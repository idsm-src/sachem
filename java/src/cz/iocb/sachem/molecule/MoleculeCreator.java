/*
 * Copyright (C) 2015-2020 Jakub Galgonek   galgonek@uochb.cas.cz
 * Copyright (C) 2008-2009 Mark Rijnbeek    markr@ebi.ac.uk
 *
 * This program is free software; you can redistribute it and/or modify it under the terms of the GNU Lesser General
 * Public License as published by the Free Software Foundation; either version 2.1 of the License, or (at your option)
 * any later version. All we ask is that proper credit is given for our work, which includes - but is not limited to -
 * adding the above copyright notice to the beginning of your source code files, and to any copyright notice that you
 * may distribute with programs based on this work.
 *
 * This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied
 * warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License for more
 * details.
 */
package cz.iocb.sachem.molecule;

import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.io.StringReader;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedList;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeoutException;
import org.openscience.cdk.CDKConstants;
import org.openscience.cdk.aromaticity.Aromaticity;
import org.openscience.cdk.aromaticity.Kekulization;
import org.openscience.cdk.atomtype.CDKAtomTypeMatcher;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.exception.InvalidSmilesException;
import org.openscience.cdk.graph.Cycles;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IAtomType;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IBond.Order;
import org.openscience.cdk.interfaces.IChemObject;
import org.openscience.cdk.interfaces.IChemObjectBuilder;
import org.openscience.cdk.interfaces.IIsotope;
import org.openscience.cdk.interfaces.IPseudoAtom;
import org.openscience.cdk.interfaces.IStereoElement;
import org.openscience.cdk.io.DefaultChemObjectReader;
import org.openscience.cdk.io.MDLV2000Reader;
import org.openscience.cdk.io.MDLV2000Writer.SPIN_MULTIPLICITY;
import org.openscience.cdk.io.MDLV3000Reader;
import org.openscience.cdk.io.RGroupQueryReader;
import org.openscience.cdk.io.formats.RGroupQueryFormat;
import org.openscience.cdk.isomorphism.matchers.IQueryBond;
import org.openscience.cdk.isomorphism.matchers.QueryBond;
import org.openscience.cdk.isomorphism.matchers.RGroupQuery;
import org.openscience.cdk.silent.AtomContainer;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;
import org.openscience.cdk.stereo.ExtendedCisTrans;
import org.openscience.cdk.stereo.ExtendedTetrahedral;
import org.openscience.cdk.tools.CDKHydrogenAdder;
import org.openscience.cdk.tools.manipulator.AtomTypeManipulator;
import cz.iocb.sachem.molecule.InChITautomerGenerator.InChITautomerException;
import cz.iocb.sachem.molecule.InChITools.InChIException;



public class MoleculeCreator
{
    /*
     * The molecules that a query is searched as: the tautomers that are searched one by one, and the molecules that
     * each stand for all their tautomers.
     */
    public static class QueryMolecule
    {
        final public String name;
        final public List<IAtomContainer> tautomers;
        final public List<Tautomerism> tautomerisms;

        QueryMolecule(String name, List<IAtomContainer> tautomers, List<Tautomerism> tautomerisms)
        {
            this.name = name;
            this.tautomers = tautomers;
            this.tautomerisms = tautomerisms;
        }
    }


    public static final String STEREO_FLAG = "STEREO_FLAG";

    /* marks a bond that is single in some tautomers of the molecule that stands for them and double in the others */
    public static final String TAUTOMER_FLAG = "TAUTOMER_FLAG";

    private static final int REQ_MODE_MIN_SB_RING_SHFT = 16;
    private static final int INCHI_QUERY_MODE = 8 << REQ_MODE_MIN_SB_RING_SHFT;
    private static final int INCHI_DB_MODE = 0;


    private static final ThreadLocal<Aromaticity> aromaticity = new ThreadLocal<Aromaticity>()
    {
        @Override
        protected Aromaticity initialValue()
        {
            return new Aromaticity(Aromaticity.Model.Daylight, Cycles.or(Cycles.all(), Cycles.cdkAromaticSet()));
        }
    };


    public static QueryMolecule translateQuery(String query, ChargeMode chargeMode, IsotopeMode isotopeMode,
            RadicalMode radicalMode, StereoMode stereoMode, AromaticityMode aromaticityMode, TautomerMode tautomerMode)
            throws CDKException, IOException, TimeoutException
    {
        return translateQuery(query, chargeMode, isotopeMode, radicalMode, stereoMode, aromaticityMode, tautomerMode,
                false, false);
    }


    /*
     * Reads a query. When its tautomers are asked for, they are made one by one, or, if the caller can search them
     * so (unified), a molecule is given as one that stands for all its tautomers wherever it can be. A caller that
     * searches whole molecules (exact) counts the hydrogens of the atoms of such a molecule, so a molecule with a
     * hydrogen that has to be matched as an atom is not given so.
     */
    public static QueryMolecule translateQuery(String query, ChargeMode chargeMode, IsotopeMode isotopeMode,
            RadicalMode radicalMode, StereoMode stereoMode, AromaticityMode aromaticityMode, TautomerMode tautomerMode,
            boolean unified, boolean exact) throws CDKException, IOException, TimeoutException
    {
        List<IAtomContainer> molecules = null;

        List<String> lines = Arrays.asList(query.split("\\n"));

        if(((RGroupQueryFormat) RGroupQueryFormat.getInstance()).matches(lines).matched())
            molecules = getMoleculesFromRGroupQuery(query);
        else if(lines.size() > 1)
            molecules = Arrays.asList(MoleculeCreator.getMoleculeFromMolfile(query));
        else
            molecules = Arrays.asList(MoleculeCreator.getMoleculeFromSmiles(query));

        for(IAtomContainer molecule : molecules)
            configureAromaticity(molecule, aromaticityMode);

        String name = molecules.size() > 0 ? molecules.get(0).getTitle() : null;

        if(name == null)
            name = "";


        List<IAtomContainer> queries = new ArrayList<IAtomContainer>();
        List<Tautomerism> tautomerisms = new ArrayList<Tautomerism>();

        if(tautomerMode == TautomerMode.IGNORE)
        {
            for(IAtomContainer molecule : molecules)
            {
                if(chargeMode == ChargeMode.IGNORE)
                    for(IAtom atom : molecule.atoms())
                        atom.setFormalCharge(0);

                if(radicalMode == RadicalMode.IGNORE)
                    for(IAtom atom : molecule.atoms())
                        atom.removeProperty(CDKConstants.SPIN_MULTIPLICITY);

                if(isotopeMode == IsotopeMode.IGNORE)
                    for(IAtom atom : molecule.atoms())
                        atom.setMassNumber(null);

                if(stereoMode == StereoMode.STRICT)
                    setStereo(molecule, new InChITools(molecule, INCHI_QUERY_MODE, false));

                queries.add(molecule);
            }
        }
        else
        {
            for(IAtomContainer molecule : molecules)
            {
                boolean resetStereo = false;

                if(isotopeMode == IsotopeMode.IGNORE)
                    for(IAtom atom : molecule.atoms())
                        atom.setMassNumber(null);

                if(stereoMode == StereoMode.STRICT && chargeMode == ChargeMode.IGNORE)
                    for(IAtom atom : molecule.atoms())
                        if(atom.getFormalCharge() != 0)
                            resetStereo = true;

                if(stereoMode == StereoMode.STRICT && radicalMode == RadicalMode.IGNORE)
                    for(IAtom atom : molecule.atoms())
                        if(atom.getProperty(CDKConstants.SPIN_MULTIPLICITY) != null)
                            resetStereo = true;


                try
                {
                    InChITools inchi = new InChITools(molecule, INCHI_QUERY_MODE, true);

                    /*
                     * The hydrogens of the heteroatoms of the tautomeric groups that the query has written as atoms
                     * move with the others, between the heteroatoms of their group, when the mode says so: they are
                     * taken from their atoms, and a molecule that stands for the tautomers has their numbers by the
                     * groups, as a matcher of it tells whether the heteroatoms of a group have so many hydrogens in a
                     * tautomer; tautomers that are made one by one get them back where their heteroatoms have
                     * hydrogens. A search of whole molecules counts the hydrogens of an atom however they are
                     * written, so it needs none of them back.
                     */
                    Map<IAtom, Integer> written = null;

                    if(tautomerMode == TautomerMode.INCHI_ALL_HYDROGENS)
                    {
                        written = takeWrittenHydrogens(molecule, inchi.getTautomericGroups());

                        if(written.isEmpty())
                            written = null;
                        else
                            inchi = new InChITools(molecule, INCHI_QUERY_MODE, true);
                    }

                    boolean placed = written != null && !exact;

                    resetStereo &= !inchi.getStereoAtoms().isEmpty() || !inchi.getStereoBonds().isEmpty();

                    if(stereoMode == StereoMode.STRICT)
                        setStereo(molecule, inchi);

                    InChITautomerGenerator generator = new InChITautomerGenerator(molecule, inchi.getTautomericBonds(),
                            inchi.getTautomericGroups());

                    if(unified && !resetStereo && !(exact && hasUncountedHydrogen(molecule))
                            && (stereoMode != StereoMode.STRICT
                                    || hasTautomerIndependentStereo(molecule, inchi.getTautomericBonds())))
                    {
                        Tautomerism tautomerism = generator.describe();

                        if(tautomerism != null)
                        {
                            if(placed)
                            {
                                List<InChITools.TautomericGroup> groups = inchi.getTautomericGroups();

                                for(int group = 0; group < groups.size(); group++)
                                {
                                    int count = 0;

                                    for(int index : groups.get(group).atoms)
                                        count += written.getOrDefault(molecule.getAtom(index), 0);

                                    tautomerism.setWrittenHydrogens(group, count);
                                }
                            }

                            if(chargeMode == ChargeMode.IGNORE)
                                for(IAtom atom : tautomerism.molecule.atoms())
                                    atom.setFormalCharge(0);

                            if(radicalMode == RadicalMode.IGNORE)
                                for(IAtom atom : tautomerism.molecule.atoms())
                                    atom.removeProperty(CDKConstants.SPIN_MULTIPLICITY);

                            /* a molecule that has no tautomer is searched as no molecule */
                            if(!tautomerism.isEmpty())
                                tautomerisms.add(tautomerism);

                            continue;
                        }
                    }

                    for(IAtomContainer tautomer : generator.generate())
                    {
                        if(chargeMode == ChargeMode.IGNORE)
                            for(IAtom atom : tautomer.atoms())
                                atom.setFormalCharge(0);

                        if(radicalMode == RadicalMode.IGNORE)
                            for(IAtom atom : tautomer.atoms())
                                atom.removeProperty(CDKConstants.SPIN_MULTIPLICITY);

                        if(resetStereo)
                        {
                            /* fix stereo */
                            InChITools tautomerInchi = new InChITools(tautomer, INCHI_QUERY_MODE, false);

                            HashSet<IChemObject> stereo = new HashSet<IChemObject>();
                            stereo.addAll(tautomerInchi.getStereoAtoms());
                            stereo.addAll(tautomerInchi.getStereoBonds());

                            /* the tautomer is a clone of the molecule, its atoms and bonds keep their indices */
                            for(IAtom atom : inchi.getStereoAtoms())
                            {
                                IAtom tautomerAtom = tautomer.getAtom(molecule.indexOf(atom));

                                if(!stereo.contains(tautomerAtom))
                                    tautomerAtom.removeProperty(STEREO_FLAG);
                            }

                            for(IBond bond : inchi.getStereoBonds())
                            {
                                IBond tautomerBond = tautomer.getBond(molecule.indexOf(bond));

                                if(!stereo.contains(tautomerBond))
                                    tautomerBond.removeProperty(STEREO_FLAG);
                            }
                        }

                        if(placed)
                            queries.addAll(placeWrittenHydrogens(tautomer, molecule, inchi.getTautomericGroups(),
                                    written));
                        else
                            queries.add(tautomer);
                    }
                }
                catch(InChIException e)
                {
                    throw new InChITautomerException(e.getMessage());
                }
            }
        }

        return new QueryMolecule(name, queries, tautomerisms);
    }


    /*
     * Takes the hydrogens that are written as atoms from the heteroatoms of the tautomeric groups of a molecule (see
     * Tautomerism.holdsWrittenHydrogens), which have them as hydrogens that are not written then. Only the plain
     * hydrogens are taken, and none that the stereo of the molecule is told by. Returns the numbers of the hydrogens
     * taken, by their atoms.
     */
    private static Map<IAtom, Integer> takeWrittenHydrogens(IAtomContainer molecule,
            List<InChITools.TautomericGroup> groups)
    {
        Set<IAtom> kept = new HashSet<IAtom>();

        for(IStereoElement<?, ?> element : molecule.stereoElements())
        {
            for(Object carrier : element.getCarriers())
            {
                if(carrier instanceof IAtom)
                    kept.add((IAtom) carrier);
                else if(carrier instanceof IBond)
                    for(IAtom atom : ((IBond) carrier).atoms())
                        kept.add(atom);
            }
        }

        Map<IAtom, List<IAtom>> hydrogens = new LinkedHashMap<IAtom, List<IAtom>>();

        for(InChITools.TautomericGroup group : groups)
        {
            for(int index : group.atoms)
            {
                IAtom atom = molecule.getAtom(index);
                List<IAtom> taken = new ArrayList<IAtom>();

                if(atom.getImplicitHydrogenCount() == null || !Tautomerism.holdsWrittenHydrogens(atom))
                    continue;

                for(IAtom neighbour : molecule.getConnectedAtomsList(atom))
                    if(isPlainHydrogen(molecule, neighbour) && !kept.contains(neighbour))
                        taken.add(neighbour);

                if(!taken.isEmpty())
                    hydrogens.put(atom, taken);
            }
        }

        Map<IAtom, Integer> result = new LinkedHashMap<IAtom, Integer>();

        for(Map.Entry<IAtom, List<IAtom>> entry : hydrogens.entrySet())
        {
            for(IAtom hydrogen : entry.getValue())
                molecule.removeAtom(hydrogen);

            IAtom atom = entry.getKey();

            atom.setImplicitHydrogenCount(atom.getImplicitHydrogenCount() + entry.getValue().size());
            result.put(atom, entry.getValue().size());
        }

        return result;
    }


    /*
     * Gives a tautomer of a molecule back the hydrogens that were written as atoms and taken from the heteroatoms of
     * its tautomeric groups: the heteroatoms of a group get as many of their hydrogens written as atoms as the
     * heteroatoms of the group had in the molecule together, in every way in which the hydrogens that they have in
     * the tautomer allow it. The tautomer has the atoms of the molecule, in their order.
     */
    private static List<IAtomContainer> placeWrittenHydrogens(IAtomContainer tautomer, IAtomContainer molecule,
            List<InChITools.TautomericGroup> groups, Map<IAtom, Integer> written) throws CDKException
    {
        List<IAtomContainer> result = new ArrayList<IAtomContainer>();

        result.add(tautomer);

        for(InChITools.TautomericGroup group : groups)
        {
            int count = 0;

            for(int index : group.atoms)
                count += written.getOrDefault(molecule.getAtom(index), 0);

            if(count == 0)
                continue;

            List<IAtomContainer> placed = new ArrayList<IAtomContainer>();

            for(IAtomContainer variant : result)
                placeWrittenHydrogens(variant, group.atoms, 0, count, placed);

            result = placed;
        }

        return result;
    }


    /*
     * Adds the copies of a molecule in which the atoms from the given one on have the given number of their
     * hydrogens written as atoms together; an atom that may not have the written hydrogens of its group has none.
     */
    private static void placeWrittenHydrogens(IAtomContainer molecule, List<Integer> atoms, int position, int count,
            List<IAtomContainer> result) throws CDKException
    {
        if(position == atoms.size())
        {
            if(count == 0)
                result.add(molecule);

            return;
        }

        IAtom candidate = molecule.getAtom(atoms.get(position));
        int hydrogens = Tautomerism.holdsWrittenHydrogens(candidate) ? candidate.getImplicitHydrogenCount() : 0;

        for(int placed = 0; placed <= Math.min(count, hydrogens); placed++)
        {
            IAtomContainer variant = molecule;

            if(placed > 0)
            {
                try
                {
                    variant = molecule.clone();
                }
                catch(CloneNotSupportedException e)
                {
                    throw new CDKException("molecule cloning is not supported", e);
                }

                IAtom atom = variant.getAtom(atoms.get(position));

                atom.setImplicitHydrogenCount(hydrogens - placed);

                /* a hydrogen is among the last atoms of a molecule */
                for(int i = 0; i < placed; i++)
                {
                    IAtom hydrogen = variant.getBuilder().newInstance(IAtom.class, "H");

                    hydrogen.setImplicitHydrogenCount(0);
                    variant.addAtom(hydrogen);
                    variant.addBond(variant.getBuilder().newInstance(IBond.class, atom, hydrogen, IBond.Order.SINGLE));
                }
            }

            placeWrittenHydrogens(variant, atoms, position + 1, count - placed, result);
        }
    }


    /* tells whether an atom is a hydrogen of one atom that has no charge, isotope or radical of its own */
    private static boolean isPlainHydrogen(IAtomContainer molecule, IAtom atom)
    {
        if(atom instanceof IPseudoAtom || atom.getAtomicNumber() == null || atom.getAtomicNumber() != 1)
            return false;

        if(atom.getFormalCharge() != null && atom.getFormalCharge() != 0 || atom.getMassNumber() != null
                || atom.getProperty(CDKConstants.SPIN_MULTIPLICITY) != null)
            return false;

        List<IAtom> neighbours = molecule.getConnectedAtomsList(atom);

        return neighbours.size() == 1 && !(neighbours.get(0) instanceof IPseudoAtom)
                && neighbours.get(0).getAtomicNumber() != null && neighbours.get(0).getAtomicNumber() != 1;
    }


    /*
     * Tells whether a molecule has a hydrogen that a matcher may have to match as an atom instead of counting it for
     * the atom that has it: one that is not a plain hydrogen of one heavy atom.
     */
    private static boolean hasUncountedHydrogen(IAtomContainer molecule)
    {
        for(IAtom atom : molecule.atoms())
        {
            if(atom instanceof IPseudoAtom || atom.getAtomicNumber() == null || atom.getAtomicNumber() != 1)
                continue;

            if(atom.getFormalCharge() != null && atom.getFormalCharge() != 0 || atom.getMassNumber() != null
                    || atom.getProperty(CDKConstants.SPIN_MULTIPLICITY) != null)
                return true;

            List<IAtom> neighbours = molecule.getConnectedAtomsList(atom);

            if(neighbours.size() != 1 || neighbours.get(0) instanceof IPseudoAtom
                    || neighbours.get(0).getAtomicNumber() == null || neighbours.get(0).getAtomicNumber() == 1)
                return true;
        }

        return false;
    }


    /*
     * Tells whether the stereo of a molecule is the same in all its tautomers, as the binary molecule records it and
     * as the matcher compares it. Both depend on the orders of the bonds only where they follow cumulated double
     * bonds, so the stereo is taken for dependent whenever an atom or a bond that has stereo touches a bond in which
     * the tautomers may differ, has more double bonds than one, or is described by a cumulene.
     */
    private static boolean hasTautomerIndependentStereo(IAtomContainer molecule, List<Integer> tautomericBonds)
    {
        for(IStereoElement<?, ?> element : molecule.stereoElements())
            if(element instanceof ExtendedTetrahedral || element instanceof ExtendedCisTrans)
                return false;

        HashSet<IAtom> changing = new HashSet<IAtom>();

        for(int index : tautomericBonds)
            for(IAtom atom : molecule.getBond(index).atoms())
                changing.add(atom);

        for(IAtom atom : molecule.atoms())
            if(Boolean.TRUE.equals(atom.getProperty(STEREO_FLAG))
                    && (changing.contains(atom) || hasCumulatedBonds(molecule, atom)))
                return false;

        for(IBond bond : molecule.bonds())
            if(Boolean.TRUE.equals(bond.getProperty(STEREO_FLAG)))
                for(IAtom atom : bond.atoms())
                    if(changing.contains(atom) || hasCumulatedBonds(molecule, atom))
                        return false;

        return true;
    }


    private static boolean hasCumulatedBonds(IAtomContainer molecule, IAtom atom)
    {
        int count = 0;

        for(IBond bond : molecule.getConnectedBondsList(atom))
            if(bond.getOrder() == Order.DOUBLE)
                count++;

        return count > 1;
    }


    public static IAtomContainer translateMolecule(String mol, boolean inchiStereo) throws CDKException, IOException
    {
        return translateMolecule(mol, AromaticityMode.AUTO, inchiStereo);
    }


    public static IAtomContainer translateMolecule(String mol, AromaticityMode aromaticityMode, boolean inchiStereo)
            throws CDKException, IOException
    {
        IAtomContainer molecule = mol.contains("\n") ? getMoleculeFromMolfile(mol) : getMoleculeFromSmiles(mol);

        configureAromaticity(molecule, aromaticityMode);

        /* the query bonds (of no order) are left out while InChI determines the stereo */
        List<IBond> otherBonds = new LinkedList<IBond>();

        for(IBond bond : molecule.bonds())
            if(bond instanceof IQueryBond)
                otherBonds.add(bond);

        for(IBond bond : otherBonds)
            molecule.removeBond(bond);

        if(inchiStereo)
            setStereo(molecule, new InChITools(molecule, INCHI_DB_MODE, false));

        for(IBond bond : otherBonds)
            molecule.addBond(bond);

        return molecule;
    }


    private static IAtomContainer getMoleculeFromMolfile(String mol) throws CDKException, IOException
    {
        final String v30 = "M  V30 BEGIN CTAB";

        DefaultChemObjectReader mdlReader = mol.contains(v30) ? new MDLV3000Reader() : new MDLV2000Reader();
        mdlReader.getSetting("AddStereoElements").setSetting("false");
        mdlReader.setReader(new StringReader(mol));

        try
        {
            IAtomContainer molecule = mdlReader.read(new AtomContainer());
            sanitizeMolecule(molecule);
            return molecule;
        }
        catch(Exception e)
        {
            throw new CDKException("cannot parse molfile: " + e.getMessage());
        }
        finally
        {
            mdlReader.close();
        }
    }


    private static IAtomContainer getMoleculeFromSmiles(String smiles) throws CDKException
    {
        SmilesParser sp = new SmilesParser(SilentChemObjectBuilder.getInstance());
        IAtomContainer molecule;

        try
        {
            molecule = sp.parseSmiles(smiles);
        }
        catch(InvalidSmilesException e)
        {
            sp.kekulise(false);
            molecule = sp.parseSmiles(smiles);
        }

        /* the atoms are still in the order of the text here */
        SmilesStereo.repair(molecule, smiles);

        sanitizeMolecule(molecule);

        molecule.setTitle(smiles);

        return molecule;
    }


    private static List<IAtomContainer> getMoleculesFromRGroupQuery(String rgroup) throws CDKException, IOException
    {
        try(RGroupQueryReader reader = new RGroupQueryReader(new ByteArrayInputStream(rgroup.getBytes())))
        {
            RGroupQuery rGroupQuery = reader.read(new RGroupQuery(SilentChemObjectBuilder.getInstance()));
            List<IAtomContainer> molecules = rGroupQuery.getAllConfigurations();

            for(IAtomContainer molecule : molecules)
                sanitizeMolecule(molecule);

            return molecules;
        }
    }


    private static void sanitizeMolecule(IAtomContainer molecule) throws CDKException
    {
        IChemObjectBuilder builder = molecule.getBuilder();

        for(int i = 0; i < molecule.getAtomCount(); i++)
        {
            IAtom atom = molecule.getAtom(i);

            /* a query atom of no element, like an atom list of a molfile, has no counterpart in a binary molecule */
            if(atom.getAtomicNumber() == null && !(atom instanceof IPseudoAtom))
                throw new CDKException("query atoms other than pseudo atoms (e.g. atom lists) are not supported");

            if(atom instanceof IPseudoAtom)
            {
                atom.setAtomicNumber(0);

                String symbol = ((IPseudoAtom) atom).getLabel();

                if(symbol.equals("D") || symbol.equals("T"))
                {
                    IIsotope isotope = builder.newInstance(IIsotope.class, "H", symbol.equals("D") ? 2 : 3);
                    IAtom hydrogen = builder.newInstance(IAtom.class, isotope);
                    hydrogen.setFormalCharge(atom.getFormalCharge());
                    hydrogen.setPoint3d(atom.getPoint3d());
                    hydrogen.setPoint2d(atom.getPoint2d());

                    molecule.setAtom(i, hydrogen);
                }
                else if(symbol.equals("Mu-"))
                {
                    ((IPseudoAtom) atom).setLabel("Mu");
                    atom.setCharge(-1.0);
                }
            }
        }


        /*
         * A radical given by single electrons, as CXSMILES gives it, gets the multiplicity that the readers of molfiles
         * set and from which the radicals are written, mapped as the MDL writer of CDK maps the electrons.
         */
        for(IAtom atom : molecule.atoms())
        {
            if(atom.getProperty(CDKConstants.SPIN_MULTIPLICITY) == null)
            {
                int electrons = molecule.getConnectedSingleElectronsCount(atom);

                if(electrons == 1)
                    atom.setProperty(CDKConstants.SPIN_MULTIPLICITY, SPIN_MULTIPLICITY.Monovalent);
                else if(electrons == 2)
                    atom.setProperty(CDKConstants.SPIN_MULTIPLICITY, SPIN_MULTIPLICITY.DivalentSinglet);
            }
        }


        CDKAtomTypeMatcher matcher = CDKAtomTypeMatcher.getInstance(molecule.getBuilder());

        for(IAtom atom : molecule.atoms())
        {
            if(atom.getImplicitHydrogenCount() == null)
            {
                if(molecule.getConnectedBondsList(atom).stream().noneMatch(b -> b instanceof QueryBond))
                {
                    IAtomType type = matcher.findMatchingAtomType(molecule, atom);
                    AtomTypeManipulator.configure(atom, type);
                    CDKHydrogenAdder adder = CDKHydrogenAdder.getInstance(molecule.getBuilder());
                    adder.addImplicitHydrogens(molecule, atom);
                }
                else
                {
                    atom.setImplicitHydrogenCount(0);
                }
            }
        }

        kekulize(withPlainBonds(molecule));

        molecule.setAtoms(BinaryMoleculeSort.atomsByFrequency(molecule));
    }


    /*
     * A molfile with query bonds is read into a QueryAtomContainer, whose atoms and bonds have no index, which the
     * kekulization and the aromaticity perception of CDK need, and whose query bonds have no order. Both therefore work
     * on a container of the atoms and the bonds of a molecule in which a single bond stands for each query bond, so
     * that its atoms keep their valence. The container refers to the same atoms and other bonds, so what the
     * kekulization and the perception set holds for the molecule, whose rings are aromatic then also when it has a
     * query bond.
     */
    private static IAtomContainer withPlainBonds(IAtomContainer molecule)
    {
        IAtomContainer container = new AtomContainer();

        for(IAtom atom : molecule.atoms())
            container.addAtom(atom);

        for(IBond bond : molecule.bonds())
        {
            if(bond instanceof IQueryBond || bond.getOrder() == null)
                container.addBond(container.getBuilder().newInstance(IBond.class, bond.getBegin(), bond.getEnd(),
                        Order.SINGLE));
            else
                container.addBond(bond);
        }

        return container;
    }


    private static void configureAromaticity(IAtomContainer molecule, AromaticityMode aromaticityMode)
            throws CDKException
    {
        IAtomContainer container = withPlainBonds(molecule);

        for(IBond bond : container.bonds())
            if(bond.getOrder() == Order.UNSET)
                return;

        switch(aromaticityMode)
        {
            case PRESERVE:
                return;

            case AUTO:
                if(molecule.getFlag(IChemObject.AROMATIC))
                    return;

                for(IBond bond : molecule.bonds())
                    if(bond.isAromatic())
                        return;

            case DETECT:
                aromaticity.get().apply(container);
        }
    }


    /*
     * Gives the aromatic bonds that have no order, as a molfile or SMILES gives them, the orders of a Kekule
     * structure. The kekulization of CDK takes every bond between two atoms that still need a double bond for one
     * that may become double, so a single bond between two aromatic rings, like the two of biphenylene, could come out
     * as a double bond, depending on the order of the bonds. It is therefore given the bonds without an order alone:
     * the other bonds of their atoms are counted as hydrogens, which leaves the valences of the atoms as they are. A
     * molecule that has no such structure keeps its bonds without orders.
     */
    private static void kekulize(IAtomContainer molecule)
    {
        List<IBond> unset = new ArrayList<IBond>();

        for(IBond bond : molecule.bonds())
            if(bond.getOrder() == Order.UNSET && bond.isAromatic())
                unset.add(bond);

        if(unset.isEmpty())
            return;


        /* what the bonds that keep their orders add to the valences of their atoms, as the kekulization counts them */
        int[] valences = new int[molecule.getAtomCount()];
        boolean[] excluded = new boolean[molecule.getAtomCount()];

        for(IBond bond : molecule.bonds())
        {
            if(bond.getOrder() == Order.UNSET && bond.isAromatic())
                continue;

            int order = bond.getOrder() != null ? bond.getOrder().numeric() : 1;

            for(IAtom atom : new IAtom[] { bond.getBegin(), bond.getEnd() })
            {
                int index = molecule.indexOf(atom);

                valences[index] += order == 2 ? 2 : 1;

                /* an atom of a triple bond gets no double bond */
                if(order > 2)
                    excluded[index] = true;
            }
        }


        IAtomContainer container = new AtomContainer();
        int[] positions = new int[molecule.getAtomCount()];
        Arrays.fill(positions, -1);

        for(IBond bond : unset)
        {
            for(IAtom atom : new IAtom[] { bond.getBegin(), bond.getEnd() })
            {
                int index = molecule.indexOf(atom);

                if(positions[index] >= 0)
                    continue;

                Integer hydrogens = atom.getImplicitHydrogenCount();
                IAtom copy = container.getBuilder().newInstance(IAtom.class);

                copy.setAtomicNumber(atom.getAtomicNumber());
                copy.setFormalCharge(atom.getFormalCharge());
                copy.setImplicitHydrogenCount(hydrogens != null ? Integer.valueOf(hydrogens + valences[index]) : null);
                copy.setIsAromatic(atom.isAromatic() && !excluded[index]);

                positions[index] = container.getAtomCount();
                container.addAtom(copy);
            }
        }

        for(IBond bond : unset)
        {
            IBond copy = container.getBuilder().newInstance(IBond.class,
                    container.getAtom(positions[molecule.indexOf(bond.getBegin())]),
                    container.getAtom(positions[molecule.indexOf(bond.getEnd())]), Order.UNSET);

            copy.setIsAromatic(true);
            container.addBond(copy);
        }


        try
        {
            Kekulization.kekulize(container);
        }
        catch(CDKException e)
        {
            return;
        }

        for(int i = 0; i < unset.size(); i++)
            unset.get(i).setOrder(container.getBond(i).getOrder());
    }


    private static void setStereo(IAtomContainer molecule, InChITools inchi)
    {
        molecule.setStereoElements(inchi.getStereoElements());

        for(IAtom atom : inchi.getStereoAtoms())
            atom.setProperty(STEREO_FLAG, Boolean.TRUE);

        for(IBond bond : inchi.getStereoBonds())
            if(!bond.isAromatic())
                bond.setProperty(STEREO_FLAG, Boolean.TRUE);
    }
}
