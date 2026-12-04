package cz.iocb.sachem.molecule;

import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IBond.Order;
import org.openscience.cdk.interfaces.IStereoElement;
import org.openscience.cdk.interfaces.ITetrahedralChirality.Stereo;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;
import org.openscience.cdk.stereo.ExtendedCisTrans;
import org.openscience.cdk.stereo.ExtendedTetrahedral;



/*
 * Puts right the stereo of cumulated double bonds that the parser of CDK makes of a SMILES, where the parser is
 * wrong (CDK 2.14.1 with Beam 1.4):
 *
 * - An allene is read as its mirror image when an end atom of it closes a ring (the parser has the winding for the
 *   neighbours of an end atom in the order of their numbers, but gives them in the order of the bonds of the atom),
 *   and when its first end atom has a neighbour written after its double bond while the neighbours of the other end
 *   are written in the other order than their numbers, as after a ring opened there (the neighbours of the two ends
 *   get mixed up). So the configuration of an allene is read from the text here: the neighbours of the end atoms in
 *   the order in which the text has them, with the mark of the middle atom. Whether the parser does any of this is
 *   asked once, by reading three texts of one molecule: a parser that reads them alike is left alone.
 *
 * - The configuration that the directions of bonds give to an odd number of cumulated double bonds is not read when
 *   the bonds are written from one of their inner atoms, as the parser follows such bonds only from the atom of an
 *   end bond that is written first. It is read from the text here, for the bonds that the parser has made no stereo
 *   element of; a parser that makes them leaves nothing to do.
 *
 * Both are reported to the authors of CDK; the molecules given as molfiles are not concerned.
 */
final class SmilesStereo
{
    /*
     * Texts of one enantiomer: one that the parser reads right, one with an end atom that closes a ring, and one
     * whose first end atom has a neighbour after its double bond while the other end opens a ring.
     */
    private static final String PLAIN_ALLENE = "C1C(=[C@]=C(F)Cl)C1C";
    private static final String[] OTHER_ALLENES = { "CC1CC1=[C@]=C(F)Cl", "FC(=[C@@]=C1CC1C)Cl" };

    /* whether the parser reads some of the texts as the mirror image of the others; null before it is asked */
    private static Boolean mirroring = null;


    /*
     * Puts right the stereo elements of a molecule as the parser has made it of a SMILES, with its atoms in the
     * order of the text.
     */
    static void repair(IAtomContainer molecule, String smiles)
    {
        if(!hasCumulatedBonds(molecule))
            return;

        List<IStereoElement<?, ?>> elements = new ArrayList<IStereoElement<?, ?>>();
        Set<IBond> configured = new HashSet<IBond>();
        Notation[] notation = new Notation[1];
        boolean changed = false;

        for(IStereoElement<?, ?> element : molecule.stereoElements())
        {
            if(element instanceof ExtendedTetrahedral && isMirroring())
            {
                ExtendedTetrahedral read = readAllene(molecule, smiles, notation, (ExtendedTetrahedral) element);

                changed |= read != element;
                element = read;
            }
            else if(element instanceof ExtendedCisTrans)
            {
                configured.add(((ExtendedCisTrans) element).getFocus());
            }

            elements.add(element);
        }

        changed |= addGeometries(molecule, smiles, notation, configured, elements);

        if(changed)
            molecule.setStereoElements(new ArrayList<IStereoElement>(elements));
    }


    /* the notation of the text of a molecule, read when it is asked for first; null when it cannot be read */
    private static Notation getNotation(IAtomContainer molecule, String smiles, Notation[] notation)
    {
        if(notation[0] == null)
            notation[0] = Notation.read(smiles, molecule);

        return notation[0];
    }


    private static boolean hasCumulatedBonds(IAtomContainer molecule)
    {
        for(IAtom atom : molecule.atoms())
            if(atom.getBondCount() == 2 && getDoubleBonds(molecule, atom).size() == 2)
                return true;

        return false;
    }


    private static List<IBond> getDoubleBonds(IAtomContainer molecule, IAtom atom)
    {
        List<IBond> bonds = new ArrayList<IBond>(2);

        for(IBond bond : molecule.getConnectedBondsList(atom))
            if(bond.getOrder() == Order.DOUBLE)
                bonds.add(bond);

        return bonds;
    }


    /*
     * Reads the element of an allene from the text: the neighbours of its end atoms in the order of the text, a
     * neighbour that an end does not have (a hydrogen or a lone pair, for which the end atom itself stands) where the
     * text has it, and the winding that the mark of the middle atom says for them. Where the neighbour of an end
     * that leads to the middle atom comes among the others does not matter, nor which end comes first: either only
     * turns the four atoms round. The element of the parser is given back when the text cannot be read so.
     */
    private static ExtendedTetrahedral readAllene(IAtomContainer molecule, String smiles, Notation[] holder,
            ExtendedTetrahedral element)
    {
        Notation notation = getNotation(molecule, smiles, holder);

        if(notation == null)
            return element;

        IAtom focus = element.focus();
        Stereo winding = getWinding(notation.atoms[molecule.indexOf(focus)]);
        IAtom[] terminals = element.findTerminalAtoms(molecule);
        IAtom[] peripherals = new IAtom[4];
        int count = 0;

        if(winding == null)
            return element;

        for(IAtom terminal : terminals)
        {
            List<IBond> doubles = getDoubleBonds(molecule, terminal);

            if(doubles.size() != 1 || terminal.getBondCount() < 2 || terminal.getBondCount() > 3)
                return element;

            int inner = molecule.indexOf(doubles.get(0).getOther(terminal));

            for(int neighbour : notation.orders[molecule.indexOf(terminal)])
            {
                if(neighbour == inner || neighbour == Notation.IMPLICIT && terminal.getBondCount() == 3)
                    continue;

                peripherals[count++] = neighbour == Notation.IMPLICIT ? terminal : molecule.getAtom(neighbour);
            }
        }

        return new ExtendedTetrahedral(focus, peripherals, winding);
    }


    /* the winding that the mark of an atom of a text says: of @ and @AL1, and of @@ and @AL2; null for another one */
    private static Stereo getWinding(String atom)
    {
        int mark = atom != null ? atom.indexOf('@') : -1;

        if(mark < 0)
            return null;

        String rest = atom.substring(mark + 1);

        if(rest.startsWith("AL1"))
            return Stereo.ANTI_CLOCKWISE;
        else if(rest.startsWith("AL2") || rest.startsWith("@"))
            return Stereo.CLOCKWISE;
        else if(rest.length() >= 2 && Character.isUpperCase(rest.charAt(0)) && Character.isUpperCase(rest.charAt(1))
                && rest.length() >= 3 && Character.isDigit(rest.charAt(2)))
            return null;

        return Stereo.ANTI_CLOCKWISE;
    }


    /*
     * Tells whether the parser reads an allene as its mirror image where it is known to: whether it reads the texts
     * of one enantiomer as different ones. A parser that cannot be asked is taken to read them alike.
     */
    private static synchronized boolean isMirroring()
    {
        if(mirroring == null)
        {
            try
            {
                boolean plain = isClockwise(PLAIN_ALLENE);

                mirroring = false;

                for(String other : OTHER_ALLENES)
                    if(isClockwise(other) != plain)
                        mirroring = true;
            }
            catch(Exception e)
            {
                mirroring = false;
            }
        }

        return mirroring;
    }


    /*
     * The winding that the parser gives to the allene of a text, told for the neighbours of either end taken by their
     * elements and hydrogens, so that it does not depend on the order of the atoms of the text.
     */
    private static boolean isClockwise(String smiles) throws Exception
    {
        IAtomContainer molecule = new SmilesParser(SilentChemObjectBuilder.getInstance()).parseSmiles(smiles);

        for(IStereoElement<?, ?> element : molecule.stereoElements())
        {
            if(element instanceof ExtendedTetrahedral)
            {
                ExtendedTetrahedral allene = (ExtendedTetrahedral) element;
                IAtom[] peripherals = allene.peripherals();
                boolean clockwise = allene.winding() == Stereo.CLOCKWISE;

                for(int end = 0; end < 4; end += 2)
                    if(getRank(peripherals[end]) > getRank(peripherals[end + 1]))
                        clockwise = !clockwise;

                return clockwise;
            }
        }

        throw new IllegalStateException();
    }


    private static int getRank(IAtom atom)
    {
        return 16 * atom.getAtomicNumber() + atom.getImplicitHydrogenCount();
    }


    /*
     * Adds the elements of the odd numbers of cumulated double bonds that have a bond with a direction at either end
     * and that the parser has made no element of (those whose middle bonds are not among the configured ones).
     * Returns whether any was added.
     */
    private static boolean addGeometries(IAtomContainer molecule, String smiles, Notation[] holder,
            Set<IBond> configured, List<IStereoElement<?, ?>> elements)
    {
        boolean added = false;

        for(IAtom start : molecule.atoms())
        {
            List<IBond> doubles = getDoubleBonds(molecule, start);

            /* an end atom has one double bond, and other bonds besides */
            if(doubles.size() != 1 || start.getBondCount() < 2)
                continue;

            List<IBond> chain = new ArrayList<IBond>();
            IAtom before = start;
            IAtom atom = doubles.get(0).getOther(start);

            chain.add(doubles.get(0));

            while(atom.getBondCount() == 2 && chain.size() <= molecule.getBondCount())
            {
                List<IBond> bonds = getDoubleBonds(molecule, atom);

                if(bonds.size() != 2)
                    break;

                IBond next = bonds.get(0).equals(chain.get(chain.size() - 1)) ? bonds.get(1) : bonds.get(0);

                before = atom;
                atom = next.getOther(atom);
                chain.add(next);
            }

            /* the bonds are come to from both their ends */
            if(chain.size() < 3 || chain.size() % 2 == 0 || molecule.indexOf(start) > molecule.indexOf(atom))
                continue;

            if(getDoubleBonds(molecule, atom).size() != 1 || configured.contains(chain.get(chain.size() / 2)))
                continue;

            Notation notation = getNotation(molecule, smiles, holder);

            if(notation == null)
                return added;

            IBond[] carriers = new IBond[2];
            boolean[] up = new boolean[2];

            if(!findDirection(molecule, notation, start, chain.get(0), carriers, up, 0)
                    || !findDirection(molecule, notation, atom, chain.get(chain.size() - 1), carriers, up, 1))
                continue;

            elements.add(new ExtendedCisTrans(chain.get(chain.size() / 2), carriers,
                    up[0] == up[1] ? IStereoElement.TOGETHER : IStereoElement.OPPOSITE));
            added = true;
        }

        return added;
    }


    /*
     * Finds the bond of an end atom of cumulated double bonds that has a direction, and whether it goes up as it is
     * looked at from the atom. As the parser does for a double bond, the first such bond is taken, and none when
     * another one goes the same way, which two bonds of an atom cannot.
     */
    private static boolean findDirection(IAtomContainer molecule, Notation notation, IAtom end, IBond cumulated,
            IBond[] carriers, boolean[] up, int place)
    {
        int index = molecule.indexOf(end);
        boolean found = false;

        for(IBond bond : molecule.getConnectedBondsList(end))
        {
            if(bond.equals(cumulated))
                continue;

            int other = molecule.indexOf(bond.getOther(end));
            Boolean direction = getDirection(notation, index, other);

            if(direction == null)
                continue;

            if(found && up[place] == direction)
                return false;

            if(!found)
            {
                carriers[place] = bond;
                up[place] = direction;
                found = true;
            }
        }

        return found;
    }


    /*
     * Whether the bond of two atoms goes up as it is looked at from the first one of them; null when the text gives
     * the bond no direction. The direction of a bond is that of the way from the atom that the bond is written
     * from; a bond that closes a ring may have it written at either atom, from which it is told then.
     */
    private static Boolean getDirection(Notation notation, int atom, int other)
    {
        for(int way = 0; way < 2; way++)
        {
            long key = way == 0 ? Notation.key(atom, other) : Notation.key(other, atom);
            String[] texts = { notation.bonds.get(key), notation.closures.get(key) };

            for(int place = 0; place < 2; place++)
            {
                if(texts[place] == null || !texts[place].equals("/") && !texts[place].equals("\\"))
                    continue;

                /* the text of a ring closure is written from the atom that closes the ring */
                boolean leaving = (way == 0) == (place == 0);

                return texts[place].equals("/") == leaving;
            }
        }

        return null;
    }
}
