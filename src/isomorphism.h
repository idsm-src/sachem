/*
 * Copyright (C) 2001
 *   Dipartimento di Informatica e Sistemistica,
 *   Universita degli studi di Napoli ``Federico II'
 *   <http://amalfi.dis.unina.it>
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy of this software and
 * associated documentation files (the "Software"), to deal in the Software without restriction, including
 * without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
 * of the Software, and to permit persons to whom the Software is furnished to do so, subject to the
 * following conditions:
 *
 *  1. The above copyright notice and this permission notice shall be included in all copies or substantial
 *      portions of the Software, together with the associated disclaimers.
 *  2. Any modification to the standard distribution of the Software shall be mentioned in a prominent notice
 *      in the documentation provided with the modified distribution, stating clearly how, when and by
 *      whom the Software has been modified.
 *  3. Either the modified distribution shall contain the entire sourcecode of the standard distribution of the
 *      Software, or the documentation shall provide instructions on where the source code of the standard
 *      distribution of the Software can be obtained.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
 * INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR
 * PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE
 * FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
 * OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
 * DEALINGS IN THE SOFTWARE.
 */

#ifndef ISOMORPHISM_H__
#define ISOMORPHISM_H__

#include <stdbool.h>
#include <jni.h>
#include "enviroment.h"
#include "memory.h"
#include "molecule.h"
#include "smarts.h"


#define UNDEFINED_CORE              -1
#define is_core_defined(value)      ((value) >= 0)


typedef enum
{
    SEARCH_SUBSTRUCTURE = 0,
    SEARCH_EXACT = 1
}
SearchMode;


typedef enum
{
    CHARGE_IGNORE = 0,
    CHARGE_DEFAULT_AS_UNCHARGED = 1,
    CHARGE_DEFAULT_AS_ANY = 2
}
ChargeMode;


typedef enum
{
    ISOTOPE_IGNORE = 0,
    ISOTOPE_DEFAULT_AS_STANDARD = 1,
    ISOTOPE_DEFAULT_AS_ANY = 2
}
IsotopeMode;


typedef enum
{
    RADICAL_IGNORE = 0,
    RADICAL_DEFAULT_AS_STANDARD = 1,
    RADICAL_DEFAULT_AS_ANY = 2
}
RadicalMode;


typedef enum
{
    STEREO_IGNORE = 0,
    STEREO_STRICT = 1
}
StereoMode;


/*
 * The type that a query has for a bond that is single in some of the tautomers that the query stands for and double
 * in the others. A stored molecule has no bond of this type.
 */
#define BOND_TAUTOMERIC             16


typedef struct
{
    AtomIdx targetSelector;
    AtomIdx targetIdx;
}
VF2Undo;


#define STEREO_FRAME_NONE           0       /* the query does not have the atoms that would tell the configuration */
#define STEREO_FRAME_TETRAHEDRAL    1       /* the neighbours of an atom */
#define STEREO_FRAME_ENDS           2       /* the neighbours of the atoms at the ends of a double bond or of cumulated ones */


/*
 * An atom or a bond of a query whose stereo a mapping is to keep, with the atoms of the query that its configuration is
 * told by: the neighbours of a tetrahedral atom, in the order of their indexes; or the neighbours of the two atoms at
 * the ends of a double bond, or of cumulated double bonds that have the atom or the bond in their middle, two for each
 * end, the one of the lower index first. MAX_ATOM_IDX stands for a neighbour that the query does not have. A mapping is
 * compared as soon as it maps all these atoms, so that the mappings that only extend a wrong one are not looked for.
 */
typedef struct
{
    int16_t item;                       /* the atom, or the bond increased by one and negated */
    int16_t length;                     /* the pairs that a mapping has when the stereo can be compared */
    int8_t kind;
    int8_t size;                        /* the number of the neighbours of a tetrahedral atom */
    AtomIdx atoms[4];
    AtomIdx ends[2];                    /* the atoms at the ends, and the atoms before them from the middle */
    AtomIdx befores[2];
}
VF2Stereo;


/*
 * The tautomerism of a query that stands for all its tautomers, by which the matcher tells whether a mapping of the
 * query maps one of them.
 *
 * The tautomers differ in the bonds of the tautomerism, in the mobile hydrogens of the atoms of its groups, and in the
 * negative charges that replace some of those hydrogens. In a tautomer, every atom of the tautomerism has as many
 * double bonds of the tautomerism and mobile hydrogens together as it needs (an atom of no group has no mobile
 * hydrogen), the atoms of a group have all the mobile hydrogens of the group together, and all its charges, an atom
 * having no more charges than mobile hydrogens. The bonds of the tautomerism that are not aromatic have the type
 * BOND_TAUTOMERIC in the query, so a mapping gives their orders; the aromatic ones are aromatic in every tautomer,
 * whatever their orders, so the orders are looked for.
 *
 * The tautomerism falls into parts that do not depend on each other (the atoms that no bond of the tautomerism and no
 * group joins are in different parts): what a tautomer has in one part can be had with whatever a tautomer has in
 * another one. When the tautomers have few patterns of the orders of the bonds of the type BOND_TAUTOMERIC of a part,
 * the patterns of the part are given: every such bond has the patterns of its part in which it is double as the bits
 * of a number. A mapping then keeps, for every part, the patterns that have the orders it has given so far, and maps
 * a tautomer as long as a pattern of every part is left, if the patterns of all the parts are given and no charge
 * moves with the mobile hydrogens; otherwise the orders of the other bonds and the charges are looked for in the end.
 *
 * An exact search asks a molecule to be a tautomer: its atoms have to have the hydrogens that the atoms of the tautomer
 * have, so the mobile hydrogens of an atom of a group are the hydrogens that the atom of the molecule has besides
 * those of the atom of the query, and they are always looked for in the end, with the orders of the other bonds and
 * the charges.
 *
 * A group may have written hydrogens: so many of the hydrogens of its heteroatoms the query has written as atoms,
 * which move with the others, between the heteroatoms of the group, so the query is without them and only their number
 * is given. The atoms of the group that may have them (its heteroatoms; a carbon atom has hydrogens of its own in every
 * tautomer) then have to have so many hydrogens in a tautomer together that the atoms of the molecule that they are
 * mapped to have as well: an atom counts the hydrogens that it has in the tautomer as far as its atom of the molecule
 * has hydrogens that the mapping does not take for other atoms of the query. They are looked for in the end too, as a
 * mapping tells them only with the mobile hydrogens and the charges of the atoms.
 *
 * Most molecules that have a tautomer of a query have the same one, and keeping the patterns costs a mapping more
 * than comparing the bonds of one tautomer does. So a molecule is first matched with the bonds of the query having
 * the orders of one pattern of every part, the favourite one: the pattern that was found last, at first the one that
 * the query was given with. Only a molecule that this does not match is matched with the other patterns, all at once.
 */
typedef struct
{
    int size;                           /* the number of the atoms of the query that the arrays by atoms are for */
    int bondSize;                       /* the number of the bonds of the query that the arrays by bonds are for */
    int atomCount;
    int bondCount;
    int groupCount;
    int partCount;
    int variableCount;
    int hydrogens;                      /* the mobile hydrogens that a tautomer has: those of the groups but for the charges */
    bool fixedCharges;                  /* whether no charge moves with the mobile hydrogens */
    bool written;                       /* whether a group has written hydrogens */
    bool known;                         /* whether the patterns of all the parts are given */
    bool single;                        /* whether no part has more patterns than one */
    bool varied;                        /* whether a bond with the order of a favourite pattern has met a bond of the other order */
    uint64_t version;                   /* the number of the changes of the favourite patterns, from one on */

    /* by the parts */
    int16_t *restrict counts;           /* the number of the patterns; zero when they are not given */
    uint64_t *restrict favourites;      /* the pattern that is tried first, with those of the other parts */

    BondIdx *restrict variables;        /* the bonds of the query in which the tautomers differ */
    int16_t *restrict variableParts;    /* their parts */

    /* by the bonds of the query */
    uint8_t *restrict variable;         /* whether the tautomers differ in a bond */
    uint64_t *restrict patterns;        /* the patterns of the part of a bond in which the bond is double */

    AtomIdx *restrict atoms;            /* the atoms of the tautomerism */
    AtomIdx (*restrict bonds)[2];       /* the aromatic bonds of the tautomerism */
    int16_t *restrict groupMobiles;     /* the mobile hydrogens of the groups */
    int16_t *restrict groupCharges;     /* the charges of the groups */
    int16_t *restrict groupWritten;     /* the written hydrogens of the groups */

    /* by the atoms of the query */
    int16_t *restrict needs;            /* the double bonds and the mobile hydrogens of an atom; -1 outside */
    int16_t *restrict groups;           /* the group of an atom, or -1 */
    int16_t *restrict parts;            /* the part of an atom, or -1 */
    int16_t *restrict mobiles;          /* the most mobile hydrogens that an atom can have */
    int16_t *restrict fixed;            /* the hydrogens that an atom has in every tautomer but those written as atoms */
    int16_t *restrict hosts;            /* whether an atom may have the written hydrogens of its group */
    int16_t *restrict aromatics;        /* the number of the aromatic bonds of the tautomerism of an atom */

    /* what the check of a mapping works with */
    int16_t *restrict rests;            /* what an atom needs besides the double bonds that it has got */
    int16_t *restrict opens;            /* the aromatic bonds of an atom whose orders are not chosen yet */
    int16_t *restrict sums;             /* by the groups */
}
Tautomerism;


typedef struct VF2State
{
    uint64_t counter;

    SearchMode searchMode;
    ChargeMode chargeMode;
    IsotopeMode isotopeMode;
    RadicalMode radicalMode;
    StereoMode stereoMode;

    const Molecule *restrict query;
    const Molecule *restrict target;

    int queryAtomCount;
    int targetAtomCount;

    AtomIdx *restrict queryCore;
    AtomIdx *restrict targetCore;
    int coreLength;

    AtomIdx *restrict queryOrder;
    AtomIdx *restrict queryParents;
    AtomIdx queryIdx;

    AtomIdx targetSelector;
    AtomIdx targetIdx;

    VF2Undo *restrict undos;

    /*
     * The tautomerism of a query that stands for its tautomers, and the version of its favourite patterns whose orders
     * the bonds of the query in which the tautomers differ have now (zero when they have the type of such bonds).
     *
     * The patterns of the orders of those bonds which have the orders given by the mapping are kept by the parts of
     * the tautomerism: a pair of an atom of a part leaves some of the patterns of that part that the pairs before it
     * have left, and the patterns that it leaves are kept at the length that the mapping has with it. So an atom has
     * the place where the patterns of its part that are left before it is paired are kept (its source): that of the
     * atom of the part that is paired last before it, or, for the first atom of a part, a place after those of the
     * lengths, where the patterns that the part starts with are. After the sources of the atoms, in the order in which
     * the atoms are paired, come the places where the patterns left by a whole mapping are, by the parts.
     */
    Tautomerism *restrict tautomerism;
    uint64_t concrete;
    uint64_t *restrict patterns;
    int16_t *restrict sources;

    /*
     * The atoms and the bonds of the query whose stereo a mapping is to keep, in the order of the lengths at which
     * they are compared, and the first of them for every length.
     */
    int stereoCount;
    VF2Stereo *restrict stereos;
    int16_t *restrict stereoStarts;

    /*
     * The patterns of a query that is a SMARTS pattern, and the one of them that this matcher matches: the query
     * itself or a recursive environment of it.
     */
    Smarts *smarts;
    const SmartsPattern *pattern;
}
VF2State;


static inline void swap_idx(AtomIdx *restrict a, AtomIdx *restrict b)
{
    AtomIdx t = *a;
    *a = *b;
    *b = t;
}


static inline void sort_stereo_atoms(AtomIdx array[4])
{
    for(int n = 4; n > 0; n--)
        for(int i = 1; i < n; i++)
            if(array[i-1] > array[i])
                swap_idx(array + i, array + i - 1);
}


static inline void sort_bond_atoms(AtomIdx array[4])
{
    if(array[0] > array[1])
        swap_idx(array + 0, array + 1);

    if(array[2] > array[3])
        swap_idx(array + 2, array + 3);
}


static inline bool is_extended_tetrahedral_centre(const Molecule *restrict molecule, AtomIdx centre)
{
    MolSize listSize = molecule_get_bonded_atom_list_size(molecule, centre);

    if(listSize != 2)
        return false;

    for(int i = 0; i < listSize; i++)
    {
        AtomIdx ligand = molecule_get_bonded_atom_list(molecule, centre)[i];
        BondIdx bond = molecule_get_bond(molecule, centre, ligand);

        if(molecule_get_bond_type(molecule, bond) != BOND_DOUBLE)
            return false;
    }

    return true;
}


static inline bool is_extended_cis_trans(const Molecule *restrict molecule, BondIdx centre)
{
    for(int i = 0; i < 2; i++)
    {
        AtomIdx end = molecule_bond_atoms(molecule, centre)[i];
        MolSize listSize = molecule_get_bonded_atom_list_size(molecule, end);

        if(listSize != 2)
            return false;

        for(int i = 0; i < listSize; i++)
        {
            AtomIdx ligand = molecule_get_bonded_atom_list(molecule, end)[i];
            BondIdx bond = molecule_get_bond(molecule, end, ligand);

            if(molecule_get_bond_type(molecule, bond) != BOND_DOUBLE)
                return false;
        }
    }

    return true;
}


/*
 * Finds the atoms at the ends of the cumulated double bonds that go from two atoms on (from each of them through its
 * given neighbour), with the atoms before them and their other neighbours, by which the configuration of the middle
 * of the bonds is told. Returns false when an end is no such atom (it has no other neighbour, or too many).
 */
static inline bool vf2stereo_find_ends(VF2Stereo *restrict stereo, const Molecule *restrict query, const AtomIdx atoms[2], const AtomIdx neighbours[2])
{
    int count = 0;

    for(int i = 0; i < 2; i++)
    {
        AtomIdx atom = atoms[i];
        AtomIdx bonded = neighbours[i];

        /* cumulated bonds that make a cycle have no end */
        for(int step = 0; step < query->atomCount; step++)
        {
            AtomIdx *restrict list = molecule_get_bonded_atom_list(query, bonded);
            MolSize size = molecule_get_bonded_atom_list_size(query, bonded);

            if(size == 3)
            {
                stereo->ends[i] = bonded;
                stereo->befores[i] = atom;

                for(int j = 0; j < 3; j++)
                    if(list[j] != atom)
                        stereo->atoms[count++] = list[j];

                break;
            }
            else if(size == 2)
            {
                AtomIdx next = molecule_get_opposite_atom(query, bonded, atom);

                if(molecule_get_bond_type(query, molecule_get_bond(query, bonded, next)) != BOND_DOUBLE)
                {
                    stereo->ends[i] = bonded;
                    stereo->befores[i] = atom;
                    stereo->atoms[count++] = next;
                    stereo->atoms[count++] = MAX_ATOM_IDX;
                    break;
                }

                atom = bonded;
                bonded = next;
            }
            else
            {
                break;
            }
        }

        if(count != 2 * (i + 1))
            return false;
    }

    sort_bond_atoms(stereo->atoms);
    return true;
}


/* describes an atom of a query that has stereo */
static inline void vf2stereo_set_atom(VF2Stereo *restrict stereo, const Molecule *restrict query, AtomIdx atom)
{
    uint8_t queryStereo = molecule_get_atom_stereo(query, atom);
    AtomIdx *restrict list = molecule_get_bonded_atom_list(query, atom);
    MolSize size = molecule_get_bonded_atom_list_size(query, atom);

    stereo->item = atom;
    stereo->kind = STEREO_FRAME_NONE;
    stereo->size = 0;

    /* an atom whose configuration is not defined only asks, in an exact search, for an atom that has none either */
    if(queryStereo == TETRAHEDRAL_STEREO_UNDEFINED)
        return;

    if(is_extended_tetrahedral_centre(query, atom))
    {
        if(vf2stereo_find_ends(stereo, query, (AtomIdx[2]) { atom, atom }, (AtomIdx[2]) { list[0], list[1] }))
            stereo->kind = STEREO_FRAME_ENDS;
    }
    else if(size == 3 || size == 4)
    {
        for(int i = 0; i < size; i++)
            stereo->atoms[i] = list[i];

        if(size == 3)
            stereo->atoms[3] = MAX_ATOM_IDX;

        sort_stereo_atoms(stereo->atoms);

        stereo->kind = STEREO_FRAME_TETRAHEDRAL;
        stereo->size = (int8_t) size;
    }
}


/* describes a bond of a query that has stereo */
static inline void vf2stereo_set_bond(VF2Stereo *restrict stereo, const Molecule *restrict query, BondIdx bond)
{
    uint8_t queryStereo = molecule_get_bond_stereo(query, bond);
    AtomIdx *restrict bondAtoms = molecule_bond_atoms(query, bond);

    stereo->item = (int16_t) (-1 - bond);
    stereo->kind = STEREO_FRAME_NONE;
    stereo->size = 0;

    if(queryStereo == BOND_STEREO_UNDEFINED)
        return;

    if(is_extended_cis_trans(query, bond))
    {
        if(vf2stereo_find_ends(stereo, query, (AtomIdx[2]) { bondAtoms[0], bondAtoms[1] }, (AtomIdx[2]) { bondAtoms[1], bondAtoms[0] }))
            stereo->kind = STEREO_FRAME_ENDS;

        return;
    }

    int count = 0;

    for(int i = 0; i < 2; i++)
    {
        AtomIdx *restrict list = molecule_get_bonded_atom_list(query, bondAtoms[i]);
        MolSize size = molecule_get_bonded_atom_list_size(query, bondAtoms[i]);

        if(size < 2 || size > 3)
            return;

        for(int j = 0; j < size; j++)
            if(list[j] != bondAtoms[1 - i])
                stereo->atoms[count++] = list[j];

        if(size == 2)
            stereo->atoms[count++] = MAX_ATOM_IDX;

        stereo->ends[i] = bondAtoms[i];
        stereo->befores[i] = bondAtoms[1 - i];
    }

    sort_bond_atoms(stereo->atoms);
    stereo->kind = STEREO_FRAME_ENDS;
}


static inline size_t vf2state_mem_size(const uint8_t *restrict data, bool extended)
{
    int atomCount = (*(data + 0) << 8 | *(data + 1)) + (*(data + 2) << 8 | *(data + 3));
    int bondCount = *(data + 6) << 8 | *(data + 7);

    if(extended)
    {
        atomCount += *(data + 4) << 8 | *(data + 5);
        bondCount += *(data + 4) << 8 | *(data + 5);
    }

    return align_size(sizeof(VF2State)) + 3 * align_size(atomCount * sizeof(AtomIdx)) + align_size(atomCount * sizeof(VF2Undo)) +
            align_size(2 * atomCount * sizeof(int16_t)) + align_size((2 * atomCount + 1) * sizeof(uint64_t)) + sizeof(uint64_t) +
            align_size((atomCount + bondCount) * sizeof(VF2Stereo)) + align_size((atomCount + 2) * sizeof(int16_t));
}


static inline size_t vf2state_extended_mem_size(const Molecule *restrict molecule)
{
    int atomCount = molecule->heavyAtomCount + molecule->hydrogenAtomCount;
    int bondCount = molecule->heavyBondCount + molecule->hydrogenBondCount;

    return align_size(sizeof(VF2State)) + 3 * align_size(atomCount * sizeof(AtomIdx)) + align_size(atomCount * sizeof(VF2Undo)) +
            align_size(2 * atomCount * sizeof(int16_t)) + align_size((2 * atomCount + 1) * sizeof(uint64_t)) + sizeof(uint64_t) +
            align_size((atomCount + bondCount) * sizeof(VF2Stereo)) + align_size((atomCount + 2) * sizeof(int16_t));
}


static inline size_t vf2state_match_mem_size(const uint8_t *restrict data, bool extended)
{
    int atomCount = (*(data + 0) << 8 | *(data + 1)) + (*(data + 2) << 8 | *(data + 3));

    if(extended)
        atomCount += *(data + 4) << 8 | *(data + 5);

    return align_size(atomCount * sizeof(AtomIdx));
}


/* the memory that matching a molecule with a SMARTS pattern takes besides that of the matcher of the pattern itself */
static inline size_t vf2state_smarts_match_mem_size(const Smarts *smarts, const uint8_t *restrict data)
{
    int atomCount = (*(data + 0) << 8 | *(data + 1)) + (*(data + 2) << 8 | *(data + 3));
    int bondCount = *(data + 6) << 8 | *(data + 7);

    return (smarts->patternCount - 1) * align_size(atomCount * sizeof(AtomIdx)) + smarts_target_mem_size(smarts, atomCount, bondCount);
}


static inline VF2State *vf2state_create(void *memory, const Molecule *restrict query, SearchMode searchMode,
        ChargeMode chargeMode, IsotopeMode isotopeMode, RadicalMode radicalMode, StereoMode stereoMode)
{
    VF2State *restrict vf2state = (VF2State *) alloc_memory(&memory, sizeof(VF2State));

    int queryAtomCount = query->atomCount;

    AtomIdx *restrict queryCore = (AtomIdx *) alloc_memory(&memory, queryAtomCount * sizeof(AtomIdx));
    AtomIdx *restrict queryOrder = (AtomIdx *) alloc_memory(&memory, queryAtomCount * sizeof(AtomIdx));
    AtomIdx *restrict queryParents = (AtomIdx *) alloc_memory(&memory, queryAtomCount * sizeof(AtomIdx));
    VF2Undo *restrict undos = (VF2Undo *) alloc_memory(&memory, queryAtomCount * sizeof(VF2Undo));

    /* a tautomerism has no more parts than atoms */
    int16_t *restrict sources = (int16_t *) alloc_memory(&memory, 2 * queryAtomCount * sizeof(int16_t));

    VF2Stereo *restrict stereos = (VF2Stereo *) alloc_memory(&memory, (queryAtomCount + query->bondCount) * sizeof(VF2Stereo));
    int16_t *restrict stereoStarts = (int16_t *) alloc_memory(&memory, (queryAtomCount + 2) * sizeof(int16_t));

    /* the memory is aligned to four bytes */
    memory += -(uintptr_t) memory & (sizeof(uint64_t) - 1);
    uint64_t *restrict patterns = (uint64_t *) alloc_memory(&memory, (2 * queryAtomCount + 1) * sizeof(uint64_t));


    for(int i = 0; i < queryAtomCount; i++)
        queryParents[i] = -1;

    uint8_t queryFlags[queryAtomCount];

    for(int i = 0; i < queryAtomCount; i++)
        queryFlags[i] = 0;

    for(int idx = 0; idx < queryAtomCount; idx++)
    {
        AtomIdx selected = -1;
        AtomIdx fallback = -1;

        for(AtomIdx i = 0; i < queryAtomCount; i++)
        {
            if(selected == -1 && queryFlags[i] == 1)
            {
                selected = i;
                break;
            }

            if(fallback == -1 && queryFlags[i] == 0)
                fallback = i;
        }

        if(selected == -1)
            selected = fallback;


        AtomIdx *restrict queryBondedAtomList = molecule_get_bonded_atom_list(query, selected);
        MolSize queryBondedAtomListSize = molecule_get_bonded_atom_list_size(query, selected);

        queryFlags[selected] = 2;

        for(int i = 0; i < queryBondedAtomListSize; i++)
        {
            AtomIdx idx = queryBondedAtomList[i];

            if(queryFlags[idx] == 0)
            {
                queryFlags[idx] = 1;
                queryParents[idx] = selected;
            }
        }

        queryOrder[idx] = selected;
    }


    vf2state->searchMode = searchMode;
    vf2state->chargeMode = chargeMode;
    vf2state->isotopeMode = isotopeMode;
    vf2state->radicalMode = radicalMode;
    vf2state->stereoMode = stereoMode;
    vf2state->query = query;
    vf2state->queryAtomCount = queryAtomCount;
    vf2state->coreLength = 0;
    vf2state->queryCore = queryCore;
    vf2state->queryOrder = queryOrder;
    vf2state->queryParents = queryParents;
    vf2state->undos = undos;
    vf2state->tautomerism = NULL;
    vf2state->concrete = 0;
    vf2state->patterns = patterns;
    vf2state->sources = sources;
    vf2state->smarts = NULL;
    vf2state->pattern = NULL;


    /*
     * The atoms and the bonds of the query whose stereo a mapping is to keep, each with the length that a mapping has
     * once it maps the atoms that the stereo is compared by, in the order of those lengths.
     */
    int stereoCount = 0;

    if(stereoMode == STEREO_STRICT && query->atomStereo != NULL && query->bondStereo != NULL)
    {
        int16_t positions[queryAtomCount + 1];

        for(int i = 0; i < queryAtomCount; i++)
            positions[queryOrder[i]] = (int16_t) i;

        for(AtomIdx atom = 0; atom < queryAtomCount; atom++)
            if(molecule_get_atom_stereo(query, atom) != TETRAHEDRAL_STEREO_NONE)
                vf2stereo_set_atom(stereos + stereoCount++, query, atom);

        for(BondIdx bond = 0; bond < query->bondCount; bond++)
            if(molecule_get_bond_stereo(query, bond) != BOND_STEREO_NONE)
                vf2stereo_set_bond(stereos + stereoCount++, query, bond);

        for(int i = 0; i < stereoCount; i++)
        {
            VF2Stereo *restrict stereo = stereos + i;
            int16_t last = 0;

            if(stereo->item >= 0)
            {
                last = positions[stereo->item];
            }
            else
            {
                AtomIdx *restrict bondAtoms = molecule_bond_atoms(query, (BondIdx) (-1 - stereo->item));

                last = positions[bondAtoms[0]] > positions[bondAtoms[1]] ? positions[bondAtoms[0]] : positions[bondAtoms[1]];
            }

            if(stereo->kind != STEREO_FRAME_NONE)
                for(int j = 0; j < 4; j++)
                    if(stereo->atoms[j] != MAX_ATOM_IDX && positions[stereo->atoms[j]] > last)
                        last = positions[stereo->atoms[j]];

            if(stereo->kind == STEREO_FRAME_ENDS)
            {
                for(int j = 0; j < 2; j++)
                {
                    if(positions[stereo->ends[j]] > last)
                        last = positions[stereo->ends[j]];

                    if(positions[stereo->befores[j]] > last)
                        last = positions[stereo->befores[j]];
                }
            }

            stereo->length = (int16_t) (last + 1);
        }

        /* in the order of the lengths */
        for(int i = 1; i < stereoCount; i++)
        {
            VF2Stereo stereo = stereos[i];
            int j = i;

            for(; j > 0 && stereos[j - 1].length > stereo.length; j--)
                stereos[j] = stereos[j - 1];

            stereos[j] = stereo;
        }
    }

    for(int length = 0, i = 0; length <= queryAtomCount + 1; length++)
    {
        while(i < stereoCount && stereos[i].length < length)
            i++;

        stereoStarts[length] = (int16_t) i;
    }

    vf2state->stereoCount = stereoCount;
    vf2state->stereos = stereos;
    vf2state->stereoStarts = stereoStarts;

    return vf2state;
}


/*
 * Orders the atoms of a pattern for its matcher: an atom of the least weight comes first, unless the first atom of the
 * pattern has to (in a recursive environment, which is matched from it), and then always the atom of the least weight
 * among those bonded to the atoms that have come; an atom is matched to a neighbour of the atom that has brought it.
 */
static inline void smarts_set_order(VF2State *restrict vf2state, const int16_t *restrict weights, bool rooted)
{
    const Molecule *restrict query = vf2state->query;
    int queryAtomCount = vf2state->queryAtomCount;
    uint8_t queryFlags[queryAtomCount];

    for(int i = 0; i < queryAtomCount; i++)
    {
        queryFlags[i] = 0;
        vf2state->queryParents[i] = -1;
    }

    for(int idx = 0; idx < queryAtomCount; idx++)
    {
        AtomIdx selected = -1;

        if(idx == 0 && rooted)
        {
            selected = 0;
        }
        else
        {
            for(AtomIdx i = 0; i < queryAtomCount; i++)
                if(queryFlags[i] == 1 && (selected == -1 || weights[i] < weights[selected]))
                    selected = i;

            /* no atom is bonded to those that have come: a new part of the pattern starts by its atom of the least weight */
            if(selected == -1)
                for(AtomIdx i = 0; i < queryAtomCount; i++)
                    if(queryFlags[i] == 0 && (selected == -1 || weights[i] < weights[selected]))
                        selected = i;
        }

        queryFlags[selected] = 2;

        for(int i = 0; i < molecule_get_bonded_atom_list_size(query, selected); i++)
        {
            AtomIdx other = molecule_get_bonded_atom_list(query, selected)[i];

            if(queryFlags[other] == 0)
            {
                queryFlags[other] = 1;
                vf2state->queryParents[other] = selected;
            }
        }

        vf2state->queryOrder[idx] = selected;
    }
}


/*
 * Finds when the matcher of a pattern can tell the configurations that the pattern asks about: a tetrahedral atom and
 * a double bond (with the atoms at the ends of the bonds that it is cumulated with) once they are mapped with their
 * neighbours of the pattern, by the order in which the matcher maps the atoms; an allene-like atom only with the whole
 * pattern, as its neighbours are those of the ends of the cumulated bonds of a molecule.
 */
static inline void smarts_set_stereo_order(VF2State *restrict vf2state, SmartsPattern *restrict pattern)
{
    int queryAtomCount = vf2state->queryAtomCount;
    int16_t positions[queryAtomCount];

    for(int i = 0; i < queryAtomCount; i++)
        positions[vf2state->queryOrder[i]] = (int16_t) i;

    for(int i = 0; i < pattern->stereoAtomCount; i++)
    {
        SmartsStereoAtom *restrict record = pattern->stereoAtoms + i;
        int16_t last = positions[record->atom];

        for(int l = 0; l < 4; l++)
            if(record->ligands[l] >= 0 && positions[record->ligands[l]] > last)
                last = positions[record->ligands[l]];

        record->length = record->kind == SMARTS_TETRAHEDRAL ? last + 1 : queryAtomCount;
    }

    for(int i = 0; i < pattern->stereoBondCount; i++)
    {
        SmartsStereoBond *restrict record = pattern->stereoBonds + i;
        int16_t last = positions[record->atoms[0]];

        for(int e = 0; e < 2; e++)
        {
            if(positions[record->atoms[e]] > last)
                last = positions[record->atoms[e]];

            if(positions[record->ends[e]] > last)
                last = positions[record->ends[e]];

            if(positions[record->befores[e]] > last)
                last = positions[record->befores[e]];

            if(record->carriers[e] >= 0 && positions[record->carriers[e]] > last)
                last = positions[record->carriers[e]];
        }

        record->length = last + 1;
    }
}


/* the memory that the patterns of a SMARTS query take, with the matchers and the molecules of its environments */
static inline size_t smarts_mem_size(const uint8_t *restrict data)
{
    int patternCount = smarts_read(data, 0);
    int flags = smarts_read(data, 1);
    size_t size = smarts_aligned_size(sizeof(Smarts)) + smarts_aligned_size(patternCount * sizeof(SmartsPattern));
    int offset = 2;

    for(int p = 0; p < patternCount; p++)
    {
        bool components = p == 0 && (flags & SMARTS_COMPONENTS);

        size += smarts_pattern_mem_size(data, offset, components);

        if(p > 0)
        {
            const uint8_t *restrict molecule = smarts_pattern_molecule(data, offset, components);

            size += smarts_aligned_size(vf2state_mem_size(molecule, false)) +
                    smarts_aligned_size(molecule_mem_size(molecule, NULL, false, false, false, false, false, false, false, false, false));
        }

        offset = smarts_pattern_length(data, offset, components) + offset;
    }

    return size;
}


/*
 * Reads the patterns of a SMARTS query for its matcher, with a matcher for every recursive environment; returns NULL
 * when the molecule of an environment has an atom with too many neighbours.
 */
static inline Smarts *smarts_create(void *memory, const uint8_t *restrict data, VF2State *restrict root)
{
    Smarts *smarts = (Smarts *) smarts_alloc(&memory, sizeof(Smarts));

    smarts->patternCount = smarts_read(data, 0);
    smarts->flags = smarts_read(data, 1);
    smarts->patterns = (SmartsPattern *) smarts_alloc(&memory, smarts->patternCount * sizeof(SmartsPattern));
    smarts->components = NULL;
    smarts->componentCount = 0;
    smarts->budget = 0;
    smarts->interrupted = false;
    smarts->target = NULL;

    int offset = 2;

    for(int p = 0; p < smarts->patternCount; p++)
    {
        SmartsPattern *restrict pattern = smarts->patterns + p;
        bool components = p == 0 && (smarts->flags & SMARTS_COMPONENTS);
        const uint8_t *restrict molecule = smarts_pattern_molecule(data, offset, components);

        offset = smarts_pattern_create(pattern, &memory, data, offset, components ? &smarts->components : NULL);

        if(p == 0)
        {
            pattern->state = root;
        }
        else
        {
            size_t statesize = vf2state_mem_size(molecule, false);
            size_t molsize = molecule_mem_size(molecule, NULL, false, false, false, false, false, false, false, false, false);

            void *statememory = smarts_alloc(&memory, statesize);
            void *molmemory = smarts_alloc(&memory, molsize);

            Molecule *query = molecule_create(molmemory, molecule, NULL, false, false, false, false, false, false, false, false, false);

            if(unlikely(query == NULL))
                return NULL;

            pattern->state = vf2state_create(statememory, query, SEARCH_SUBSTRUCTURE, CHARGE_IGNORE, ISOTOPE_IGNORE, RADICAL_IGNORE, STEREO_IGNORE);
        }

        pattern->state->smarts = smarts;
        pattern->state->pattern = pattern;

        smarts_set_order(pattern->state, pattern->weights, p > 0);
        smarts_set_stereo_order(pattern->state, pattern);
    }

    if(smarts->components != NULL)
        for(int i = 0; i < smarts->patterns[0].atomCount; i++)
            if(smarts->components[i] > smarts->componentCount)
                smarts->componentCount = smarts->components[i];

    return smarts;
}


static inline int tautomerism_read(const uint8_t *restrict data, int index)
{
    return data[2 * index] << 8 | data[2 * index + 1];
}


static inline size_t tautomerism_mem_size(const uint8_t *restrict data, int queryAtomCount, int queryBondCount)
{
    int atomCount = tautomerism_read(data, 0);
    int bondCount = tautomerism_read(data, 1);
    int groupCount = tautomerism_read(data, 2);
    int partCount = tautomerism_read(data, 3);

    return align_size(sizeof(Tautomerism)) + align_size(atomCount * sizeof(AtomIdx)) + align_size(bondCount * sizeof(AtomIdx[2])) +
            4 * align_size(groupCount * sizeof(int16_t)) + 9 * align_size(queryAtomCount * sizeof(int16_t)) +
            align_size(queryBondCount * sizeof(uint64_t)) + 2 * sizeof(uint64_t) + align_size(bondCount * sizeof(BondIdx)) +
            align_size(bondCount * sizeof(int16_t)) + align_size(queryBondCount * sizeof(uint8_t)) +
            align_size(partCount * sizeof(uint64_t)) + align_size(partCount * sizeof(int16_t));
}


/*
 * Reads the tautomerism of a query (the numbers of its atoms, bonds, groups and parts, and whether its charges are
 * fixed; the atoms with their needs, their groups increased by one, their parts, the hydrogens that they have in every
 * tautomer and whether they may have the written hydrogens of their groups; the bonds with their atoms, whether they
 * are aromatic, and their patterns in four pieces from the lowest one; the groups with their mobile hydrogens, charges
 * and written hydrogens; the parts with the numbers of their patterns and the patterns that the query was given with;
 * every number in two bytes) and marks the bonds of the query in which its tautomers differ.
 */
static inline Tautomerism *tautomerism_create(void *memory, const uint8_t *restrict data, Molecule *restrict query)
{
    Tautomerism *restrict tautomerism = (Tautomerism *) alloc_memory(&memory, sizeof(Tautomerism));

    int atomCount = tautomerism_read(data, 0);
    int bondCount = tautomerism_read(data, 1);
    int groupCount = tautomerism_read(data, 2);
    int partCount = tautomerism_read(data, 3);
    int size = query->atomCount;

    /* the memory is aligned to four bytes */
    memory += -(uintptr_t) memory & (sizeof(uint64_t) - 1);

    tautomerism->size = size;
    tautomerism->bondSize = query->bondCount;
    tautomerism->atomCount = atomCount;
    tautomerism->groupCount = groupCount;
    tautomerism->partCount = partCount;
    tautomerism->fixedCharges = tautomerism_read(data, 4);
    tautomerism->known = true;
    tautomerism->single = true;
    tautomerism->varied = false;
    tautomerism->version = 1;
    tautomerism->patterns = (uint64_t *) alloc_memory_zero(&memory, query->bondCount * sizeof(uint64_t));
    tautomerism->favourites = (uint64_t *) alloc_memory(&memory, partCount * sizeof(uint64_t));
    tautomerism->counts = (int16_t *) alloc_memory(&memory, partCount * sizeof(int16_t));
    tautomerism->variables = (BondIdx *) alloc_memory(&memory, bondCount * sizeof(BondIdx));
    tautomerism->variableParts = (int16_t *) alloc_memory(&memory, bondCount * sizeof(int16_t));
    tautomerism->variable = (uint8_t *) alloc_memory_zero(&memory, query->bondCount * sizeof(uint8_t));
    tautomerism->atoms = (AtomIdx *) alloc_memory(&memory, atomCount * sizeof(AtomIdx));
    tautomerism->bonds = (AtomIdx (*)[2]) alloc_memory(&memory, bondCount * sizeof(AtomIdx[2]));
    tautomerism->groupMobiles = (int16_t *) alloc_memory(&memory, groupCount * sizeof(int16_t));
    tautomerism->groupCharges = (int16_t *) alloc_memory(&memory, groupCount * sizeof(int16_t));
    tautomerism->groupWritten = (int16_t *) alloc_memory(&memory, groupCount * sizeof(int16_t));
    tautomerism->sums = (int16_t *) alloc_memory(&memory, groupCount * sizeof(int16_t));
    tautomerism->needs = (int16_t *) alloc_memory_one(&memory, size * sizeof(int16_t));
    tautomerism->groups = (int16_t *) alloc_memory_one(&memory, size * sizeof(int16_t));
    tautomerism->parts = (int16_t *) alloc_memory_one(&memory, size * sizeof(int16_t));
    tautomerism->mobiles = (int16_t *) alloc_memory_zero(&memory, size * sizeof(int16_t));
    tautomerism->fixed = (int16_t *) alloc_memory_zero(&memory, size * sizeof(int16_t));
    tautomerism->hosts = (int16_t *) alloc_memory_zero(&memory, size * sizeof(int16_t));
    tautomerism->aromatics = (int16_t *) alloc_memory_zero(&memory, size * sizeof(int16_t));
    tautomerism->rests = (int16_t *) alloc_memory_zero(&memory, size * sizeof(int16_t));
    tautomerism->opens = (int16_t *) alloc_memory_zero(&memory, size * sizeof(int16_t));

    const uint8_t *restrict atomData = data + 10;
    const uint8_t *restrict bondData = atomData + 12 * atomCount;
    const uint8_t *restrict groupData = bondData + 14 * bondCount;
    const uint8_t *restrict partData = groupData + 6 * groupCount;

    tautomerism->hydrogens = 0;
    tautomerism->written = false;

    for(int i = 0; i < groupCount; i++)
    {
        tautomerism->groupMobiles[i] = tautomerism_read(groupData, 3 * i);
        tautomerism->groupCharges[i] = tautomerism_read(groupData, 3 * i + 1);
        tautomerism->groupWritten[i] = tautomerism_read(groupData, 3 * i + 2);
        tautomerism->hydrogens += tautomerism->groupMobiles[i] - tautomerism->groupCharges[i];

        if(tautomerism->groupWritten[i] > 0)
            tautomerism->written = true;
    }

    for(int i = 0; i < partCount; i++)
    {
        tautomerism->counts[i] = tautomerism_read(partData, 2 * i);
        tautomerism->favourites[i] = (uint64_t) 1 << tautomerism_read(partData, 2 * i + 1);

        if(tautomerism->counts[i] == 0)
            tautomerism->known = false;

        if(tautomerism->counts[i] != 1)
            tautomerism->single = false;
    }

    for(int i = 0; i < atomCount; i++)
    {
        AtomIdx atom = tautomerism_read(atomData, 6 * i);
        int need = tautomerism_read(atomData, 6 * i + 1);
        int group = tautomerism_read(atomData, 6 * i + 2) - 1;

        tautomerism->atoms[i] = atom;
        tautomerism->needs[atom] = need;
        tautomerism->groups[atom] = group;
        tautomerism->parts[atom] = tautomerism_read(atomData, 6 * i + 3);
        tautomerism->fixed[atom] = tautomerism_read(atomData, 6 * i + 4);
        tautomerism->hosts[atom] = tautomerism_read(atomData, 6 * i + 5);

        if(group >= 0)
            tautomerism->mobiles[atom] = need < tautomerism->groupMobiles[group] ? need : tautomerism->groupMobiles[group];
    }

    int aromaticCount = 0;
    int variableCount = 0;

    for(int i = 0; i < bondCount; i++)
    {
        AtomIdx atom0 = tautomerism_read(bondData, 7 * i);
        AtomIdx atom1 = tautomerism_read(bondData, 7 * i + 1);

        if(tautomerism_read(bondData, 7 * i + 2))
        {
            tautomerism->bonds[aromaticCount][0] = atom0;
            tautomerism->bonds[aromaticCount][1] = atom1;
            tautomerism->aromatics[atom0]++;
            tautomerism->aromatics[atom1]++;
            aromaticCount++;
        }
        else
        {
            BondIdx bond = molecule_get_bond(query, atom0, atom1);

            query->bondTypes[bond] = BOND_TAUTOMERIC;
            tautomerism->variableParts[variableCount] = tautomerism->parts[atom0];
            tautomerism->variables[variableCount++] = bond;
            tautomerism->variable[bond] = true;

            for(int piece = 0; piece < 4; piece++)
                tautomerism->patterns[bond] |= (uint64_t) tautomerism_read(bondData, 7 * i + 3 + piece) << 16 * piece;
        }
    }

    tautomerism->bondCount = aromaticCount;
    tautomerism->variableCount = variableCount;

    return tautomerism;
}


/*
 * Gives the bonds of a query in which its tautomers differ the orders that they have in the favourite patterns of their
 * parts (concrete), or the type of such bonds.
 */
static inline void tautomerism_set_bonds(const Tautomerism *restrict tautomerism, const Molecule *restrict query, bool concrete)
{
    for(int i = 0; i < tautomerism->variableCount; i++)
    {
        BondIdx bond = tautomerism->variables[i];

        query->bondTypes[bond] = !concrete ? BOND_TAUTOMERIC :
                (tautomerism->patterns[bond] & tautomerism->favourites[tautomerism->variableParts[i]]) != 0 ? BOND_DOUBLE : BOND_SINGLE;
    }
}


/*
 * Gives a matcher the tautomerism of its query, and finds where the matcher keeps the patterns of the parts of the
 * tautomerism that a mapping has left, by the order in which it pairs the atoms of the query.
 */
static inline void vf2state_set_tautomerism(VF2State *restrict vf2state, Tautomerism *restrict tautomerism)
{
    int queryAtomCount = vf2state->queryAtomCount;
    int16_t last[tautomerism->partCount + 1];

    /* the patterns that the parts start with are kept after those of the lengths of a mapping */
    for(int part = 0; part < tautomerism->partCount; part++)
        last[part] = (int16_t) (queryAtomCount + 1 + part);

    for(int i = 0; i < queryAtomCount; i++)
    {
        AtomIdx atom = vf2state->queryOrder[i];
        int part = atom < tautomerism->size ? tautomerism->parts[atom] : -1;

        /* an atom of no part leaves all the patterns that there can be, which are kept for no length */
        vf2state->sources[i] = part >= 0 ? last[part] : 0;

        if(part >= 0)
            last[part] = (int16_t) (i + 1);
    }

    for(int part = 0; part < tautomerism->partCount; part++)
        vf2state->sources[queryAtomCount + part] = last[part];

    vf2state->tautomerism = tautomerism;
}


/* tells whether a bond of a query is one in which the tautomers of the query differ, whatever type it has now */
static inline bool tautomerism_is_variable(const Tautomerism *restrict tautomerism, BondIdx bond)
{
    return bond < tautomerism->bondSize && tautomerism->variable[bond];
}


/* the atom that a mapping, or the pair that is being added to it, gives to an atom of the query */
static inline AtomIdx vf2state_get_image(const VF2State *restrict vf2state, AtomIdx queryAtom)
{
    return queryAtom == vf2state->queryIdx ? vf2state->targetIdx : vf2state->queryCore[queryAtom];
}


/*
 * Tells whether an atom of the tautomerism can still get what it needs, when the pair that is being considered is
 * added to the mapping: its bonds in which the tautomers differ that are mapped to double bonds are no more than it
 * needs, and with those that are not mapped yet, its aromatic bonds of the tautomerism and its most mobile hydrogens
 * they are no fewer.
 */
static inline bool vf2state_is_tautomer_atom_feasible(const VF2State *restrict vf2state, AtomIdx queryAtom)
{
    const Tautomerism *restrict tautomerism = vf2state->tautomerism;
    const Molecule *restrict query = vf2state->query;

    AtomIdx targetAtom = vf2state_get_image(vf2state, queryAtom);
    AtomIdx *restrict list = molecule_get_bonded_atom_list(query, queryAtom);
    MolSize size = molecule_get_bonded_atom_list_size(query, queryAtom);

    int doubles = 0;
    int unmapped = 0;

    for(int i = 0; i < size; i++)
    {
        if(!tautomerism_is_variable(tautomerism, molecule_get_bond(query, queryAtom, list[i])))
            continue;

        AtomIdx other = vf2state_get_image(vf2state, list[i]);

        if(!is_core_defined(other))
            unmapped++;
        else if(molecule_get_bond_type(vf2state->target, molecule_get_bond(vf2state->target, targetAtom, other)) == BOND_DOUBLE)
            doubles++;
    }

    int need = tautomerism->needs[queryAtom];

    return doubles <= need && doubles + unmapped + tautomerism->aromatics[queryAtom] + tautomerism->mobiles[queryAtom] >= need;
}


/*
 * Tells whether the atom of the query that is being paired, whose charge does not match the charge of the target atom
 * as it is, can have the charge in a tautomer: an atom of a group of the tautomerism, which has its charge without the
 * charges that move with the mobile hydrogens, gets the charge of the target atom, or the charge that matches any, by
 * taking some of the charges of its group, no more than it can have mobile hydrogens. Which charges the atoms of a
 * group take is found for a whole mapping.
 */
static inline bool vf2state_is_tautomer_charge_feasible(const VF2State *restrict vf2state, int queryCharge, int targetCharge)
{
    const Tautomerism *restrict tautomerism = vf2state->tautomerism;
    AtomIdx atom = vf2state->queryIdx;

    if(tautomerism->fixedCharges || atom >= tautomerism->size || tautomerism->groups[atom] < 0)
        return false;

    int limit = tautomerism->mobiles[atom];
    int taken = queryCharge - targetCharge;

    if(taken >= 0 && taken <= limit)
        return true;

    return vf2state->chargeMode == CHARGE_DEFAULT_AS_ANY && queryCharge >= 0 && queryCharge <= limit;
}


static inline bool vf2state_next_query(VF2State *restrict vf2state)
{
    if(unlikely(vf2state->coreLength >= vf2state->queryAtomCount))
        return false;

    vf2state->queryIdx = vf2state->queryOrder[vf2state->coreLength];
    vf2state->targetIdx = -1;
    vf2state->targetSelector = -1;

    return true;
}


static inline bool vf2state_next_target(VF2State *restrict vf2state)
{
    AtomIdx query_parent = vf2state->queryParents[vf2state->queryIdx];

    if(likely(query_parent >= 0))
    {
        AtomIdx target_parent = vf2state->queryCore[query_parent];
        AtomIdx *restrict targetBondedAtomList = molecule_get_bonded_atom_list(vf2state->target, target_parent);
        MolSize targetBondedAtomListSize = molecule_get_bonded_atom_list_size(vf2state->target, target_parent);

        for(vf2state->targetSelector++; vf2state->targetSelector < targetBondedAtomListSize; vf2state->targetSelector++)
        {
            AtomIdx targetIdx = targetBondedAtomList[vf2state->targetSelector];

            if(!is_core_defined(vf2state->targetCore[targetIdx]))
            {
                vf2state->targetIdx = targetIdx;
                return true;
            }
        }
    }
    else
    {
        for(vf2state->targetIdx++; vf2state->targetIdx < vf2state->targetAtomCount; vf2state->targetIdx++)
        {
            if(!is_core_defined(vf2state->targetCore[vf2state->targetIdx]))
                return true;
        }
    }

    return false;
}


static inline bool vf2state_atom_matches(const VF2State *restrict vf2state, AtomIdx queryAtom, AtomIdx targetAtom)
{
    int8_t queryAtomNumber = molecule_get_atom_number(vf2state->query, queryAtom);
    int8_t targetAtomNumber = molecule_get_atom_number(vf2state->target, targetAtom);


    if(unlikely(queryAtomNumber == UNKNOWN_ATOM_NUMBER && targetAtomNumber == UNKNOWN_ATOM_NUMBER))
    {
        AtomLabel *queryLabel = molecule_get_atom_label(vf2state->query, queryAtom);
        AtomLabel *targetLabel = molecule_get_atom_label(vf2state->target, targetAtom);

        if(queryLabel->length != targetLabel->length)
            return false;

        return memcmp(queryLabel->label, targetLabel->label, queryLabel->length) == 0;
    }


    if(vf2state->searchMode == SEARCH_EXACT)
        return queryAtomNumber == targetAtomNumber;
    else if(queryAtomNumber == UNKNOWN_ATOM_NUMBER || targetAtomNumber == UNKNOWN_ATOM_NUMBER)
        return false;
    else if(queryAtomNumber == targetAtomNumber || queryAtomNumber == R_ATOM_NUMBER)
        return true;
    else if(molecule_is_pseudo_atom(vf2state->target, targetAtom))
        return queryAtomNumber == Q_ATOM_NUMBER && (targetAtomNumber == M_ATOM_NUMBER || targetAtomNumber == X_ATOM_NUMBER);
    else if(queryAtomNumber == Q_ATOM_NUMBER)
        return targetAtomNumber != C_ATOM_NUMBER && targetAtomNumber != H_ATOM_NUMBER;
    else if(queryAtomNumber == M_ATOM_NUMBER)
        return molecule_is_metal(vf2state->target, targetAtom);
    else if(queryAtomNumber == X_ATOM_NUMBER)
        return molecule_is_halogen(vf2state->target, targetAtom);
    else
        return false;
}


/*
 * The functions that match a query stand for three matchers each, by arguments that the compiler knows: the matcher of
 * the queries that do not stand for their tautomers, which takes no step for tautomers; the matcher of a query that
 * stands for its tautomers, with its bonds having the orders of one of them (tautomers); and the matcher of such a
 * query with the bonds in which the tautomers differ having the type of such bonds, which keeps the patterns of their
 * orders (tautomers and patterns).
 */
static inline bool vf2state_bond_matches(const VF2State *restrict vf2state, AtomIdx qIdx1, AtomIdx qIdx2, AtomIdx tIdx1, AtomIdx tIdx2, const bool tautomers, const bool patterns, uint64_t *restrict pattern, bool *restrict variable)
{
    BondIdx queryBond = molecule_get_bond(vf2state->query, qIdx1, qIdx2);
    BondIdx targetbond = molecule_get_bond(vf2state->target, tIdx1, tIdx2);

    if(likely(queryBond < 0 || targetbond < 0))
        return false;

    uint8_t queryBondType = molecule_get_bond_type(vf2state->query, queryBond);
    uint8_t targetbondType = molecule_get_bond_type(vf2state->target, targetbond);

    if(queryBondType == targetbondType)
        return true;
    else if(vf2state->searchMode == SEARCH_EXACT && !tautomers)
        return false;
    else if(queryBondType == BOND_ANY && vf2state->searchMode != SEARCH_EXACT)
        return true;
    else if(patterns && queryBondType == BOND_TAUTOMERIC)
    {
        /* of the given patterns of the orders of such bonds, those in which the bond has the order of the target bond are left */
        if(targetbondType == BOND_DOUBLE)
            *pattern &= vf2state->tautomerism->patterns[queryBond];
        else if(targetbondType == BOND_SINGLE)
            *pattern &= ~vf2state->tautomerism->patterns[queryBond];
        else
            return false;

        *variable = true;
        return true;
    }
    else if(vf2state->searchMode == SEARCH_EXACT)
    {
        /* an exact search of a query that stands for its tautomers takes no other bond of the query for several types */
    }
    else if(queryBondType == BOND_SINGLE_OR_DOUBLE)
        return targetbondType == BOND_SINGLE || targetbondType == BOND_DOUBLE;
    else if(queryBondType == BOND_SINGLE_OR_AROMATIC)
        return targetbondType == BOND_SINGLE || targetbondType == BOND_AROMATIC;
    else if(queryBondType == BOND_DOUBLE_OR_AROMATIC)
        return targetbondType == BOND_DOUBLE || targetbondType == BOND_AROMATIC;

    /*
     * A bond in which the tautomers differ, which has the order of the favourite pattern of its part now, and a bond
     * that has the other order: a tautomer of another pattern would match here.
     */
    if(tautomers && !patterns && (targetbondType == BOND_SINGLE || targetbondType == BOND_DOUBLE) &&
            tautomerism_is_variable(vf2state->tautomerism, queryBond))
        vf2state->tautomerism->varied = true;

    return false;
}


static inline __attribute__((always_inline)) bool vf2state_is_feasible_pair(const VF2State *restrict vf2state, const bool tautomers, const bool patterns, const bool smarts, uint64_t *restrict pairPattern)
{
    /* an atom of a SMARTS pattern says by its expression all that it asks of an atom, its charge and isotope included */
    if(smarts)
    {
        if(likely(!smarts_atom_matches(vf2state->smarts, vf2state->pattern, vf2state->queryIdx, vf2state->targetIdx)))
            return false;
    }
    else if(likely(!vf2state_atom_matches(vf2state, vf2state->queryIdx, vf2state->targetIdx)))
    {
        return false;
    }


    if(!smarts && vf2state->chargeMode != CHARGE_IGNORE)
    {
        int8_t queryCharge = molecule_get_formal_charge(vf2state->query, vf2state->queryIdx);
        int8_t targetCharge = molecule_get_formal_charge(vf2state->target, vf2state->targetIdx);

        /* a charge that does not match as it is may still be the charge that the atom has in some tautomers */
        if(queryCharge != targetCharge && (queryCharge != 0 || vf2state->chargeMode == CHARGE_DEFAULT_AS_UNCHARGED) &&
                !(tautomers && vf2state_is_tautomer_charge_feasible(vf2state, queryCharge, targetCharge)))
            return false;
    }


    if(!smarts && vf2state->isotopeMode != ISOTOPE_IGNORE)
    {
        int8_t queryMass = molecule_get_atom_mass(vf2state->query, vf2state->queryIdx);
        int8_t targetMass = molecule_get_atom_mass(vf2state->target, vf2state->targetIdx);

        if(queryMass != targetMass && (queryMass != 0 || vf2state->isotopeMode == ISOTOPE_DEFAULT_AS_STANDARD))
            return false;
    }


    if(!smarts && vf2state->radicalMode != RADICAL_IGNORE)
    {
        int8_t queryType = molecule_get_atom_radical_type(vf2state->query, vf2state->queryIdx);
        int8_t targetType = molecule_get_atom_radical_type(vf2state->target, vf2state->targetIdx);

        if(queryType != targetType && (queryType != 0 || vf2state->radicalMode == RADICAL_DEFAULT_AS_STANDARD))
            return false;
    }


    if(likely(vf2state->searchMode == SEARCH_EXACT))
    {
        int hydrogens = molecule_get_hydrogen_count(vf2state->target, vf2state->targetIdx) -
                molecule_get_hydrogen_count(vf2state->query, vf2state->queryIdx);

        /* an atom of a group of the tautomerism has its mobile hydrogens besides, which are counted for a whole mapping */
        if(unlikely(hydrogens != 0) && !(tautomers && hydrogens > 0 && vf2state->queryIdx < vf2state->tautomerism->size &&
                hydrogens <= vf2state->tautomerism->mobiles[vf2state->queryIdx]))
            return false;
    }
    else
    {
        if(unlikely(molecule_get_hydrogen_count(vf2state->query, vf2state->queryIdx) >
                molecule_get_hydrogen_count(vf2state->target, vf2state->targetIdx)))
            return false;
    }


    int newQuery = 0;
    int newTarget = 0;

    AtomIdx *restrict queryBondedAtomList = molecule_get_bonded_atom_list(vf2state->query, vf2state->queryIdx);
    MolSize queryBondedAtomListSize = molecule_get_bonded_atom_list_size(vf2state->query, vf2state->queryIdx);

    /*
     * The patterns of the orders of the bonds in which the tautomers of the query differ that have the orders that the
     * pair gives to such bonds of the atom, which are its bonds to its neighbours that are mapped; and whether there
     * is any such bond. The steps for the tautomers are taken for the pairs that have one only, as a matcher takes
     * many times more pairs than it finds molecules.
     */
    uint64_t pattern = ~(uint64_t) 0;
    bool variable = false;

    for(int i = 0; i < queryBondedAtomListSize; i++)
    {
        AtomIdx other1 = queryBondedAtomList[i];

        if(is_core_defined(vf2state->queryCore[other1]))
        {
            AtomIdx other2 = vf2state->queryCore[other1];

            if(smarts)
            {
                BondIdx targetBond = molecule_get_bond(vf2state->target, vf2state->targetIdx, other2);

                if(targetBond < 0 || !smarts_bond_matches(vf2state->smarts, vf2state->pattern,
                        molecule_get_bond(vf2state->query, vf2state->queryIdx, other1), targetBond))
                    return false;
            }
            else if(!vf2state_bond_matches(vf2state, vf2state->queryIdx, other1, vf2state->targetIdx, other2, tautomers, patterns, &pattern, &variable))
            {
                return false;
            }
        }
        else
        {
            newQuery++;
        }
    }


    if(patterns)
    {
        if(variable)
        {
            /* the bonds of an atom in which the tautomers differ are bonds of the part of the atom */
            if(vf2state->tautomerism->counts[vf2state->tautomerism->parts[vf2state->queryIdx]] > 0)
            {
                /* some pattern of the part that the mapping has left has to have the orders */
                if((vf2state->patterns[vf2state->sources[vf2state->coreLength]] & pattern) == 0)
                    return false;
            }
            else
            {
                /* the atom and its neighbours that have got an order of a bond have to be able to get what they need */
                if(!vf2state_is_tautomer_atom_feasible(vf2state, vf2state->queryIdx))
                    return false;

                for(int i = 0; i < queryBondedAtomListSize; i++)
                {
                    AtomIdx other1 = queryBondedAtomList[i];

                    if(is_core_defined(vf2state->queryCore[other1]) &&
                            molecule_get_bond_type(vf2state->query, molecule_get_bond(vf2state->query, vf2state->queryIdx, other1)) == BOND_TAUTOMERIC &&
                            !vf2state_is_tautomer_atom_feasible(vf2state, other1))
                        return false;
                }
            }
        }

        *pairPattern = pattern;
    }


    AtomIdx *restrict targetBondedAtomList = molecule_get_bonded_atom_list(vf2state->target, vf2state->targetIdx);
    MolSize targetBondedAtomListSize = molecule_get_bonded_atom_list_size(vf2state->target, vf2state->targetIdx);

    for(int i = 0; i < targetBondedAtomListSize; i++)
    {
        AtomIdx other2 = targetBondedAtomList[i];

        if(is_core_defined(vf2state->targetCore[other2]))
        {
            if(unlikely(vf2state->searchMode == SEARCH_EXACT))
            {
                AtomIdx other1 = vf2state->targetCore[other2];

                if(!vf2state_bond_matches(vf2state, vf2state->queryIdx, other1, vf2state->targetIdx, other2, tautomers, patterns, &pattern, &variable))
                    return false;
            }
        }
        else
        {
            newTarget++;
        }
    }

    if(unlikely(vf2state->searchMode == SEARCH_EXACT))
        return newQuery == newTarget;
    else
        return newQuery <= newTarget;
}


static inline void vf2state_undo_add_pair(VF2State *restrict vf2state)
{
    VF2Undo *restrict undo = &vf2state->undos[--vf2state->coreLength];

    vf2state->queryIdx = vf2state->queryOrder[vf2state->coreLength];

    vf2state->queryCore[vf2state->queryIdx] = UNDEFINED_CORE;
    vf2state->targetCore[undo->targetIdx] = UNDEFINED_CORE;

    vf2state->targetSelector = undo->targetSelector;
    vf2state->targetIdx = undo->targetIdx;
}


static inline __attribute__((always_inline)) void vf2state_add_pair(VF2State *restrict vf2state, const bool patterns, uint64_t pairPattern)
{
    VF2Undo *restrict undo = &vf2state->undos[vf2state->coreLength];

    vf2state->coreLength++;
    vf2state->queryCore[vf2state->queryIdx] = vf2state->targetIdx;
    vf2state->targetCore[vf2state->targetIdx] = vf2state->queryIdx;

    /*
     * The patterns of the part of the atom that the mapping has left are those that it had left before which have the
     * orders that the pair gives.
     */
    if(patterns)
        vf2state->patterns[vf2state->coreLength] = vf2state->patterns[vf2state->sources[vf2state->coreLength - 1]] & pairPattern;

    undo->targetSelector = vf2state->targetSelector;
    undo->targetIdx = vf2state->targetIdx;
}


/*
 * Tells whether a mapping that maps the atoms by which the stereo of an atom or a bond of the query is compared keeps
 * that stereo. A query asks nothing by an atom or a bond without stereo. In an exact search, a configuration that is
 * not defined is to be undefined in the molecule too, and a defined one defined; otherwise an atom or a bond of the
 * molecule that has no configuration matches any, and a configuration is to be the same when the query has the atoms
 * that tell it.
 */
static inline bool vf2state_is_item_stereo_valid(const VF2State *restrict vf2state, const VF2Stereo *restrict stereo)
{
    const Molecule *restrict query = vf2state->query;
    const Molecule *restrict target = vf2state->target;

    uint8_t queryStereo;
    uint8_t targetStereo;

    if(stereo->item >= 0)
    {
        queryStereo = molecule_get_atom_stereo(query, stereo->item);
        targetStereo = molecule_get_atom_stereo(target, vf2state->queryCore[stereo->item]);
    }
    else
    {
        BondIdx queryBond = (BondIdx) (-1 - stereo->item);
        AtomIdx *restrict bondAtoms = molecule_bond_atoms(query, queryBond);

        queryStereo = molecule_get_bond_stereo(query, queryBond);
        targetStereo = molecule_get_bond_stereo(target, molecule_get_bond(target, vf2state->queryCore[bondAtoms[0]], vf2state->queryCore[bondAtoms[1]]));
    }

    /* the values that stand for no stereo and for an undefined one are the same for the atoms and the bonds */
    if(queryStereo == TETRAHEDRAL_STEREO_UNDEFINED)
        return vf2state->searchMode != SEARCH_EXACT || targetStereo == TETRAHEDRAL_STEREO_UNDEFINED;

    if(vf2state->searchMode == SEARCH_EXACT && targetStereo == TETRAHEDRAL_STEREO_UNDEFINED)
        return false;

    if(targetStereo == TETRAHEDRAL_STEREO_NONE || targetStereo == TETRAHEDRAL_STEREO_UNDEFINED || stereo->kind == STEREO_FRAME_NONE)
        return true;

    AtomIdx targetAtoms[4] = { -1, -1, -1, -1 };

    if(stereo->kind == STEREO_FRAME_TETRAHEDRAL)
    {
        for(int i = 0; i < stereo->size; i++)
            targetAtoms[i] = vf2state->queryCore[stereo->atoms[i]];

        if(stereo->size == 3)
            targetAtoms[3] = molecule_get_last_chiral_ligand(target, vf2state->queryCore[stereo->item], targetAtoms);

        return normalize_atom_stereo(targetAtoms, targetStereo) == queryStereo;
    }

    for(int i = 0; i < 4; i++)
        if(stereo->atoms[i] != MAX_ATOM_IDX)
            targetAtoms[i] = vf2state->queryCore[stereo->atoms[i]];

    /* a neighbour of an end that the query does not have is the other neighbour that the end has in the molecule */
    for(int i = 0; i < 2; i++)
        if(stereo->atoms[2 * i + 1] == MAX_ATOM_IDX)
            targetAtoms[2 * i + 1] = molecule_get_last_stereo_bond_ligand(target, vf2state->queryCore[stereo->ends[i]],
                    vf2state->queryCore[stereo->befores[i]], targetAtoms[2 * i]);

    return normalize_bond_stereo(targetAtoms, targetStereo) == queryStereo;
}


/*
 * Tells whether a mapping keeps the stereo of the atoms and the bonds of the query that it can be compared by since
 * its last pair.
 */
static inline bool vf2state_is_stereo_valid(const VF2State *restrict vf2state)
{
    for(int i = vf2state->stereoStarts[vf2state->coreLength]; i < vf2state->stereoStarts[vf2state->coreLength + 1]; i++)
        if(!vf2state_is_item_stereo_valid(vf2state, vf2state->stereos + i))
            return false;

    return true;
}


static inline AtomIdx sgroup_get_query_atom(const VF2State *restrict vf2state, int atom)
{
    if(atom >= vf2state->query->atomCount)
        return UNDEFINED_CORE;

    return atom;
}


static inline AtomIdx sgroup_get_target_atom(const VF2State *restrict vf2state, int atom)
{
    if(atom >= vf2state->target->atomCount)
        return UNDEFINED_CORE;

    return vf2state->targetCore[atom];
}


static inline bool vf2state_match_sgroup(const VF2State *restrict vf2state, const SGroup *restrict queryGroup, const SGroup *restrict targetGroup)
{
    if(vf2state->searchMode == SEARCH_EXACT)
    {
        if(queryGroup->atomCount != targetGroup->atomCount || queryGroup->bondCount != targetGroup->bondCount)
            return false;
    }
    else
    {
        if(queryGroup->atomCount > targetGroup->atomCount || queryGroup->bondCount > targetGroup->bondCount)
            return false;
    }


    if(queryGroup->type != targetGroup->type)
        return false;

    if(queryGroup->subtype != targetGroup->subtype)
        return false;

    if(queryGroup->connectivity != targetGroup->connectivity)
        return false;


    for(int i = 0; i < queryGroup->atomCount; i++)
    {
        bool found = false;

        for(int j = 0; j < targetGroup->atomCount; j++)
            if(sgroup_get_query_atom(vf2state, queryGroup->atoms[i]) == sgroup_get_target_atom(vf2state, targetGroup->atoms[j]))
                found = true;

        if(!found)
            return false;
    }

    for(int i = 0; i < queryGroup->bondCount; i++)
    {
        bool found = false;

        for(int j = 0; j < targetGroup->bondCount; j++)
        {
            AtomIdx q0 = sgroup_get_query_atom(vf2state, queryGroup->bonds[i][0]);
            AtomIdx q1 = sgroup_get_query_atom(vf2state, queryGroup->bonds[i][1]);

            AtomIdx t0 = sgroup_get_target_atom(vf2state, targetGroup->bonds[j][0]);
            AtomIdx t1 = sgroup_get_target_atom(vf2state, targetGroup->bonds[j][1]);

            if((q0 == t0 && q1 == t1) || (q0 == t1 && q1 == t0))
                found = true;
        }

        if(!found)
            return false;
    }

    return true;
}


static inline bool vf2state_are_sgroups_valid(VF2State *restrict vf2state)
{
    SGroup *restrict queryGroups = vf2state->query->sgroups;
    SGroup *restrict targetGroups = vf2state->target->sgroups;

    if(likely(queryGroups == NULL && targetGroups == NULL))
        return true;

    if(vf2state->query->sgroupCount > vf2state->target->sgroupCount)
        return false;

    if(vf2state->searchMode == SEARCH_EXACT && vf2state->query->sgroupCount != vf2state->target->sgroupCount)
        return false;

    bool used[vf2state->target->sgroupCount];
    int undo[vf2state->query->sgroupCount];

    memset(used, 0, sizeof(bool) * vf2state->target->sgroupCount);

    int q = 0;
    int t = 0;

    main:
    while(true)
    {
        if(q == vf2state->query->sgroupCount)
            return true;

        while(t < vf2state->target->sgroupCount)
        {
            /* the search for an assignment of the sgroups counts to the iteration limit of the match too */
            if(unlikely(vf2state->counter == 0 || --vf2state->counter == 0) || QUERY_CANCEL_PENDING())
                return false;

            if(!used[t] && vf2state_match_sgroup(vf2state, queryGroups + q, targetGroups + t))
            {
                used[t] = true;
                undo[q++] = t;
                t = 0;
                goto main;
            }

            t++;
        }

        if(q == 0)
            return false;

        t = undo[--q];
        used[t++] = false;
    }
}


/*
 * The hydrogens of the atom of the molecule that an atom of the query is mapped to which a whole mapping takes for
 * other atoms of the query: those that the hydrogens of the atom of the query are matched with, and, in a search of
 * the hydrogens as atoms, every hydrogen that a neighbour of the atom is mapped to (a neighbour that matches any atom
 * may be mapped to a hydrogen), of which the hydrogens of the atom are a part.
 */
static inline int vf2state_get_taken_hydrogens(const VF2State *restrict vf2state, AtomIdx queryAtom)
{
    const Molecule *restrict query = vf2state->query;
    const Molecule *restrict target = vf2state->target;

    int taken = molecule_get_hydrogen_count(query, queryAtom);

    if(!target->extended)
        return taken;

    AtomIdx *restrict list = molecule_get_bonded_atom_list(query, queryAtom);
    MolSize size = molecule_get_bonded_atom_list_size(query, queryAtom);
    int mapped = 0;

    for(int i = 0; i < size; i++)
        if(molecule_get_atom_number(target, vf2state->queryCore[list[i]]) == H_ATOM_NUMBER)
            mapped++;

    return mapped > taken ? mapped : taken;
}


/*
 * Tells whether the atoms of the groups of the tautomerism can share the charges of their groups so that every atom
 * has the charge of the atom that it is mapped to (or the charge that matches any) and takes no more charges than it
 * has mobile hydrogens, which the rests of the atoms are then. In an exact search, an atom has to be left with the
 * mobile hydrogens that the atom that it is mapped to has besides the hydrogens of the atom itself; when the charges
 * are not looked at, an atom takes the charges that leave it with them, and any that it can in another search.
 *
 * The atoms of a group that has written hydrogens that may have them (its heteroatoms) have to be left, together, with
 * so many hydrogens that the atoms that they are mapped to have too: an atom has the hydrogens that it has in every
 * tautomer and the mobile ones that its charges leave it, of which no more count than the atom that it is mapped to has
 * besides those that the mapping takes for other atoms of the query, so that a hydrogen of the molecule is counted
 * once. An exact search, which counts the hydrogens of every atom, has none written.
 */
static inline bool vf2state_are_tautomer_charges_valid(const VF2State *restrict vf2state)
{
    const Tautomerism *restrict tautomerism = vf2state->tautomerism;
    bool exact = vf2state->searchMode == SEARCH_EXACT;

    for(int group = 0; group < tautomerism->groupCount; group++)
    {
        int charges = tautomerism->groupCharges[group];
        int written = exact ? 0 : tautomerism->groupWritten[group];

        /* which numbers of charges the atoms taken so far can have together, by the written hydrogens that they have */
        bool sums[written + 1][charges + 1];
        bool next[written + 1][charges + 1];

        memset(sums, 0, sizeof(sums));
        sums[0][0] = true;

        for(int i = 0; i < tautomerism->atomCount; i++)
        {
            AtomIdx atom = tautomerism->atoms[i];

            if(tautomerism->groups[atom] != group)
                continue;

            int limit = tautomerism->rests[atom];
            int targetHydrogens = molecule_get_hydrogen_count(vf2state->target, vf2state->queryCore[atom]);

            /* the mobile hydrogens that the atom has to be left with in an exact search */
            int hydrogens = !exact ? 0 : targetHydrogens - molecule_get_hydrogen_count(vf2state->query, atom);

            /* the hydrogens of the target atom that the written hydrogens of the group may be matched with */
            int free = written == 0 || !tautomerism->hosts[atom] ? 0 :
                    targetHydrogens - vf2state_get_taken_hydrogens(vf2state, atom);

            /* the charges that the atom may take: any of a range, or one of two numbers */
            int taken[2] = { -1, -1 };
            int most = -1;

            if(vf2state->chargeMode == CHARGE_IGNORE)
            {
                if(exact)
                    taken[0] = limit - hydrogens;
                else
                    most = limit;
            }
            else
            {
                int queryCharge = molecule_get_formal_charge(vf2state->query, atom);
                int targetCharge = molecule_get_formal_charge(vf2state->target, vf2state->queryCore[atom]);

                /* the charges that the atom takes to have the charge of the target atom, or no charge */
                taken[0] = queryCharge - targetCharge;
                taken[1] = vf2state->chargeMode == CHARGE_DEFAULT_AS_ANY ? queryCharge : -1;
            }

            memset(next, 0, sizeof(next));

            for(int j = 0; j < (most >= 0 ? most + 1 : 2); j++)
            {
                int take = most >= 0 ? j : taken[j];

                if(take < 0 || take > limit || (exact && limit - take != hydrogens))
                    continue;

                /* the hydrogens that the atom is left with and the atom that it is mapped to has free as well */
                int left = tautomerism->fixed[atom] + limit - take;
                int found = free <= 0 ? 0 : left < free ? left : free;

                for(int have = 0; have <= written; have++)
                {
                    int reached = have + found < written ? have + found : written;

                    for(int sum = 0; sum + take <= charges; sum++)
                        if(sums[have][sum])
                            next[reached][sum + take] = true;
                }
            }

            memcpy(sums, next, sizeof(sums));
        }

        if(!sums[written][charges])
            return false;
    }

    return true;
}


/*
 * Chooses the orders of the aromatic bonds of the tautomerism from the given one on, so that every atom gets the
 * double bonds that it needs besides the mobile hydrogens that it can have; then the mobile hydrogens of the atoms are
 * what the atoms still need, and the groups have to have theirs, and their charges.
 */
static inline bool vf2state_choose_tautomer_bonds(VF2State *restrict vf2state, int bond)
{
    Tautomerism *restrict tautomerism = vf2state->tautomerism;

    /* the search counts to the iteration limit of the match too */
    if(unlikely(vf2state->counter == 0 || --vf2state->counter == 0) || QUERY_CANCEL_PENDING())
        return false;

    if(bond == tautomerism->bondCount)
    {
        for(int group = 0; group < tautomerism->groupCount; group++)
            tautomerism->sums[group] = 0;

        for(int i = 0; i < tautomerism->atomCount; i++)
        {
            AtomIdx atom = tautomerism->atoms[i];

            if(tautomerism->groups[atom] >= 0)
                tautomerism->sums[tautomerism->groups[atom]] += tautomerism->rests[atom];
        }

        for(int group = 0; group < tautomerism->groupCount; group++)
            if(tautomerism->sums[group] != tautomerism->groupMobiles[group])
                return false;

        /* the charges, the written hydrogens, and in an exact search the mobile hydrogens of every atom as well */
        return (vf2state->chargeMode == CHARGE_IGNORE && vf2state->searchMode != SEARCH_EXACT && !tautomerism->written) ||
                vf2state_are_tautomer_charges_valid(vf2state);
    }

    AtomIdx atom0 = tautomerism->bonds[bond][0];
    AtomIdx atom1 = tautomerism->bonds[bond][1];
    bool valid = false;

    tautomerism->opens[atom0]--;
    tautomerism->opens[atom1]--;

    /* as a double bond */
    if(tautomerism->rests[atom0] > 0 && tautomerism->rests[atom1] > 0)
    {
        tautomerism->rests[atom0]--;
        tautomerism->rests[atom1]--;

        valid = vf2state_choose_tautomer_bonds(vf2state, bond + 1);

        tautomerism->rests[atom0]++;
        tautomerism->rests[atom1]++;
    }

    /* as a single bond, if the other bonds and the mobile hydrogens of its atoms can still give them what they need */
    if(!valid && tautomerism->rests[atom0] <= tautomerism->opens[atom0] + tautomerism->mobiles[atom0] &&
            tautomerism->rests[atom1] <= tautomerism->opens[atom1] + tautomerism->mobiles[atom1])
        valid = vf2state_choose_tautomer_bonds(vf2state, bond + 1);

    tautomerism->opens[atom0]++;
    tautomerism->opens[atom1]++;

    return valid;
}


/*
 * Tells whether a mapping of a query that stands for its tautomers maps one of them: whether, with the orders that
 * the mapping gives to the bonds in which the tautomers differ, the aromatic bonds of the tautomerism, the mobile
 * hydrogens and the charges can be chosen as a tautomer has them.
 */
static inline bool vf2state_is_tautomer_valid(VF2State *restrict vf2state)
{
    Tautomerism *restrict tautomerism = vf2state->tautomerism;
    const Molecule *restrict query = vf2state->query;
    const Molecule *restrict target = vf2state->target;

    for(int i = 0; i < tautomerism->atomCount; i++)
    {
        AtomIdx atom = tautomerism->atoms[i];
        AtomIdx *restrict list = molecule_get_bonded_atom_list(query, atom);
        MolSize size = molecule_get_bonded_atom_list_size(query, atom);

        int rest = tautomerism->needs[atom];

        for(int j = 0; j < size; j++)
            if(tautomerism_is_variable(tautomerism, molecule_get_bond(query, atom, list[j])) &&
                    molecule_get_bond_type(target, molecule_get_bond(target, vf2state->queryCore[atom], vf2state->queryCore[list[j]])) == BOND_DOUBLE)
                rest--;

        if(rest < 0 || rest > tautomerism->aromatics[atom] + tautomerism->mobiles[atom])
            return false;

        tautomerism->rests[atom] = rest;
        tautomerism->opens[atom] = tautomerism->aromatics[atom];
    }

    return vf2state_choose_tautomer_bonds(vf2state, 0);
}


/*
 * Tells whether a whole mapping of a SMARTS pattern keeps the components of the pattern: the atoms of a component of
 * the pattern are mapped to the atoms of one component of the molecule, and those of different components to
 * different ones. An atom of no component of the pattern may be anywhere.
 */
static inline bool vf2state_are_components_valid(const VF2State *restrict vf2state)
{
    Smarts *smarts = vf2state->smarts;

    if(likely(smarts->components == NULL) || vf2state->pattern != smarts->patterns)
        return true;

    if(!smarts->componentsKnown)
        smarts_find_components(smarts);

    int queryAtomCount = vf2state->queryAtomCount;
    int targetAtomCount = vf2state->targetAtomCount;
    int16_t usedBy[targetAtomCount + 1];
    int16_t usedIn[smarts->componentCount + 1];

    for(int i = 0; i <= targetAtomCount; i++)
        usedBy[i] = 0;

    for(int i = 0; i <= smarts->componentCount; i++)
        usedIn[i] = 0;

    for(AtomIdx atom = 0; atom < queryAtomCount; atom++)
    {
        int16_t queryComponent = smarts->components[atom];

        if(queryComponent == 0)
            continue;

        int16_t targetComponent = smarts->targetComponents[vf2state->queryCore[atom]];

        if(usedBy[targetComponent] == 0)
            usedBy[targetComponent] = queryComponent;
        else if(usedBy[targetComponent] != queryComponent)
            return false;

        if(usedIn[queryComponent] == 0)
            usedIn[queryComponent] = targetComponent;
        else if(usedIn[queryComponent] != targetComponent)
            return false;
    }

    return true;
}


/*
 * The configuration that the atom of the molecule to which a tetrahedral atom of a pattern is mapped has in the order
 * in which the pattern has the neighbours of the atom: SMARTS_UNSPECIFIED, 1 for the anticlockwise order and 2 for the
 * clockwise one. A neighbour that the pattern does not have is the neighbour of the atom of the molecule that is left;
 * the hydrogen or the lone pair of an atom of three neighbours is its last neighbour, as in the stored configuration.
 */
static inline int smarts_get_tetrahedral_configuration(const VF2State *restrict vf2state, const SmartsStereoAtom *restrict record)
{
    const Molecule *restrict target = vf2state->target;
    AtomIdx centre = vf2state->queryCore[record->atom];
    uint8_t stereo = molecule_get_atom_stereo(target, centre);

    if(stereo != TETRAHEDRAL_STEREO_CLOCKWISE && stereo != TETRAHEDRAL_STEREO_ANTI_CLOCKWISE)
        return SMARTS_UNSPECIFIED;

    MolSize size = molecule_get_bonded_atom_list_size(target, centre);
    const AtomIdx *restrict neighbours = molecule_get_bonded_atom_list(target, centre);

    if(size != 3 && size != 4)
        return SMARTS_UNSPECIFIED;

    /* the neighbours of the atom to which no neighbour of the atom of the pattern is mapped */
    AtomIdx rest = MAX_ATOM_IDX;
    int restCount = 0;

    for(int i = 0; i < size; i++)
    {
        bool mapped = false;

        for(int l = 0; l < 4; l++)
            if(record->ligands[l] >= 0 && vf2state->queryCore[record->ligands[l]] == neighbours[i])
                mapped = true;

        if(!mapped)
        {
            rest = neighbours[i];
            restCount++;
        }
    }

    AtomIdx atoms[4];
    int missing = 0;

    for(int l = 0; l < 4; l++)
    {
        if(record->ligands[l] >= 0)
        {
            atoms[l] = vf2state->queryCore[record->ligands[l]];
        }
        else if(record->ligands[l] == SMARTS_IMPLICIT && restCount == 1)
        {
            atoms[l] = rest;
            restCount = 0;
        }
        else
        {
            atoms[l] = MAX_ATOM_IDX;
            missing++;
        }
    }

    /* the stored configuration is one of four neighbours of which at most one is no atom */
    if(missing > 1 || restCount > 0)
        return SMARTS_UNSPECIFIED;

    return normalize_atom_stereo(atoms, stereo) == TETRAHEDRAL_STEREO_ANTI_CLOCKWISE ? 1 : 2;
}


/* the place that an atom, or what stands for one, has among the neighbours of an atom of a pattern; negative when it has none */
static inline int smarts_get_place(const SmartsPattern *pattern, AtomIdx atom, int neighbour)
{
    for(int i = 0; i < SMARTS_PLACES; i++)
        if(pattern->orders[SMARTS_PLACES * atom + i] == neighbour)
            return i;

    return -1;
}


/*
 * The configuration that the atom of the molecule to which an allene-like atom of a pattern is mapped has: the atom is
 * to be the middle atom of cumulated double bonds, whose configuration a molecule keeps by the neighbours of the atoms
 * at their ends, each end having its neighbour of the lower index first. The pattern has the neighbours of the atom
 * that is mapped to an end in the order in which it was written: a neighbour of the end to which a neighbour of that
 * atom is mapped has the place of that neighbour; a hydrogen of the end has the place of the hydrogen of the atom,
 * and where the pattern has none, as any other neighbour of the end, the place of the neighbour that the pattern does
 * not have. Two neighbours of an end that would have the same place are in no order, and so is anything when the
 * pattern does not reach an end: the configuration is not specified then.
 */
static inline int smarts_get_allene_configuration(const VF2State *restrict vf2state, const SmartsStereoAtom *restrict record)
{
    const Molecule *restrict target = vf2state->target;
    const SmartsPattern *pattern = vf2state->pattern;
    AtomIdx centre = vf2state->queryCore[record->atom];
    uint8_t stereo = molecule_get_atom_stereo(target, centre);

    if(stereo != TETRAHEDRAL_STEREO_CLOCKWISE && stereo != TETRAHEDRAL_STEREO_ANTI_CLOCKWISE)
        return SMARTS_UNSPECIFIED;

    if(molecule_get_bonded_atom_list_size(target, centre) != 2 || pattern->orders == NULL)
        return SMARTS_UNSPECIFIED;

    AtomIdx places[4];

    for(int i = 0; i < 2; i++)
    {
        AtomIdx atom = centre;
        AtomIdx terminal = molecule_get_bonded_atom_list(target, centre)[i];
        AtomIdx ligands[2] = { MAX_ATOM_IDX, MAX_ATOM_IDX };
        int length = 0;

        while(true)
        {
            /* cumulated bonds that make a cycle have no ends */
            if(molecule_get_bond_type(target, molecule_get_bond(target, atom, terminal)) != BOND_DOUBLE || length++ > target->atomCount)
                return SMARTS_UNSPECIFIED;

            MolSize size = molecule_get_bonded_atom_list_size(target, terminal);
            const AtomIdx *restrict list = molecule_get_bonded_atom_list(target, terminal);

            if(size == 3)
            {
                int count = 0;

                for(int j = 0; j < 3; j++)
                    if(list[j] != atom)
                        ligands[count++] = list[j];

                break;
            }
            else if(size == 2)
            {
                AtomIdx next = list[0] == atom ? list[1] : list[0];

                if(molecule_get_bond_type(target, molecule_get_bond(target, terminal, next)) != BOND_DOUBLE)
                {
                    ligands[0] = next;
                    break;
                }

                atom = terminal;
                terminal = next;
            }
            else
            {
                return SMARTS_UNSPECIFIED;
            }
        }

        AtomIdx end = vf2state->targetCore[terminal];

        if(end == UNDEFINED_CORE)
            return SMARTS_UNSPECIFIED;

        if(ligands[0] > ligands[1])
            swap_idx(ligands + 0, ligands + 1);

        for(int j = 0; j < 2; j++)
        {
            int place = -1;

            if(ligands[j] == MAX_ATOM_IDX)
                place = smarts_get_place(pattern, end, SMARTS_HYDROGEN);
            else if(vf2state->targetCore[ligands[j]] != UNDEFINED_CORE)
                place = smarts_get_place(pattern, end, vf2state->targetCore[ligands[j]]);

            if(place < 0)
                place = smarts_get_place(pattern, end, SMARTS_IMPLICIT);

            places[2 * i + j] = (AtomIdx) place;
        }

        if(places[2 * i] < 0 || places[2 * i + 1] < 0 || places[2 * i] == places[2 * i + 1])
            return SMARTS_UNSPECIFIED;
    }

    /* the stored value says the opposite of the order of the last three neighbours seen from the first one */
    return normalize_bond_stereo(places, stereo) == TETRAHEDRAL_STEREO_CLOCKWISE ? 1 : 2;
}


/*
 * The configuration that the bond of the molecule to which a double bond of a pattern is mapped has for the neighbours
 * by which the pattern tells it: SMARTS_UNSPECIFIED, BOND_STEREO_OPPOSITE or BOND_STEREO_TOGETHER. A molecule keeps it
 * for the neighbours of the lower indexes of the atoms of the bond, a hydrogen being the last neighbour, and for the
 * middle one of an odd number of cumulated double bonds likewise for the atoms at the ends of those.
 */
static inline int smarts_get_bond_configuration(const VF2State *restrict vf2state, const SmartsStereoBond *restrict record)
{
    const Molecule *restrict target = vf2state->target;
    AtomIdx ends[2] = { vf2state->queryCore[record->ends[0]], vf2state->queryCore[record->ends[1]] };
    AtomIdx befores[2] = { vf2state->queryCore[record->befores[0]], vf2state->queryCore[record->befores[1]] };
    BondIdx bond = molecule_get_bond(target, vf2state->queryCore[record->atoms[0]], vf2state->queryCore[record->atoms[1]]);
    uint8_t stereo = molecule_get_bond_stereo(target, bond);

    if(stereo != BOND_STEREO_OPPOSITE && stereo != BOND_STEREO_TOGETHER)
        return SMARTS_UNSPECIFIED;

    AtomIdx atoms[4];

    for(int i = 0; i < 2; i++)
    {
        MolSize size = molecule_get_bonded_atom_list_size(target, ends[i]);
        const AtomIdx *restrict list = molecule_get_bonded_atom_list(target, ends[i]);
        AtomIdx ligands[2] = { MAX_ATOM_IDX, MAX_ATOM_IDX };
        int count = 0;

        if(size != 2 && size != 3)
            return SMARTS_UNSPECIFIED;

        for(int j = 0; j < size; j++)
            if(list[j] != befores[i])
                ligands[count++] = list[j];

        if(record->carriers[i] == SMARTS_HYDROGEN)
        {
            /* the hydrogen of an atom that has one other neighbour */
            if(count != 1)
                return SMARTS_UNSPECIFIED;

            atoms[2 * i] = MAX_ATOM_IDX;
            atoms[2 * i + 1] = ligands[0];
        }
        else
        {
            AtomIdx carrier = vf2state->queryCore[record->carriers[i]];

            if(carrier != ligands[0] && carrier != ligands[1])
                return SMARTS_UNSPECIFIED;

            atoms[2 * i] = carrier;
            atoms[2 * i + 1] = carrier == ligands[0] ? ligands[1] : ligands[0];
        }
    }

    return normalize_bond_stereo(atoms, stereo);
}


/*
 * Tells whether the atoms and the bonds of a pattern whose configurations a mapping tells since its last pair are
 * mapped to atoms and bonds of the configurations that they ask for. The mappings that extend a mapping that maps such
 * an atom or a bond to another configuration are not looked for so.
 */
static inline bool smarts_is_stereo_valid(const VF2State *restrict vf2state)
{
    const SmartsPattern *pattern = vf2state->pattern;
    const Molecule *restrict target = vf2state->target;
    Smarts *smarts = vf2state->smarts;

    if(likely(pattern->stereoAtomCount == 0 && pattern->stereoBondCount == 0))
        return true;

    /* a molecule read without its stereo says none */
    bool known = target->atomStereo != NULL && target->bondStereo != NULL;

    for(int i = 0; i < pattern->stereoAtomCount; i++)
    {
        const SmartsStereoAtom *restrict record = pattern->stereoAtoms + i;
        int configuration = SMARTS_UNSPECIFIED;

        if(record->length != vf2state->coreLength)
            continue;

        if(known)
            configuration = record->kind == SMARTS_TETRAHEDRAL ? smarts_get_tetrahedral_configuration(vf2state, record) :
                    smarts_get_allene_configuration(vf2state, record);

        int16_t root = record->roots[configuration];

        if(root == SMARTS_NEVER)
            return false;

        if(root != SMARTS_ALWAYS && !smarts_evaluate(smarts, pattern, root, vf2state->queryCore[record->atom]))
            return false;
    }

    for(int i = 0; i < pattern->stereoBondCount; i++)
    {
        const SmartsStereoBond *restrict record = pattern->stereoBonds + i;

        if(record->length != vf2state->coreLength)
            continue;

        const uint16_t *allowed = record->allowed[known ? smarts_get_bond_configuration(vf2state, record) : SMARTS_UNSPECIFIED];
        BondIdx bond = molecule_get_bond(target, vf2state->queryCore[record->atoms[0]], vf2state->queryCore[record->atoms[1]]);
        uint8_t type = molecule_get_bond_type(target, bond);

        if(!(allowed[allowed[0] == allowed[1] ? 0 : smarts_is_ring_bond(smarts, bond)] >> type & 1))
            return false;
    }

    return true;
}


static inline bool vf2state_is_match_valid(VF2State *restrict vf2state, const bool tautomers, const bool smarts)
{
    const Molecule *restrict query = vf2state->query;
    const Molecule *restrict target = vf2state->target;

    if(smarts)
        return vf2state_are_components_valid(vf2state);

    int queryAtomCount = query->atomCount;

    int queryBondCount = query->bondCount;
    int targetBondCount = target->bondCount;

    /*
     * A mapping that has left a pattern of the orders of the bonds maps a tautomer, unless its charges, which move with
     * the mobile hydrogens then, do not fit; whether they do, and whether a mapping without patterns maps a tautomer,
     * is found by choosing what the mapping does not give. An exact search asks for the mobile hydrogens of every
     * atom too, and a query with written hydrogens for those of its groups, so they always choose.
     */
    if(tautomers && (!vf2state->tautomerism->known || vf2state->searchMode == SEARCH_EXACT || vf2state->tautomerism->written ||
            (vf2state->chargeMode != CHARGE_IGNORE && !vf2state->tautomerism->fixedCharges)) && !vf2state_is_tautomer_valid(vf2state))
        return false;

    /*
    The goal has been reached, so the query has been mapped to target,
    therfore query is a substructure of the target.

    However, if this was an R-group query, the result could still be
    rejected.If the RestH property is true for some atom with an R-group
    linked, then the R-group may only be substituted with a member
    of the Rgroup or with H..
    This can be verified:
        - find any atom in the query with RestH flagged
        - find the atom mapped to it in the target container
        - see if the target has more (non hydrogen) bonds than the query.
          if so,discard it.
    */

    if(molecule_has_restH_flags(query))
    {
        for(AtomIdx i = 0; i < queryAtomCount; i++)
        {
            if(molecule_get_atom_restH_flag(query, i) == true)
            {
                AtomIdx targetAtomIdx = vf2state->queryCore[i];

                int queryConnectivityCount = 0;
                int targetConnectivityCount = 0;

                for(BondIdx b = 0; b < queryBondCount; b++)
                    if(molecule_bond_contains(query, b, i) &&
                            !(molecule_get_atom_number(query, molecule_get_other_bond_atom(query, b, i)) == H_ATOM_NUMBER))
                        queryConnectivityCount++;

                for(BondIdx b = 0; b < targetBondCount; b++)
                    if(molecule_bond_contains(target, b, targetAtomIdx) &&
                            !(molecule_get_atom_number(target, molecule_get_other_bond_atom(target, b, targetAtomIdx)) == H_ATOM_NUMBER))
                        targetConnectivityCount++;

                if(targetConnectivityCount > queryConnectivityCount)
                    return false;
            }
        }
    }


    if(unlikely(!vf2state_are_sgroups_valid(vf2state)))
            return false;

    return true;
}


/*
 * Looks for a mapping of the query that extends the pairs that the matcher has already (as many as the floor says,
 * which the search does not take back).
 */
static inline __attribute__((always_inline)) bool vf2state_match_core(VF2State *restrict vf2state, const bool tautomers, const bool patterns, const bool smarts, const int floor)
{
    while(true)
    {
        recursion_entry:

        if(unlikely(vf2state->coreLength == vf2state->query->atomCount))
        {
            if(vf2state_is_match_valid(vf2state, tautomers, smarts))
                return true;

            /* the limit of iterations may have been spent, or the query cancelled, while the sgroups were assigned */
            if(unlikely(vf2state->counter == 0) || QUERY_CANCEL_PENDING())
                return false;

            goto recursion_return;
        }

        if(!vf2state_next_query(vf2state))
            goto recursion_return;


        while(vf2state_next_target(vf2state))
        {
            if(unlikely(--vf2state->counter == 0) || QUERY_CANCEL_PENDING())
                return false;

            /* a search of an environment that was not finished may have missed what a mapping needs */
            if(smarts && unlikely(vf2state->smarts->interrupted))
                return false;

            /* the patterns of the orders of the bonds in which the tautomers differ that have the orders given by the pair */
            uint64_t pairPattern;

            if(vf2state_is_feasible_pair(vf2state, tautomers, patterns, smarts, &pairPattern))
            {
                vf2state_add_pair(vf2state, patterns, pairPattern);

                /* a pair that tells a configuration that the query does not ask for is taken back at once */
                if(smarts ? smarts_is_stereo_valid(vf2state) : likely(vf2state->stereoCount == 0) || vf2state_is_stereo_valid(vf2state))
                    goto recursion_entry;

                recursion_return:

                if(vf2state->coreLength == floor)
                    return false;

                vf2state_undo_add_pair(vf2state);
            }
        }

        goto recursion_return;
    }

    return false;
}


/* the matcher of the queries that do not stand for their tautomers */
static inline bool vf2state_match_plain(VF2State *restrict vf2state)
{
    return vf2state_match_core(vf2state, false, false, false, 0);
}


/* the matcher of a query that stands for its tautomers, with its bonds having the orders of one of them */
static __attribute__((noinline, unused)) bool vf2state_match_tautomer(VF2State *restrict vf2state)
{
    return vf2state_match_core(vf2state, true, false, false, 0);
}


/* the matcher of a query that stands for its tautomers, for all the patterns of their bonds that it is let to start with */
static __attribute__((noinline, unused)) bool vf2state_match_tautomers(VF2State *restrict vf2state)
{
    return vf2state_match_core(vf2state, true, true, false, 0);
}


/* the matcher of a query that is a SMARTS pattern */
static __attribute__((noinline, unused)) bool vf2state_match_smarts(VF2State *restrict vf2state)
{
    return vf2state_match_core(vf2state, false, false, true, 0);
}


/*
 * Tells whether a recursive environment of a SMARTS pattern can be mapped to the molecule with its first atom mapped
 * to the given atom. The searches of the environments of a query have a limit of iterations together, which is the
 * limit of the matcher of the query once more; a search that the limit or a cancel of the query has ended finds
 * nothing and marks the patterns as interrupted, which ends the matcher of the query as well.
 */
static __attribute__((noinline, unused)) bool smarts_match_environment(VF2State *restrict vf2state, AtomIdx targetAtom)
{
    Smarts *smarts = vf2state->smarts;

    if(unlikely(smarts->interrupted))
        return false;

    /* an environment of the environment takes its iterations from the limit while this search goes on */
    uint64_t budget = smarts->budget;

    vf2state->counter = budget;
    vf2state->coreLength = 0;

    vf2state_next_query(vf2state);
    vf2state->targetIdx = targetAtom;

    uint64_t pairPattern;
    bool result = false;

    if(vf2state_is_feasible_pair(vf2state, false, false, true, &pairPattern))
    {
        vf2state_add_pair(vf2state, false, 0);

        if(smarts_is_stereo_valid(vf2state))
            result = vf2state_match_core(vf2state, false, false, true, 1);

        /* the pairs of a mapping that was found are taken back, as the search takes back those that led nowhere */
        while(vf2state->coreLength > 0)
            vf2state_undo_add_pair(vf2state);
    }

    uint64_t spent = budget - vf2state->counter;

    if(!result && (unlikely(vf2state->counter == 0) || spent >= smarts->budget || QUERY_CANCEL_PENDING()))
    {
        smarts->interrupted = true;
        smarts->budget = 0;
    }
    else
    {
        smarts->budget -= spent < smarts->budget ? spent : smarts->budget - 1;
    }

    return result;
}


/*
 * Matches a query that stands for its tautomers: with the favourite patterns of the orders of the bonds in which they
 * differ first, by themselves, and then with all the patterns at once (a tautomerism of one part without its favourite
 * one; of the choices of the patterns of several parts, the favourite one cannot be left out); where the patterns of a
 * part are not given, with what the atoms of the bonds allow.
 */
static __attribute__((noinline, unused)) bool vf2state_match_any_tautomer(VF2State *restrict vf2state)
{
    Tautomerism *restrict tautomerism = vf2state->tautomerism;
    int queryAtomCount = vf2state->queryAtomCount;

    if(tautomerism->known)
    {
        if(vf2state->concrete != tautomerism->version)
        {
            tautomerism_set_bonds(tautomerism, vf2state->query, true);
            vf2state->concrete = tautomerism->version;
        }

        tautomerism->varied = false;

        if(vf2state_match_tautomer(vf2state))
            return true;

        /*
         * The other patterns differ from the favourite ones only in the orders of the bonds. So when the search has
         * met no bond of the molecule that has the other order than a bond of the query had, it would have gone the
         * same way with any pattern, and no tautomer matches; and when no part has another pattern, the favourite
         * patterns are all that there are.
         */
        if(!tautomerism->varied || tautomerism->single || unlikely(vf2state->counter == 0) || QUERY_CANCEL_PENDING())
            return false;

        tautomerism_set_bonds(tautomerism, vf2state->query, false);
        vf2state->concrete = 0;
    }

    /* every part starts with all its patterns, and an atom of no part leaves all that there can be */
    vf2state->patterns[0] = ~(uint64_t) 0;

    for(int part = 0; part < tautomerism->partCount; part++)
    {
        int count = tautomerism->counts[part];

        vf2state->patterns[queryAtomCount + 1 + part] = count > 0 && count < 64 ? ((uint64_t) 1 << count) - 1 : ~(uint64_t) 0;
    }

    /* the favourite pattern of a tautomerism of one part need not be tried again */
    if(tautomerism->known && tautomerism->partCount == 1)
        vf2state->patterns[queryAtomCount + 1] &= ~tautomerism->favourites[0];

    if(!vf2state_match_tautomers(vf2state))
        return false;

    /* a whole mapping leaves, of every part, the one pattern that has the orders of all the bonds of the part */
    if(tautomerism->known)
    {
        bool changed = false;

        for(int part = 0; part < tautomerism->partCount; part++)
        {
            uint64_t left = vf2state->patterns[vf2state->sources[queryAtomCount + part]];

            if(left != tautomerism->favourites[part])
            {
                tautomerism->favourites[part] = left;
                changed = true;
            }
        }

        if(changed)
            tautomerism->version++;
    }

    return true;
}


static inline bool vf2state_match(VF2State *restrict vf2state, const Molecule *restrict target, void *memory, int64_t limit)
{
    vf2state->counter = limit > 0 ? limit : (uint64_t) -1;

    if(vf2state->query->sgroups != NULL && target->sgroups == NULL)
        return false;

    if(likely(vf2state->searchMode != SEARCH_EXACT))
    {
        if(vf2state->query->heavyAtomCount + vf2state->query->hydrogenAtomCount > target->heavyAtomCount + target->hydrogenAtomCount)
            return false;

        if(vf2state->queryAtomCount > target->atomCount)
            return false;

        if(vf2state->query->bondCount > target->bondCount)
            return false;

        if(vf2state->query->sgroups != NULL && vf2state->query->sgroupCount != target->sgroupCount)
            return false;
    }
    else
    {
        if(vf2state->query->heavyAtomCount != target->heavyAtomCount)
            return false;

        /* a query that stands for its tautomers is without their mobile hydrogens */
        int mobile = unlikely(vf2state->tautomerism != NULL) ? vf2state->tautomerism->hydrogens : 0;

        if(vf2state->query->hydrogenAtomCount + mobile != target->hydrogenAtomCount)
            return false;

        if(vf2state->query->heavyBondCount != target->heavyBondCount)
            return false;

        if(vf2state->query->hydrogenBondCount + mobile != target->hydrogenBondCount)
            return false;
    }

    int targetAtomCount = target->atomCount;

    vf2state->target = target;
    vf2state->targetAtomCount = targetAtomCount;
    vf2state->coreLength = 0;

    vf2state->targetCore = (AtomIdx *) memory;

    for(int i = 0; i < targetAtomCount; i++)
        vf2state->targetCore[i] = UNDEFINED_CORE;

    for(int i = 0; i < vf2state->queryAtomCount; i++)
        vf2state->queryCore[i] = UNDEFINED_CORE;

    if(unlikely(vf2state->tautomerism != NULL))
        return vf2state_match_any_tautomer(vf2state);

    if(unlikely(vf2state->smarts != NULL))
    {
        /* the matchers of the environments of the pattern map their own atoms to the atoms of the molecule */
        Smarts *smarts = vf2state->smarts;
        void *rest = memory + align_size(targetAtomCount * sizeof(AtomIdx));

        for(int p = 1; p < smarts->patternCount; p++)
        {
            VF2State *restrict state = smarts->patterns[p].state;

            state->target = target;
            state->targetAtomCount = targetAtomCount;
            state->targetCore = (AtomIdx *) alloc_memory(&rest, targetAtomCount * sizeof(AtomIdx));

            for(int i = 0; i < targetAtomCount; i++)
                state->targetCore[i] = UNDEFINED_CORE;

            for(int i = 0; i < state->queryAtomCount; i++)
                state->queryCore[i] = UNDEFINED_CORE;
        }

        smarts_set_target(smarts, target, &rest);
        smarts->budget = vf2state->counter;

        return vf2state_match_smarts(vf2state);
    }

    return vf2state_match_plain(vf2state);
}


void native_isomorphism_init(JNIEnv *env);

#endif /* ISOMORPHISM_H__ */
