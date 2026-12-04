/*
 * The patterns of SMARTS queries, as the matcher of substructures takes them.
 *
 * A query that is a SMARTS pattern is matched as a molecule whose atoms and bonds do not say by themselves what they
 * match: an atom of the pattern has an expression, a tree of conditions that an atom of a molecule meets or not, and a
 * bond of the pattern has the types of the bonds that it matches, by whether a bond lies on a cycle (that is all that a
 * condition of a bond can ask about). A condition may be a pattern of its own, a recursive environment: an atom meets it
 * when the environment can be mapped to the molecule with its first atom mapped to that atom. Such an environment is
 * matched by a matcher of its own, started from the atom, and what it has found for an atom of a molecule is kept.
 *
 * The conditions ask about what a stored molecule says of an atom itself (its element, hydrogens, neighbours, charge and
 * isotope) and about what is found in the molecule when a condition needs it: the aromatic atoms (those that have an
 * aromatic bond), the bonds on cycles, the smallest cycles and the cycles of a minimum cycle basis of the atoms. A stored
 * molecule does not keep the orders that its aromatic bonds have in a Kekule structure, so the valence and the
 * unsaturation of an aromatic atom count its aromatic bonds as single ones and add a double bond when the atom needs one
 * by its element, charge and other bonds, as the kekulization does. The hydrogens are not told apart as implicit and
 * explicit ones either: an atom has its hydrogens, and its neighbours are its other atoms.
 *
 * A pattern may ask about the stereo: an atom or a bond of a molecule has one of three configurations for an atom or a
 * bond of the pattern (none, when the molecule says none, or one of the two that there are, told by the order in which
 * the pattern has the neighbours), which is known only once the atom or the bond is mapped with those neighbours. So
 * such an atom has, besides the expression that holds whenever it holds for some configuration, by which the atom is
 * mapped, an expression for each configuration, which a mapping is checked by as soon as it tells the configuration; and
 * such a bond has the types of the bonds that it matches in each configuration.
 */

#ifndef SMARTS_H__
#define SMARTS_H__

#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include "memory.h"
#include "molecule.h"


#define SMARTS_AROMATICITY          1       /* the pattern asks whether atoms are aromatic */
#define SMARTS_COMPONENTS           2       /* the atoms of the pattern are grouped into components */

#define SMARTS_UNKNOWN              0
#define SMARTS_NO                   1
#define SMARTS_YES                  2

/* the numbers that a pattern starts with, and those that it has for an atom: its elements, the root of its expression, exactness and weight */
#define SMARTS_HEADER_SIZE          8
#define SMARTS_ATOM_SIZE            19

/* the numbers that a pattern has for an atom and for a bond whose configuration it asks about */
#define SMARTS_STEREO_ATOM_SIZE     9
#define SMARTS_STEREO_BOND_SIZE     14

/* the configurations of an atom or a bond; the two that there are mean what the kind of the atom or the bond says */
#define SMARTS_CONFIGURATIONS       3
#define SMARTS_UNSPECIFIED          0

/* the kinds of the atoms that have a configuration */
#define SMARTS_TETRAHEDRAL          0
#define SMARTS_ALLENE               1

/* what stands for a neighbour that is no atom of the pattern: one that the pattern does not have, and a hydrogen */
#define SMARTS_IMPLICIT             (-1)
#define SMARTS_HYDROGEN             (-2)

/* the neighbours that an atom of a pattern has places for in their order, and what stands for a place without any */
#define SMARTS_PLACES               4
#define SMARTS_NONE                 (-3)

/* what stands for an expression that never holds, and for one that holds whenever the atom matches at all */
#define SMARTS_NEVER                (-1)
#define SMARTS_ALWAYS               (-2)


typedef enum
{
    SMARTS_TRUE = 0,
    SMARTS_FALSE = 1,
    SMARTS_AND = 2,
    SMARTS_OR = 3,
    SMARTS_NOT = 4,
    SMARTS_IS_AROMATIC = 5,
    SMARTS_IS_ALIPHATIC = 6,
    SMARTS_IS_IN_RING = 7,
    SMARTS_IS_IN_CHAIN = 8,
    SMARTS_IS_HETERO = 9,
    SMARTS_HAS_HYDROGEN = 10,
    SMARTS_HAS_ISOTOPE = 11,
    SMARTS_HAS_NO_ISOTOPE = 12,
    SMARTS_UNSATURATED = 13,
    SMARTS_ELEMENT = 14,
    SMARTS_ALIPHATIC_ELEMENT = 15,
    SMARTS_AROMATIC_ELEMENT = 16,
    SMARTS_HYDROGENS = 17,
    SMARTS_DEGREE = 18,
    SMARTS_TOTAL_DEGREE = 19,
    SMARTS_VALENCE = 20,
    SMARTS_ISOTOPE = 21,
    SMARTS_CHARGE = 22,
    SMARTS_RING_BONDS = 23,
    SMARTS_RING_COUNT = 24,
    SMARTS_RING_SMALLEST = 25,
    SMARTS_RING_SIZE = 26,
    SMARTS_HETERO_NEIGHBORS = 27,
    SMARTS_INSATURATION = 28,
    SMARTS_RECURSIVE = 29
}
SmartsOperation;


/* a node of the expression of an atom: a condition with its value, or an operation with the nodes that it joins */
typedef struct
{
    int16_t operation;
    int16_t value;                      /* of a condition; the pattern of a recursive environment */
    int16_t left;
    int16_t right;
}
SmartsNode;


typedef struct
{
    /*
     * The elements that an atom meeting the expression can be, as bits by their numbers (zero for an atom that is no
     * element), for an atom that is not aromatic and for one that is; and whether they say all that the expression does.
     */
    uint64_t elements[2][2];
    bool exact;
    int16_t root;
}
SmartsAtom;


/* the types of the bonds that a bond of a pattern matches, for a bond that lies on no cycle and for one that does */
typedef struct
{
    uint16_t allowed[2];
}
SmartsBond;


/*
 * An atom of a pattern whose configuration the pattern asks about. A tetrahedral one has its four neighbours in the
 * order of the pattern, and its configurations are the anticlockwise and the clockwise order of the last three seen from
 * the first one; an allene-like one is the middle atom of cumulated double bonds, whose configurations are those of the
 * four neighbours of their ends, taken end by end, each end having its neighbours in the order of the pattern.
 */
typedef struct
{
    AtomIdx atom;
    int16_t kind;
    int16_t ligands[4];                         /* atoms of the pattern, SMARTS_IMPLICIT or SMARTS_HYDROGEN */
    int16_t roots[SMARTS_CONFIGURATIONS];       /* the expression to meet by the configuration, or SMARTS_NEVER, SMARTS_ALWAYS */
    int16_t length;                             /* the pairs that a mapping has when the configuration can be told */
}
SmartsStereoAtom;


/*
 * A double bond of a pattern whose configuration the pattern asks about, or the middle one of an odd number of
 * cumulated double bonds, for which a molecule keeps their configuration: the atoms at the ends of the bonds, the
 * neighbours of those by which the configuration is told (opposite, together) and the types of the bonds that the bond
 * matches by the configuration and by whether a bond lies on a cycle.
 */
typedef struct
{
    AtomIdx atoms[2];
    AtomIdx ends[2];                            /* the atoms at the ends: those of the bond, unless it is cumulated */
    AtomIdx befores[2];                         /* the neighbours of the ends on the way to the bond */
    int16_t carriers[2];                        /* atoms of the pattern, or SMARTS_HYDROGEN */
    uint16_t allowed[SMARTS_CONFIGURATIONS][2];
    int16_t length;                             /* the pairs that a mapping has when the configuration can be told */
}
SmartsStereoBond;


struct VF2State;


typedef struct
{
    int atomCount;
    int bondCount;
    int stereoAtomCount;
    int stereoBondCount;

    SmartsAtom *restrict atoms;
    SmartsBond *restrict bonds;         /* by the bonds of the molecule of the pattern */
    SmartsNode *restrict nodes;
    int16_t *restrict weights;          /* the atoms of the least weights are mapped first */
    SmartsStereoAtom *restrict stereoAtoms;
    SmartsStereoBond *restrict stereoBonds;
    int16_t *restrict orders;           /* by atoms: the neighbours in the order of the pattern as it was written, when an atom is allene-like */

    struct VF2State *state;             /* the matcher of a recursive environment */
}
SmartsPattern;


typedef struct
{
    int patternCount;                   /* the query and its recursive environments */
    int flags;
    SmartsPattern *restrict patterns;
    int16_t *components;                /* the components of the atoms of the query, zero for an atom of none */
    int componentCount;

    /*
     * The iterations that the searches of the environments may still take in the molecule that is being matched, and
     * whether one of them was ended before it was finished, by this limit or by a cancel of the query.
     */
    uint64_t budget;
    bool interrupted;

    /* what is known of the molecule that is being matched */
    const Molecule *restrict target;
    uint8_t *restrict aromatic;         /* by atoms: whether an atom has an aromatic bond */
    uint8_t *restrict ringBond;         /* by bonds: whether a bond lies on a cycle */
    uint8_t *restrict ringBonds;        /* by atoms: the number of such bonds */
    int8_t *restrict smallest;          /* by atoms: the size of the smallest cycle, zero when it is not known */
    uint8_t *restrict ringCounts;       /* by atoms: the cycles of a minimum cycle basis that hold an atom */
    int16_t *restrict targetComponents; /* by atoms: the connected component of the molecule */
    uint8_t *restrict environments;     /* by environments and atoms: whether the environment was found at an atom */
    bool ringsKnown;
    bool smallestKnown;
    bool countsKnown;
    bool componentsKnown;
}
Smarts;


static inline int smarts_read(const uint8_t *restrict data, int index)
{
    return data[2 * index] << 8 | data[2 * index + 1];
}


static inline uint64_t smarts_read_long(const uint8_t *restrict data, int index)
{
    return (uint64_t) smarts_read(data, index) << 48 | (uint64_t) smarts_read(data, index + 1) << 32 |
            (uint64_t) smarts_read(data, index + 2) << 16 | (uint64_t) smarts_read(data, index + 3);
}


/* the memory of the structures is aligned for the numbers and pointers that they hold */
static inline void *smarts_alloc(void **memory, size_t size)
{
    *memory += -(uintptr_t) *memory & (sizeof(uint64_t) - 1);

    void *address = *memory;
    *memory += size;
    return address;
}


static inline size_t smarts_aligned_size(size_t size)
{
    return size + sizeof(uint64_t);
}


/* the number of the numbers that the description of a pattern has before the bytes of its molecule */
static inline int smarts_pattern_molecule_offset(const uint8_t *restrict data, int offset, bool components)
{
    int atomCount = smarts_read(data, offset);
    int bondCount = smarts_read(data, offset + 1);
    int nodeCount = smarts_read(data, offset + 2);
    int stereoAtomCount = smarts_read(data, offset + 5);
    int stereoBondCount = smarts_read(data, offset + 6);
    bool ordered = smarts_read(data, offset + 7) != 0;

    return SMARTS_HEADER_SIZE + SMARTS_ATOM_SIZE * atomCount + 2 * bondCount + 4 * nodeCount + (components ? atomCount : 0) +
            SMARTS_STEREO_ATOM_SIZE * stereoAtomCount + SMARTS_STEREO_BOND_SIZE * stereoBondCount + (ordered ? SMARTS_PLACES * atomCount : 0);
}


/* the number of the numbers that the description of a pattern takes, the bytes of its molecule included */
static inline int smarts_pattern_length(const uint8_t *restrict data, int offset, bool components)
{
    int moleculeLength = smarts_read(data, offset + 3) << 16 | smarts_read(data, offset + 4);

    return smarts_pattern_molecule_offset(data, offset, components) + (moleculeLength + 1) / 2;
}


/* where the molecule of a pattern is in the description */
static inline const uint8_t *smarts_pattern_molecule(const uint8_t *restrict data, int offset, bool components)
{
    return data + 2 * (offset + smarts_pattern_molecule_offset(data, offset, components));
}


/* reads a pattern but its matcher; returns the offset of the next one */
static inline int smarts_pattern_create(SmartsPattern *restrict pattern, void **memory, const uint8_t *restrict data, int offset,
        int16_t **components)
{
    int atomCount = smarts_read(data, offset);
    int bondCount = smarts_read(data, offset + 1);
    int nodeCount = smarts_read(data, offset + 2);
    int stereoAtomCount = smarts_read(data, offset + 5);
    int stereoBondCount = smarts_read(data, offset + 6);
    bool ordered = smarts_read(data, offset + 7) != 0;
    int length = smarts_pattern_length(data, offset, components != NULL);
    int position = offset + SMARTS_HEADER_SIZE;

    pattern->atomCount = atomCount;
    pattern->bondCount = bondCount;
    pattern->stereoAtomCount = stereoAtomCount;
    pattern->stereoBondCount = stereoBondCount;
    pattern->atoms = (SmartsAtom *) smarts_alloc(memory, atomCount * sizeof(SmartsAtom));
    pattern->bonds = (SmartsBond *) smarts_alloc(memory, bondCount * sizeof(SmartsBond));
    pattern->nodes = (SmartsNode *) smarts_alloc(memory, nodeCount * sizeof(SmartsNode));
    pattern->weights = (int16_t *) smarts_alloc(memory, atomCount * sizeof(int16_t));
    pattern->stereoAtoms = (SmartsStereoAtom *) smarts_alloc(memory, stereoAtomCount * sizeof(SmartsStereoAtom));
    pattern->stereoBonds = (SmartsStereoBond *) smarts_alloc(memory, stereoBondCount * sizeof(SmartsStereoBond));
    pattern->orders = NULL;
    pattern->state = NULL;

    for(int i = 0; i < atomCount; i++)
    {
        SmartsAtom *restrict atom = pattern->atoms + i;

        atom->elements[0][0] = smarts_read_long(data, position);
        atom->elements[0][1] = smarts_read_long(data, position + 4);
        atom->elements[1][0] = smarts_read_long(data, position + 8);
        atom->elements[1][1] = smarts_read_long(data, position + 12);
        atom->root = (int16_t) smarts_read(data, position + 16);
        atom->exact = smarts_read(data, position + 17) != 0;
        pattern->weights[i] = (int16_t) smarts_read(data, position + 18);

        position += SMARTS_ATOM_SIZE;
    }

    for(int i = 0; i < bondCount; i++)
    {
        pattern->bonds[i].allowed[0] = (uint16_t) smarts_read(data, position);
        pattern->bonds[i].allowed[1] = (uint16_t) smarts_read(data, position + 1);

        position += 2;
    }

    for(int i = 0; i < nodeCount; i++)
    {
        pattern->nodes[i].operation = (int16_t) smarts_read(data, position);
        pattern->nodes[i].value = (int16_t) smarts_read(data, position + 1);
        pattern->nodes[i].left = (int16_t) smarts_read(data, position + 2);
        pattern->nodes[i].right = (int16_t) smarts_read(data, position + 3);

        position += 4;
    }

    if(components != NULL)
    {
        *components = (int16_t *) smarts_alloc(memory, atomCount * sizeof(int16_t));

        for(int i = 0; i < atomCount; i++)
            (*components)[i] = (int16_t) smarts_read(data, position + i);

        position += atomCount;
    }

    for(int i = 0; i < stereoAtomCount; i++)
    {
        SmartsStereoAtom *restrict atom = pattern->stereoAtoms + i;

        atom->atom = (AtomIdx) smarts_read(data, position);
        atom->kind = (int16_t) smarts_read(data, position + 1);

        for(int l = 0; l < 4; l++)
            atom->ligands[l] = (int16_t) smarts_read(data, position + 2 + l);

        for(int c = 0; c < SMARTS_CONFIGURATIONS; c++)
            atom->roots[c] = (int16_t) smarts_read(data, position + 6 + c);

        atom->length = (int16_t) atomCount;
        position += SMARTS_STEREO_ATOM_SIZE;
    }

    for(int i = 0; i < stereoBondCount; i++)
    {
        SmartsStereoBond *restrict bond = pattern->stereoBonds + i;

        for(int e = 0; e < 2; e++)
        {
            bond->atoms[e] = (AtomIdx) smarts_read(data, position + e);
            bond->carriers[e] = (int16_t) smarts_read(data, position + 2 + e);
            bond->ends[e] = (AtomIdx) smarts_read(data, position + 4 + e);
            bond->befores[e] = (AtomIdx) smarts_read(data, position + 6 + e);
        }

        for(int c = 0; c < SMARTS_CONFIGURATIONS; c++)
            for(int r = 0; r < 2; r++)
                bond->allowed[c][r] = (uint16_t) smarts_read(data, position + 8 + 2 * c + r);

        bond->length = (int16_t) atomCount;
        position += SMARTS_STEREO_BOND_SIZE;
    }

    if(ordered)
    {
        pattern->orders = (int16_t *) smarts_alloc(memory, SMARTS_PLACES * atomCount * sizeof(int16_t));

        for(int i = 0; i < SMARTS_PLACES * atomCount; i++)
            pattern->orders[i] = (int16_t) smarts_read(data, position + i);
    }

    return offset + length;
}


/* the memory that the structures of a pattern take, without the matcher and the molecule of an environment */
static inline size_t smarts_pattern_mem_size(const uint8_t *restrict data, int offset, bool components)
{
    int atomCount = smarts_read(data, offset);
    int bondCount = smarts_read(data, offset + 1);
    int nodeCount = smarts_read(data, offset + 2);
    int stereoAtomCount = smarts_read(data, offset + 5);
    int stereoBondCount = smarts_read(data, offset + 6);
    bool ordered = smarts_read(data, offset + 7) != 0;

    return smarts_aligned_size(atomCount * sizeof(SmartsAtom)) + smarts_aligned_size(bondCount * sizeof(SmartsBond)) +
            smarts_aligned_size(nodeCount * sizeof(SmartsNode)) + smarts_aligned_size(atomCount * sizeof(int16_t)) +
            smarts_aligned_size(stereoAtomCount * sizeof(SmartsStereoAtom)) + smarts_aligned_size(stereoBondCount * sizeof(SmartsStereoBond)) +
            (ordered ? smarts_aligned_size(SMARTS_PLACES * atomCount * sizeof(int16_t)) : 0) +
            (components ? smarts_aligned_size(atomCount * sizeof(int16_t)) : 0);
}


/* the memory that the matching of a molecule of the given numbers of atoms and bonds takes besides the matchers */
static inline size_t smarts_target_mem_size(const Smarts *smarts, int atomCount, int bondCount)
{
    return align_size(atomCount) * (4 + (smarts->patternCount - 1)) + align_size(bondCount) + align_size(atomCount * sizeof(int16_t));
}


/* takes a molecule to match: nothing is known of it yet, but which of its atoms are aromatic if the pattern asks */
static inline void smarts_set_target(Smarts *smarts, const Molecule *restrict target, void **memory)
{
    int atomCount = target->atomCount;
    int bondCount = target->bondCount;

    smarts->target = target;
    smarts->aromatic = (uint8_t *) alloc_memory_zero(memory, atomCount);
    smarts->ringBonds = (uint8_t *) alloc_memory(memory, atomCount);
    smarts->smallest = (int8_t *) alloc_memory(memory, atomCount);
    smarts->ringCounts = (uint8_t *) alloc_memory(memory, atomCount);
    smarts->environments = (uint8_t *) alloc_memory_zero(memory, atomCount * (smarts->patternCount - 1));
    smarts->ringBond = (uint8_t *) alloc_memory(memory, bondCount);
    smarts->targetComponents = (int16_t *) alloc_memory(memory, atomCount * sizeof(int16_t));
    smarts->ringsKnown = false;
    smarts->smallestKnown = false;
    smarts->countsKnown = false;
    smarts->componentsKnown = false;
    smarts->interrupted = false;

    if(smarts->flags & SMARTS_AROMATICITY)
    {
        for(BondIdx bond = 0; bond < bondCount; bond++)
        {
            if(molecule_get_bond_type(target, bond) == BOND_AROMATIC)
            {
                smarts->aromatic[molecule_bond_atoms(target, bond)[0]] = 1;
                smarts->aromatic[molecule_bond_atoms(target, bond)[1]] = 1;
            }
        }
    }
}


/*
 * Finds the bonds of the molecule that lie on cycles: those that are no bridges. The atoms are walked through by their
 * bonds, each from the atom that the walk has met it from, and numbered as they are met; a bond that the walk has gone
 * by is a bridge when no atom met behind it is bonded to an atom met before it.
 */
static inline void smarts_find_rings(Smarts *smarts)
{
    const Molecule *restrict target = smarts->target;
    int count = target->atomCount;

    int numbers[count];                 /* the atoms as they were met, zero for an atom that was not */
    int reached[count];                 /* the least number that an atom, or an atom met behind it, is bonded to */
    BondIdx entries[count];             /* the bonds by which the walk has come to the atoms */
    AtomIdx path[count];                /* the atoms from the start of the walk to its current atom */
    int tried[count];                   /* how many neighbours of each of them were tried */
    int met = 0;

    for(int i = 0; i < count; i++)
    {
        numbers[i] = 0;
        smarts->ringBonds[i] = 0;
    }

    for(int i = 0; i < target->bondCount; i++)
        smarts->ringBond[i] = 1;

    for(AtomIdx start = 0; start < count; start++)
    {
        if(numbers[start] != 0)
            continue;

        int depth = 0;

        path[0] = start;
        tried[0] = 0;
        entries[start] = -1;
        numbers[start] = reached[start] = ++met;

        while(depth >= 0)
        {
            AtomIdx atom = path[depth];

            if(tried[depth] < molecule_get_bonded_atom_list_size(target, atom))
            {
                AtomIdx other = molecule_get_bonded_atom_list(target, atom)[tried[depth]++];
                BondIdx bond = molecule_get_bond(target, atom, other);

                if(bond == entries[atom])
                    continue;

                if(numbers[other] == 0)
                {
                    entries[other] = bond;
                    numbers[other] = reached[other] = ++met;

                    path[++depth] = other;
                    tried[depth] = 0;
                }
                else if(numbers[other] < reached[atom])
                {
                    reached[atom] = numbers[other];
                }
            }
            else if(--depth >= 0)
            {
                AtomIdx previous = path[depth];

                if(reached[atom] < reached[previous])
                    reached[previous] = reached[atom];

                if(reached[atom] > numbers[previous])
                    smarts->ringBond[entries[atom]] = 0;
            }
        }
    }

    for(BondIdx bond = 0; bond < target->bondCount; bond++)
    {
        if(smarts->ringBond[bond])
        {
            smarts->ringBonds[molecule_bond_atoms(target, bond)[0]]++;
            smarts->ringBonds[molecule_bond_atoms(target, bond)[1]]++;
        }
    }

    smarts->ringsKnown = true;
}


static inline bool smarts_is_ring_bond(Smarts *smarts, BondIdx bond)
{
    if(!smarts->ringsKnown)
        smarts_find_rings(smarts);

    return smarts->ringBond[bond];
}


static inline int smarts_get_ring_bonds(Smarts *smarts, AtomIdx atom)
{
    if(!smarts->ringsKnown)
        smarts_find_rings(smarts);

    return smarts->ringBonds[atom];
}


/*
 * The size of the smallest cycle that an atom on a cycle lies on: the shortest way back to the atom from a neighbour
 * on a cycle that does not go by the bond to that neighbour.
 */
static inline int smarts_get_smallest_ring(Smarts *smarts, AtomIdx atom)
{
    const Molecule *restrict target = smarts->target;
    int count = target->atomCount;

    if(!smarts->smallestKnown)
    {
        memset(smarts->smallest, 0, count);
        smarts->smallestKnown = true;
    }

    if(smarts->smallest[atom] != 0)
        return smarts->smallest[atom];

    int distances[count];
    AtomIdx queue[count];
    int smallest = count + 1;

    for(int f = 0; f < molecule_get_bonded_atom_list_size(target, atom); f++)
    {
        AtomIdx neighbor = molecule_get_bonded_atom_list(target, atom)[f];
        BondIdx first = molecule_get_bond(target, atom, neighbor);

        if(!smarts->ringBond[first])
            continue;

        for(int i = 0; i < count; i++)
            distances[i] = 0;

        int head = 0;
        int tail = 0;
        bool closed = false;

        distances[neighbor] = 1;
        queue[tail++] = neighbor;

        while(head < tail && !closed)
        {
            AtomIdx current = queue[head++];
            int distance = 1 + distances[current];

            if(distance >= smallest)
                break;

            for(int i = 0; i < molecule_get_bonded_atom_list_size(target, current); i++)
            {
                AtomIdx other = molecule_get_bonded_atom_list(target, current)[i];
                BondIdx bond = molecule_get_bond(target, current, other);

                if(bond == first || !smarts->ringBond[bond])
                    continue;

                if(other == atom)
                {
                    smallest = distance;
                    closed = true;
                    break;
                }

                if(distances[other] == 0)
                {
                    distances[other] = distance;
                    queue[tail++] = other;
                }
            }
        }
    }

    /* the sizes are kept in a byte */
    return smarts->smallest[atom] = (int8_t) (smallest > 127 ? 127 : smallest);
}


/* tells whether a walk that has come to an atom can get back to its start by cycle bonds in so many steps as are left */
static inline bool smarts_closes_ring(Smarts *smarts, AtomIdx atom, BondIdx previous, AtomIdx start, int size, int required,
        uint8_t *restrict visited)
{
    const Molecule *restrict target = smarts->target;

    visited[atom] = 1;

    for(int i = 0; i < molecule_get_bonded_atom_list_size(target, atom); i++)
    {
        AtomIdx other = molecule_get_bonded_atom_list(target, atom)[i];
        BondIdx bond = molecule_get_bond(target, atom, other);

        if(bond == previous || !smarts->ringBond[bond])
            continue;

        if(other == start)
        {
            if(size == required)
                return true;
        }
        else if(size < required && !visited[other] && smarts_closes_ring(smarts, other, bond, start, size + 1, required, visited))
        {
            return true;
        }
    }

    visited[atom] = 0;
    return false;
}


/* tells whether an atom on a cycle lies on a cycle of the given size */
static inline bool smarts_is_in_ring_of_size(Smarts *smarts, AtomIdx atom, int size)
{
    int count = smarts->target->atomCount;

    if(size < 3 || size > count)
        return false;

    uint8_t visited[count];
    memset(visited, 0, count);

    return smarts_closes_ring(smarts, atom, -1, atom, 1, size, visited);
}


/*
 * Counts the cycles of a minimum cycle basis of the molecule that each atom lies on. The cycles that a basis is chosen
 * from are those made of a bond and the shortest ways from its atoms to another atom, which hold the cycles of every
 * such basis; they are taken from the shortest one, each that is no sum of those taken before, until the basis has as
 * many cycles as the cycle bonds, their atoms and components give. A molecule may have several such bases: which one is
 * taken is given by the order of its atoms and bonds.
 */
static inline void smarts_count_rings(Smarts *smarts)
{
    const Molecule *restrict target = smarts->target;
    int atomCount = target->atomCount;
    int bondCount = target->bondCount;

    if(!smarts->ringsKnown)
        smarts_find_rings(smarts);

    memset(smarts->ringCounts, 0, atomCount);
    smarts->countsKnown = true;


    /* the cycle bonds are numbered; the basis has as many cycles as each part joined by them has more bonds than atoms, plus one */
    int numbers[bondCount];
    int ringBondCount = 0;

    for(BondIdx bond = 0; bond < bondCount; bond++)
        numbers[bond] = smarts->ringBond[bond] ? ringBondCount++ : -1;

    if(ringBondCount == 0)
        return;

    int16_t parts[atomCount];
    AtomIdx queue[atomCount];
    int ringAtomCount = 0;
    int partCount = 0;

    for(int i = 0; i < atomCount; i++)
        parts[i] = -1;

    for(AtomIdx start = 0; start < atomCount; start++)
    {
        if(smarts->ringBonds[start] == 0 || parts[start] != -1)
            continue;

        int head = 0;
        int tail = 0;

        parts[start] = partCount;
        queue[tail++] = start;

        while(head < tail)
        {
            AtomIdx atom = queue[head++];
            ringAtomCount++;

            for(int i = 0; i < molecule_get_bonded_atom_list_size(target, atom); i++)
            {
                AtomIdx other = molecule_get_bonded_atom_list(target, atom)[i];

                if(smarts->ringBond[molecule_get_bond(target, atom, other)] && parts[other] == -1)
                {
                    parts[other] = partCount;
                    queue[tail++] = other;
                }
            }
        }

        partCount++;
    }

    int basisSize = ringBondCount - ringAtomCount + partCount;
    int words = (ringBondCount + 63) / 64;


    /* the candidates: by the atoms from which the shortest ways are found, the cycle bonds that close two such ways */
    int limit = 0;

    for(AtomIdx atom = 0; atom < atomCount; atom++)
        if(smarts->ringBonds[atom] != 0)
            limit += ringBondCount;

    uint64_t *restrict cycles = (uint64_t *) malloc((size_t) limit * words * sizeof(uint64_t));
    int *restrict lengths = (int *) malloc((size_t) limit * sizeof(int));
    int *restrict order = (int *) malloc((size_t) limit * sizeof(int));
    uint64_t *restrict basis = (uint64_t *) malloc((size_t) basisSize * words * sizeof(uint64_t));
    int *restrict pivots = (int *) malloc((size_t) basisSize * sizeof(int));

    if(cycles == NULL || lengths == NULL || order == NULL || basis == NULL || pivots == NULL)
    {
        /* without the memory, the atoms are left as lying on as many cycles as they have cycle bonds less one */
        for(AtomIdx atom = 0; atom < atomCount; atom++)
            smarts->ringCounts[atom] = smarts->ringBonds[atom] > 0 ? smarts->ringBonds[atom] - 1 : 0;

        free(cycles);
        free(lengths);
        free(order);
        free(basis);
        free(pivots);
        return;
    }

    int candidates = 0;
    int distances[atomCount];
    AtomIdx parents[atomCount];
    AtomIdx branches[atomCount];        /* the neighbour of the first atom by which the shortest way goes */

    for(AtomIdx root = 0; root < atomCount; root++)
    {
        if(smarts->ringBonds[root] == 0)
            continue;

        for(int i = 0; i < atomCount; i++)
            distances[i] = -1;

        int head = 0;
        int tail = 0;

        distances[root] = 0;
        parents[root] = -1;
        branches[root] = -1;
        queue[tail++] = root;

        while(head < tail)
        {
            AtomIdx atom = queue[head++];

            for(int i = 0; i < molecule_get_bonded_atom_list_size(target, atom); i++)
            {
                AtomIdx other = molecule_get_bonded_atom_list(target, atom)[i];

                if(!smarts->ringBond[molecule_get_bond(target, atom, other)] || distances[other] != -1)
                    continue;

                distances[other] = distances[atom] + 1;
                parents[other] = atom;
                branches[other] = atom == root ? other : branches[atom];
                queue[tail++] = other;
            }
        }

        for(BondIdx bond = 0; bond < bondCount; bond++)
        {
            if(!smarts->ringBond[bond])
                continue;

            AtomIdx x = molecule_bond_atoms(target, bond)[0];
            AtomIdx y = molecule_bond_atoms(target, bond)[1];

            /* the bond closes a cycle when it is on neither way and the ways meet at the first atom only */
            if(distances[x] == -1 || distances[y] == -1 || parents[x] == y || parents[y] == x)
                continue;

            if(x == root || y == root || branches[x] == branches[y])
                continue;

            uint64_t *restrict cycle = cycles + (size_t) candidates * words;

            for(int w = 0; w < words; w++)
                cycle[w] = 0;

            cycle[numbers[bond] / 64] |= (uint64_t) 1 << numbers[bond] % 64;

            for(AtomIdx atom = x; atom != root; atom = parents[atom])
            {
                int number = numbers[molecule_get_bond(target, atom, parents[atom])];
                cycle[number / 64] |= (uint64_t) 1 << number % 64;
            }

            for(AtomIdx atom = y; atom != root; atom = parents[atom])
            {
                int number = numbers[molecule_get_bond(target, atom, parents[atom])];
                cycle[number / 64] |= (uint64_t) 1 << number % 64;
            }

            lengths[candidates] = distances[x] + distances[y] + 1;
            order[candidates] = candidates;
            candidates++;
        }
    }


    /* the candidates from the shortest one, in the order in which they were found among those of a length */
    int starts[atomCount + 2];

    for(int i = 0; i < atomCount + 2; i++)
        starts[i] = 0;

    for(int i = 0; i < candidates; i++)
        starts[lengths[i] + 1]++;

    for(int i = 1; i < atomCount + 2; i++)
        starts[i] += starts[i - 1];

    for(int i = 0; i < candidates; i++)
        order[starts[lengths[i]]++] = i;

    int taken = 0;
    uint64_t reduced[words];

    for(int c = 0; c < candidates && taken < basisSize; c++)
    {
        const uint64_t *restrict cycle = cycles + (size_t) order[c] * words;

        for(int w = 0; w < words; w++)
            reduced[w] = cycle[w];

        /* the cycle is reduced by the cycles of the basis, each of which has a bond that none taken after it has */
        for(int b = 0; b < taken; b++)
            if(reduced[pivots[b] / 64] >> pivots[b] % 64 & 1)
                for(int w = 0; w < words; w++)
                    reduced[w] ^= basis[(size_t) b * words + w];

        int pivot = -1;

        for(int w = 0; w < words && pivot == -1; w++)
            if(reduced[w] != 0)
                pivot = 64 * w + __builtin_ctzll(reduced[w]);

        if(pivot == -1)
            continue;

        for(int w = 0; w < words; w++)
            basis[(size_t) taken * words + w] = reduced[w];

        pivots[taken++] = pivot;

        /* the atoms of the cycle: those of its bonds, each of which has two of them */
        for(BondIdx bond = 0; bond < bondCount; bond++)
        {
            if(numbers[bond] != -1 && (cycle[numbers[bond] / 64] >> numbers[bond] % 64 & 1))
            {
                smarts->ringCounts[molecule_bond_atoms(target, bond)[0]]++;
                smarts->ringCounts[molecule_bond_atoms(target, bond)[1]]++;
            }
        }
    }

    for(AtomIdx atom = 0; atom < atomCount; atom++)
        smarts->ringCounts[atom] /= 2;

    free(cycles);
    free(lengths);
    free(order);
    free(basis);
    free(pivots);
}


static inline int smarts_get_ring_count(Smarts *smarts, AtomIdx atom)
{
    if(!smarts->countsKnown)
        smarts_count_rings(smarts);

    return smarts->ringCounts[atom];
}


/* numbers the connected components of the molecule from one */
static inline void smarts_find_components(Smarts *smarts)
{
    const Molecule *restrict target = smarts->target;
    int count = target->atomCount;
    AtomIdx queue[count];
    int16_t component = 0;

    for(int i = 0; i < count; i++)
        smarts->targetComponents[i] = 0;

    for(AtomIdx start = 0; start < count; start++)
    {
        if(smarts->targetComponents[start] != 0)
            continue;

        int head = 0;
        int tail = 0;

        smarts->targetComponents[start] = ++component;
        queue[tail++] = start;

        while(head < tail)
        {
            AtomIdx atom = queue[head++];

            for(int i = 0; i < molecule_get_bonded_atom_list_size(target, atom); i++)
            {
                AtomIdx other = molecule_get_bonded_atom_list(target, atom)[i];

                if(smarts->targetComponents[other] == 0)
                {
                    smarts->targetComponents[other] = component;
                    queue[tail++] = other;
                }
            }
        }
    }

    smarts->componentsKnown = true;
}


/*
 * Tells whether an aromatic atom has a double bond in a Kekule structure of its aromatic bonds: whether its element,
 * with its charge and the bonds and hydrogens that it has (its neighbours, hydrogens and double bonds that are not
 * aromatic), leaves room for one, as the kekulization takes it.
 */
static inline bool smarts_needs_double_bond(int number, int charge, int valence)
{
    switch(number)
    {
        case 5:
            return (charge == 0 && valence <= 2) || (charge == -1 && valence <= 3);

        case 6:
        case 14:
        case 32:
        case 50:
            return charge == 0 && valence <= 3;

        case 7:
        case 15:
        case 33:
        case 51:
            return (charge == 0 && (valence <= 2 || valence == 4)) || (charge == 1 && valence <= 3);

        case 8:
        case 16:
        case 34:
        case 52:
            return (charge == 0 && (valence <= 1 || valence == 3 || valence == 5)) || (charge == 1 && (valence <= 2 || valence == 4));

        default:
            return false;
    }
}


/*
 * The valence of an atom (the orders of its bonds with its hydrogens), with the number of the bonds that its multiple
 * bonds have above single ones. An aromatic bond counts as a single one, and the aromatic bonds of an atom together as
 * one double bond more when the atom needs it.
 */
static inline int smarts_get_valence(const Smarts *smarts, AtomIdx atom, int *restrict insaturation)
{
    const Molecule *restrict target = smarts->target;
    int valence = molecule_get_hydrogen_count(target, atom);
    int count = molecule_get_bonded_atom_list_size(target, atom) + molecule_get_hydrogen_count(target, atom);
    int multiple = 0;
    bool aromatic = false;
    bool excluded = false;

    for(int i = 0; i < molecule_get_bonded_atom_list_size(target, atom); i++)
    {
        uint8_t type = molecule_get_bond_type(target, molecule_get_bond(target, atom, molecule_get_bonded_atom_list(target, atom)[i]));

        if(type == BOND_AROMATIC)
        {
            valence += 1;
            aromatic = true;
        }
        else if(type <= BOND_SEXTUPLE)
        {
            valence += type;
            multiple += type - 1;

            if(type == BOND_DOUBLE)
                count++;
            else if(type > BOND_DOUBLE)
                excluded = true;
        }
    }

    if(aromatic && !excluded)
    {
        int number = molecule_get_atom_number(target, atom);
        int charge = target->atomCharges != NULL ? molecule_get_formal_charge(target, atom) : 0;

        if(smarts_needs_double_bond(number, charge, count))
        {
            valence++;
            multiple++;
        }
    }

    *insaturation = multiple;
    return valence;
}


static bool smarts_match_environment(struct VF2State *restrict vf2state, AtomIdx targetAtom);


/* tells whether a recursive environment can be mapped to the molecule with its first atom mapped to the given atom */
static inline bool smarts_has_environment(Smarts *smarts, int pattern, AtomIdx atom)
{
    uint8_t *restrict known = smarts->environments + (size_t) (pattern - 1) * smarts->target->atomCount + atom;

    if(*known != SMARTS_UNKNOWN)
        return *known == SMARTS_YES;

    bool result = smarts_match_environment(smarts->patterns[pattern].state, atom);

    /* what a search that was not finished has not found may still be there */
    if(result)
        *known = SMARTS_YES;
    else if(!smarts->interrupted)
        *known = SMARTS_NO;

    return result;
}


/* tells whether an atom of the molecule meets the expression of the given node */
static __attribute__((unused)) bool smarts_evaluate(Smarts *smarts, const SmartsPattern *pattern, int index, AtomIdx atom)
{
    const Molecule *restrict target = smarts->target;
    const SmartsNode *restrict node = pattern->nodes + index;
    int number = molecule_get_atom_number(target, atom);

    if(number < 0)
        number = 0;

    switch(node->operation)
    {
        case SMARTS_TRUE:
            return true;

        case SMARTS_FALSE:
            return false;

        case SMARTS_AND:
            return smarts_evaluate(smarts, pattern, node->left, atom) && smarts_evaluate(smarts, pattern, node->right, atom);

        case SMARTS_OR:
            return smarts_evaluate(smarts, pattern, node->left, atom) || smarts_evaluate(smarts, pattern, node->right, atom);

        case SMARTS_NOT:
            return !smarts_evaluate(smarts, pattern, node->left, atom);

        case SMARTS_IS_AROMATIC:
            return smarts->aromatic[atom];

        case SMARTS_IS_ALIPHATIC:
            return !smarts->aromatic[atom];

        case SMARTS_IS_IN_RING:
            return smarts_get_ring_bonds(smarts, atom) != 0;

        case SMARTS_IS_IN_CHAIN:
            return smarts_get_ring_bonds(smarts, atom) == 0;

        case SMARTS_IS_HETERO:
            return number != C_ATOM_NUMBER && number != H_ATOM_NUMBER;

        case SMARTS_HAS_HYDROGEN:
            return molecule_get_hydrogen_count(target, atom) > 0;

        case SMARTS_HAS_ISOTOPE:
            return target->atomMasses != NULL && molecule_get_atom_mass(target, atom) != 0;

        case SMARTS_HAS_NO_ISOTOPE:
            return target->atomMasses == NULL || molecule_get_atom_mass(target, atom) == 0;

        case SMARTS_UNSATURATED:
        {
            int insaturation;
            smarts_get_valence(smarts, atom, &insaturation);
            return insaturation > 0;
        }

        case SMARTS_ELEMENT:
            return number == node->value;

        case SMARTS_ALIPHATIC_ELEMENT:
            return number == node->value && !smarts->aromatic[atom];

        case SMARTS_AROMATIC_ELEMENT:
            return number == node->value && smarts->aromatic[atom];

        case SMARTS_HYDROGENS:
            return molecule_get_hydrogen_count(target, atom) == node->value;

        case SMARTS_DEGREE:
            return molecule_get_bonded_atom_list_size(target, atom) == node->value;

        case SMARTS_TOTAL_DEGREE:
            return molecule_get_bonded_atom_list_size(target, atom) + molecule_get_hydrogen_count(target, atom) == node->value;

        case SMARTS_VALENCE:
        {
            int insaturation;
            return smarts_get_valence(smarts, atom, &insaturation) == node->value;
        }

        case SMARTS_ISOTOPE:
            /* a molecule keeps the mass of an isotope as its difference from the atomic number, plus one */
            return target->atomMasses != NULL && molecule_get_atom_mass(target, atom) != 0 &&
                    molecule_get_atom_mass(target, atom) == (int8_t) (node->value - number + 1);

        case SMARTS_CHARGE:
            return (target->atomCharges != NULL ? molecule_get_formal_charge(target, atom) : 0) == node->value;

        case SMARTS_RING_BONDS:
            return smarts_get_ring_bonds(smarts, atom) == node->value;

        case SMARTS_RING_COUNT:
            if(smarts_get_ring_bonds(smarts, atom) == 0)
                return node->value == 0;

            return smarts_get_ring_count(smarts, atom) == node->value;

        case SMARTS_RING_SMALLEST:
            if(smarts_get_ring_bonds(smarts, atom) == 0)
                return node->value < 3;

            return smarts_get_smallest_ring(smarts, atom) == node->value;

        case SMARTS_RING_SIZE:
            if(smarts_get_ring_bonds(smarts, atom) == 0)
                return node->value < 3;

            return smarts_is_in_ring_of_size(smarts, atom, node->value);

        case SMARTS_HETERO_NEIGHBORS:
        {
            int count = 0;

            for(int i = 0; i < molecule_get_bonded_atom_list_size(target, atom); i++)
            {
                int other = molecule_get_atom_number(target, molecule_get_bonded_atom_list(target, atom)[i]);

                if(other != C_ATOM_NUMBER && other != H_ATOM_NUMBER)
                    count++;
            }

            return count == node->value;
        }

        case SMARTS_INSATURATION:
        {
            int insaturation;
            smarts_get_valence(smarts, atom, &insaturation);
            return insaturation == node->value;
        }

        case SMARTS_RECURSIVE:
            return smarts_has_environment(smarts, node->value, atom);
    }

    return false;
}


/* tells whether an atom of the molecule matches an atom of a pattern */
static inline bool smarts_atom_matches(Smarts *smarts, const SmartsPattern *pattern, AtomIdx queryAtom, AtomIdx targetAtom)
{
    const SmartsAtom *restrict atom = pattern->atoms + queryAtom;
    int number = molecule_get_atom_number(smarts->target, targetAtom);

    if(number < 0)
        number = 0;

    if(!(atom->elements[smarts->aromatic[targetAtom]][number >> 6] >> (number & 63) & 1))
        return false;

    if(atom->exact)
        return true;

    return smarts_evaluate(smarts, pattern, atom->root, targetAtom);
}


/* tells whether a bond of the molecule matches a bond of a pattern */
static inline bool smarts_bond_matches(Smarts *smarts, const SmartsPattern *pattern, BondIdx queryBond, BondIdx targetBond)
{
    const SmartsBond *restrict bond = pattern->bonds + queryBond;
    uint8_t type = molecule_get_bond_type(smarts->target, targetBond);

    /* whether the bond lies on a cycle is found only for a bond of the pattern that asks */
    if(likely(bond->allowed[0] == bond->allowed[1]))
        return bond->allowed[0] >> type & 1;

    return bond->allowed[smarts_is_ring_bond(smarts, targetBond)] >> type & 1;
}

#endif /* SMARTS_H__ */
