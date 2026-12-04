package cz.iocb.sachem.molecule;

import java.io.ByteArrayOutputStream;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.openscience.cdk.AtomRef;
import org.openscience.cdk.BondRef;
import org.openscience.cdk.CDKConstants;
import org.openscience.cdk.config.Elements;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IBond.Order;
import org.openscience.cdk.interfaces.IChemObjectBuilder;
import org.openscience.cdk.interfaces.IPseudoAtom;
import org.openscience.cdk.isomorphism.matchers.Expr;
import org.openscience.cdk.isomorphism.matchers.QueryAtom;
import org.openscience.cdk.isomorphism.matchers.QueryAtomContainer;
import org.openscience.cdk.isomorphism.matchers.QueryBond;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smarts.Smarts;
import org.openscience.cdk.smarts.SmartsResult;
import cz.iocb.sachem.molecule.Molecule.BondType;



/*
 * A query that is a SMARTS pattern, as the native matcher and the fingerprints take it.
 *
 * The pattern is read by CDK, which gives its atoms and bonds with expressions. The matcher gets a molecule that has
 * the atoms and the bonds of the pattern (its skeleton), and, beside it, the expression of every atom as a tree of
 * conditions and the types of the bonds that every bond matches; a recursive environment is a pattern of its own.
 * The skeleton says what the pattern says for sure: an atom that can be of one element only is that element, and a
 * bond that can be of one type only has that type; the other atoms are atoms of no element and the other bonds are
 * query bonds, as in a query of a molfile, so the fingerprint of the skeleton holds only what every molecule matching
 * the pattern has.
 *
 * The conditions mean what they mean to the matcher of CDK for a molecule whose hydrogens are all implicit and whose
 * aromatic bonds have no order: a stored molecule keeps no more. So the degree of an atom counts its neighbours other
 * than hydrogens, and the implicit hydrogens of an atom are all its hydrogens. A hydrogen of the pattern that is plain
 * (nothing but the element is asked of it) and bonded to one atom asks that atom to have a hydrogen; other hydrogen
 * atoms are not supported. The stereo of the pattern is not looked at.
 */
public class SmartsQuery
{
    /* the conditions and the operations of the expressions, numbered as the matcher numbers them */
    private static final int TRUE = 0;
    private static final int FALSE = 1;
    private static final int AND = 2;
    private static final int OR = 3;
    private static final int NOT = 4;
    private static final int IS_AROMATIC = 5;
    private static final int IS_ALIPHATIC = 6;
    private static final int IS_IN_RING = 7;
    private static final int IS_IN_CHAIN = 8;
    private static final int IS_HETERO = 9;
    private static final int HAS_HYDROGEN = 10;
    private static final int HAS_ISOTOPE = 11;
    private static final int HAS_NO_ISOTOPE = 12;
    private static final int UNSATURATED = 13;
    private static final int ELEMENT = 14;
    private static final int ALIPHATIC_ELEMENT = 15;
    private static final int AROMATIC_ELEMENT = 16;
    private static final int HYDROGENS = 17;
    private static final int DEGREE = 18;
    private static final int TOTAL_DEGREE = 19;
    private static final int VALENCE = 20;
    private static final int ISOTOPE = 21;
    private static final int CHARGE = 22;
    private static final int RING_BONDS = 23;
    private static final int RING_COUNT = 24;
    private static final int RING_SMALLEST = 25;
    private static final int RING_SIZE = 26;
    private static final int HETERO_NEIGHBORS = 27;
    private static final int INSATURATION = 28;
    private static final int RECURSIVE = 29;

    /* what the matcher is told about the patterns */
    private static final int AROMATICITY_FLAG = 1;
    private static final int COMPONENTS_FLAG = 2;

    /* the values of a condition for an atom of which only something is known */
    private static final int NO = 0;
    private static final int YES = 1;
    private static final int MAYBE = 2;

    /* the atomic numbers that an atom of a molecule can have; zero stands for an atom that is no element */
    private static final int ELEMENTS = 128;

    /* the types that a bond of a molecule can have */
    private static final int[] BOND_TYPES = { BondType.SINGLE, BondType.DOUBLE, BondType.TRIPLE, BondType.QUADRUPLE,
            BondType.QUINTUPLE, BondType.SEXTUPLE, BondType.AROMATIC, BondType.SINGLE_OR_DOUBLE,
            BondType.SINGLE_OR_AROMATIC, BondType.DOUBLE_OR_AROMATIC, BondType.ANY };

    /* an atom or a bond that can be more things than this is not taken as one that can be a few things */
    private static final int CHOICE_LIMIT = 4;

    /*
     * The matcher asks the conditions of an expression, and matches an environment of an environment, by calling
     * itself, so an expression is refused when its operations are nested deeper than the first limit, and a pattern
     * when its environments are nested deeper than the second one.
     */
    private static final int DEPTH_LIMIT = 256;
    private static final int NESTING_LIMIT = 16;

    /* the shares of the atoms of common molecules that the common elements have, in thousandths */
    private static final int[] FREQUENCIES = new int[ELEMENTS];

    static
    {
        java.util.Arrays.fill(FREQUENCIES, 1);

        FREQUENCIES[6] = 700;
        FREQUENCIES[7] = 100;
        FREQUENCIES[8] = 130;
        FREQUENCIES[9] = 12;
        FREQUENCIES[15] = 2;
        FREQUENCIES[16] = 15;
        FREQUENCIES[17] = 10;
        FREQUENCIES[35] = 3;
    }


    /* a condition of an atom, or an operation over conditions */
    private static final class Node
    {
        private final int operation;
        private final int value;
        private final Node left;
        private final Node right;
        private final Pattern environment;


        private Node(int operation, int value, Node left, Node right, Pattern environment)
        {
            this.operation = operation;
            this.value = value;
            this.left = left;
            this.right = right;
            this.environment = environment;
        }


        private Node(int operation)
        {
            this(operation, 0, null, null, null);
        }


        private Node(int operation, int value)
        {
            this(operation, value, null, null, null);
        }
    }


    /* what is known about an atom of a molecule; the numbers that are not known are negative */
    public static final class Facts
    {
        public int element;
        public boolean aromatic;
        public int ring = -1;
        public int hydrogens = -1;
        public int degree = -1;
        public boolean charged = false;
        public int charge;
    }


    /* the query itself, or a recursive environment of it; the atoms and the bonds are those of its skeleton */
    private static final class Pattern
    {
        private int index;
        private Node[] atoms;
        private int[] hydrogens;            /* the hydrogens of the pattern that the atoms are asked to have */
        private int[] degrees;              /* the neighbours that the atoms have in the pattern */
        private boolean[] cyclic;           /* whether the atoms lie on a cycle of the pattern */
        private int[] weights;
        private int[][] bonds;
        private int[][] allowed;
        private int[] components;
        private byte[] molecule;
        private IAtomContainer skeleton;
        private Pattern screen;             /* the pattern with the skeleton that the fingerprints take */
    }


    private static final String HYDROGEN_MESSAGE = "a hydrogen of a SMARTS pattern is supported only as a plain "
            + "hydrogen of an atom";

    private static final Node TRUE_NODE = new Node(TRUE);
    private static final Node FALSE_NODE = new Node(FALSE);

    private final List<Pattern> patterns = new ArrayList<Pattern>();
    private final byte[] data;
    private boolean aromaticity = false;
    private boolean charges = false;
    private boolean isotopes = false;
    private boolean stereo = false;
    private int nesting = 0;

    /*
     * The classes of the atoms of the skeleton: the atoms of which the pattern asks the same have one class, and an
     * atom of which it asks nothing has none. A class is given by an atom that stands for it.
     */
    private int[] representatives;


    public SmartsQuery(String smarts) throws CDKException
    {
        IAtomContainer query = new QueryAtomContainer(SilentChemObjectBuilder.getInstance());
        SmartsResult result = Smarts.parseToResult(query, smarts.trim());

        if(!result.ok())
            throw new CDKException("cannot parse SMARTS: " + result.getMessage());

        if(query.getAtomCount() == 0)
            throw new CDKException("cannot parse SMARTS: the pattern has no atom");

        if(query.getProperty(CDKConstants.CTAB_SGROUPS) != null)
            throw new CDKException("the extensions of SMARTS patterns are not supported");

        compile(query, false);
        findClasses();

        this.data = serialize();
    }


    /* the skeleton of the pattern, as a binary molecule */
    public byte[] getMolecule()
    {
        return patterns.get(0).molecule;
    }


    public IAtomContainer getSkeleton()
    {
        return patterns.get(0).skeleton;
    }


    /* the patterns as the native matcher takes them */
    public byte[] getData()
    {
        return data;
    }


    /* whether the matcher needs the charges of the atoms of the molecules */
    public boolean usesCharges()
    {
        return charges;
    }


    /* whether the matcher needs the isotopes of the atoms of the molecules */
    public boolean usesIsotopes()
    {
        return isotopes;
    }


    /* whether the pattern says anything of the stereo of its atoms or bonds, which is not looked at */
    public boolean hasStereo()
    {
        return stereo;
    }


    /* the atoms of the skeleton, which are the first atoms of its molecule (the others are hydrogens) */
    public int getAtomCount()
    {
        return patterns.get(0).atoms.length;
    }


    /* the bonds of the atoms of the skeleton, which are the first bonds of its molecule */
    public int getBondCount()
    {
        return patterns.get(0).bonds.length;
    }


    /*
     * The elements that an atom of the skeleton can be, when they are a few: the atomic numbers. An atom that can be
     * no element, or more elements than a few, has none.
     */
    public int[] getAtomElements(int atom)
    {
        return getAtomElements(patterns.get(0), atom);
    }


    private static int[] getAtomElements(Pattern pattern, int atom)
    {
        int[] elements = new int[CHOICE_LIMIT];
        int count = 0;

        Facts facts = new Facts();

        for(int element = 0; element < ELEMENTS; element++)
        {
            boolean possible = false;

            for(int aromatic = 0; aromatic < 2; aromatic++)
            {
                facts.element = element;
                facts.aromatic = aromatic == 1;

                if(evaluate(pattern.atoms[atom], facts) != NO)
                    possible = true;
            }

            /* an atom of a pattern is never matched with a hydrogen */
            if(!possible || element == 1)
                continue;

            if(element == 0 || count == CHOICE_LIMIT)
                return null;

            elements[count++] = element;
        }

        return java.util.Arrays.copyOf(elements, count);
    }


    /* the types that a bond of a molecule matching a bond of the skeleton can have */
    public int[] getBondTypes(int bond)
    {
        return getBondTypes(patterns.get(0), bond);
    }


    private static int[] getBondTypes(Pattern pattern, int bond)
    {
        int mask = getBondMask(pattern, bond);
        int[] types = new int[BOND_TYPES.length];
        int count = 0;

        for(int type : BOND_TYPES)
            if((mask >> type & 1) != 0)
                types[count++] = type;

        return java.util.Arrays.copyOf(types, count);
    }


    /*
     * Tells whether an atom of a molecule of which the given is known can be matched with an atom of the skeleton:
     * whether the expression of the atom can hold for it, and whether it has the hydrogens and the neighbours that
     * the atom of the pattern has, and lies on a cycle when that atom does.
     */
    public boolean canMatch(int atom, Facts facts)
    {
        Pattern pattern = patterns.get(0);

        if(facts.hydrogens >= 0 && facts.hydrogens < pattern.hydrogens[atom])
            return false;

        if(facts.degree >= 0 && facts.degree < pattern.degrees[atom])
            return false;

        if(facts.ring == 0 && pattern.cyclic[atom])
            return false;

        return evaluate(pattern.atoms[atom], facts) != NO;
    }


    /*
     * A skeleton that every molecule matching the pattern holds, or one of a few of which it holds one: the skeleton
     * of a recursive environment that an atom of the pattern asks for. It is given as the skeleton of the pattern
     * itself is: a binary molecule, with the elements of its atoms and the types of its bonds that can be a few
     * things, and with the atom of the pattern that asks for it.
     */
    public static final class Environment
    {
        public final byte[] molecule;
        public final int[][] elements;
        public final int[][] types;
        public final int atom;


        private Environment(Pattern pattern, int atom)
        {
            this.molecule = pattern.molecule;
            this.elements = new int[pattern.atoms.length][];
            this.types = new int[pattern.bonds.length][];
            this.atom = atom;

            for(int i = 0; i < pattern.atoms.length; i++)
                elements[i] = getAtomElements(pattern, i);

            for(int i = 0; i < pattern.bonds.length; i++)
                types[i] = getBondTypes(pattern, i);
        }
    }


    /* the environments of which an atom meeting the expression has one for sure, when it has any; none otherwise */
    private static boolean findAlternatives(Node node, List<Pattern> alternatives)
    {
        int size = alternatives.size();

        if(node.operation == RECURSIVE)
        {
            alternatives.add(node.environment);
            return true;
        }

        /* a disjunction asks for one of the environments that its sides ask for, when both ask for some */
        if(node.operation == OR && findAlternatives(node.left, alternatives)
                && findAlternatives(node.right, alternatives))
            return true;

        /* a conjunction asks for the environments that either of its sides asks for */
        if(node.operation == AND)
        {
            if(findAlternatives(node.left, alternatives))
                return true;

            while(alternatives.size() > size)
                alternatives.remove(alternatives.size() - 1);

            if(findAlternatives(node.right, alternatives))
                return true;
        }

        /* what a side that asks for nothing has added is taken back */
        while(alternatives.size() > size)
            alternatives.remove(alternatives.size() - 1);

        return false;
    }


    /*
     * Finds the environments that an atom meeting the expression has for sure: each group is of the environments of
     * which it has one. An environment that it has for sure brings what its own atoms have for sure.
     */
    private static void findRequired(Node node, List<List<Pattern>> groups)
    {
        final int limit = 16;

        if(groups.size() >= limit)
            return;

        if(node.operation == AND)
        {
            findRequired(node.left, groups);
            findRequired(node.right, groups);
        }
        else if(node.operation == RECURSIVE)
        {
            List<Pattern> group = new ArrayList<Pattern>();
            group.add(node.environment);
            groups.add(group);

            for(Node atom : node.environment.atoms)
                findRequired(atom, groups);
        }
        else if(node.operation == OR)
        {
            List<Pattern> alternatives = new ArrayList<Pattern>();

            if(findAlternatives(node, alternatives))
                groups.add(alternatives);
        }
    }


    /*
     * The recursive environments that every molecule matching the pattern holds: each group is of the environments
     * of which a molecule holds one at least.
     */
    public List<List<Environment>> getEnvironments()
    {
        Pattern pattern = patterns.get(0);
        List<List<Environment>> result = new ArrayList<List<Environment>>();

        for(int atom = 0; atom < pattern.atoms.length; atom++)
        {
            List<List<Pattern>> groups = new ArrayList<List<Pattern>>();
            findRequired(pattern.atoms[atom], groups);

            for(List<Pattern> group : groups)
            {
                List<Environment> environments = new ArrayList<Environment>(group.size());

                for(Pattern environment : group)
                    environments.add(new Environment(environment.screen, atom));

                result.add(environments);
            }
        }

        return result;
    }


    /* whether the pattern asks of an atom of its skeleton more than that it is there */
    public boolean isConstrained(int atom)
    {
        Pattern pattern = patterns.get(0);

        return pattern.atoms[atom].operation != TRUE || pattern.hydrogens[atom] > 0 || pattern.degrees[atom] > 0;
    }


    /* the number of the classes of the atoms of the skeleton */
    public int getClassCount()
    {
        return representatives.length;
    }


    /*
     * The classes of the atoms of the skeleton that an atom of a molecule of which the given is known can be matched
     * with, as bits by the numbers of the classes. When it is not known whether the atom is aromatic, it is taken
     * both ways.
     */
    public long getClasses(Facts facts, boolean aromaticKnown)
    {
        long mask = 0;

        for(int i = 0; i < representatives.length; i++)
        {
            boolean possible = canMatch(representatives[i], facts);

            if(!possible && !aromaticKnown)
            {
                facts.aromatic = !facts.aromatic;
                possible = canMatch(representatives[i], facts);
                facts.aromatic = !facts.aromatic;
            }

            if(possible)
                mask |= 1L << i;
        }

        return mask;
    }


    private static void describe(Node node, StringBuilder builder)
    {
        builder.append('(').append(node.operation).append(' ');
        builder.append(node.operation == RECURSIVE ? node.environment.index : node.value);

        if(node.left != null)
            describe(node.left, builder);

        if(node.right != null)
            describe(node.right, builder);

        builder.append(')');
    }


    private void findClasses()
    {
        Pattern pattern = patterns.get(0);
        Map<String, Integer> numbers = new HashMap<String, Integer>();
        List<Integer> atoms = new ArrayList<Integer>();

        for(int atom = 0; atom < pattern.atoms.length; atom++)
        {
            if(!isConstrained(atom))
                continue;

            StringBuilder builder = new StringBuilder();
            describe(pattern.atoms[atom], builder);
            builder.append(pattern.hydrogens[atom]).append(' ').append(pattern.degrees[atom]);
            builder.append(pattern.cyclic[atom]);

            /* the classes are given as the bits of a number, so there are no more of them than it has bits */
            if(!numbers.containsKey(builder.toString()) && numbers.size() < Long.SIZE)
            {
                numbers.put(builder.toString(), numbers.size());
                atoms.add(atom);
            }
        }

        representatives = new int[atoms.size()];

        for(int i = 0; i < representatives.length; i++)
            representatives[i] = atoms.get(i);
    }


    private static boolean canBeAromatic(Node node)
    {
        Facts facts = new Facts();
        facts.aromatic = true;

        for(int element = 0; element < ELEMENTS; element++)
        {
            facts.element = element;

            if(evaluate(node, facts) != NO)
                return true;
        }

        return false;
    }


    private static Expr getExpression(IAtom atom) throws CDKException
    {
        IAtom plain = AtomRef.deref(atom);

        if(!(plain instanceof QueryAtom))
            throw new CDKException("cannot parse SMARTS: an atom has no expression");

        return ((QueryAtom) plain).getExpression();
    }


    private static Expr getExpression(IBond bond) throws CDKException
    {
        IBond plain = BondRef.deref(bond);

        if(!(plain instanceof QueryBond))
            throw new CDKException("cannot parse SMARTS: a bond has no expression");

        return ((QueryBond) plain).getExpression();
    }


    /* a condition of the stereo holds whatever the stereo is, as it is not looked at; and so does its negation */
    private static boolean isStereo(Expr expr)
    {
        return expr.type() == Expr.Type.STEREOCHEMISTRY
                || expr.type() == Expr.Type.OR && expr.left().type() == Expr.Type.STEREOCHEMISTRY;
    }


    private static Node and(Node left, Node right)
    {
        if(left.operation == FALSE || right.operation == FALSE)
            return FALSE_NODE;

        if(left.operation == TRUE)
            return right;

        if(right.operation == TRUE)
            return left;

        /* the condition that costs less is asked first */
        return getCost(left) <= getCost(right) ? new Node(AND, 0, left, right, null)
                : new Node(AND, 0, right, left, null);
    }


    private static Node or(Node left, Node right)
    {
        if(left.operation == TRUE || right.operation == TRUE)
            return TRUE_NODE;

        if(left.operation == FALSE)
            return right;

        if(right.operation == FALSE)
            return left;

        return getCost(left) <= getCost(right) ? new Node(OR, 0, left, right, null)
                : new Node(OR, 0, right, left, null);
    }


    private static Node not(Node node)
    {
        if(node.operation == TRUE)
            return FALSE_NODE;

        if(node.operation == FALSE)
            return TRUE_NODE;

        if(node.operation == NOT)
            return node.left;

        return new Node(NOT, 0, node, null, null);
    }


    /* how deep the operations of an expression are nested; found without a call for each of them */
    private static int getDepth(Node root)
    {
        List<Node> nodes = new ArrayList<Node>();
        List<Integer> depths = new ArrayList<Integer>();
        int depth = 0;

        nodes.add(root);
        depths.add(1);

        while(!nodes.isEmpty())
        {
            Node node = nodes.remove(nodes.size() - 1);
            int own = depths.remove(depths.size() - 1);

            depth = Math.max(depth, own);

            if(node.left != null)
            {
                nodes.add(node.left);
                depths.add(own + 1);
            }

            if(node.right != null)
            {
                nodes.add(node.right);
                depths.add(own + 1);
            }
        }

        return depth;
    }


    /* what asking a condition costs the matcher, roughly */
    private static int getCost(Node node)
    {
        switch(node.operation)
        {
            case AND:
            case OR:
                return getCost(node.left) + getCost(node.right);

            case NOT:
                return getCost(node.left);

            case IS_IN_RING:
            case IS_IN_CHAIN:
            case RING_BONDS:
            case UNSATURATED:
            case VALENCE:
            case INSATURATION:
            case HETERO_NEIGHBORS:
                return 4;

            case RING_SMALLEST:
            case RING_SIZE:
                return 16;

            case RING_COUNT:
                return 64;

            case RECURSIVE:
                return 256 * node.environment.atoms.length;

            default:
                return 1;
        }
    }


    /* the expression of an atom as the matcher takes it */
    private Node compile(Expr expr) throws CDKException
    {
        switch(expr.type())
        {
            case TRUE:
                return TRUE_NODE;

            case FALSE:
                return FALSE_NODE;

            case AND:
                return and(compile(expr.left()), compile(expr.right()));

            case OR:
                return or(compile(expr.left()), compile(expr.right()));

            case NOT:
                if(isStereo(expr.left()))
                {
                    stereo = true;
                    return TRUE_NODE;
                }

                return not(compile(expr.left()));

            case STEREOCHEMISTRY:
                stereo = true;
                return TRUE_NODE;

            case IS_AROMATIC:
                aromaticity = true;
                return new Node(IS_AROMATIC);

            case IS_ALIPHATIC:
                aromaticity = true;
                return new Node(IS_ALIPHATIC);

            case IS_IN_RING:
                return new Node(IS_IN_RING);

            case IS_IN_CHAIN:
                return new Node(IS_IN_CHAIN);

            case IS_HETERO:
                return new Node(IS_HETERO);

            case HAS_IMPLICIT_HYDROGEN:
                return new Node(HAS_HYDROGEN);

            case HAS_ISOTOPE:
                isotopes = true;
                return new Node(HAS_ISOTOPE);

            case HAS_UNSPEC_ISOTOPE:
                isotopes = true;
                return new Node(HAS_NO_ISOTOPE);

            case UNSATURATED:
                charges = true;
                return new Node(UNSATURATED);

            case ELEMENT:
                return new Node(ELEMENT, expr.value());

            case ALIPHATIC_ELEMENT:
                aromaticity = true;
                return new Node(ALIPHATIC_ELEMENT, expr.value());

            case AROMATIC_ELEMENT:
                aromaticity = true;
                return new Node(AROMATIC_ELEMENT, expr.value());

            case IMPL_H_COUNT:
            case TOTAL_H_COUNT:
                return new Node(HYDROGENS, expr.value());

            case DEGREE:
            case HEAVY_DEGREE:
                return new Node(DEGREE, expr.value());

            case TOTAL_DEGREE:
                return new Node(TOTAL_DEGREE, expr.value());

            case VALENCE:
                charges = true;
                return new Node(VALENCE, expr.value());

            case ISOTOPE:
                isotopes = true;
                return new Node(ISOTOPE, expr.value());

            case FORMAL_CHARGE:
                charges = true;
                return new Node(CHARGE, expr.value());

            case RING_BOND_COUNT:
                return new Node(RING_BONDS, expr.value());

            case RING_COUNT:
                return new Node(RING_COUNT, expr.value());

            case RING_SMALLEST:
                return new Node(RING_SMALLEST, expr.value());

            case RING_SIZE:
                return new Node(RING_SIZE, expr.value());

            case HETERO_SUBSTITUENT_COUNT:
                return new Node(HETERO_NEIGHBORS, expr.value());

            case INSATURATION:
                charges = true;
                return new Node(INSATURATION, expr.value());

            case PERIODIC_GROUP:
            {
                /* the elements of the group */
                Node node = FALSE_NODE;

                for(int element = 1; element < 119; element++)
                    if(Elements.ofNumber(element).group() == expr.value())
                        node = or(node, new Node(ELEMENT, element));

                return node;
            }

            case RECURSIVE:
            {
                if(++nesting > NESTING_LIMIT)
                    throw new CDKException("the SMARTS pattern is too complex");

                Node node = new Node(RECURSIVE, 0, null, null, compile(expr.subquery(), true));
                nesting--;

                return node;
            }

            case REACTION_ROLE:
                throw new CDKException("SMARTS patterns of reactions are not supported");

            default:
                throw new CDKException("the SMARTS primitive " + expr.type() + " is not supported");
        }
    }


    /* whether an expression has a condition of the stereo anywhere */
    private static boolean hasStereo(Expr expr)
    {
        switch(expr.type())
        {
            case STEREOCHEMISTRY:
                return true;

            case AND:
            case OR:
                return hasStereo(expr.left()) || hasStereo(expr.right());

            case NOT:
                return hasStereo(expr.left());

            default:
                return false;
        }
    }


    /* tells whether a bond of a type, lying on a cycle or not, matches the expression of a bond */
    private static boolean matches(Expr expr, int type, boolean ring) throws CDKException
    {
        switch(expr.type())
        {
            case TRUE:
                return true;

            case FALSE:
                return false;

            case AND:
                return matches(expr.left(), type, ring) && matches(expr.right(), type, ring);

            case OR:
                return matches(expr.left(), type, ring) || matches(expr.right(), type, ring);

            case NOT:
                return isStereo(expr.left()) || !matches(expr.left(), type, ring);

            case STEREOCHEMISTRY:
                return true;

            case ALIPHATIC_ORDER:
            case ORDER:
                return type <= BondType.SEXTUPLE && type == expr.value();

            case IS_AROMATIC:
                return type == BondType.AROMATIC;

            case IS_ALIPHATIC:
                return type != BondType.AROMATIC;

            case IS_IN_RING:
                return ring;

            case IS_IN_CHAIN:
                return !ring;

            case SINGLE_OR_AROMATIC:
                return type == BondType.SINGLE || type == BondType.AROMATIC;

            case DOUBLE_OR_AROMATIC:
                return type == BondType.DOUBLE || type == BondType.AROMATIC;

            case SINGLE_OR_DOUBLE:
                return type == BondType.SINGLE || type == BondType.DOUBLE;

            default:
                throw new CDKException("the SMARTS primitive " + expr.type() + " is not supported in a bond");
        }
    }


    /*
     * Tells whether the expression holds for an atom of a molecule of which the given is known: yes, no, or maybe,
     * when it depends on what is not known.
     */
    private static int evaluate(Node node, Facts facts)
    {
        switch(node.operation)
        {
            case TRUE:
                return YES;

            case FALSE:
                return NO;

            case AND:
            {
                int left = evaluate(node.left, facts);

                if(left == NO)
                    return NO;

                int right = evaluate(node.right, facts);

                return right == NO ? NO : left == YES && right == YES ? YES : MAYBE;
            }

            case OR:
            {
                int left = evaluate(node.left, facts);

                if(left == YES)
                    return YES;

                int right = evaluate(node.right, facts);

                return right == YES ? YES : left == NO && right == NO ? NO : MAYBE;
            }

            case NOT:
            {
                int value = evaluate(node.left, facts);

                return value == YES ? NO : value == NO ? YES : MAYBE;
            }

            case IS_AROMATIC:
                return facts.aromatic ? YES : NO;

            case IS_ALIPHATIC:
                return facts.aromatic ? NO : YES;

            case IS_IN_RING:
                return facts.ring < 0 ? MAYBE : facts.ring == 1 ? YES : NO;

            case IS_IN_CHAIN:
                return facts.ring < 0 ? MAYBE : facts.ring == 0 ? YES : NO;

            case IS_HETERO:
                return facts.element != 6 && facts.element != 1 ? YES : NO;

            case HAS_HYDROGEN:
                return facts.hydrogens < 0 ? MAYBE : facts.hydrogens > 0 ? YES : NO;

            case ELEMENT:
                return facts.element == node.value ? YES : NO;

            case ALIPHATIC_ELEMENT:
                return facts.element == node.value && !facts.aromatic ? YES : NO;

            case AROMATIC_ELEMENT:
                return facts.element == node.value && facts.aromatic ? YES : NO;

            case HYDROGENS:
                return facts.hydrogens < 0 ? MAYBE : facts.hydrogens == node.value ? YES : NO;

            case DEGREE:
                return facts.degree < 0 ? MAYBE : facts.degree == node.value ? YES : NO;

            case TOTAL_DEGREE:
                if(facts.degree < 0 || facts.hydrogens < 0)
                    return MAYBE;

                return facts.degree + facts.hydrogens == node.value ? YES : NO;

            case CHARGE:
                return !facts.charged ? MAYBE : facts.charge == node.value ? YES : NO;

            case RING_BONDS:
                /* an atom on a cycle has two bonds on cycles at least */
                if(facts.ring < 0)
                    return MAYBE;

                if(facts.ring == 0)
                    return node.value == 0 ? YES : NO;

                return node.value < 2 ? NO : MAYBE;

            case RING_COUNT:
                if(facts.ring < 0)
                    return MAYBE;

                if(facts.ring == 0)
                    return node.value == 0 ? YES : NO;

                return node.value == 0 ? NO : MAYBE;

            case RING_SMALLEST:
            case RING_SIZE:
                if(facts.ring < 0)
                    return MAYBE;

                if(facts.ring == 0)
                    return node.value < 3 ? YES : NO;

                return node.value < 3 ? NO : MAYBE;

            case HETERO_NEIGHBORS:
                return facts.degree >= 0 && node.value > facts.degree ? NO : MAYBE;

            case RECURSIVE:
                /* the atom is the first atom of the environment */
                return evaluate(node.environment.atoms[0], facts) == NO ? NO : MAYBE;

            default:
                return MAYBE;
        }
    }


    /* whether an expression asks only about the element of an atom and whether the atom is aromatic */
    private static boolean isOfElements(Node node)
    {
        switch(node.operation)
        {
            case TRUE:
            case FALSE:
            case IS_AROMATIC:
            case IS_ALIPHATIC:
            case IS_HETERO:
            case ELEMENT:
            case ALIPHATIC_ELEMENT:
            case AROMATIC_ELEMENT:
                return true;

            case AND:
            case OR:
                return isOfElements(node.left) && isOfElements(node.right);

            case NOT:
                return isOfElements(node.left);

            default:
                return false;
        }
    }


    /* whether an expression has a condition of the given kinds anywhere */
    private static boolean has(Node node, int... operations)
    {
        for(int operation : operations)
            if(node.operation == operation)
                return true;

        return node.left != null && has(node.left, operations) || node.right != null && has(node.right, operations);
    }


    /*
     * The weight of an atom of a pattern for the order in which the matcher maps the atoms: the share of the atoms of
     * common molecules that the atom is taken to match, so that the atoms that match the fewest atoms come first.
     */
    private static int getWeight(Node node, int hydrogens, int degree)
    {
        Facts facts = new Facts();
        double weight = 0;

        for(int element = 0; element < ELEMENTS; element++)
        {
            for(int aromatic = 0; aromatic < 2; aromatic++)
            {
                facts.element = element;
                facts.aromatic = aromatic == 1;

                if(evaluate(node, facts) != NO)
                    weight += FREQUENCIES[element] * (element == 6 ? 0.5 : aromatic == 1 ? 0.25 : 0.75);
            }
        }

        if(has(node, CHARGE))
            weight *= 0.1;

        if(has(node, HYDROGENS, HAS_HYDROGEN, DEGREE, TOTAL_DEGREE, VALENCE) || hydrogens > 0)
            weight *= 0.4;

        if(has(node, IS_IN_RING, IS_IN_CHAIN, RING_BONDS, RING_COUNT, RING_SMALLEST, RING_SIZE))
            weight *= 0.6;

        if(has(node, RECURSIVE))
            weight *= 0.5;

        /* of the atoms taken to match as many atoms, the one with more neighbours comes first */
        return Math.max(0, Math.min(30000, (int) (16 * weight) - degree));
    }


    /* reads a pattern; returns it with its number among the patterns of the query */
    private Pattern compile(IAtomContainer query, boolean environment) throws CDKException
    {
        /* the query is the first pattern, and an environment is numbered after its own environments */
        if(!environment)
            patterns.add(null);

        int count = query.getAtomCount();
        Node[] nodes = new Node[count];
        boolean[] hydrogen = new boolean[count];
        int[] hydrogens = new int[count];

        for(int i = 0; i < count; i++)
        {
            nodes[i] = compile(getExpression(query.getAtom(i)));

            if(getDepth(nodes[i]) > DEPTH_LIMIT)
                throw new CDKException("the SMARTS pattern is too complex");

            /* an atom that can be nothing but a hydrogen */
            Facts facts = new Facts();
            boolean other = false;

            for(int element = 0; element < ELEMENTS; element++)
            {
                for(int aromatic = 0; aromatic < 2; aromatic++)
                {
                    facts.element = element;
                    facts.aromatic = aromatic == 1;

                    if(element != 1 && evaluate(nodes[i], facts) != NO)
                        other = true;
                }
            }

            facts.element = 1;
            facts.aromatic = false;
            hydrogen[i] = !other && evaluate(nodes[i], facts) != NO;
        }

        for(int i = 0; i < count; i++)
        {
            if(!hydrogen[i])
                continue;

            IAtom atom = query.getAtom(i);
            List<IBond> bonds = query.getConnectedBondsList(atom);

            if(bonds.size() != 1 || nodes[i].operation != ELEMENT || environment && i == 0)
                throw new CDKException(HYDROGEN_MESSAGE);

            int other = query.indexOf(bonds.get(0).getOther(atom));

            /* the bond of a hydrogen is a single bond on no cycle */
            if(hydrogen[other] || !matches(getExpression(bonds.get(0)), BondType.SINGLE, false))
                throw new CDKException(HYDROGEN_MESSAGE);

            hydrogens[other]++;
        }


        /* the bonds of the atoms other than hydrogens, with the types of the bonds that they match */
        List<int[]> bonds = new ArrayList<int[]>();
        List<int[]> allowed = new ArrayList<int[]>();

        for(IBond bond : query.bonds())
        {
            int begin = query.indexOf(bond.getBegin());
            int end = query.indexOf(bond.getEnd());

            if(hydrogen[begin] || hydrogen[end])
                continue;

            Expr expr = getExpression(bond);
            int[] masks = new int[2];

            if(hasStereo(expr))
                stereo = true;

            for(int ring = 0; ring < 2; ring++)
                for(int type : BOND_TYPES)
                    if(matches(expr, type, ring == 1))
                        masks[ring] |= 1 << type;

            bonds.add(new int[] { begin, end });
            allowed.add(masks);
        }


        /*
         * The matcher takes an environment from its first atom, so the atoms of its skeleton stay as they are in the
         * pattern, all as atoms of no element (a binary molecule has its carbons as its last atoms); the skeleton
         * that says what the environment says for sure, which the fingerprints take, is made beside it.
         */
        int[] order = new int[count];
        Pattern pattern = build(nodes, hydrogen, hydrogens, bonds, allowed, !environment, order);

        pattern.screen = pattern;

        if(environment)
            pattern.screen = build(nodes, hydrogen, hydrogens, bonds, allowed, true, new int[count]);


        /* the components of the atoms: the parts of the pattern that are to be in one part of a molecule each */
        if(!environment)
        {
            boolean grouped = false;
            int[] components = new int[pattern.atoms.length];

            for(int i = 0; i < pattern.atoms.length; i++)
            {
                Integer component = query.getAtom(order[i]).getProperty(CDKConstants.REACTION_GROUP);

                if(component != null && component > 0)
                {
                    components[i] = component;
                    grouped = true;
                }
            }

            if(grouped)
                pattern.components = components;
        }

        if(environment)
            patterns.add(pattern);
        else
            patterns.set(0, pattern);

        pattern.index = patterns.indexOf(pattern);

        return pattern;
    }


    /*
     * Makes the skeleton of a pattern from the expressions of its atoms, the atoms that are hydrogens of others, and
     * its bonds, all by the atoms of the pattern as it was read. The atoms of the skeleton that are carbons for sure
     * are its last ones, as a binary molecule has them, when the skeleton is to say what the pattern says for sure
     * (typed); otherwise its atoms are atoms of no element in the order of the pattern, and its bonds are any bonds.
     * The order gets the atoms of the pattern by the atoms of the skeleton.
     */
    private static Pattern build(Node[] nodes, boolean[] hydrogen, int[] hydrogens, List<int[]> bonds,
            List<int[]> allowed, boolean typed, int[] order) throws CDKException
    {
        Pattern pattern = new Pattern();
        int count = nodes.length;
        int[] elements = new int[count];
        int[] positions = new int[count];
        int size = 0;

        for(int i = 0; i < count; i++)
        {
            elements[i] = -1;

            if(hydrogen[i] || !typed)
                continue;

            Facts facts = new Facts();
            int found = 0;

            for(int element = 0; element < ELEMENTS && found < 2; element++)
            {
                if(element == 1)
                    continue;

                for(int aromatic = 0; aromatic < 2; aromatic++)
                {
                    facts.element = element;
                    facts.aromatic = aromatic == 1;

                    if(evaluate(nodes[i], facts) != NO)
                    {
                        if(elements[i] != element)
                            found++;

                        elements[i] = element;
                    }
                }
            }

            if(found != 1 || elements[i] == 0)
                elements[i] = -1;
        }

        for(int pass = 0; pass < 2; pass++)
        {
            for(int i = 0; i < count; i++)
            {
                if(!hydrogen[i] && (elements[i] == 6) == (pass == 1))
                {
                    positions[i] = size;
                    order[size++] = i;
                }
            }
        }

        pattern.atoms = new Node[size];
        pattern.hydrogens = new int[size];
        pattern.degrees = new int[size];
        pattern.weights = new int[size];

        for(int i = 0; i < size; i++)
        {
            pattern.atoms[i] = nodes[order[i]];
            pattern.hydrogens[i] = hydrogens[order[i]];
        }


        /* the skeleton, with a hydrogen for every hydrogen that an atom is asked to have */
        IChemObjectBuilder builder = SilentChemObjectBuilder.getInstance();
        IAtomContainer skeleton = new QueryAtomContainer(builder);

        for(int i = 0; i < size; i++)
        {
            if(elements[order[i]] > 0)
            {
                IAtom atom = builder.newInstance(IAtom.class);
                atom.setAtomicNumber(elements[order[i]]);
                atom.setImplicitHydrogenCount(0);
                skeleton.addAtom(atom);
            }
            else
            {
                IPseudoAtom atom = builder.newInstance(IPseudoAtom.class, "*");
                atom.setAtomicNumber(0);
                atom.setImplicitHydrogenCount(0);
                skeleton.addAtom(atom);
            }
        }

        pattern.bonds = new int[bonds.size()][];
        pattern.allowed = allowed.toArray(new int[0][]);

        for(int i = 0; i < bonds.size(); i++)
        {
            pattern.bonds[i] = new int[] { positions[bonds.get(i)[0]], positions[bonds.get(i)[1]] };
            pattern.degrees[pattern.bonds[i][0]]++;
            pattern.degrees[pattern.bonds[i][1]]++;
        }

        pattern.cyclic = findCyclic(size, pattern.bonds);

        for(int i = 0; i < pattern.bonds.length; i++)
        {
            IAtom begin = skeleton.getAtom(pattern.bonds[i][0]);
            IAtom end = skeleton.getAtom(pattern.bonds[i][1]);

            skeleton.addBond(getSkeletonBond(builder, begin, end, typed ? getBondMask(pattern, i) : -1));
        }

        for(int i = 0; i < size; i++)
        {
            for(int h = 0; h < pattern.hydrogens[i]; h++)
            {
                IAtom atom = builder.newInstance(IAtom.class);
                atom.setAtomicNumber(1);
                atom.setImplicitHydrogenCount(0);
                skeleton.addAtom(atom);
                skeleton.addBond(builder.newInstance(IBond.class, skeleton.getAtom(i), atom, Order.SINGLE));
            }
        }

        for(int i = 0; i < size; i++)
            pattern.weights[i] = getWeight(pattern.atoms[i], pattern.hydrogens[i], pattern.degrees[i]);

        pattern.skeleton = skeleton;
        pattern.molecule = BinaryMoleculeBuilder.asBytes(skeleton, false);

        return pattern;
    }


    /* the types that a bond of a molecule matching a bond of a pattern can have, as the bits of a number */
    private static int getBondMask(Pattern pattern, int bond)
    {
        int mask = pattern.allowed[bond][0] | pattern.allowed[bond][1];

        /* an aromatic bond is a bond of two aromatic atoms */
        if(!canBeAromatic(pattern.atoms[pattern.bonds[bond][0]])
                || !canBeAromatic(pattern.atoms[pattern.bonds[bond][1]]))
            mask &= ~(1 << BondType.AROMATIC);

        return mask;
    }


    /* the bond of a skeleton that stands for the bonds of the types of the mask; any bond for a negative mask */
    private static IBond getSkeletonBond(IChemObjectBuilder builder, IAtom begin, IAtom end, int mask)
    {
        if(mask == 1 << BondType.SINGLE)
            return builder.newInstance(IBond.class, begin, end, Order.SINGLE);

        if(mask == 1 << BondType.DOUBLE)
            return builder.newInstance(IBond.class, begin, end, Order.DOUBLE);

        if(mask == 1 << BondType.TRIPLE)
            return builder.newInstance(IBond.class, begin, end, Order.TRIPLE);

        if(mask == 1 << BondType.QUADRUPLE)
            return builder.newInstance(IBond.class, begin, end, Order.QUADRUPLE);

        if(mask == 1 << BondType.AROMATIC)
        {
            IBond bond = builder.newInstance(IBond.class, begin, end, Order.SINGLE);
            bond.setIsAromatic(true);
            return bond;
        }

        if(mask == (1 << BondType.SINGLE | 1 << BondType.DOUBLE))
            return new QueryBond(begin, end, Expr.Type.SINGLE_OR_DOUBLE);

        if(mask == (1 << BondType.SINGLE | 1 << BondType.AROMATIC))
            return new QueryBond(begin, end, Expr.Type.SINGLE_OR_AROMATIC);

        if(mask == (1 << BondType.DOUBLE | 1 << BondType.AROMATIC))
            return new QueryBond(begin, end, Expr.Type.DOUBLE_OR_AROMATIC);

        return new QueryBond(begin, end, Expr.Type.TRUE);
    }


    /* tells which atoms of a pattern lie on a cycle of its bonds: those with a bond that is no bridge */
    private static boolean[] findCyclic(int count, int[][] bonds)
    {
        boolean[] cyclic = new boolean[count];

        /* a bond lies on a cycle when its atoms stay joined without it */
        for(int b = 0; b < bonds.length; b++)
        {
            boolean[] visited = new boolean[count];
            int[] stack = new int[count];
            int size = 0;

            visited[bonds[b][0]] = true;
            stack[size++] = bonds[b][0];

            while(size > 0)
            {
                int atom = stack[--size];

                for(int o = 0; o < bonds.length; o++)
                {
                    if(o == b || bonds[o][0] != atom && bonds[o][1] != atom)
                        continue;

                    int other = bonds[o][0] == atom ? bonds[o][1] : bonds[o][0];

                    if(!visited[other])
                    {
                        visited[other] = true;
                        stack[size++] = other;
                    }
                }
            }

            if(visited[bonds[b][1]])
                cyclic[bonds[b][0]] = cyclic[bonds[b][1]] = true;
        }

        return cyclic;
    }


    private static void write(ByteArrayOutputStream stream, int value)
    {
        stream.write(value >> 8 & 0xff);
        stream.write(value & 0xff);
    }


    private static void write(ByteArrayOutputStream stream, long value)
    {
        write(stream, (int) (value >>> 48));
        write(stream, (int) (value >>> 32));
        write(stream, (int) (value >>> 16));
        write(stream, (int) value);
    }


    /* numbers the nodes of an expression, the nodes that an operation joins before the operation */
    private static int number(Node node, List<Node> nodes, List<int[]> links)
    {
        int left = node.left != null ? number(node.left, nodes, links) : -1;
        int right = node.right != null ? number(node.right, nodes, links) : -1;

        nodes.add(node);
        links.add(new int[] { left, right });

        return nodes.size() - 1;
    }


    /* writes the patterns as the native matcher reads them */
    private byte[] serialize() throws CDKException
    {
        ByteArrayOutputStream stream = new ByteArrayOutputStream();
        Pattern query = patterns.get(0);

        if(patterns.size() > Short.MAX_VALUE)
            throw new CDKException("the SMARTS pattern is too big");

        write(stream, patterns.size());
        write(stream, (aromaticity ? AROMATICITY_FLAG : 0) | (query.components != null ? COMPONENTS_FLAG : 0));

        for(Pattern pattern : patterns)
        {
            List<Node> nodes = new ArrayList<Node>();
            List<int[]> links = new ArrayList<int[]>();
            int[] roots = new int[pattern.atoms.length];

            for(int i = 0; i < pattern.atoms.length; i++)
                roots[i] = number(pattern.atoms[i], nodes, links);

            if(nodes.size() > Short.MAX_VALUE)
                throw new CDKException("the SMARTS pattern is too big");

            /* the matcher has the molecule of the query itself by another way */
            byte[] molecule = pattern == query ? new byte[0] : pattern.molecule;

            write(stream, pattern.atoms.length);
            write(stream, pattern.bonds.length);
            write(stream, nodes.size());
            write(stream, molecule.length >> 16);
            write(stream, molecule.length);

            for(int i = 0; i < pattern.atoms.length; i++)
            {
                long[][] elements = new long[2][2];
                Facts facts = new Facts();

                for(int element = 0; element < ELEMENTS; element++)
                {
                    for(int aromatic = 0; aromatic < 2; aromatic++)
                    {
                        facts.element = element;
                        facts.aromatic = aromatic == 1;

                        if(evaluate(pattern.atoms[i], facts) != NO)
                            elements[aromatic][element >> 6] |= 1L << (element & 63);
                    }
                }

                write(stream, elements[0][0]);
                write(stream, elements[0][1]);
                write(stream, elements[1][0]);
                write(stream, elements[1][1]);
                write(stream, roots[i]);
                write(stream, isOfElements(pattern.atoms[i]) ? 1 : 0);
                write(stream, pattern.weights[i]);
            }

            for(int i = 0; i < pattern.bonds.length; i++)
            {
                write(stream, pattern.allowed[i][0]);
                write(stream, pattern.allowed[i][1]);
            }

            for(int i = 0; i < nodes.size(); i++)
            {
                Node node = nodes.get(i);

                write(stream, node.operation);
                write(stream, node.operation == RECURSIVE ? node.environment.index : node.value);
                write(stream, links.get(i)[0]);
                write(stream, links.get(i)[1]);
            }

            if(pattern == query && query.components != null)
                for(int component : query.components)
                    write(stream, component);

            stream.write(molecule, 0, molecule.length);

            if(molecule.length % 2 != 0)
                stream.write(0);
        }

        return stream.toByteArray();
    }
}
