package cz.iocb.sachem.molecule;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;



/*
 * What the text of a SMILES or of a SMARTS pattern says besides what the parsers of CDK give of it.
 *
 * The neighbours of the atoms in the order in which the text has them, by which the stereo of the atoms is told: the
 * atom that an atom follows, then the atoms that close a ring with it and the atoms that follow it, as they come. A
 * neighbour that the text does not have (IMPLICIT) comes where a hydrogen written inside the atom would: after the
 * atom that the atom follows, or first when it follows none. The parser of patterns gives the order only by the
 * tetrahedral centres that it makes.
 *
 * The texts of the bonds, by the atom that a bond is written from and its other atom: the parsers forget the
 * directions of the bonds once they have made the geometries of the double bonds.
 *
 * The texts of the atoms written in brackets, without the brackets, which have the marks of the stereo of the atoms.
 */
final class Notation
{
    /* a neighbour that an atom does not have in the text, and a place of the order of the neighbours that is empty */
    static final int IMPLICIT = -1;
    static final int NONE = -3;

    int[][] orders;
    String[] atoms;                                                     /* null for an atom without brackets */
    final Map<Long, String> bonds = new HashMap<Long, String>();
    final Map<Long, String> closures = new HashMap<Long, String>();     /* written where a ring is closed */


    static long key(int from, int to)
    {
        return (long) from << 32 | to & 0xffffffffL;
    }


    /*
     * Reads a text just for its atoms, bonds, branches and ring closures, in the way of the parsers: the atoms have
     * the numbers that they have in the molecule that the parser has made of the text. Returns null when what is
     * read is not what the parser has read, by the numbers of the atoms and by their neighbours.
     */
    static Notation read(String text, IAtomContainer molecule)
    {
        Notation notation = new Notation();
        List<List<Integer>> orders = new ArrayList<List<Integer>>();
        List<String> atoms = new ArrayList<String>();
        List<Boolean> first = new ArrayList<Boolean>();
        List<Integer> stack = new ArrayList<Integer>();
        Map<Integer, int[]> rings = new HashMap<Integer, int[]>();
        StringBuilder bond = new StringBuilder();
        int previous = -1;

        for(int position = 0; position < text.length(); position++)
        {
            char c = text.charAt(position);
            boolean atom = false;
            String brackets = null;
            int ring = -1;

            if(c == '[')
            {
                /* an atom in brackets, which may have patterns of recursive environments, with their atoms, inside */
                int start = position;
                int depth = 0;

                for(; position < text.length(); position++)
                {
                    if(text.charAt(position) == '[')
                        depth++;
                    else if(text.charAt(position) == ']' && --depth == 0)
                        break;
                }

                if(position == text.length())
                    return null;

                brackets = text.substring(start + 1, position);
                atom = true;
            }
            else if("*ABCNOPSFIabcnops".indexOf(c) >= 0)
            {
                if(position + 1 < text.length() && (c == 'C' && text.charAt(position + 1) == 'l'
                        || c == 'B' && text.charAt(position + 1) == 'r'))
                    position++;

                atom = true;
            }
            else if(c == '.')
            {
                previous = -1;
                bond.setLength(0);
            }
            else if(c == '(')
            {
                /* a branch, or a group of components when no atom comes before */
                if(previous >= 0)
                    stack.add(previous);
            }
            else if(c == ')')
            {
                if(!stack.isEmpty())
                    previous = stack.remove(stack.size() - 1);
            }
            else if(c >= '0' && c <= '9')
            {
                ring = c - '0';
            }
            else if(c == '%')
            {
                if(position + 2 >= text.length() || !Character.isDigit(text.charAt(position + 1))
                        || !Character.isDigit(text.charAt(position + 2)))
                    return null;

                ring = 10 * (text.charAt(position + 1) - '0') + text.charAt(position + 2) - '0';
                position += 2;
            }
            else if(c == ' ' || c == '\t' || c == '\r' || c == '\n')
            {
                break;
            }
            else if("-=#$:@~!/\\&,;?".indexOf(c) >= 0)
            {
                bond.append(c);
            }
            else
            {
                return null;
            }

            if(atom)
            {
                int index = orders.size();

                orders.add(new ArrayList<Integer>());
                atoms.add(brackets);
                first.add(previous < 0);

                if(previous >= 0)
                {
                    orders.get(previous).add(index);
                    orders.get(index).add(previous);
                    notation.bonds.put(key(previous, index), bond.toString());
                }

                previous = index;
                bond.setLength(0);
            }
            else if(ring >= 0)
            {
                if(previous < 0)
                    return null;

                int[] open = rings.remove(ring);

                if(open == null)
                {
                    /* the place is kept for the atom that closes the ring */
                    rings.put(ring, new int[] { previous, orders.get(previous).size() });
                    orders.get(previous).add(NONE);
                    notation.bonds.put(key(previous, -1 - ring), bond.toString());
                }
                else
                {
                    orders.get(open[0]).set(open[1], previous);
                    orders.get(previous).add(open[0]);
                    notation.bonds.put(key(open[0], previous),
                            notation.bonds.remove(key(open[0], -1 - ring)));
                    notation.closures.put(key(open[0], previous), bond.toString());
                }

                bond.setLength(0);
            }
        }

        if(orders.size() != molecule.getAtomCount() || !rings.isEmpty())
            return null;

        notation.orders = new int[orders.size()][];
        notation.atoms = atoms.toArray(new String[0]);

        for(int i = 0; i < notation.orders.length; i++)
        {
            List<Integer> order = orders.get(i);
            List<Integer> expected = new ArrayList<Integer>();

            for(IAtom neighbour : molecule.getConnectedAtomsList(molecule.getAtom(i)))
                expected.add(molecule.indexOf(neighbour));

            /* the neighbours are those that the parser has given the atom */
            if(order.size() != expected.size() || !order.containsAll(expected) || !expected.containsAll(order))
                return null;

            order.add(first.get(i) ? 0 : 1, IMPLICIT);
            notation.orders[i] = new int[order.size()];

            for(int j = 0; j < notation.orders[i].length; j++)
                notation.orders[i][j] = order.get(j);
        }

        return notation;
    }
}
