using FastGoat.Commons;
using FastGoat.Structures;
using FastGoat.Structures.Subgroups;
using FastGoat.Structures.VecSpace;

namespace FastGoat.UserGroup.PCGroup;

public readonly struct PcgsElt : IElt<PcgsElt>
{
    public (Xi xi, int ei)[] Elt { get; }

    public PcgsElt()
    {
        Elt = [];
    }

    public PcgsElt(Xi xi)
    {
        Elt = [(xi, 1)];
    }

    public int Count => Elt.Length;

    public PcgsElt(IEnumerable<(Xi xi, int ei)> elt)
    {
        Stack<(Xi xi, int ei)> stack = new();
        foreach (var l in elt)
        {
            if (stack.Count == 0)
            {
                if (l.ei != 0)
                    stack.Push(l);
            }
            else if (l.xi.Equals(stack.Peek().xi))
            {
                var l0 = stack.Pop();
                var p = l.ei + l0.ei;
                if (p != 0)
                    stack.Push((l.xi, p));
            }
            else
            {
                if (l.ei != 0)
                    stack.Push(l);
            }
        }

        Elt = stack.Reverse().Where(e => e.ei != 0).ToArray();
    }

    public int Hash => Elt.Length;

    public PcgsElt Invert() => new(Elt.Reverse().Select(e => (e.xi, -e.ei)));

    public PcgsElt Pow(int k)
    {
        if (k == 0)
            return new();

        if (k < 0)
            return Invert().Pow(-k);

        return new(Enumerable.Repeat(Elt, k).SelectMany(e => e));
    }

    public PcgsElt Op(PcgsElt other) => new(Elt.Concat(other.Elt));

    public bool Equals(PcgsElt other) => Count == other.Count && Elt.SequenceEqual(other.Elt);

    public int CompareTo(PcgsElt other) => Elt.SequenceCompareTo(other.Elt);
    public PcgsElt Take(int k) => new(Elt.Take(k));
    public PcgsElt Skip(int k) => new(Elt.Skip(k));

    public (Xi xi, int ei) this[int index] => Elt[index];

    public override int GetHashCode() => Hash;

    public override string ToString()
    {
        return Count == 0 ? "()" : Elt.Select(e => e.ei == 1 ? $"{e.xi}" : $"{e.xi}^{e.ei}").Glue(" * ");
    }
}