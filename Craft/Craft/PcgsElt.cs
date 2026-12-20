using FastGoat.Commons;
using FastGoat.Structures;
using FastGoat.Structures.Subgroups;
using FastGoat.Structures.VecSpace;

namespace Craft.Craft;

public readonly struct PcgsElt : IElt<PcgsElt>
{
    public XArray<(Xi xi, int ei)> Elt { get; }

    public PcgsElt()
    {
        Elt = new();
    }

    public PcgsElt(Xi xi)
    {
        Elt = new([(xi, 1)]);
    }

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

        Elt = stack.Reverse().Where(e => e.ei != 0).ToXArray();
    }
    
    public int Hash => Elt.Count;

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

    public bool Equals(PcgsElt other) => Elt.Equals(other.Elt);

    public int CompareTo(PcgsElt other) => Elt.CompareTo(other.Elt);
    public PcgsElt Take(int k) => new(Elt.Take(k));
    public PcgsElt Skip(int k) => new(Elt.Skip(k));

    public (Xi xi, int ei) this[int index] => Elt[index];

    public override string ToString()
    {
        return Elt.Count == 0 ? "()" : Elt.Select(e => e.ei == 1 ? $"{e.xi}" : $"{e.xi}^{e.ei}").Glue(" * ");
    }
}