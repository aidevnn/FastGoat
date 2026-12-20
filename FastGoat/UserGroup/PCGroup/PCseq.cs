using FastGoat.Commons;
using FastGoat.Structures;
using FastGoat.Structures.GenericGroup;
using FastGoat.Structures.Subgroups;

namespace FastGoat.UserGroup.PCGroup;

public readonly struct PCseq<T> : IElt<PCseq<T>> where T : struct, IElt<T>
{
    
    public PCseq() : this([],[])
    {
    }

    public PCseq(T[] x, int[] r)
    {
        X = x;
        R = r;
        Dim = Hash = X.Length;
        Order = r.Aggregate(1, (ord, ri) => ri * ord);
    }

    public int Hash { get; }
    public T[] X { get; }
    public int[] R { get; }
    public (T xi, int ri)[] XiRi => X.Zip(R).ToArray();

    public PCseq<T> Take(HashSet<int> set)
    {
        var X1 = X.Where((_, i) => set.Contains(i)).ToArray();
        var R1 = R.Where((_, i) => set.Contains(i)).ToArray();
        return new(X1, R1);
    }

    public PCseq<T> Skip(HashSet<int> set)
    {
        var X1 = X.Where((_, i) => !set.Contains(i)).ToArray();
        var R1 = R.Where((_, i) => !set.Contains(i)).ToArray();
        return new(X1, R1);
    }

    public (PCseq<T> h, PCseq<T> t) Split(int k) => Split(k.SeqLazy().ToHashSet());

    public (PCseq<T> h, PCseq<T> t) Split(HashSet<int> set) => (Skip(set), Take(set));

    public bool IsTrivial => Dim == 0;
    public int Order { get; }
    public int Dim { get; }
    public PCseq<T> Prepend(T xi, int ri) => new([xi, ..X], [ri, ..R]);
    
    public bool Equals(PCseq<T> other) => Dim == other.Dim && X.SequenceEqual(other.X);

    public int CompareTo(PCseq<T> other)
    {
        var compOrder = Order.CompareTo(other.Order);
        if (compOrder != 0)
            return compOrder;
        
        var compLength = Dim.CompareTo(other.Dim);
        if (compLength != 0)
            return compLength;

        return X.SequenceCompareTo(other.X);
    }
    
    public HashSet<T> Elements(ConcreteGroup<T> G)
    {
        return ExponentVectors(G).Keys.ToHashSet();
        var set = G.C1.ToHashSet();
        foreach (var (xi, ri) in XiRi)
        {
            foreach (var (e1, e2) in ri.SeqLazy().Select(k => G.Times(xi, k)).Grid2D(set.ToArray()))
                set.Add(G.Op(e1, e2));
        }
        return set;
    }

    public HashSet<T> AllElements(IGroup<T> G)
    {
        if (Dim == 0)
            return [G.Neutral()];
        return Group.GenerateElements(G, X);
    }

    public ConcreteGroup<T> GenerateGroup(IGroup<T> G, string name = "H")
    {
        if (Dim == 0)
            return G.C1;
        return Group.Generate(name, G, X);
    }

    public Dictionary<T, int[]> ExponentVectors(ConcreteGroup<T> G)
    {
        var x = X.ToArray();
        var expVec = R.Select((k, i) => k.Range().Select(ei => (i, ei)).ToArray())
            .MultiLoop()
            .Select(l => l.ToArray())
            .ToDictionary(l => G.OpSeq(l.Select(e => G.Times(x[e.i], e.ei))), l => l.Select(e => e.ei).ToArray());

        return expVec;
    }

    public override int GetHashCode() => Hash;
    public override string ToString() => $"[{Order}]< X:{X.ToXArray()} R:{R.ToXArray()} >";
}