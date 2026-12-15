using System.Collections;
using FastGoat.Commons;

namespace FastGoat.Structures.GenericGroup;

public class Quotient<T> : IGroup<Coset<T>> where T : struct, IElt<T>
{
    public Quotient(ConcreteGroup<T> grG, ConcreteGroup<T> grH, bool fill = true)
    {
        G = grG;
        H = grH;
        Hash = (G.Hash, H.Hash, "Quo").GetHashCode();
        Name = $"{G.NameParenthesis()}/{H.NameParenthesis()}";

        Ord = H.Count();
        if (Ord < Group.GetStorageCapacity())
        {
            InvertTable = new(2 * Ord);
            OpTable = new(2 * Ord * Ord);
        }
        else
        {
            InvertTable = new();
            OpTable = new();
        }
        
        if(fill)
        {
            Map = Group.Cosets(G, H);
            Elements = Map.Values.ToHashSet();
        }
        else
        {
            Map = new();
            Elements = new();
        }
    }

    public Quotient(Dictionary<T, Coset<T>> map)
    {
        var cos0 = map.First().Value;
        (G, H) = (cos0.G, cos0.H);
        Hash = (G.Hash, H.Hash, "Quo").GetHashCode();
        Name = $"{G.NameParenthesis()}/{H.NameParenthesis()}";

        Ord = H.Count();
        if (Ord < Group.GetStorageCapacity())
        {
            InvertTable = new(2 * Ord);
            OpTable = new(2 * Ord * Ord);
        }
        else
        {
            InvertTable = new();
            OpTable = new();
        }
        
        Map = map;
        Elements = Map.Values.ToHashSet();
    }

    private Dictionary<T, Coset<T>> Map { get; }
    private HashSet<Coset<T>> Elements { get; }

    public Coset<T> GetRepresentative(T x)
    {
        if (Map.TryGetValue(x, out var cx))
            return cx;

        cx = new Coset<T>(G, H, x);
        Elements.Add(cx);
        foreach (var xj in cx)
            Map[xj] = cx;

        return cx;
    }
    public ConcreteGroup<T> G { get; }
    public ConcreteGroup<T> H { get; }
    private int Ord { get; }
    public Dictionary<T, T> InvertTable { get; }
    public Dictionary<(T, T), T> OpTable { get; }
    public IEnumerator<Coset<T>> GetEnumerator() => GetElements().GetEnumerator();
    IEnumerator IEnumerable.GetEnumerator() => GetElements().GetEnumerator();
    public IEnumerable<Coset<T>> GetElements() => Elements;

    public bool Equals(IGroup<Coset<T>>? other) => other?.Hash == Hash;

    public int Hash { get; }
    public string Name { get; }

    public Coset<T> this[params ValueType[] us] => GetRepresentative(G[us]);

    public IEnumerable<Coset<T>> GetGenerators()
    {
        yield return Neutral();
    }

    public Coset<T> Neutral() => GetRepresentative(H.Neutral());

    public Coset<T> Invert(Coset<T> e)
    {
        if (Ord >= Group.GetStorageCapacity())
            return GetRepresentative(H.Invert(e.X));
        
        if (InvertTable.TryGetValue(e.X, out var r))
            return GetRepresentative(r);

        var ei = InvertTable[e.X] = H.Invert(e.X);
        return GetRepresentative(ei);
    }

    public Coset<T> Op(Coset<T> e1, Coset<T> e2)
    {
        if (Ord >= Group.GetStorageCapacity())
            return GetRepresentative(H.Op(e1.X, e2.X));

        var e12 = (e1.X, e2.X);
        if (OpTable.TryGetValue(e12, out var r))
            return GetRepresentative(r);

        var e3 = OpTable[e12] = H.Op(e1.X, e2.X);
        return GetRepresentative(e3);
    }

    public override int GetHashCode() => Hash;
    public override string ToString() => Name;
}