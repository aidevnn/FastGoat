using System.Collections;
using FastGoat.Commons;
using FastGoat.Structures;
using FastGoat.Structures.Subgroups;
using FastGoat.Structures.VecSpace;

namespace Craft.Craft;

public readonly struct PCGS : IGroup<PcgsElt>
{
    public Xi[] X { get; }
    public int[] R { get; }
    public int Order { get; }
    public int Dim { get; }
    public  Dictionary<(int i, int j), PcgsElt> Relators { get; }
    public Dictionary<Xi, int> XiDepth { get; }
    public HashSet<PcgsElt> Elements { get; }

    public int[] ExpVec(PcgsElt e)
    {
        var expVec = new int[Dim];
        foreach (var (xi, ei) in e.Elt)
            expVec[XiDepth[xi]] = ei;
        
        return expVec;
    }

    public int Depth(PcgsElt e) => e.Elt.Count == 0 ? Dim : XiDepth[e.Elt[0].xi];
    public int LT(PcgsElt e) => e.Elt.Count == 0 ? 0 : e.Elt[0].ei;

    public PCGS()
    {
        (X, R) = (new Xi[0], new int[0]);
        (Order, Dim) = (1, 0);
        Elements = new([new()]);
        (Relators, XiDepth) = (new(), new());
    }
    
    public PCGS(int ri)
    {
        if(!IntExt.IsPrime(ri))
            throw new();

        Xi xi = new("x0");
        (X, R) = ([xi], [ri]);
        (Order, Dim) = (ri, 1);
        var w = new PcgsElt(xi);
        Elements = ri.SeqLazy().Select(i => w.Pow(i)).ToHashSet();
        Relators = new() { [(0, 0)] = new() };
        XiDepth = new() { [xi] = 0 };
    }

    public PCGS(PCGS prev, int ri, Dictionary<(int i, int j), PcgsElt> rels)
    {
        if (!IntExt.IsPrime(ri))
            throw new();
        
        Xi xi = new($"x{prev.Dim}");
        (X, R) = ([..prev.X, xi], [..prev.R, ri]);
        (Order, Dim) = (prev.Order * ri, prev.Dim + 1);
        
        var w = new PcgsElt(xi);
        var wk = ri.SeqLazy().Select(i => w.Pow(i)).ToArray();
        Elements = prev.Elements.SelectMany(w1 => wk.Select(w2 => w1.Op(w2))).ToHashSet();
        
        Relators = prev.Relators.Concat(rels).ToDictionary();
        XiDepth = prev.XiDepth.Append(new(xi, prev.Dim)).ToDictionary();
    }

    public PCGS(int[] r, Dictionary<(int i, int j), (int i, int p)[]> rels)
    {
        if (r.Any(ri => !IntExt.IsPrime(ri)))
            throw new();

        (Order, Dim) = (r.Aggregate(1, (acc, ri) => acc * ri), r.Length);
        (X, R) = (Dim.SeqLazy().Select(k=>new Xi($"x{k}")).ToArray(), r.ToArray());

        Elements = X.Zip(R).Select(e => e.Second.SeqLazy().Select(k => new PcgsElt(e.First).Pow(k)).ToArray())
            .MultiLoop().Select(l => l.Aggregate(new PcgsElt(), (acc, wi) => acc.Op(wi)))
            .ToHashSet();
        
        XiDepth = X.Index().ToDictionary(e => e.Item, e => e.Index);
        var _X = X;
        Relators = rels.ToDictionary(e => e.Key,
            e => e.Value.Select(f => new PcgsElt(_X[f.i]).Pow(f.p)).Aggregate(new PcgsElt(), (acc, w) => acc.Op(w)));
    }

    private PcgsElt CollectWords(PcgsElt w)
    {
        var (tp1, tp2, nf) = ("Type1", "Type2", "NotFound");
        var W = w;
        var dim = W.Elt.Count;
        var dim1 = dim;
        var w1 = W;
        var _R = R;
        var _XiDepth = XiDepth;
        var (k, tp) = dim.SeqLazy().Select(k =>
        {
            if (k + 1 < dim1 && _XiDepth[w1[k].xi] > _XiDepth[w1[k + 1].xi])
                return (k, tp: tp1);

            if (int.Abs(w1[k].ei) >= _R[_XiDepth[w1[k].xi]])
                return (k, tp: tp2);
        
            return (k: -1, tp: nf);
        }).FirstOrDefault(e => e.k != -1, (k: -1, tp: nf));
    
        if (tp == nf)
            return W;
        else
        {
            var lhs = W.Take(k);
            var rhs = W.Skip(k + 1).Elt.ToArray();
            var (ik, pk) = W[k];
            if (tp == tp1)
            {
                var (ik1, pk1) = W[k + 1];
                if (pk1 > 0)
                {
                    rhs[0] = (ik1, pk1 - 1);
                    var v = new PcgsElt(ik1).Op(Relators[(XiDepth[ik], XiDepth[ik1])].Pow(pk));
                    return CollectWords(lhs.Op(v).Op(new(rhs)));
                }
                else
                {
                    rhs[0] = (ik1, pk1 + 1);
                    var v = new PcgsElt(ik1).Invert().Op(Relators[(XiDepth[ik1], XiDepth[ik])].Pow(pk));
                    return CollectWords(lhs.Op(v).Op(new(rhs)));
                }
            }
            else
            {
                var (q, r) = int.DivRem(pk, R[XiDepth[ik]]);
                var v = new PcgsElt(ik).Pow(r).Op(Relators[(XiDepth[ik], XiDepth[ik])].Pow(q));
                return CollectWords(lhs.Op(v).Op(new(rhs)));
            }
        }
    }

    public IEnumerator<PcgsElt> GetEnumerator() => Elements.GetEnumerator();

    IEnumerator IEnumerable.GetEnumerator() => GetEnumerator();

    public bool Equals(IGroup<PcgsElt>? other) => false;

    public int Hash => (Order, Dim).GetHashCode();
    public string Name => $"Pcgs({X.Glue(", ")})";

    public PcgsElt this[params ValueType[] us] => throw new NotImplementedException();

    public IEnumerable<PcgsElt> GetElements() => Elements;

    public IEnumerable<PcgsElt> GetGenerators() => X.Select(xi => new PcgsElt(xi)).ToArray();

    public PcgsElt Neutral() => new();

    public PcgsElt Invert(PcgsElt e) => CollectWords(e.Invert());

    public PcgsElt Op(PcgsElt e1, PcgsElt e2) => CollectWords(e1.Op(e2));
}