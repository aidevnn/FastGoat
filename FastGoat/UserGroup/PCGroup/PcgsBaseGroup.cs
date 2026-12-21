using System.Collections;
using FastGoat.Commons;
using FastGoat.Structures;
using FastGoat.Structures.GenericGroup;
using FastGoat.Structures.VecSpace;
using FastGoat.UserGroup.Words;

namespace FastGoat.UserGroup.PCGroup;

public readonly struct PcgsBaseGroup : IGroup<PcgsElt>
{
    public Xi[] X { get; }
    public int[] R { get; }
    public int Order { get; }
    public int Dim { get; }
    public Dictionary<(int i, int j), PcgsElt> Relators { get; }
    public Dictionary<Xi, int> XiDepth { get; }

    public int[] ExpVec(PcgsElt e)
    {
        var expVec = new int[Dim];
        foreach (var (xi, ei) in e.Elt)
            expVec[XiDepth[xi]] = ei;

        return expVec;
    }

    public int Depth(PcgsElt e) => e.Count == 0 ? Dim : XiDepth[e.Elt[0].xi];
    public int LT(PcgsElt e) => e.Count == 0 ? 0 : e.Elt[0].ei;

    public PcgsBaseGroup()
    {
        (X, R) = (new Xi[0], new int[0]);
        (Order, Dim) = (1, 0);
        (Relators, XiDepth) = (new(), new());
        Name = "Pcgs()";
        Hash = Guid.NewGuid().GetHashCode();
    }

    public PcgsBaseGroup(int[] r, Dictionary<(int i, int j), (int i, int p)[]> rels)
    {
        if (r.Any(ri => !IntExt.IsPrime(ri)))
            throw new();

        var ab = "abcdefghjklmnopqrstuvwxyz";
        (Order, Dim) = (r.Aggregate(1, (acc, ri) => acc * ri), r.Length);
        (X, R) = (Dim.SeqLazy().Select(k => new Xi($"{ab[k]}")).ToArray(), r.ToArray());

        XiDepth = X.Index().ToDictionary(e => e.Item, e => e.Index);
        var _X = X;
        Relators = rels.ToDictionary(e => e.Key,
            e => e.Value.Select(f => new PcgsElt(_X[f.i]).Pow(f.p)).Aggregate(new PcgsElt(), (acc, w) => acc.Op(w)));
        Name = $"Pcgs({X.Glue(", ")})";
        Hash = Guid.NewGuid().GetHashCode();
    }

    public PcgsElt CollectWords(PcgsElt w)
    {
        var (tp1, tp2, nf) = ("Type1", "Type2", "NotFound");
        var W = w;
        var dim = W.Count;
        var (k, tp) = (0, nf);
        for (; k < dim; k++)
        {
            if (k + 1 < dim && XiDepth[W[k].xi] > XiDepth[W[k + 1].xi])
            {
                tp = tp1;
                break;
            }

            if (int.Abs(W[k].ei) >= R[XiDepth[W[k].xi]])
            {
                tp = tp2;
                break;
            }
        }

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

    public IEnumerator<PcgsElt> GetEnumerator() => GetElements().GetEnumerator();

    IEnumerator IEnumerable.GetEnumerator() => GetEnumerator();

    public bool Equals(IGroup<PcgsElt>? other) => false;

    public int Hash { get; }
    public string Name { get; }

    public PcgsElt this[string s] => CollectWords(new(StringExt.ParseReducedWord(s).Select(e => (new Xi(e.c), e.pow))));

    public PcgsElt this[params ValueType[] us]
    {
        get
        {
            if (us.Length != 0)
                throw new GroupException(GroupExceptionType.BaseGroup);

            return this[$"{us[0]}"];
        }
    }

    public IEnumerable<PcgsElt> GetElements() => X.Zip(R)
        .Select(e => e.Second.SeqLazy().Select(k => new PcgsElt(e.First).Pow(k)).ToArray())
        .MultiLoop()
        .Select(l => l.Aggregate(new PcgsElt(), (acc, wi) => acc.Op(wi)));

    public IEnumerable<PcgsElt> GetGenerators() => X.Select(xi => new PcgsElt(xi)).ToArray();

    public PcgsElt Neutral() => new();

    public PcgsElt Invert(PcgsElt e) => CollectWords(e.Invert());

    public PcgsElt Op(PcgsElt e1, PcgsElt e2) => CollectWords(e1.Op(e2));

    public override string ToString() => Name;
}

public class PcgsGroup : ConcreteGroup<PcgsElt>
{
    public PcgsBaseGroup PcgsBaseGroup { get; }
    public string Relators { get; }
    public string Definition => $"< ({Relators.Where(c => char.IsLetter(c)).Distinct().Order().Glue(",")}) | {Relators} >";

    public PcgsGroup(PcgsBaseGroup pcgs) : base(pcgs)
    {
        PcgsBaseGroup = pcgs;

        string StrRels(Dictionary<int, string> Xis, int[] seq)
        {
            var strRii = seq.Select((ei, i) => (ei, i))
                .Select(t => t.ei == 0 ? "" : t.ei == 1 ? Xis[t.i] : $"{Xis[t.i]}{t.ei}")
                .Glue();
            return string.IsNullOrEmpty(strRii) ? "" : $" = {strRii}";
        }

        string Conj(Dictionary<int, string> Xis, int i, int j, bool left)
        {
            var (a, b) = (Xis[i], Xis[j]);
            return left ? $"{b}-1{a}{b}" : $"{b}{a}{b}-1";
        }

        var r = PcgsBaseGroup.R;
        var S = PcgsBaseGroup.Relators.Where(e => e.Key.i == e.Key.j)
            .Select(e => (e.Key.i, eis: PcgsBaseGroup.ExpVec(e.Value)))
            .ToArray();
        var Rij = PcgsBaseGroup.Relators.Where(e => e.Key.i < e.Key.j)
            .Select(e => (e.Key.i, e.Key.j, eis: PcgsBaseGroup.ExpVec(e.Value)))
            .ToArray();
        var Rji = PcgsBaseGroup.Relators.Where(e => e.Key.i < e.Key.j).OrderBy(e => e.Key)
            .Select(e => (e.Key.i, e.Key.j, eis: PcgsBaseGroup.ExpVec(e.Value)))
            .ToArray();
        var relators = new HashSet<string>(PcgsBaseGroup.Order);
        var Xis = PcgsBaseGroup.Dim.SeqLazy().ToDictionary(i => i, i => $"{(char)('a' + i)}");
        relators.UnionWith(S.Select(e => $"{Xis[e.i]}{r[e.i]}{StrRels(Xis, e.eis)}"));
        relators.UnionWith(Rji.Select(e => $"{Conj(Xis, e.i, e.j, false)}{StrRels(Xis, e.eis)}"));
        Relators = relators.Glue(", ");
    }
}