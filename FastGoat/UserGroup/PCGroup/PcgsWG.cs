using FastGoat.Commons;
using FastGoat.Structures;
using FastGoat.Structures.GenericGroup;
using FastGoat.UserGroup.Words;

namespace FastGoat.UserGroup.PCGroup;

public class PcgsWG : ConcreteGroup<Word>
{
    public char[] X { get; }
    public int[] R { get; }
    public int Dim { get; }
    public Dictionary<(int i, int j), Word> TableRelators { get; }
    public Dictionary<char, int> XiDepth { get; }
    public Dictionary<char, int> XiRi { get; }
    public WordGroupBase WGbase { get; }
    public PcgsWG(int[] r, Dictionary<(int i, int j), (int i, int p)[]> rels, WordGroupBase wg) : base(wg.Name, wg, true)
    {
        Dim = r.Length;
        WGbase = wg;
        (X, R) = (WGbase.GetGenerators().Select(w => w.Get()[0]).ToArray(), r.ToArray());

        var _X = X;
        XiDepth = X.Index().ToDictionary(e => e.Item, e => e.Index);
        XiRi = X.Zip(R).ToDictionary(e => e.First, e => e.Second);
        TableRelators = rels.ToDictionary(e => e.Key,
            e => new Word(wg, e.Value.SelectMany(f => Enumerable.Repeat(_X[f.i], f.p))));
        Name = $"Pcgs({X.Glue(", ")})";
        Elements = WGbase.GetElements().ToHashSet();
        
        ElementsOrders = Group.ElementsOrders(this, Elements);
        PseudoGenerators = new(wg.GetGenerators().ToList());
        GroupType = (Group.IsCommutative(this, PseudoGenerators)
            ? GroupType.AbelianGroup
            : GroupType.NonAbelianGroup);
    }

    public string Relators => WGbase.Relators;
    public string Definition => WGbase.Definition;
    public int[] ExpVec(Word e)
    {
        var expVec = new int[Dim];
        foreach (var (xi, ei) in StringExt.ParseReducedWord(e.Get()))
            expVec[XiDepth[xi]] = ei;

        return expVec;
    }

    public int Depth(Word e) => e.Equals(Neutral()) ? Dim : XiDepth[e.Get()[0]];

    public int LT(Word e)
    {
        var w = e.Get();
        var c0 = w[0];
        return w.Length == 0 ? 0 : w.Count(c => c == c0);
    }

    private Word Rewrite(Word w)
    {
        var seq = Rewrite(StringExt.ParseReducedWord(w.Get()).ToArray());
        return new(WGbase, StringExt.ReducedWordForm1(seq));
    }

    private (char c, int pow)[] Rewrite((char c, int pow)[] w)
    {
        var (tp1, tp2, nf) = ("Type1", "Type2", "NotFound");
        var W = StringExt.Reduce(w).ToArray();
        var dim = W.Length;
        var (k, tp) = (0, nf);
        for (; k < dim; k++)
        {
            var (ck, pk) = W[k];
            if (k + 1 < dim && XiDepth[ck] > XiDepth[W[k + 1].c])
            {
                tp = tp1;
                break;
            }

            if (pk >= XiRi[ck] || pk < 1)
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
            var rhs = W.Skip(k + 1).ToArray();
            var (ik, pk) = W[k];
            if (tp == tp1)
            {
                var (ik1, pk1) = W[k + 1];
                if (pk1 > 0)
                {
                    rhs[0] = (ik1, pk1 - 1);

                    var v = StringExt.ParseReducedWord(WGbase.Op(new Word(WGbase, [ik1]),
                        WGbase.Times(TableRelators[(XiDepth[ik], XiDepth[ik1])], pk)).Get());
                    return Rewrite(lhs.Concat(v).Concat(rhs).ToArray());
                }
                else
                {
                    rhs[0] = (ik1, pk1 + 1);
                    var v = StringExt.ParseReducedWord(WGbase.Op(WGbase.Invert(new Word(WGbase, [ik1])),
                        WGbase.Times(TableRelators[(XiDepth[ik1], XiDepth[ik])], pk)).Get());
                    return Rewrite(lhs.Concat(v).Concat(rhs).ToArray());
                }
            }
            else
            {
                var rik = XiRi[ik];
                var r = IntExt.AmodP(pk, rik);
                var q = (pk - r) / rik;
                var v = StringExt.ParseReducedWord(WGbase.Op(WGbase.Times(new Word(WGbase, [ik]), r),
                    WGbase.Times(TableRelators[(XiDepth[ik], XiDepth[ik])], q)).Get());
                return Rewrite(lhs.Concat(v).Concat(rhs).ToArray());
            }
        }
    }

    public override Word Neutral() => new(WGbase);

    public override Word Invert(Word e) => Rewrite(WGbase.Invert(e));

    public override Word Op(Word e1, Word e2) => Rewrite(WGbase.Op(e1, e2));
    
    public Word this[string s]
    {
        get
        {
            var s0 = WGbase[s];
            return new(WGbase, Rewrite(s0).Get());
        }
    }

    public new Word this[params ValueType[] us]
    {
        get
        {
            var s0 = WGbase[us];
            return new(WGbase, Rewrite(s0).Get());
        }
    }

    public override int GetHashCode() => Hash;

    public override string ToString() => Name;
}