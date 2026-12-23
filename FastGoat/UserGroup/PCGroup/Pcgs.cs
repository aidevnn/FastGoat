using FastGoat.Commons;
using FastGoat.Structures;
using FastGoat.Structures.GenericGroup;
using FastGoat.Structures.Subgroups;

namespace FastGoat.UserGroup.PCGroup;

public readonly struct Pcgs<T> : IElt<Pcgs<T>> where T : struct, IElt<T>
{
    public PCseq<T> Seq { get; }
    public ConcreteGroup<T> G { get; }
    public T[] X => Seq.X;
    public int[] R => Seq.R;
    public int Order => Seq.Order;

    public int Hash { get; }
    private Dictionary<T, int[]> ExpVector { get; }
    public int[] ExpVec(T e) => ExpVector[e];

    public Pcgs(ConcreteGroup<T> G)
    {
        if (G.Order != 1)
            throw new GroupException(GroupExceptionType.GroupDef);

        (this.G, Seq) = (G, new());
        ExpVector = new() { [G.Neutral()] = [] };
        IsSimpleCycleOnly = true;
        Hash = (this.G.Order, Seq.Dim).GetHashCode();
    }

    public Pcgs(ConcreteGroup<T> G, PCseq<T> seq, Dictionary<T, int[]> expVec)
    {
        (this.G, Seq) = (G, seq);
        ExpVector = expVec;
        IsSimpleCycleOnly = Seq.R.Distinct().All(ri => IntExt.IsPrime(ri));
        Hash = (this.G.Order, Seq.Dim).GetHashCode();
    }

    public bool Equals(Pcgs<T> other) => Seq.Equals(other.Seq);
    public int CompareTo(Pcgs<T> other) => Seq.CompareTo(other.Seq);
    public bool IsSimpleCycleOnly { get; }
    public int Dim => X.Length;

    public bool IsSplit => PCGroup.SRelators(this).All(e => e.eis.All(ei => ei == 0));

    public string ElementToString(T e)
    {
        var seq = ExpVec(e);
        var Xis = Dim.SeqLazy().Select(i => $"k.{i + 1}").ToArray();
        var G0 = G;
        var O = X.Select(xi => G0.ElementsOrders[xi]).ToArray();
        var strRii = seq.Select((ei, i) => (ei, i))
            .Select(t => t.ei == 0 ? "" : t.ei == 1 ? Xis[t.i] : $"{Xis[t.i]}^{IntExt.AmodPSigned(t.ei, O[t.i])}")
            .Where(s => !string.IsNullOrWhiteSpace(s))
            .Glue(" * ");
        return string.IsNullOrEmpty(strRii) ? "()" : strRii;
    }

    public Dictionary<T, int[]> ExpVectorPrepend(T xi, int ri)
    {
        var G0 = G;
        var expVec = ExpVector;
        return ri.SeqLazy().Select(k => (k, ek: G0.Times(xi, k)))
            .SelectMany(e => expVec.ToDictionary(f => G0.Op(e.ek, f.Key), f => f.Value.Prepend(e.k).ToArray()))
            .ToDictionary();
    }

    public (int depth, int lt) Depth(T e)
    {
        var nf = ExpVec(e);
        var depth = nf.TakeWhile(a => a == 0).Count();
        if (depth == nf.Length)
            return (depth, 0);

        var lt = nf[depth];
        return (depth, lt);
    }

    public T Sift(T[] Z, int[] RZ, T g)
    {
        var n = Z.Length;
        var h = g;
        var d = Depth(h).depth;
        while (d < n && !Z[d].Equals(G.Neutral()))
        {
            var k = Z[d];
            var rd = RZ[d];
            var ledk = Depth(k).lt;
            var e = IntExt.AmodP(Depth(h).lt * IntExt.InvModPbez(ledk, rd), rd);
            var h0 = G.Op(G.Times(k, -e), h);
            d = Depth(h0).depth;
            h = h0;
        }

        return h;
    }

    public GroupType TypeGroup(PCseq<T> seq)
    {
        var G0 = G;
        return seq.X.Grid2D().All(e => G0.OpSeq(e.t1, e.t2, G0.Invert(e.t1)).Equals(e.t2))
            ? GroupType.AbelianGroup
            : GroupType.NonAbelianGroup;
    }

    public PCseq<T> InducedPCseq(T[] gensH)
    {
        if (!IsSimpleCycleOnly)
            throw new GroupException(GroupExceptionType.GroupDef);

        var G0 = G;
        var depth = Depth;
        var Z = R.Select(_ => G0.Neutral()).ToArray();
        var n = Z.Length;
        var gensH0 = new HashSet<T>(G.Order);
        gensH0.UnionWith(gensH);
        while (gensH0.Any())
        {
            var tmp = gensH0.ToArray();
            gensH0.Clear();
            foreach (var g in tmp)
            {
                var h = Sift(Z, R, g);
                var d = Depth(h).depth;
                if (d < n)
                {
                    gensH0.UnionWith(Z.Select(z => G0.Commute(z, h)).Prepend(G.Times(h, R[d])));
                    Z[d] = h;
                }
            }
        }

        var Y = CanonicalInducedPCSeq(Z.Where(z => !z.Equals(G0.Neutral())).ToArray(), R);
        var _R = R;
        var RY = Y.Select(yi => _R[depth(yi).depth]).ToArray();
        return new(Y, RY);
    }

    T[] CanonicalInducedPCSeq(T[] Y, int[] RY)
    {
        var depth = Depth;
        var ds = Y.Select(y => depth(y).depth).ToArray();
        for (int i = Y.Length - 1; i >= 0; i--)
        {
            var b0 = ExpVec(Y[i]);
            var f = IntExt.InvModPbez(b0[ds[i]], RY[ds[i]]);
            Y[i] = G.Times(Y[i], f);
            for (int j = i + 1; j < Y.Length; j++)
            {
                var b1 = ExpVec(Y[i]);
                Y[i] = G.Op(Y[i], G.Times(Y[j], -b1[ds[j]]));
            }
        }

        return Y;
    }

    public PCseq<T> InducedPCseq(ConcreteGroup<T> H) => InducedPCseq(H.GetGenerators().ToArray());
    
    public Dictionary<int, (int i, T xi, int ri, int depth, int lt)> XiRiDepthLT(PCseq<T> seq)
    {
        var depth = Depth;
        return seq.XiRi.Select((e, i) => (i, e.xi, e.ri, dlt: depth(e.xi)))
            .ToDictionary(f => f.dlt.depth, f => (f.i, f.xi, f.ri, f.dlt.depth, f.dlt.lt));
    }

    public (T h, int[] expVec) Membership(PCseq<T> seq, Dictionary<int, (int i, T xi, int ri, int depth, int lt)> xiRiDepthLt, T g)
    {
        if (seq.IsTrivial)
            return (g, []);
        
        var e = Enumerable.Repeat(0, seq.Dim).ToArray();
        var h = g;
        var (d, lh) = Depth(h);
        while (xiRiDepthLt.TryGetValue(d, out var j))
        {
            var f = IntExt.AmodP(lh * IntExt.InvModPbez(j.lt, j.ri), j.ri);
            e[j.i] = f;
            h = G.Op(G.Times(j.xi, -f), h);
            (d, lh) = Depth(h);
        }

        return (h, e);
    }

    public Func<T, (T h, int[] expVec)> FMembership(PCseq<T> seq)
    {
        var xiRiDepthLT = XiRiDepthLT(seq);
        var membership = Membership;
        return g => membership(seq, xiRiDepthLT, g);
    }

    public void Display(string caption = "") => Display(Seq, G.Name, caption);
    public void Display(PCseq<T> seq, string name) => Display(seq, name, "");
    public void Display(PCseq<T> seq) => Display(seq, $"G[{seq.Order}]", "");
    public void Display(PCseq<T> seq, string name, string caption)
    {
        if (!string.IsNullOrEmpty(caption))
            Console.WriteLine(caption);
        if (seq.Dim == 0)
        {
            Console.WriteLine("C1");
            Console.WriteLine();
            return;
        }
        
        var _X = seq.X;
        var Nord = seq.R.Reverse().Aggregate(new XArray<int>([1]), (acc, e) => acc.Add(e * acc.Last()))
            .Select(o => $"N[{o}]").Reverse().ToArray();
        var Kord = seq.R.Select(ri => $"K[{ri}]").ToArray();
        Nord[0] = name;
        var digitsNormal = Nord.Max(k => k.Length);
        var digitsFactor = Kord.Max(k => k.Length);
        var digitsBaseGroup = int.Max(name.Length, digitsNormal);
        var digitsX = seq.X.Max(xi => $"{xi}".Length);
        var fmt = $"{{0,-{digitsFactor}}} = {{1,{digitsBaseGroup}}}/{{2,-{digitsNormal}}} gen = {{3,{digitsX}}}{{4,-{digitsNormal + 2}}} -> {{5}}";

        var eltStr = ElementToString;
        Kord.Select((k, i) => (k, i))
            .Println(e => string.Format(fmt, e.k, Nord[e.i], Nord[e.i + 1], _X[e.i], $"({Nord[e.i + 1]})", eltStr(_X[e.i])), $"{Nord.Glue(" > ")}");
        Console.WriteLine();
    }
    
    public override int GetHashCode() => Hash;

    public override string ToString() => $"{Seq}";
}