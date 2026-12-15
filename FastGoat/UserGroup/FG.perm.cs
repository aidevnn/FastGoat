using FastGoat.Commons;
using FastGoat.Structures;
using FastGoat.Structures.CartesianProduct;
using FastGoat.Structures.GenericGroup;
using FastGoat.UserGroup.Integers;
using FastGoat.UserGroup.Perms;

namespace FastGoat.UserGroup;

public static partial class FG
{
    public static Perm NeutralPerm(int n) => new Sn(n).Neutral();
    public static Perm ConcatPerm(params Perm[] perms)
    {
        var perms0 = perms.Where(e => e.Sn.N != 1).ToArray();
        if (perms0.Length == 0)
            return NeutralPerm(1);

        var Ns = perms0.Select(p => p.Sn.N).ToArray();
        var sn = new Sn(Ns.Sum());
        var cum = Ns.Aggregate(new[] { 0 }, (acc, e) => acc.Append(acc.Last() + e).ToArray());
        var table = perms0.Zip(cum).SelectMany(e => e.First.Table.Select(i => i + e.Second)).ToArray();
        return sn.CreateElementTable(table);
    }

    public static Perm ConcatPerm(params int[] orders) => ConcatPerm(orders.Select(o => Cycles(o)).ToArray());
    public static Perm PaddingRight(Perm perm, int pad) => pad == 0 ? perm : ConcatPerm(perm, NeutralPerm(pad));
    public static Perm PaddingLeft(Perm perm, int pad) => pad == 0 ? perm : ConcatPerm(NeutralPerm(pad), perm);
    public static Perm Padding(int padLeft, Perm perm, int padRight) => PaddingLeft(PaddingRight(perm, padRight), padLeft);
    public static Perm Repeat(Perm a, int k) => ConcatPerm(Enumerable.Repeat(a, k).ToArray());
    static Perm[] CyclesSplit(int m)
    {
        var dec = IntExt.PrimesDec(m).Select(e => e.Key.Pow(e.Value)).Order().ToArray();
        return dec.Select(e => new Sn(e).Cycle(e.Range(1))).ToArray();
    }

    public static Perm Cycles(int m, bool split = true)
    {
        if (m == 1)
            return NeutralPerm(1);

        return split ? ConcatPerm(CyclesSplit(m)) : new Sn(m).Cycle(m.Range(1));
    }
    public static (Perm a, Perm b) ExceptionalPerm(Perm a, int k, int r = 1)
    {
        if (k % r != 0)
            throw new();
        var b = Repeat(a, k / r);
        var c = ConcatPerm((k / r).SeqLazy(1).Select(i => a ^ (i * r)).ToArray());
        return (b, c);
    }

    public static (Perm a, Perm b) ExceptionalPerm(int k, int r = 1, bool split = false) => ExceptionalPerm(Cycles(k, split), k, r);

    public static (string name, Sn sn, Perm[] gens) AbelianPermGens(params int[] seq0)
    {
        var seq = seq0.Where(k => k != 1).ToArray();
        if (seq.Length == 0)
        {
            var s1 = new Sn(1);
            return ("C1", s1, [s1.Neutral()]);
        }

        var cycles = seq.Select(c => Cycles(c)).ToArray();
        var dims = cycles.Select(a => a.Sn.N).ToArray();
        var name = cycles.Select(c => c.Order).ToAbString();
        var gens = cycles.Select((a, i) => Padding(dims.Take(i).Sum(), a, dims.Skip(i + 1).Sum())).ToArray();
        return (name, gens[0].Sn, gens);
    }

    static (Perm a, Perm b) rUmToPerm(int m, int r)
    {
        var cycles = CyclesSplit(m).Select(c =>
        {
            var N = c.Sn.N;
            if (IntExt.Gcd(N, r) != 1)
                return c;

            var ri = new ZnInt(N, r).Inv();
            return c.Sn.CreateElementTable(N.Range().Select(i => (i * ri).K).ToArray());
        }).ToArray();

        return (Cycles(m), ConcatPerm(cycles.ToArray()));
    }

    static (Perm a, Perm b) OpsCnByUm(int n, Perm a, Perm b)
    {
        // Vibe-math with Grok
        var n0 = IntExt.DividorsInt(n).Order().First(x => IntExt.Lcm(x, b.Order) == n);
        var b0 = Cycles(n0);
        return (PaddingRight(a, b0.Sn.N), ConcatPerm(b, b0));
    }

    public static (string name, Sn sn, Perm[] gens) MetaCyclicGens(int m, int n, int r)
    {
        var (a, b) = rUmToPerm(m, r);
        (a, b) = OpsCnByUm(n, a, b);
        var sn = a.Sn;
        var name = MetaCyclicName(m, n, r);
        return (name, sn, [a, b]);
    }

    static (string name, Sn sn, Perm[] gens) QuaternionGens(int n)
    {
        if (!int.IsPow2(n))
            throw new();

        var k1 = n / 2;
        var k2 = n / 4;
        var sn = new Sn(n);
        var a = sn.Cycle(k1.Range(1)) * sn.Cycle(k1.Range(k1 + 1));
        var b = Group.OpSeq(sn, k2.SeqLazy().Select(i => sn.Cycle(i + 1, n - i, i + 1 + k2, n - i - k2)));
        return ($"Q{n}", sn, [a, b]);
    }

    static (string name, Sn sn, Perm[] gens) DicyclicGens(int n)
    {
        var k = IntExt.PrimesDecomposition(n).Count(i => i == 2);
        if (k != 0)
        {
            var m = n / (1 << k);
            var (Qname, sn0, gens) = QuaternionGens(1 << (k + 2));
            if (m == 1)
                return (Qname, sn0, gens);

            var (b, c) = gens.Deconstruct();
            var (a0, b0) = rUmToPerm(m, m - 1);
            var a1 = PaddingRight(a0, b.Sn.N);
            var b1 = PaddingLeft(b, b0.Sn.N);
            var c1 = ConcatPerm(b0, c);

            return ($"C{m} x: {Qname}", a1.Sn, [a1, b1, c1]);
        }

        var (b2, c2) = rUmToPerm(n, n - 1);
        var (b3, c3) = OpsCnByUm(4, b2, c2);
        return ($"Dic{n}", b3.Sn, [b3, c3]);
    }

    public static ConcreteGroup<Perm> PermGroup(string name, int n, params ValueType[] generators)
    {
        var sn = new Sn(n);
        var gi = generators.Select(g => sn.ComposesCycles(Tuple2Array.ComplexTuples(g))).ToArray();
        return Group.Generate(name, sn, gi);
    }

    public static ConcreteGroup<Perm> PermGroup(int n, params ValueType[] generators) => PermGroup("G", n, generators);

    public static ConcreteGroup<Perm> Symmetric(int n) => new Symm(n);

    public static ConcreteGroup<Perm> Alternate(int n)
    {
        if (n < 2)
            throw new GroupException(GroupExceptionType.GroupDef);
        
        var sn = new Sn(n);
        if (n == 2)
            return Group.Generate($"Alt{n}", sn, sn.Neutral());
        
        var gi = (n - 2).Range(3).Select(i => sn[(1, 2, i)]).ToArray();
        return Group.Generate($"Alt{n}", sn, gi);
    }

    public static ConcreteGroup<Perm> AbelianPerm(params int[] seq)
    {
        var (name, sn, gens) = AbelianPermGens(seq);
        return Group.Generate(name, sn, gens.ToArray());
    }

    public static ConcreteGroup<Perm> ElementaryAbelianPerm(int q)
    {
        var dec = IntExt.PrimesDec(q);
        if (dec.Count != 1)
            throw new GroupException(GroupExceptionType.GroupDef);

        var (p, n) = dec.First();
        return AbelianPerm(Enumerable.Repeat(p, n).ToArray());
    }

    public static ConcreteGroup<Perm> MetaCyclicPg(int m, int n, int r)
    {
        var (name, sn, gens) = MetaCyclicGens(m, n, r);
        return Group.Generate(name, sn, gens);
    }

    public static List<ConcreteGroup<Perm>> FrobeniusPg(int order)
    {
        return IntExt.Dividors(order).Where(d => d > 1 && d % 2 == 1)
            .SelectMany(m => FrobeniusGetR(m, order / m).Select(r => (m, n: order / m, r)))
            .Select(e => MetaCyclicPg(e.m, e.n, e.r))
            .ToList();
    }

    public static ConcreteGroup<Perm> Dihedral(int n) => MetaCyclicPg(n, 2, n - 1);
    public static ConcreteGroup<Perm> SemiDihedralPg(int n) => MetaCyclicPg(1 << (n - 1), 2, (1 << (n - 2)) - 1);
    public static ConcreteGroup<Perm> ModularMaxPg(int n) => MetaCyclicPg(1 << (n - 1), 2, (1 << (n - 2)) + 1);

    public static ConcreteGroup<Perm> QuaternionPg(int m)
    {
        var (name, sn, gens) = QuaternionGens(m);
        return Group.Generate(name, sn, gens);
    }

    public static ConcreteGroup<Perm> DicyclicPg(int m)
    {
        var (name, sn, gens) = DicyclicGens(m);
        return Group.Generate(name, sn, gens);
    }

    public static List<ConcreteGroup<Perm>> AllAbelianGroupsOfOrderPg(int ord)
    {
        return AbelianExt.AllAbTypes(ord).Select(ab => AbelianPerm(ab.can)).ToList();
    }

    public static List<ConcreteGroup<Perm>> MetaCyclicPg(int ord)
    {
        return MetaCyclicCoefs(ord).Select(e => MetaCyclicPg(e.m, e.n, e.r)).ToList();
    }

    private static GroupAction<T, Perm> Action2Perm<T>(ConcreteGroup<T> g, Sn sn) where T : struct, IElt<T>
    {
        var mapEltIdx = g.Select((e, i) => (e, i: i + 1))
            .OrderBy(e => g.ElementsOrders[e.e])
            .ToDictionary(e => e.e, e => e.i);
        var mapIdxElt = mapEltIdx.ToDictionary(e => e.Value, e => e.Key);
        return (e, p) => sn.CreateElement(p.Table.Select(i => mapEltIdx[g.Op(e, mapIdxElt[i + 1])]).ToArray());
    }

    public static (ConcreteGroup<Perm>, Dictionary<T, Perm> mapReg) ToPermGroup<T>(this ConcreteGroup<T> g)
        where T : struct, IElt<T>
    {
        var sn = new Sn(g.Count());
        var act = Action2Perm(g, sn);
        var mapGens = g.GetGenerators().ToDictionary(e => e, e => act(e, sn.Neutral()));
        var mapReg = g.ToDictionary(e => e, e => act(e, sn.Neutral()));
        return (Group.Generate($"{g.Name}", sn, mapGens.Values.ToArray()), mapReg);
    }

    public static (ConcreteGroup<Perm>, Dictionary<Perm, int> idx) RegPermAutGroup(ConcreteGroup<Automorphism<Perm>> aut)
    {
        var Dom = aut.Neutral().Domain;
        var sn = Dom.Neutral().Sn;
        if (sn.N != Dom.Count())
            throw new($"{sn} G:{Dom.Count()}");

        var idx = Dom.Index().ToDictionary(e => e.Item, e => e.Index);
        var gens = aut.GetGenerators().Select(e => e.AutMap.ToDictionary(f => idx[f.Key], f => idx[f.Value]))
            .Select(e => sn.CreateElementTable(e.OrderBy(f => f.Key).Select(f => f.Value).ToArray()))
            .ToArray();

        return (Group.Generate(aut.Name, sn, gens), idx);
    }

    public static (ConcreteGroup<Perm> G, ConcreteGroup<Perm> autG, Dictionary<T, Perm> idx)
        RegPermAutGroup<T>(ConcreteGroup<T> G) where T : struct, IElt<T>
    {
        var sn = new Sn(G.Count());
        var mapEltIdx = G.Index().OrderBy(e => G.ElementsOrders[e.Item])
            .ToDictionary(e => e.Item, e => e.Index);
        var mapIdxElt = mapEltIdx.ToDictionary(e => e.Value, e => e.Key);
        GroupAction<T, Perm> act = (e, p) =>
            sn.CreateElementTable(p.Table.Select(i => mapEltIdx[G.Op(e, mapIdxElt[i])]).ToArray());
        var mapReg = G.ToDictionary(e => e, e => act(e, sn.Neutral()));
        var gensReg = G.GetGenerators().Select(e => mapReg[e]).ToArray();
        var Greg = Group.Generate(G.Name, sn, gensReg);

        var autG = Group.AutomorphismGroup(G);
        var gens = autG.GetGenerators().Select(e => e.AutMap.ToDictionary(f => mapEltIdx[f.Key], f => mapEltIdx[f.Value]))
            .Select(e => sn.CreateElementTable(e.OrderBy(f => f.Key).Select(f => f.Value).ToArray()))
            .ToArray();
        var autGreg = Group.Generate(autG.Name, sn, gens);
        return (Greg, autGreg, mapReg);
    }

    public static (Perm a, Perm b, Perm[] gensUn) AutomorphismDihedralGens(int n)
    {
        var (a, b) = MetaCyclicGens(n, 2, n - 1).gens.Deconstruct();
        var gensUn = UnPermGens(n);
        return (a, b, gensUn);
    }

    public static Perm[] UnPermGens(int n)
    {
        var Ui = IntExt.PrimesDec(n).Select(e => e.Key.Pow(e.Value)).Order()
            .Select(mod =>
            {
                var su = new Sn(mod);
                var gens = Group.AbelianDecompositions(UnInt(mod)).abType
                    .Select(e => su.CreateElementTable(mod.SeqLazy().Select(i => (i * e.g).K).ToArray()))
                    .ToArray();
                return Group.Generate($"U{mod}i", su, gens);
            }).Cast<IGroup<Perm>>().ToArray();
        return Group.AbelianDecompositions(Product.GpGenerate(Ui)).abType
            .Select(e => ConcatPerm(e.g.Ei)).ToArray();
    }

    public static ConcreteGroup<Perm> UnPg(int n)
    {
        var gens = UnPermGens(n);
        return Group.Generate($"U{n}", gens[0].Sn, gens);
    }

    public static (ConcreteGroup<Perm> D2n, ConcreteGroup<Perm> AutD2n) AutomorphismDihedralPg(int n)
    {
        var (a, b, gensUi) = AutomorphismDihedralGens(n);
        var d2n = Group.Generate($"D{2 * n}", a.Sn, a, b);
        var autd2n = Group.Generate($"Aut[{d2n}]", a.Sn, gensUi.Prepend(a).ToArray());
        return (d2n, autd2n);
    }

    public static (string name, Sn n, Perm[] gens) AutomorphismDicyclicGens(int m)
    {
        if (m == 2)
            return ($"Aut[Q{m * 4}]", new Sn(4), new Sn(4).GetGenerators().ToArray());
        else
        {
            var (a2m, _, gensU2m) = AutomorphismDihedralGens(2 * m);
            var k = IntExt.PrimesDecomposition(m).Count(i => i == 2);
            var n = m / (1 << k);
            var q = 1 << (k + 1);
            var name = int.IsPow2(m) ? $"Aut[Q{m * 4}]" : (m % 2 == 1) ? $"Aut[Dic{m}]" : $"Aut[C{n} x: Q{2 * q}]";
            return (name, a2m.Sn, gensU2m.Prepend(a2m).ToArray());
        }
    }

    public static (ConcreteGroup<Perm> Dicm, ConcreteGroup<Perm> AutDicm) AutomorphismDicyclicPg(int m)
    {
        var (name, sn, gens) = AutomorphismDicyclicGens(m);
        var autDicm = Group.Generate($"{name}", sn, gens);
        return (DicyclicPg(m), autDicm);
    }

    public static ConcreteGroup<Perm> ProductPermGroup(params ConcreteGroup<Perm>[] Gs)
    {
        var HnBase = Product.Gp(Gs.Cast<IGroup<Perm>>().ToArray());
        var HnGens = HnBase.GetGenerators().Select(e => FG.ConcatPerm(e.Ei)).ToArray();
        return Group.Generate(HnBase.Name, HnGens[0].Sn, HnGens);
    }

    public static ConcreteGroup<Perm> ProductPermGroup(string name, params ConcreteGroup<Perm>[] Gs)
    {
        var prod = ProductPermGroup(Gs);
        prod.Name = name;
        return prod;
    }
}