using FastGoat.Commons;
using FastGoat.Structures;
using FastGoat.Structures.GenericGroup;
using FastGoat.Structures.Subgroups;
using FastGoat.UserGroup.Integers;

namespace FastGoat.UserGroup.PCGroup;

public enum PcgsType
{
    SimpleCycle,
    AnyCycle
}

public static class PCGroup
{
    public static IEnumerable<Pcgs<T>> PolyCyclicSerie<T>(ConcreteGroup<T> G, PcgsType pcgsType = PcgsType.SimpleCycle)
        where T : struct, IElt<T>
    {
        if (G.Order == 1)
            yield return new(G);
        else
        {
            var decompStep = G.ElementsOrders.Values.Distinct()
                .OrderBy(e => pcgsType == PcgsType.AnyCycle ? -e : e).Except([1])
                .Where(k => pcgsType == PcgsType.AnyCycle || IntExt.IsPrime(k))
                .SelectMany(k => Group.AllMorphisms(G, new Cn(k))
                    .Select(hom => hom.Kernel().ToXSet())
                    .Where(ker => ker.Count * k == G.Order).Distinct().Select(ker => (ker, k)))
                .Select(e => (N: Group.Generate($"N[{e.ker.Count}]", G, e.ker.ToArray()), e.k))
                .Select(e => (e.N, e: G.Over2(e.N).GetGenerators().First().X, e.k));

            foreach (var (N, xi, ri) in decompStep)
            {
                foreach (var subSeq in PolyCyclicSerie(N, pcgsType).Distinct())
                    yield return new(G, subSeq.Seq.Prepend(xi, ri), subSeq.ExpVectorPrepend(xi, ri));
            }
        }
    }

    public static (Pcgs<T> pcgs, ConcreteGroup<T>[] Normals, ConcreteGroup<Coset<T>>[] Factors)
        CreatePCseq<T>(ConcreteGroup<T> G, PCseq<T> seq) where T : struct, IElt<T>
    {
        if (G.Order == 1)
            return (new(G), [G, G.C1], [G.Over(G)]);

        List<ConcreteGroup<T>> N = [G.C1];
        List<ConcreteGroup<Coset<T>>> K = [];
        var x0 = seq.X.First();
        N[0].Name = "N[1]";
        foreach (var (x, r) in seq.XiRi.Reverse())
        {
            var Ni = N.Last();
            var gens0 = Ni.GetGenerators().ToArray();
            var Ni1 = Group.Generate("N", G, [x, ..gens0]);
            Ni1.Name = $"N[{Ni1.Order}]";
            if (!x.Equals(x0))
                N.Add(Ni1);
            else
                Ni1.Name = G.Name;

            var o = Ni1.Order / Ni.Order;
            if (r != o)
                throw new GroupException(GroupExceptionType.NotNormal);

            var map = o.SeqLazy()
                .Select(k => new Coset<T>(Ni1, Ni, G.Times(x, k)))
                .SelectMany(c => c.Select(d => (d, c))).ToDictionary();
            var quo = new Quotient<T>(map);
            var Ki = Group.Generate($"K[{o}]", quo, map[x]);
            K.Add(Ki);
        }

        var (Normals, Factors) = (N.Append(G).Reverse().ToArray(), K.Reverse<ConcreteGroup<Coset<T>>>().ToArray());
        return (new Pcgs<T>(G, seq, seq.ExponentVectors(G)), Normals, Factors);
    }

    public static GroupAction<T, PCseq<T>> ByConjugatePcgs<T>(Pcgs<T> pcgs) where T : struct, IElt<T>
    {
        var act = Group.ByConjugate(pcgs.G);
        return (g, seq) =>
        {
            if (seq.Dim == 0)
                return seq;

            return pcgs.InducedPCseq(seq.X.Select(x => act(g, x)).ToArray());
        };
    }

    public static bool PcsgIsNormal<T>(Pcgs<T> pcgs, PCseq<T> seq, GroupAction<T, PCseq<T>> actPcgs) where T : struct, IElt<T>
    {
        return Group.Orbits(pcgs.X.ToHashSet(), actPcgs, seq).Count == 1;
    }

    public static bool IsPcgsSubGroup<T>(Pcgs<T> pcgs, PCseq<T> subSeqH, Func<T, (T h, int[] expVec)> fmsH, PCseq<T> subSeqK) where T : struct, IElt<T>
    {
        var n = pcgs.G.Neutral();
        return subSeqK.X.All(g => fmsH(g).h.Equals(n));
    }

    public static bool IsPcgsSubGroup<T>(Pcgs<T> pcgs, PCseq<T> subSeqH, PCseq<T> subSeqK) where T : struct, IElt<T>
    {
        return IsPcgsSubGroup(pcgs, subSeqH, pcgs.FMembership(subSeqH), subSeqK);
    }

    public static bool IsPcgsFactor<T>(Pcgs<T> pcgs, int ord, PCseq<T> seqN, Func<T, (T h, int[] expVec)> fmsN, PCseq<T> seqK) 
        where T : struct, IElt<T>
    {
        var n = pcgs.G.Neutral();
        return ord == seqN.Order * seqK.Order && seqK.Elements(pcgs.G).Select(g => fmsN(g).h).Count(e => e.Equals(n)) == 1;
    }

    public static bool IsPcgsFactor<T>(Pcgs<T> pcgs, int ord, PCseq<T> seqN, PCseq<T> seqK) where T : struct, IElt<T>
    {
        return IsPcgsFactor(pcgs, ord, seqN, pcgs.FMembership(seqN), seqK);
    }

    public static Dictionary<PCseq<T>, PcgsSubgroups<T>> PcgsSubGroups<T>(Pcgs<T> pcgs) where T : struct, IElt<T>
    {
        var G = pcgs.G;
        var actPcgs = ByConjugatePcgs(pcgs);
        var reprs = Group.AllOrbitClasses(G, G.Select(e => pcgs.InducedPCseq([e])).Distinct().ToArray(), actPcgs)
            .Select(e => new PcgsSubgroups<T>(pcgs, e.Value.ToArray()))
            .ToDictionary(c => c.Representative, c => c);

        var all = reprs.Values.SelectMany(e => e.Conjugates).ToHashSet();
        var cycConjs = reprs.Where(e => e.Value.IsPGroup())
            .SelectMany(e => e.Value.Conjugates.ToDictionary(f => f, _ => e.Value)).ToDictionary();
        var sgsRem = reprs.Keys.ToHashSet();

        var cycRem = cycConjs.Keys.ToHashSet();
        while (sgsRem.Count != 0)
        {
            var (sgsTmp, cycTmp) = (sgsRem.ToArray(), cycRem.ToArray());
            sgsRem.Clear();
            cycRem.Clear();
            // Console.WriteLine($"sgsTmp:{sgsTmp.Length,-4} cycTmp:{cycTmp.Length,-4} all:{all.Count}");
            foreach (var (seqCyc, seqSub) in cycTmp.Grid2D(sgsTmp))
            {
                if (seqCyc.X.All(e => seqSub.X.Contains(e)) || seqSub.X.All(e => seqCyc.X.Contains(e)))
                    continue;

                var sg = pcgs.InducedPCseq(seqCyc.X.Concat(seqSub.X).ToArray());
                if (!all.Contains(sg))
                {
                    var conjs = reprs[sg] = new PcgsSubgroups<T>(pcgs, sg);
                    all.UnionWith(conjs.Conjugates);
                    sgsRem.Add(sg);
                    cycRem.UnionWith(cycConjs[seqCyc].Conjugates);
                }
            }
        }

        return reprs.OrderBy(e => e.Key.Order).ThenByDescending(e => e.Value.GroupType == GroupType.AbelianGroup).ToDictionary();
    }

    public static AllPcgsSubgroups<T> AllPcgsSubgroups<T>(this Pcgs<T> pcgs) where T : struct, IElt<T>
    {
        return new(PcgsSubGroups(pcgs).Values.ToArray());
    }

    public static PCseq<Coset<T>> PcgsQuo<T>(Pcgs<T> pcgs, PCseq<T> N) where T : struct, IElt<T>
    {
        var NG = N.GenerateGroup(pcgs.G, "N");
        var dSet = N.X.Select(xi => pcgs.Depth(xi).depth).ToHashSet();
        var R = pcgs.R.Where((_, i) => !dSet.Contains(i)).ToArray();
        var Z = pcgs.X.Where((_, i) => !dSet.Contains(i)).Select(z => new Coset<T>(pcgs.G, NG, z)).ToArray();
        return new(Z, R);
    }

    public static ConcreteGroup<Coset<T>> GeneratePcgs<T>(this PCseq<Coset<T>> Z) where T : struct, IElt<T>
    {
        var (G, N) = (Z.X[0].G, Z.X[0].H);
        var quo = new Quotient<T>(G, N, fill: false);
        return Z.GenerateGroup(quo, quo.Name);
    }

    public static (int i, T xi, int ei, int[] eis)[] SRelators<T>(Pcgs<T> pcgs) where T : struct, IElt<T>
    {
        var G = pcgs.G;
        var X = pcgs.X;
        var R = pcgs.R;
        return X.Length.SeqLazy().Select(i => R[i].SeqLazy(1)
                .Select(j => (i, xi: X[i], j, xi_j: G.Times(X[i], j)))
                .Select(e => (e.i, e.xi, e.j, seq: pcgs.ExpVec(e.xi_j)))
                .First(e => e.seq.Take(i + 1).All(f => f == 0)))
            .ToArray();
    }

    public static (int i, T xi, int j, T xj, int[] eis)[] RijRelators<T>(Pcgs<T> pcgs) where T : struct, IElt<T>
    {
        var G = pcgs.G;
        var X = pcgs.X;
        return X.Length.Range().Grid2D().Select(e => (i: e.t1, j: e.t2)).Where(e => e.j < e.i)
            .Select(e => (e.i, e.j, xj1_xi_xj: G.OpSeq(G.Invert(X[e.j]), X[e.i], X[e.j])))
            .Select(e => (e.i, e.j, e.xj1_xi_xj, seq: pcgs.ExpVec(e.xj1_xi_xj)))
            .Where(e => e.seq.Take(e.j + 1).All(f => f == 0))
            .Select(Rij => (Rij.i, X[Rij.i], Rij.j, X[Rij.j], Rij.seq))
            .ToArray();
    }

    public static (int i, T xi, int j, T xj, int[] eis)[] RjiRelators<T>(Pcgs<T> pcgs) where T : struct, IElt<T>
    {
        var G = pcgs.G;
        var X = pcgs.X;
        return X.Length.Range().Grid2D().Select(e => (i: e.t1, j: e.t2)).Where(e => e.j < e.i)
            .Select(e => (e.i, e.j, xj_xi_xj1: G.OpSeq(X[e.j], X[e.i], G.Invert(X[e.j]))))
            .Select(e => (e.i, e.j, xj1_xi_xj: e.xj_xi_xj1, seq: pcgs.ExpVec(e.xj_xi_xj1)))
            .Where(e => e.seq.Take(e.j + 1).All(f => f == 0))
            .Select(Rji => (Rji.i, X[Rji.i], Rji.j, X[Rji.j], Rji.seq))
            .ToArray();
    }

    public static Dictionary<(int i, int j), (int i, int p)[]> TableRelators<T>(Pcgs<T> pcgs) where T : struct, IElt<T>
    {
        var dicR = new Dictionary<(int i, int j), (int i, int p)[]>();
        foreach (var (i, _, ei, arr) in SRelators(pcgs))
            dicR[(i, i)] = arr.Select((e, k) => (k, e)).Where(e => e.e != 0).ToArray();

        foreach (var (i, _, j, _, arr) in RjiRelators(pcgs))
            dicR[(j, i)] = arr.Select((e, k) => (k, e)).Where(e => e.e != 0).ToArray();

        foreach (var (i, _, j, _, arr) in RijRelators(pcgs))
            dicR[(i, j)] = arr.Select((e, k) => (k, e)).Where(e => e.e != 0).ToArray();

        return dicR;
    }

    public static string Relators<T>(Pcgs<T> pcgs, bool leftRelators = false) where T : struct, IElt<T>
    {
        var dicR = TableRelators(pcgs);
        return Relators(pcgs, dicR, leftRelators);
    }

    public static string Relators<T>(Pcgs<T> pcgs, Dictionary<(int i, int j), (int i, int p)[]> dicR, bool leftRelators = false) 
        where T : struct, IElt<T>
    {
        var G = pcgs.G;
        var X = pcgs.X;
        var R = pcgs.R;

        string StrRels(Dictionary<int, string> Xis, int[] O, int[] seq)
        {
            var strRii = seq.Select((ei, i) => (ei, i))
                .Select(t => t.ei == 0 ? "" : t.ei == 1 ? Xis[t.i] : $"{Xis[t.i]}{IntExt.AmodPSigned(t.ei, O[t.i])}")
                .Glue();
            return string.IsNullOrEmpty(strRii) ? "" : $" = {strRii}";
        }

        string Conj(Dictionary<int, string> Xis, int i, int j, bool left)
        {
            var (a, b) = (Xis[i], Xis[j]);
            if (G.ElementsOrders[X[j]] == 2)
                return $"{b}{a}{b}";

            return left ? $"{b}-1{a}{b}" : $"{b}{a}{b}-1";
        }

        int[] Pows((int e, int p)[] pows)
        {
            var set = pows.ToDictionary(e => e.e, e => e.p);
            return pcgs.Dim.SeqLazy().Select(k => set.ContainsKey(k) ? set[k] : 0).ToArray();
        }

        var O = X.Select(xi => G.ElementsOrders[xi]).ToArray();
        var relators = new HashSet<string>(G.Order);
        var Xis = X.Length.SeqLazy().ToDictionary(i => i, i => $"{(char)('a' + i)}");
        var S = dicR.Where(e => e.Key.i == e.Key.j).Select(e => (e.Key.i, eis: Pows(e.Value)));
        var Rij = dicR.Where(e => e.Key.i > e.Key.j).Select(e => (e.Key.i, e.Key.j, eis: Pows(e.Value)));
        var Rji = dicR.Where(e => e.Key.i < e.Key.j).Select(e => (e.Key.i, e.Key.j, eis: Pows(e.Value)));
        relators.UnionWith(S.Select(e => $"{Xis[e.i]}{R[e.i]}{StrRels(Xis, O, e.eis)}"));

        if (leftRelators)
            relators.UnionWith(Rij.Select(e => $"{Conj(Xis, e.i, e.j, true)}{StrRels(Xis, O, e.eis)}"));

        relators.UnionWith(Rji.Select(e => $"{Conj(Xis, e.j, e.i, false)}{StrRels(Xis, O, e.eis)}"));

        return relators.Glue(", ").Replace("i", "t");
    }

    public static PcgsWG CreateWG<T>(Pcgs<T> pcgs) where T : struct, IElt<T>
    {
        var tableRelators = TableRelators(pcgs);
        var rels = Relators(pcgs, tableRelators);
        return new PcgsWG(pcgs.R, tableRelators, new(rels, pcgs.R));
    }
}