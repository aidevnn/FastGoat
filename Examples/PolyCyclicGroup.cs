using FastGoat.Commons;
using FastGoat.Structures;
using FastGoat.Structures.GenericGroup;
using FastGoat.Structures.Subgroups;
using FastGoat.UserGroup;
using FastGoat.UserGroup.PCGroup;
using FastGoat.UserGroup.Words;

namespace Examples;

public static class PolyCyclicGroup
{
    static void TestRelators(Pcgs<Word> pcgs)
    {
        var G = pcgs.G;
        var G0 = FG.WordGroup($"{G.NameParenthesis()}[2]", PCGroup.Relators(pcgs));
        Console.WriteLine($"{G0}:{G0.Definition}");
        Console.WriteLine();

        if (!G.IsIsomorphicTo(G0))
        {
            DisplayGroup.HeadOrders(G);
            DisplayGroup.HeadOrders(G0);
            throw new();
        }
    }

    static string ShowSift<T>(T[] X, int[] E, T h) => $"({X.Zip(E).Select(f => $"{f.First}^{f.Second}").Glue(" * ")}) * {h}";

    static void TestSift(Pcgs<Word> pcgs)
    {
        var G = pcgs.G;
        var allSubs = G.AllSubgroups().AllRepresentatives.ToArray();
        G.ToDictionary(e => $"{e,-10}", e => pcgs.ExpVec(e).ToXArray()).Println("ExponentVectors");
        foreach (var sub in allSubs.Select(s => pcgs.InducedPCseq([..s.GetGenerators()])))
        {
            var expVec = sub.ExponentVectors(G);
            var sl = pcgs.LongForm(sub);
            var table = G.Select(e => (e, h: pcgs.Sift(sl.X, sl.R, e)))
                .Select(e => (e.e, e.h, pow: expVec[G.Op(e.e, G.Invert(e.h))]))
                .Select(e => (e.e, e.h, e.pow,
                    r: G.OpSeq(sub.X.Zip(e.pow).Select(f => G.Times(f.First, f.Second)).Append(e.h))))
                .ToArray();
            var ker = table.Where(e => e.h.Equals(G.Neutral())).Select(e => e.e).Order().ToXArray();

            var digitsG = G.Max(xi => $"{xi}".Length);
            var digits = sub.XiRi.Select(e => $"{e.xi}^{e.ri}").Glue(" * ").Length + digitsG + 3;
            var fmt = $"{{0,-{digitsG}}} = {{1,-{digits}}} ?= {{2,-{digitsG}}}";
            table.Println(e => string.Format(fmt, e.e, ShowSift(pcgs.X, e.pow, e.h), e.r),
                $"{sub} {{e in G, Sift(sub, e) = ()}} count:{ker.Count} equal sub: {expVec.Keys.ToHashSet().SetEquals(ker)}");

            if (table.Any(e => !e.e.Equals(e.r)) || ker.Count != sub.Order)
                throw new();

            Console.WriteLine();
        }
    }

    static void TestSubgroups(Pcgs<Word> pcgs, Dictionary<PCseq<Word>, PcgsSubgroups<Word>> allPcgsSubs,
        AllSubgroups<Word> allSubsOld)
    {
        var G = pcgs.G;
        var digits = allSubsOld.Max(c => c.FullName.Length);
        var fmt = $"{{0,-{digits}}} => {{1}}";
        var testReprs = allPcgsSubs.Keys.ToDictionary(seq => seq,
            seq =>
            {
                var elts = seq.Elements(G);
                return allSubsOld.Single(c => c.Order == seq.Order && c.Equals(elts));
            });
        var testAll = allSubsOld.SelectMany(c => c.Conjugates.Select(s => pcgs.InducedPCseq(s))).ToHashSet()
            .SetEquals(allPcgsSubs.Values.SelectMany(c => c.Conjugates).ToHashSet());

        testReprs.Println(s => string.Format(fmt, s.Value, s.Key), $"Subgroups Test:{testAll} {allSubsOld.Infos}");
        if (!testAll)
        {
            allPcgsSubs.OrderBy(e => e.Key).Println(e => $"{e.Key} => {e.Value.Conjugates.Count}", "Problem");
            throw new();
        }

        var allSets = allPcgsSubs.SelectMany(c => c.Value.Conjugates).ToDictionary(seq => seq, seq => seq.Elements(G));
        Console.WriteLine($"allSets:{allSets.Count}");
        if (allSets.Grid2D(allSets).Where(e => e.t1.Key.Order >= e.t2.Key.Order).Any(e =>
                PCGroup.IsPcgsSubGroup(pcgs, pcgs.LongForm(e.t1.Key), e.t2.Key) != e.t1.Value.IsSupersetOf(e.t2.Value)))
            throw new();
    }

    static void TestFactors(Pcgs<Word> pcgs, Dictionary<PCseq<Word>, PcgsSubgroups<Word>> allPcgsSubs,
        AllSubgroups<Word> allSubsOld)
    {
        var G = pcgs.G;
        var mapReprs = allPcgsSubs.Keys.ToDictionary(seq => seq,
            seq =>
            {
                var elts = seq.Elements(G);
                return allSubsOld.Single(c => c.Order == seq.Order && c.Equals(elts));
            });
        var mapReprsRev = mapReprs.ToDictionary(e => e.Value, e => e.Key);
        var allProds1 = allSubsOld.DecomposeProducts(allSubsOld.ProperNonTrivialNormalSubgroups())
            .Select(e => (mapReprsRev[e.lhs], mapReprsRev[e.rhs]))
            .ToHashSet();
        var ord1 = pcgs.Order;
        var allProds2a = allPcgsSubs.Where(e => !e.Key.IsTrivial && e.Value.IsProperNormal).Select(e => e.Key)
            .SelectMany(n =>
            {
                var nl = pcgs.LongForm(n);
                return allPcgsSubs.Where(c => c.Value.IsProperNormal && n.Order <= c.Value.Order).Select(c => c.Key)
                    .Where(k => PCGroup.IsPcgsFactor(pcgs, ord1, nl, k)).Select(k => (n, k));
            });
        var allProds2b = allPcgsSubs.Where(e => !e.Key.IsTrivial && e.Value.IsProperNormal).Select(e => e.Key)
            .SelectMany(n =>
            {
                var nl = pcgs.LongForm(n);
                return allPcgsSubs.Where(c => !c.Value.IsNormal).Select(c => c.Key)
                    .Where(k => PCGroup.IsPcgsFactor(pcgs, ord1, nl, k)).Select(k => (n, k));
            });
        var allProds2 = allProds2a.Concat(allProds2b).ToHashSet();
        var allProds3 = allProds1.ToHashSet();
        allProds3.SymmetricExceptWith(allProds2);
        allProds2.OrderBy(e => e.Item1)
            .Println(e => $"N:{mapReprs[e.n]} K:{mapReprs[e.k]} N:{e.n} K:{e.k}",
                $"allProds1:{allProds1.Count} allProds2:{allProds2.Count}");
        if (allProds3.Count != 0)
        {
            allProds3.Select(e => (e, e.Item1.Elements(G).Intersect(e.Item2.Elements(G)).ToXSet())).Println();
            throw new();
        }
    }

    static (Pcgs<T> pcseq, List<(PCseq<T> n, bool isDirectProd)>) TestSplit<T>(Pcgs<T> pcgs) where T : struct, IElt<T>
    {
        var backSeq = PCGroup.PcgsBackwardSeq(pcgs, PCGroup.PcgsAllSubGroups(pcgs)).ToList();
        backSeq.Select((xr, i) => $"{Enumerable.Repeat("    ", i).Glue()}{xr.n,-40} isDirectProd:{xr.isDirectProd}")
            .Println("Backward Sequence");
        Console.WriteLine();
        return (pcgs, backSeq);
    }

    public static void Example1DihedralAndDicyclic()
    {
        for (int n = 2; n < 15; n++)
        {
            var D2n = FG.DihedralWg(n);
            Console.WriteLine($"-------------------- {D2n,-6} --------------------");
            var pcgsD2nSimpleCycles = PCGroup.PolyCyclicSerie(D2n, PcgsType.SimpleCycle).First();
            pcgsD2nSimpleCycles.Display($"{pcgsD2nSimpleCycles}");
            var pcgsD2nConsistant = PCGroup.PolyCyclicSerie(D2n, PcgsType.AnyCycle).First(pcgs => pcgs.IsSplit);
            pcgsD2nConsistant.Display($"{pcgsD2nConsistant}");

            var Dicn = FG.DiCyclic(n);
            Console.WriteLine($"-------------------- {Dicn,-6} --------------------");
            var pcgsDicnSimpleCycles = PCGroup.PolyCyclicSerie(Dicn, PcgsType.SimpleCycle).First();
            pcgsDicnSimpleCycles.Display($"{pcgsDicnSimpleCycles}");
            var pcgsDicn = PCGroup.PolyCyclicSerie(Dicn, PcgsType.AnyCycle)
                .FirstOrDefault(pcgs => pcgs.IsSplit, pcgsDicnSimpleCycles);
            pcgsDicn.Display($"{pcgsDicn}");
        }
    }


    public static void Example2RelatorsAndSifting()
    {
        var ordMax = 24;
        GlobalStopWatch.Restart();
        for (int ord = 1; ord <= ordMax; ord++)
        {
            if (ord == 64)
                continue;

            foreach (var G in FG.AllGroupsOfOrder(ord).Where(g => g.GroupType == GroupType.NonAbelianGroup))
            {
                if (!Group.IsSoluble(G))
                    continue;

                Console.WriteLine($"-------------------------------------------------- {G.ShortName}");
                var pcgs = PCGroup.PolyCyclicSerie(G).First();
                pcgs.Display($"{G}:{G.Definition}");
                TestRelators(pcgs);
                TestSift(pcgs);
            }
        }
    }

    public static void Example3InducedSubgroups()
    {
        var G = FG.MetaCyclicSdpWg(6, 6, 5);
        var pcgs = PCGroup.PolyCyclicSerie(G).First();
        pcgs.Display($"{pcgs}");
        // M(6x:6)5 > N[18] > N[9] > N[3] > N[1]
        // K[2] = M(6x:6)5/N[18]    gen = b3(N[18])
        // K[2] =    N[18]/N[9]     gen = a3(N[9])
        // K[3] =     N[9]/N[3]     gen = b2(N[3])
        // K[3] =     N[3]/N[1]     gen = a2(N[1])

        {
            var Nseq = pcgs.InducedPCseq([G["a3"], G["b2"]]);
            var Kseq = PCGroup.PcgsQuo(pcgs, Nseq);
            Console.WriteLine($"Nseq:{Nseq}");
            Console.WriteLine($"Kseq:{Kseq}");
            // Nseq:[6]< X:[a3, b2] R:[2, 3] >
            // Kseq:[6]< X:[b3(N), a2(N)] R:[2, 3] >

            var N = Kseq.X[0].H;
            var K = Kseq.GeneratePcgs();
            DisplayGroup.HeadOrders(N); // N ~ C6
            DisplayGroup.HeadCosets(K); // K ~ S3, and G = C6 x S3
        }

        {
            var Nseq = pcgs.InducedPCseq([G["a2"]]);
            var Kseq = PCGroup.PcgsQuo(pcgs, Nseq);
            Console.WriteLine($"Nseq:{Nseq}");
            Console.WriteLine($"Kseq:{Kseq}");
            // Nseq:[3]< X:[a2] R:[3] >
            // Kseq:[12]< X:[b3(N), a3(N), b2(N)] R:[2, 2, 3] >

            var N = Kseq.X[0].H;
            var K = Kseq.GeneratePcgs();
            DisplayGroup.HeadOrders(N); // N ~ C3
            DisplayGroup.HeadCosets(K); // K ~ D12, and G = C3 x: D12
        }
    }

    public static void Example4Orbits()
    {
        var G = FG.MetaCyclicSdpWg(6, 6, 5);
        var pcgs = PCGroup.PolyCyclicSerie(G).First();
        pcgs.Display($"{pcgs}");

        var actPcgs = PCGroup.ByConjugatePcgs(pcgs);

        {
            var Nseq = pcgs.InducedPCseq([G["a3"], G["b2"]]);
            Group.Orbits([..G.GetGenerators()], actPcgs, Nseq).Println($"Orbits Nseq:{Nseq}");
            // Orbits Nseq:[6]< X:[a3, b2] R:[2, 3] >
            // [6]< X:[a3, b2] R:[2, 3] >

            var Kseq = pcgs.InducedPCseq([G["a2"], G["b3"]]);
            Group.Orbits([..G.GetGenerators()], actPcgs, Kseq).Println($"Orbits Kseq:{Kseq}");
            // Orbits Kseq:[6]< X:[b3, a2] R:[2, 3] >
            // [6]< X:[b3, a2] R:[2, 3] >

            Console.WriteLine();
        }

        {
            var Nseq = pcgs.InducedPCseq([G["a2"]]);
            Group.Orbits([..G.GetGenerators()], actPcgs, Nseq).Println($"Orbits Nseq:{Nseq}");
            // Orbits Nseq:[3]< X:[a2] R:[3] >
            // [3]< X:[a2] R:[3] >

            var Kseq = pcgs.InducedPCseq([G["b3"], G["a3"], G["b2"]]);
            Group.Orbits([..G.GetGenerators()], actPcgs, Kseq).Println($"Orbits Kseq:{Kseq}"); // 3 orbits
            // Orbits Kseq:[12]< X:[b3, a3, b2] R:[2, 2, 3] >
            // [12]< X:[b3, a3, b2] R:[2, 2, 3] >
            // [12]< X:[a2b3, a3, b2] R:[2, 2, 3] >
            // [12]< X:[ba2b2, a3, b2] R:[2, 2, 3] >

            Console.WriteLine();
            Console.WriteLine(
                $"Kseq IsPcgsFactor of Nseq:{PCGroup.IsPcgsFactor(pcgs, G.Order, pcgs.LongForm(Nseq), Kseq)}"); // True
        }
    }
    
    public static void Example5SubGroups()
    {
        var ordMax = 24;
        GlobalStopWatch.Restart();
        for (int ord = 1; ord <= ordMax; ord++)
        {
            if (ord == 64)
                continue;

            foreach (var G in FG.AllGroupsOfOrder(ord).Where(g => g.GroupType == GroupType.NonAbelianGroup))
            {
                if (!Group.IsSoluble(G))
                    continue;

                Console.WriteLine($"-------------------------------------------------- {G.ShortName}");
                var pcgs = PCGroup.PolyCyclicSerie(G).First();
                Console.WriteLine($"{G}:{G.Definition}");
                pcgs.Display();
                var allPcgsSubs = PCGroup.PcgsAllSubGroups(pcgs);
                var allSubsOld = G.AllSubgroups();
                allSubsOld.Naming();

                TestSubgroups(pcgs, allPcgsSubs, allSubsOld);
                TestFactors(pcgs, allPcgsSubs, allSubsOld);
                TestSplit(pcgs);

                Console.WriteLine();
            }
        }

        GlobalStopWatch.Show();
    }
}