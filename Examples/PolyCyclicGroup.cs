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
            var fmsSub = pcgs.FMembership(sub);
            var table = G.Select(e => (e, fms: fmsSub(e)))
                .Select(e => (e.e, e.fms.h, e.fms.expVec))
                .Select(e => (e.e, e.h, e.expVec,
                    r: G.OpSeq(sub.X.Zip(e.expVec).Select(f => G.Times(f.First, f.Second)).Append(e.h))))
                .ToArray();
            var ker = table.Where(e => e.h.Equals(G.Neutral())).Select(e => e.e).Order().ToXArray();

            var digitsG = G.Max(xi => $"{xi}".Length);
            var digits = sub.XiRi.Select(e => $"{e.xi}^{e.ri}").Glue(" * ").Length + digitsG + 3;
            var fmt = $"{{0,-{digitsG}}} = {{1,-{digits}}} ?= {{2,-{digitsG}}}";
            table.Println(e => string.Format(fmt, e.e, ShowSift(pcgs.X, e.expVec, e.h), e.r),
                $"{sub} {{e in G, Sift(sub, e) = ()}} count:{ker.Count} equal sub: {expVec.Keys.ToHashSet().SetEquals(ker)}");

            if (table.Any(e => !e.e.Equals(e.r)) || ker.Count != sub.Order)
                throw new();

            Console.WriteLine();
        }
    }

    static void TestSubgroups(AllPcgsSubgroups<Word> allPcgsSubs, AllSubgroups<Word> allSubsOld)
    {
        var pcgs = allPcgsSubs.BasePcgs;
        var G = pcgs.G;
        var digits = allSubsOld.Max(c => c.FullName.Length);
        var fmt = $"{{0,-{digits}}} => {{1}}";
        var testReprs = allPcgsSubs.AllRepresentatives.ToDictionary(seq => seq,
            seq =>
            {
                var elts = seq.Elements(G);
                return allSubsOld.Single(c => c.Order == seq.Order && c.Equals(elts));
            });
        var testAll = allSubsOld.SelectMany(c => c.Conjugates.Select(s => pcgs.InducedPCseq(s))).ToHashSet()
            .SetEquals(allPcgsSubs.All);

        testReprs.Println(s => string.Format(fmt, s.Value, s.Key), $"Subgroups {allSubsOld.Infos}");
        if (!allSubsOld.Infos.Equals(allPcgsSubs.Infos) || !testAll)
        {
            allPcgsSubs.Println(e => $"{e} => {e.Conjugates.Count}", $"Subgroups {allPcgsSubs.Infos}");
            throw new();
        }

        var allSets = allPcgsSubs.All.ToDictionary(seq => seq, seq => seq.Elements(G));
        Console.WriteLine($"allSets:{allSets.Count}");
        if (allSets.Grid2D(allSets).Where(e => e.t1.Key.Order >= e.t2.Key.Order).Any(e =>
                PCGroup.IsPcgsSubGroup(pcgs, e.t1.Key, e.t2.Key) != e.t1.Value.IsSupersetOf(e.t2.Value)))
            throw new();
    }

    static void TestFactors(AllPcgsSubgroups<Word> allPcgsSubs, AllSubgroups<Word> allSubsOld)
    {
        var pcgs = allPcgsSubs.BasePcgs;
        var G = pcgs.G;
        var mapReprs = allPcgsSubs.AllRepresentatives.ToDictionary(seq => seq,
            seq =>
            {
                var elts = seq.Elements(G);
                return allSubsOld.Single(c => c.Order == seq.Order && c.Equals(elts));
            });
        var mapReprsRev = mapReprs.ToDictionary(e => e.Value, e => e.Key);
        var allProds1 = allSubsOld.DecomposeProducts(allSubsOld.ProperNonTrivialNormalSubgroups())
            .Select(e => (mapReprsRev[e.lhs], mapReprsRev[e.rhs], e.isDirectProduct))
            .ToHashSet();
        
        var allProds2 = allPcgsSubs.DecomposeProducts().ToHashSet();
        var allProds3 = allProds1.ToHashSet();
        allProds3.SymmetricExceptWith(allProds2);
        var d1 = mapReprs.Max(e => $"{e.Value}".Length);
        var d2 = allPcgsSubs.AllRepresentatives.Max(e => $"{e}".Length);
        var fmt = $"N:{{0,-{d1}}} {{1,-{d2}}} K:{{2,-{d1}}} {{3,-{d2}}} IsDirectProd:{{4}}";

        allProds2.OrderBy(e => e.Item1)
            .Println(e => string.Format(fmt, mapReprs[e.N], e.N, mapReprs[e.K], e.K, e.IsDirectProduct),
                $"allProds1:{allProds1.Count} allProds2:{allProds2.Count}");
        if (allProds3.Count != 0)
        {
            allProds3.Select(e => (e, e.Item1.Elements(G).Intersect(e.Item2.Elements(G)).ToXSet())).Println();
            throw new();
        }
    }

    static void TestSplit<T>(AllPcgsSubgroups<T> allPcgsSubs) where T : struct, IElt<T>
    {
        var pcgs = allPcgsSubs.BasePcgs;
        var backSeq = allPcgsSubs.PcgsBackwardSeq().ToList();
        backSeq.Select((seq, i) => $"{Enumerable.Repeat("    ", i).Glue()}{seq.n,-40} isDirectProd:{seq.isDirectProd} {pcgs.TypeGroup(seq.n)}")
            .Println("Backward Sequence");
        Console.WriteLine();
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
            Console.WriteLine($"Kseq IsPcgsFactor of Nseq:{PCGroup.IsPcgsFactor(pcgs, G.Order, Nseq, Kseq)}"); // True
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
            Console.WriteLine($"Kseq IsPcgsFactor of Nseq:{PCGroup.IsPcgsFactor(pcgs, G.Order, Nseq, Kseq)}"); // True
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
                var allPcgsSubs = pcgs.AllPcgsSubgroups();
                
                var allSubsOld = G.AllSubgroups();
                allSubsOld.Naming();
                TestSubgroups(allPcgsSubs, allSubsOld);
                TestFactors(allPcgsSubs, allSubsOld);
                
                TestSplit(allPcgsSubs);

                Console.WriteLine();
            }
        }

        GlobalStopWatch.Show();
    }

    public static void Example6PcgsBaseGroup()
    {
        var maxOrd = 24;
        for (int ord = 1; ord <= maxOrd; ord++)
        {
            foreach (var G in FG.AllGroupsOfOrder(ord).Where(g => g.GroupType == GroupType.NonAbelianGroup))
            {
                if (!Group.IsSoluble(G))
                    continue;
            
                var pcgs = PCGroup.PolyCyclicSerie(G).First();
                pcgs.Display(PCGroup.Relators(pcgs));
    
                var Pcgs = PCGroup.Create(pcgs);
                DisplayGroup.HeadElements(Pcgs);
                if (!G.IsIsomorphicTo(Pcgs))
                    throw new();
            
                var bg = Pcgs.PcgsBaseGroup;
                5.SeqLazy().Select(_ => IntExt.Rng.Next(3, 7).SeqLazy().Select(_ => IntExt.Rng.Next(bg.Dim)))
                    .Select(l => l.Select(e => (bg.X[e].xi[0], IntExt.Rng.Next(1, bg.R[e]))).Shuffle().ToArray())
                    .Select(l => StringExt.ReducedWordForm1(l))
                    .Distinct()
                    .ToDictionary(s => s, s => bg[s])
                    .Println("Word to PcgsElt");
            
                Console.WriteLine(Pcgs.Definition);
                Console.WriteLine();
            }
        }
    }
}