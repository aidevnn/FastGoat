using System.Collections;
using FastGoat.Commons;
using FastGoat.Structures;
using FastGoat.Structures.Subgroups;

namespace FastGoat.UserGroup.PCGroup;

public readonly struct AllPcgsSubgroups<T> : IEnumerable<PcgsSubgroups<T>> where T : struct, IElt<T>
{
    public PcgsSubgroups<T>[] AllSubgroupConjugates { get; }
    public PCseq<T> Parent => AllSubgroupConjugates[0].Parent;
    public Pcgs<T> BasePcgs => AllSubgroupConjugates[0].BasePcgs;
    public PcgsSubgroups<T> ParentClass => AllSubgroupConjugates.Last();
    public PcgsSubgroups<T> TrivialClass => AllSubgroupConjugates.First();
    public Dictionary<int, int> Factors => ParentClass.Factors;
    public int Order => BasePcgs.Order;
    public SubGroupsInfos Infos { get;}
    private Dictionary<PCseq<T>, PcgsSubgroups<T>> Table { get; }
    
    public AllPcgsSubgroups(PcgsSubgroups<T>[] allSubgroupConjugates)
    {
        AllSubgroupConjugates = allSubgroupConjugates.Order().ToArray();
        var conjs = AllSubgroupConjugates.Length;
        var subs = AllSubgroupConjugates.Sum(sc => sc.Size);
        var norms = AllSubgroupConjugates.Count(sc => sc.IsNormal);
        Infos = new(subs, conjs, norms);
        Table = allSubgroupConjugates.SelectMany(e => e.Conjugates.ToDictionary(f => f, _ => e)).ToDictionary();
    }

    public IEnumerator<PcgsSubgroups<T>> GetEnumerator() => AllSubgroupConjugates.AsEnumerable().GetEnumerator();

    IEnumerator IEnumerable.GetEnumerator() => GetEnumerator();
    
    public bool IsSimple() => Infos.AllNorms == 2;

    public bool IsSylow() => Factors.Count == 1;

    public Dictionary<int, PcgsSubgroups<T>[]> AllSylows()
    {
        var allConjs = AllSubgroupConjugates;
        return Factors.Select(e => e.Key.Pow(e.Value))
            .ToDictionary(q => q, q => allConjs.Where(cj => cj.Order == q).ToArray());
    }
    
    public List<(int p, int q, PcgsSubgroups<T>)> AllPGroups()
    {
        return AllSubgroupConjugates.Where(cj => cj.IsPGroup())
            .Select(cj => (cj.Factors.First().Key, cj.Order, cj))
            .ToList();
    }
    
    public PcgsSubgroups<T>[] ProperNonTrivialNormalSubgroups()
    {
        return AllSubgroupConjugates.Where(cj => cj.IsProperNormal && !cj.IsTrivial)
            .OrderBy(e => e.Order)
            .ThenByDescending(e => e.GroupType == GroupType.AbelianGroup)
            .ToArray();
    }

    public AllPcgsSubgroups<T> PcgsRestriction(PCseq<T> top)
    {
        var pcgs = BasePcgs;
        var fmsTop = pcgs.FMembership(top);
        var resSubgroups = AllSubgroupConjugates.Where(e => e.IsSubClassOf(top))
            .Select(e =>
            {
                var subs = e.Conjugates.Where(f => PCGroup.IsPcgsSubGroup(pcgs, top, fmsTop, f)).ToArray();
                return new PcgsSubgroups<T>(pcgs, top,subs);
            })
            .ToArray();
        
        return new(resSubgroups);
    }

    public IEnumerable<(PCseq<T> n, bool isDirectProd)> PcgsBackwardSeq()
    {
        var pcgs = BasePcgs;
        var allSubs = AllSubgroupConjugates;
        var maxOrd = Order;

        var allProperNorms = ProperNonTrivialNormalSubgroups();
        
        var (N, K) = allProperNorms
            .Select(N =>
            {
                var (ord, Nrep, fmsN) = (maxOrd, N.Representative, pcgs.FMembership(N.Representative));
                return (N, K: allSubs.Where(k => k.Order * N.Order == ord)
                    .FirstOrDefault(k => PCGroup.IsPcgsFactor(pcgs, ord, Nrep, fmsN, k.Representative), N));
            })
            .FirstOrDefault(e => !e.N.Equals(e.K), (N: ParentClass, K: TrivialClass));

        yield return (N.Representative, K.IsNormal);

        if (!N.Equals(ParentClass))
        {
            foreach (var (n1, k1) in PcgsRestriction(K.Representative).PcgsBackwardSeq())
                yield return (n1, k1);
        }
    }

    public PcgsSubgroups<T>[] MaximalSubgroups(PcgsSubgroups<T> top)
    {
        var allMax = new HashSet<PcgsSubgroups<T>>();
        foreach (var h in AllSubgroupConjugates.Where(cj => cj.IsProperSubClassOf(top)))
        {
            allMax.RemoveWhere(h0 => h0.IsProperSubClassOf(h));
            if (allMax.All(h0 => !h.IsProperSubClassOf(h0)))
                allMax.Add(h);
        }

        return allMax.Order().ToArray();
    }

    public PcgsSubgroups<T>[] MaximalSubgroups() => MaximalSubgroups(ParentClass);

    public PcgsSubgroups<T>[] MaximalNormalSubgroups(PcgsSubgroups<T> top)
    {
        var allMax = new HashSet<PcgsSubgroups<T>>();
        foreach (var h in AllSubgroupConjugates.Where(cj => cj.IsNormal && cj.IsProperSubClassOf(top)))
        {
            allMax.RemoveWhere(h0 => h0.IsProperSubClassOf(h));
            if (allMax.All(h0 => !h.IsProperSubClassOf(h0)))
                allMax.Add(h);
        }

        return allMax.Order().ToArray();
    }

    public PcgsSubgroups<T>[] MaximalNormalSubgroups() => MaximalNormalSubgroups(ParentClass);
    
    public List<PcgsSubgroups<T>>[] MaximalSubgroupSeries()
    {
        var all = new List<List<PcgsSubgroups<T>>>([new([ParentClass])]);
        var sz = 0;
        while (all.Sum(s => s.Count) != sz)
        {
            sz = all.Sum(s => s.Count);
            var tmp = all.ToList();
            all.Clear();
            foreach (var serie in tmp)
            {
                var last = serie.Last();
                if (last.Order == 1)
                {
                    all.Add(serie);
                    continue;
                }

                foreach (var m in MaximalSubgroups(last))
                    all.Add(serie.Append(m).ToList());
            }
        }

        return all.OrderBy(s => s.Count).ToArray();
    }

    public IEnumerable<(PCseq<T> N, PCseq<T> K, bool IsDirectProduct)> DecomposeProducts()
    {
        var pcgs = BasePcgs;
        var ord1 = Order;
        var allSubgroups = AllSubgroupConjugates;
        var directProds = allSubgroups.Where(e => !e.IsTrivial && e.IsProperNormal).Select(n => n.Representative)
            .SelectMany(n =>
            {
                var fmsN = pcgs.FMembership(n);
                return allSubgroups.Where(c => c.IsProperNormal && n.Order <= c.Order).Select(k => k.Representative)
                    .Where(k => PCGroup.IsPcgsFactor(pcgs, ord1, n, fmsN, k)).Select(k => (n, k, true));
            });
        var semiDirectProd = allSubgroups.Where(e => !e.IsTrivial && e.IsProperNormal).Select(n => n.Representative)
            .SelectMany(n =>
            {
                var fmsN = pcgs.FMembership(n);
                return allSubgroups.Where(c => !c.IsNormal).Select(k => k.Representative)
                    .Where(k => PCGroup.IsPcgsFactor(pcgs, ord1, n, fmsN, k)).Select(k => (n, k, false));
            });

        return directProds.Concat(semiDirectProd);
    }

    public IEnumerable<PCseq<T>> All => AllSubgroupConjugates.SelectMany(sc => sc.Conjugates);
    public IEnumerable<PCseq<T>> AllRepresentatives => AllSubgroupConjugates.Select(sc => sc.Representative);

    public PcgsSubgroups<T> this[PCseq<T> seq] => Table[seq];
}