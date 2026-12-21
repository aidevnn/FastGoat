using FastGoat.Commons;
using FastGoat.Structures;

namespace FastGoat.UserGroup.PCGroup;

public struct PcgsSubgroups<T> : IElt<PcgsSubgroups<T>> where T : struct, IElt<T>
{
    public Pcgs<T> BasePcgs { get; }
    public PCseq<T> Parent { get; }
    public List<PCseq<T>> Conjugates { get; }
    public PCseq<T> Representative { get; }
    public int Index { get; }
    public int Order { get; }
    public Dictionary<int, int> Factors { get; }

    public PcgsSubgroups(Pcgs<T> basePcgs, PCseq<T> parent, PCseq<T> subGroup)
    {
        BasePcgs = basePcgs;
        Parent = parent;

        var act = Group.ByConjugate(BasePcgs.G);
        var actPcgs = PCGroup.ByConjugatePcgs(basePcgs);
        Conjugates = Group.Orbits([..basePcgs.G.GetGenerators()], actPcgs, subGroup).ToList();
        Representative = Conjugates[0];
        GroupType = Representative.X.Grid2D().All(e => act(e.t1, e.t2).Equals(e.t2))
            ? GroupType.AbelianGroup
            : GroupType.NonAbelianGroup;
        Order = Representative.Order;
        Index = parent.Order / Order;
        Hash = (Parent.Hash, Order, Index).GetHashCode();
        if (Order == 1)
            Factors = new() { [1] = 1 };
        else
            Factors = IntExt.PrimesDec(Order);
    }

    public PcgsSubgroups(Pcgs<T> basePcgs, PCseq<T> parent, PCseq<T>[] subGroup)
    {
        BasePcgs = basePcgs;
        Parent = parent;

        var act = Group.ByConjugate(BasePcgs.G);
        Conjugates = subGroup.ToList();
        Representative = Conjugates[0];
        GroupType = Representative.X.Grid2D().All(e => act(e.t1, e.t2).Equals(e.t2))
            ? GroupType.AbelianGroup
            : GroupType.NonAbelianGroup;
        Order = Representative.Order;
        Index = parent.Order / Order;
        Hash = (Parent.Hash, Order, Index).GetHashCode();
        if (Order == 1)
            Factors = new() { [1] = 1 };
        else
            Factors = IntExt.PrimesDec(Order);
    }


    public PcgsSubgroups(Pcgs<T> basePcgs) : this(basePcgs, basePcgs.Seq)
    {
        
    }

    public PcgsSubgroups(Pcgs<T> basePcgs, PCseq<T> subGroup) : this(basePcgs, basePcgs.Seq, subGroup)
    {
    }

    public PcgsSubgroups(Pcgs<T> basePcgs, PCseq<T>[] subGroup) : this(basePcgs, basePcgs.Seq, subGroup)
    {
    }

    public bool IsPGroup() => Order != 1 && Factors.Count == 1;
    public bool IsPCycle() => Order != 1 && Factors.Count == 1 && Factors.First().Value == 1;

    public bool IsPSylow(int p)
    {
        if (!IsPGroup() || !Factors.ContainsKey(p))
            return false;
        var quo = Parent.Order / Order;
        return quo % p != 0;
    }

    public bool IsSylow()
    {
        if (!IsPGroup())
            return false;

        return IsPSylow(Factors.Keys.First());
    }

    public bool Contains(PCseq<T> g) => Conjugates.Any(e => e.Equals(g));

    public bool SubSetOf(PCseq<T> g)
    {
        var pcgs = BasePcgs;
        return Conjugates.All(e => PCGroup.IsPcgsSubGroup(pcgs, g, e));
    }

    public GroupType GroupType { get; }
    public int Size => Conjugates.Count;
    public (int, int, GroupType) OST => (Order, Size, GroupType);
    public bool IsNormal => Size == 1;
    public bool IsProper => Index != 1;
    public bool IsTrivial => Order == 1;
    public bool IsProperNormal => IsNormal && IsProper;

    public bool IsProperSubClassOf(PCseq<T> other)
    {
        var pcgs = BasePcgs;
        var fmsOther = pcgs.FMembership(other);
        return Order < other.Order && Conjugates.Any(cj => PCGroup.IsPcgsSubGroup(pcgs, other, fmsOther, cj));
    }

    public bool IsProperSubClassOf(PcgsSubgroups<T> other) => IsProperSubClassOf(other.Representative);

    public bool IsProperSuperClassOf(PCseq<T> other)
    {
        var pcgs = BasePcgs;
        return Order > other.Order && Conjugates.Any(cj => PCGroup.IsPcgsSubGroup(pcgs, cj, other));
    }

    public bool IsProperSuperClassOf(PcgsSubgroups<T> other) => IsProperSuperClassOf(other.Representative);

    public bool IsSubClassOf(PCseq<T> other)
    {
        var pcgs = BasePcgs;
        var fmsOther = pcgs.FMembership(other);
        return Order <= other.Order && Conjugates.Any(cj => PCGroup.IsPcgsSubGroup(pcgs, other, fmsOther, cj));
    }

    public bool IsSubClassOf(PcgsSubgroups<T> other) => IsSubClassOf(other.Representative);
    
    public bool IsSuperClassOf(PCseq<T> other)
    {
        var pcgs = BasePcgs;
        return Order >= other.Order && Conjugates.Any(cj => PCGroup.IsPcgsSubGroup(pcgs, cj, other));
    }

    public bool IsSuperClassOf(PcgsSubgroups<T> other) => IsSuperClassOf(other.Representative);

    public bool Equals(PcgsSubgroups<T> other) => Hash == other.Hash &&
                                                  Parent.Equals(other.Parent) && 
                                                  Conjugates.Any(e => e.Equals(other.Representative));

    public int CompareTo(PcgsSubgroups<T> other) => OST.CompareTo(other.OST);

    public int Hash { get; }

    public override int GetHashCode() => Hash;
    public override string ToString() => $"{Representative}";
}