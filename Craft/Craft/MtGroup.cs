using System.Collections;
using FastGoat.Commons;
using FastGoat.Structures;
using FastGoat.Structures.GenericGroup;
using FastGoat.UserGroup;
using FastGoat.UserGroup.Integers;

namespace Craft.Craft;

public readonly struct MtGroup : IGroup<MtElt>
{
    public int M { get; }
    public int N { get; }
    public int R { get; }
    public (int M, int N, int R) MNR => (M, N, R);

    public MtGroup(int m, int n, int r)
    {
        (M, N, R) = (m, n, r);
        Hash = (m, n, r).GetHashCode();
        Name = FG.MetaCyclicName(m, n, r);
    }

    public IEnumerator<MtElt> GetEnumerator() => GetElements().GetEnumerator();

    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }

    public bool Equals(IGroup<MtElt>? other) => other?.Hash == Hash;

    public int Hash { get; }
    public string Name { get; }

    public MtElt this[params ValueType[] us] =>
        new(IntExt.AmodP(Convert.ToInt32(us[0]), M), IntExt.AmodP(Convert.ToInt32(us[1]), N));

    public IEnumerable<MtElt> GetElements() => M.Range().Grid2D(N.Range()).Select(e => new MtElt(e.t1, e.t2));

    public IEnumerable<MtElt> GetGenerators()
    {
        yield return new(1, 0);
        yield return new(0, 1);
    }

    public MtElt Neutral() => new();

    public MtElt Invert(MtElt e)
    {
        ZnInt r = new ZnInt(M, R);
        var i = (-e.I) * r.Pow(-e.J);
        ZnInt j = new(N, -e.J);
        return new(i.K, j.K);
    }

    public MtElt Op(MtElt e1, MtElt e2)
    {
        ZnInt r = new(M, R);
        var i = e1.I + e2.I * r.Pow(e1.J);
        ZnInt j = new(N, e1.J + e2.J);
        return new(i.K, j.K);
    }

    public override int GetHashCode() => Hash;
    public override string ToString() => Name;
    public static ConcreteGroup<MtElt> Create(int m, int n, int r) => Group.Create(new MtGroup(m, n, r));
}