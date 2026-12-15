using System.Collections;
using System.Text;
using Craft;
using Craft.Craft;
using Examples;
using FastGoat.Commons;
using FastGoat.Structures;
using FastGoat.Structures.CartesianProduct;
using FastGoat.Structures.GenericGroup;
using FastGoat.Structures.Naming;
using FastGoat.Structures.Subgroups;
using FastGoat.Structures.VecSpace;
using FastGoat.UserGroup;
using FastGoat.UserGroup.DatabaseSmallGroups;
using FastGoat.UserGroup.EllCurve;
using FastGoat.UserGroup.Floats;
using FastGoat.UserGroup.GModuleN;
using FastGoat.UserGroup.Integers;
using FastGoat.UserGroup.Matrix;
using FastGoat.UserGroup.Perms;
using FastGoat.UserGroup.Polynoms;
using FastGoat.UserGroup.Words;
using FastGoat.UserGroup.Words.Tools;

//////////////////////////////////
//                              //
//    Work Table for crafting   //
//                              //
//////////////////////////////////

Console.WriteLine("Hello World");

Perm.Style = DisplayPerm.CyclesComma;

{
    var G = FG.WordGroup("D16 x: C2", "a2, b2, c8, aba = bc4, aca = c-1, bcb = c"); // Gap SmallGroup(32,42)

    var (c, b) = UGCraft.RegularAbelian(8, 2).Deconstruct();
    var C8C2 = Group.Generate("C8 x C2", c.Sn, c, b);
    DisplayGroup.HeadNames(C8C2);
    Console.WriteLine(new { c, b });

    var a = UGCraft.InnerAutMatrix(new() { [b] = b * c.Pow(4), [c] = c ^ -1 }).First(a => a.Order == 2);
    var G1 = GroupCraft.DirectProduct(C8C2, Group.Generate("C2", a.Sn, a));
    DisplayGroup.HeadOrdersGenerators(G1);
    GroupCraft.DisplayAreIsomorphic(G, G1);
}