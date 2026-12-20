using System.Text;
using Craft;
using Craft.Craft;
using Examples;
using FastGoat.Commons;
using FastGoat.Structures;
using FastGoat.Structures.CartesianProduct;
using FastGoat.Structures.GenericGroup;
using FastGoat.Structures.Naming;
using FastGoat.UserGroup;
using FastGoat.UserGroup.DatabaseSmallGroups;
using FastGoat.UserGroup.EllCurve;
using FastGoat.UserGroup.Floats;
using FastGoat.UserGroup.GModuleN;
using FastGoat.UserGroup.Integers;
using FastGoat.UserGroup.Matrix;
using FastGoat.UserGroup.PCGroup;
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
    var maxOrd = 32;
    for (int ord = 1; ord <= maxOrd; ord++)
    {
        if (ord == 64)
            continue;
        foreach (var G in FG.AllGroupsOfOrder(ord).Where(g => g.GroupType == GroupType.NonAbelianGroup))
        {
            if (!Group.IsSoluble(G))
                continue;
            
            var pcgs = PCGroup.PolyCyclicSerie(G).First();
            pcgs.Display(PCGroup.Relators(pcgs));
    
            var pcgs2 = new PCGS(pcgs.R, PCGroup.TableRelators(pcgs));
            var Pcgs = Group.Create(pcgs2);
            DisplayGroup.HeadElements(Pcgs);
            if (!GroupCraft.AreIsomorphic(G, Pcgs))
                throw new();

            Console.WriteLine();
        }
    }
}