using FastGoat.Commons;
using FastGoat.Structures;

namespace FastGoat.UserGroup.Words;

public struct Word : IElt<Word>
{
    private string _word;
    public WordGroupBase WGroup { get; }
    public string Get() => _word;

    public Word(WordGroupBase wg)
    {
        WGroup = wg;
        _word = "";
        Hash = (_word, wg).GetHashCode();
    }

    public Word(WordGroupBase wg, IEnumerable<char> letters)
    {
        WGroup = wg;
        _word = letters.Glue();
        Hash = (_word, wg).GetHashCode();
    }

    public bool Equals(Word other) => Hash == other.Hash;

    public int CompareTo(Word other)
    {
        var compLength = _word.Length.CompareTo(other._word.Length);
        if (compLength != 0)
            return compLength;

        return string.Compare(_word, other._word, StringComparison.CurrentCulture);
    }

    public int Hash { get; }
    public override int GetHashCode() => Hash;

    public override string ToString()
    {
        return _word.Length == 0 ? "()" : StringExt.ReducedWordForm1(_word.Glue());
    }
}