// The editor of one formula: its tree, the cursor, undo, and what each key does. See mathfield.h
#include "document/mathfield.h"
#include "language/expression.h"

#include <algorithm>
#include <cstring>

using Type = MathItem::Type;
using ItemPtr = std::unique_ptr<MathItem>;

namespace {

bool isLetter(char c) { return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z'); }
bool isDigit(char c) { return c >= '0' && c <= '9'; }

// Names that LaTeX has. The others need \operatorname
const std::vector<std::string> LATEX_WORDS = {"sin", "cos", "tan", "sec", "csc", "cot", "arcsin", "arccos", "arctan", "sinh", "cosh", "tanh",
                                              "exp", "ln", "log", "min", "max", "arg"};
const std::vector<std::string> BIG = {"sum", "prod", "int", "stem", "lim", "iint", "iiint", "oint", "oiint"};
// asin(x) is arcsin(x) in a text, but in the editor it is a sin(x), as in Desmos
const std::vector<std::string> SHORT = {"asin", "acos", "atan", "asinh", "acosh", "atanh"};

bool contains(const std::vector<std::string>& list, const std::string& s) { return std::find(list.begin(), list.end(), s) != list.end(); }

ItemPtr make(Type type, const std::string& text = "") {
    auto item = std::make_unique<MathItem>();
    item->type = type;
    item->text = text;
    return item;
}
MathBlock& part(MathItem& item, int i) {
    if (!item.parts[i]) {
        item.parts[i] = std::make_unique<MathBlock>();
        item.parts[i]->parent = &item;
    }
    return *item.parts[i];
}
MathItem* insertAt(MathBlock& block, int at, ItemPtr item) {
    item->block = &block;
    return block.items.insert(block.items.begin() + at, std::move(item))->get();
}
MathItem* append(MathBlock& block, ItemPtr item) { return insertAt(block, (int)block.items.size(), std::move(item)); }
void moveItems(MathBlock& from, int first, int last, MathBlock& to, int at) {
    std::vector<ItemPtr> moved;
    for (int i = first; i < last; i++) moved.push_back(std::move(from.items[i]));
    from.items.erase(from.items.begin() + first, from.items.begin() + last);
    for (ItemPtr& item : moved) insertAt(to, at++, std::move(item));
}
int size(const MathBlock& b) { return (int)b.items.size(); }
MathBlock& cell(MathItem& matrix, int at) {                    // a new one
    auto block = std::make_unique<MathBlock>();
    block->parent = &matrix;
    return **matrix.cells.insert(matrix.cells.begin() + at, std::move(block));
}
int cellOf(const MathBlock& b) {                               // its position in a matrix, or -1
    if (!b.parent || b.parent->type != Type::Matrix) return -1;
    for (size_t i = 0; i < b.parent->cells.size(); i++) if (b.parent->cells[i].get() == &b) return (int)i;
    return -1;
}
int position(const MathItem& item) {
    for (int i = 0; i < size(*item.block); i++) if (item.block->items[i].get() == &item) return i;
    return 0;
}
bool isPart(const MathBlock& b, Type type, int i) { return b.parent && b.parent->type == type && b.parent->parts[i].get() == &b; }
bool isLetterItem(const MathItem& i) { return i.type == Type::Symbol && i.text.size() == 1 && isLetter(i.text[0]); }
bool isDigits(const MathBlock& b) {
    return size(b) && std::all_of(b.items.begin(), b.items.end(), [](const ItemPtr& i) { return i->type == Type::Symbol && isDigit(i->text[0]); });
}
bool isGreek(const std::string& name) { return contains(GREEK_LETTERS, name); }

std::unique_ptr<MathItem> makeFraction() { auto f = make(Type::Fraction); part(*f, 0); part(*f, 1); return f; }
std::unique_ptr<MathItem> makeBig(const std::string& name) { auto b = make(Type::Big, name); part(*b, 0); part(*b, 1); return b; }

// First item of the numerator when "/" is written at this position
int numeratorStart(const MathBlock& b, int at) {
    while (at > 0 && b.items[at - 1]->type != Type::Big && !isOperator(*b.items[at - 1])) at--;
    return at;
}

// Without this, "\pi x" would be the command \pix
void add(std::string& out, const std::string& text) {
    if (text.empty()) return;
    size_t i = out.size();
    while (i > 0 && isLetter(out[i - 1])) i--;
    if (i > 0 && i < out.size() && out[i - 1] == '\\' && isLetter(text[0])) out += ' ';
    out += text;
}

std::string write(const MathBlock& b, int first, int last);
std::string braces(const MathBlock& b) { return size(b) ? "{" + write(b, 0, size(b)) + "}" : "{ }"; }

std::string write(const MathBlock& b, int first, int last) {
    std::string out;
    for (int i = first; i < last; i++) {
        const MathItem& item = *b.items[i];
        switch (item.type) {
        case Type::Symbol: add(out, item.text); break;
        case Type::Word: add(out, contains(LATEX_WORDS, item.text) ? "\\" + item.text : "\\operatorname{" + item.text + "}"); break;
        case Type::Fraction: add(out, "\\frac" + braces(*item.parts[0]) + braces(*item.parts[1])); break;
        case Type::Root:
            add(out, "\\sqrt" + (item.parts[0] ? "[" + write(*item.parts[0], 0, size(*item.parts[0])) + "]" : "") + braces(*item.parts[1]));
            break;
        case Type::Script:
            if (item.parts[0]) add(out, "_" + braces(*item.parts[0]));
            if (item.parts[1]) add(out, "^" + braces(*item.parts[1]));
            break;
        case Type::Big:
            add(out, (item.text == "stem" ? "\\operatorname{stem}" : "\\" + item.text) + "_" + braces(*item.parts[0]) + (item.text == "lim" ? "" : "^" + braces(*item.parts[1])));
            break;
        case Type::Matrix:
            add(out, "\\begin{bmatrix}");
            for (size_t k = 0; k < item.cells.size(); k++) { if (k) out += k % item.cols ? "&" : "\\\\"; add(out, write(*item.cells[k], 0, size(*item.cells[k]))); }
            add(out, "\\end{bmatrix}");
            break;
        case Type::Bracket:
            add(out, item.text == "{" ? "\\left\\{" : "\\left" + item.text);
            add(out, write(*item.parts[0], 0, size(*item.parts[0])));
            add(out, item.text == "(" ? "\\right)" : item.text == "{" ? "\\right\\}" : "\\right|");
            break;
        }
    }
    return out;
}

// LaTeX, or plain text such as 1/2 x^10, to items
class Reader {
public:
    explicit Reader(const std::string& text) : s(text) {}

    // Until one of these characters, which is not read
    void block(MathBlock& out, const char* stops = "") {
        const bool subscript = subscript_;           // a_{max} has letters, not the function max
        subscript_ = false;
        for (;;) {
            spaces();
            if (i >= s.size() || at("\\right") || (matrix_ && (at("&") || at("\\\\") || at("\\end")))) return;
            const char c = s[i];
            if (at("\\}") && std::strchr(stops, '}')) return;
            const bool ended = size(out) && !isOperator(*out.items.back());
            if (std::strchr(stops, c) && (c != '|' || ended)) return;
            if (c == '^' || c == '_') scripts(out);
            else if (subscript && isLetter(c)) append(out, make(Type::Symbol, std::string(1, s[i++])));
            else if (c == '/') {
                i++;
                auto f = makeFraction();
                const int start = numeratorStart(out, size(out));
                moveItems(out, start, size(out), *f->parts[0], 0);
                strip(*f->parts[0]);
                MathItem* fraction = append(out, std::move(f));
                // d/dx x^2: only "dx" is below
                const MathBlock& top = *fraction->parts[0];
                const bool derivative = size(top) && top.items[0]->type == Type::Symbol && top.items[0]->text == "d" && (size(top) == 1 || (size(top) == 2 && top.items[1]->type == Type::Script));
                spaces();
                if (derivative && at("d") && i + 1 < s.size() && (isLetter(s[i + 1]) || s[i + 1] == '\\')) {
                    MathBlock& below = *fraction->parts[1];
                    append(below, make(Type::Symbol, std::string(1, s[i++])));
                    if (s[i] == '\\') atom(below); else append(below, make(Type::Symbol, std::string(1, s[i++])));
                    if (at("^")) scripts(below);
                } else unit(*fraction->parts[1]);
            } else atom(out);
        }
    }

private:
    const std::string& s;
    size_t i = 0;
    bool subscript_ = false;                       // the next block is a subscript
    int matrix_ = 0;                               // inside of \begin{bmatrix}

    void matrix(MathBlock& out, bool latex) {
        MathItem* m = append(out, make(Type::Matrix));
        if (latex) matrix_++;
        int rows = 0;
        for (bool more = true; more;) {
            const size_t start = m->cells.size();
            do block(cell(*m, (int)m->cells.size()), latex ? "" : ",;]"); while (accept(latex ? "&" : ","));
            const int count = (int)(m->cells.size() - start);
            if (!rows++) m->cols = count;
            // Shorter rows get empty places, and longer ones make all of them longer
            for (int k = count; k < m->cols; k++) cell(*m, (int)m->cells.size());
            if (count > m->cols) { for (int r = rows - 1; r-- > 0;) for (int k = m->cols; k < count; k++) cell(*m, (r + 1) * m->cols); m->cols = count; }
            more = accept(latex ? "\\\\" : ";");
        }
        if (latex) matrix_--;
        if (latex) { if (accept("\\end")) { while (i < s.size() && s[i++] != '}') {} } else i = s.size(); }
        else accept("]");
    }

    void spaces() { while (i < s.size() && (s[i] == ' ' || s[i] == '\t' || s[i] == '\n' || s[i] == '\r')) i++; }
    bool at(const char* text) const { return s.compare(i, std::strlen(text), text) == 0; }
    bool accept(const char* text) {
        if (!at(text)) return false;
        i += std::strlen(text);
        return true;
    }
    static void strip(MathBlock& b) {              // (x + 1) -> x + 1
        if (size(b) != 1 || b.items[0]->type != Type::Bracket || b.items[0]->text != "(") return;
        for (const ItemPtr& inside : b.items[0]->parts[0]->items) if (inside->type == Type::Symbol && inside->text == ",") return;     // a vector
        ItemPtr bracket = std::move(b.items[0]);
        b.items.clear();
        moveItems(*bracket->parts[0], 0, size(*bracket->parts[0]), b, 0);
    }
    void group(MathBlock& out, bool power = true) {
        spaces();
        if (!accept("{")) { unit(out, power); return; }
        block(out, "}");
        accept("}");
    }
    MathItem& script(MathBlock& out, int i) {
        if (!size(out) || out.items.back()->type != Type::Script || out.items.back()->parts[i]) append(out, make(Type::Script));
        part(*out.items.back(), i);
        return *out.items.back();
    }
    void scripts(MathBlock& out) {
        const bool upper = s[i++] == '^';
        const bool logarithm = size(out) && out.items.back()->type == Type::Word;
        MathBlock& target = *script(out, upper).parts[upper];
        spaces();
        subscript_ = !upper;
        if (upper || logarithm || at("{")) { group(target); subscript_ = false; return; }
        subscript_ = false;
        const bool digits = i < s.size() && isDigit(s[i]);         // a_1x is a_1 times x
        while (i < s.size() && (isDigit(s[i]) || (!digits && isLetter(s[i])))) append(target, make(Type::Symbol, std::string(1, s[i++])));
    }
    // What "^" and "/" take from plain text: -2, x^2, f(x), (x + 1)
    void unit(MathBlock& out, bool power = true) {
        spaces();
        while (i < s.size() && (s[i] == '-' || s[i] == '+')) { append(out, make(Type::Symbol, std::string(1, s[i++]))); spaces(); }
        if (i >= s.size() || std::strchr(")}],|=<>*/:", s[i])) { if (!at("|")) return; }
        const int first = size(out);
        atom(out);
        const bool word = size(out) > first && out.items.back()->type == Type::Word;
        const bool number = isDigit(s[i - 1]);
        while (number && i < s.size() && (isDigit(s[i]) || s[i] == '.')) atom(out);
        while (i < s.size() && (s[i] == '_' || s[i] == '!')) { if (s[i] == '_') scripts(out); else atom(out); }
        size_t next = i;
        while (next < s.size() && s[next] == ' ') next++;
        if (power && next < s.size() && s[next] == '^') { i = next; scripts(out); }
        else if (first == 0) strip(out);
        if (word) unit(out);
        else if (i < s.size() && s[i] == '(' && size(out) > first && isLetterItem(*out.items[first])) atom(out);   // f(x)
    }
    void bracket(MathBlock& out, char c, bool latex) {
        MathItem* b = append(out, make(Type::Bracket, std::string(1, c)));
        block(part(*b, 0), latex ? "" : c == '(' ? ")" : c == '{' ? "}" : "|");
        if (latex && accept("\\right")) i += at("\\") ? 2 : 1;
        else if (!accept(c == '(' ? ")" : c == '{' ? "}" : "|") && c == '{') accept("\\}");
    }
    // {0 < x < 5} is a condition, but {x + 1} only a group of LaTeX. i is after the brace
    bool isCondition() const {
        int depth = 0;
        for (size_t k = i; k < s.size(); k++) {
            if (s[k] == '{' || s[k] == '(') depth++;
            else if ((s[k] == '}' || s[k] == ')') && depth-- == 0) return false;
            else if (depth == 0 && (std::strchr("<>=:", s[k]) || s.compare(k, 3, "\\le") == 0 || s.compare(k, 3, "\\ge") == 0)) return true;
        }
        return false;
    }
    void big(MathBlock& out, const std::string& name) {
        MathItem* b = append(out, makeBig(name));
        spaces();
        if (at("(")) {                                               // sum(n=1, 10, n^2)
            std::vector<std::string> values(1);
            int depth = 0;
            size_t end = i;
            for (; end < s.size(); end++) {
                const char c = s[end];
                if (c == '(' && depth++ == 0) continue;
                if (c == ')' && --depth == 0) break;
                if (c == ',' && depth == 1) values.emplace_back(); else values.back() += c;
            }
            if (name == "lim" && values.size() == 2) values.insert(values.begin() + 1, "");     // lim(x -> 0, f)
            if (values.size() == 4) { values[0] += "=" + values[1]; values.erase(values.begin() + 1); }
            if (values.size() != 3) return;
            i = std::min(end + 1, s.size());
            Reader(values[0]).block(*b->parts[0]);
            Reader(values[1]).block(*b->parts[1]);
            MathItem* body = append(out, make(Type::Bracket, "("));
            Reader(values[2]).block(part(*body, 0));
            return;
        }
        for (int k = 0; k < (name == "lim" ? 1 : 2); k++) {
            spaces();
            const bool upper = at("^");
            if (!upper && !at("_")) return;
            i++;
            MathBlock& limit = *b->parts[upper];
            spaces();
            const bool latex = at("{");
            group(limit, false);
            if (!latex) strip(limit);
        }
    }
    void word(MathBlock& out, std::string name) {
        if (contains(SHORT, name)) name = "arc" + name.substr(1);
        if (name == "infinity") name = "infty";
        if (contains(BIG, name)) { big(out, name); return; }
        if (name == "sqrt" || name == "cbrt") {
            MathItem* root = append(out, make(Type::Root));
            spaces();
            if (name == "cbrt") append(part(*root, 0), make(Type::Symbol, "3"));
            else if (accept("[")) { block(part(*root, 0), "]"); accept("]"); }
            group(part(*root, 1));
        } else if (name == "frac") {
            MathItem* f = append(out, makeFraction());
            group(*f->parts[0]);
            group(*f->parts[1]);
        } else if (isGreek(name) || name == "infty" || name == "nabla" || name == "partial" || name == "approx") append(out, make(Type::Symbol, "\\" + name));
        else append(out, make(Type::Word, name));
    }
    void atom(MathBlock& out) {
        const char c = s[i];
        if (c == '\\') {
            i++;
            if (accept(" ")) { append(out, make(Type::Symbol, "\\ ")); return; }
            std::string name;
            while (i < s.size() && isLetter(s[i])) name += s[i++];
            if (name.empty()) { if (accept("{")) bracket(out, '{', false); else i++; return; }
            if (name == "left" && i < s.size()) { if (accept("\\{")) bracket(out, '{', true); else { const char b = s[i++]; bracket(out, b == '|' ? '|' : '(', true); } }
            else if (name == "operatorname" || name == "mathrm") {
                name.clear();
                if (accept("{")) while (i < s.size() && s[i] != '}') name += s[i++];
                accept("}");
                if (!name.empty()) word(out, name);
            }
            else if (name == "begin") { while (i < s.size() && s[i++] != '}') {} matrix(out, true); }
            else if (name == "cdot" || name == "times" || name == "pm") append(out, make(Type::Symbol, "\\" + name));
            else if (name == "le" || name == "leq") append(out, make(Type::Symbol, "\\le"));
            else if (name == "ge" || name == "geq") append(out, make(Type::Symbol, "\\ge"));
            else if (name == "to" || name == "rightarrow") append(out, make(Type::Symbol, "\\to"));
            else if (name == "dfrac" || name == "tfrac") word(out, "frac");
            else word(out, name);
        } else if (isLetter(c)) {
            const std::string name = knownWord(s, i);
            i += std::max<size_t>(name.size(), 1);
            if (name.empty()) append(out, make(Type::Symbol, std::string(1, c)));
            else word(out, name);
        } else {
            i++;
            if (c == '[') matrix(out, false);
            else if (c == '(' || c == '|') bracket(out, c, false);
            else if (c == '{' && isCondition()) bracket(out, c, false);
            else if (c == '{') { block(out, "}"); accept("}"); }
            else if (c == '*') append(out, make(Type::Symbol, "\\cdot"));
            else if (c == '-' && accept(">")) append(out, make(Type::Symbol, "\\to"));
            else if ((c == '<' || c == '>') && accept("=")) append(out, make(Type::Symbol, c == '<' ? "\\le" : "\\ge"));
            else append(out, make(Type::Symbol, std::string(1, c)));
        }
    }
};

} // namespace

// A limit has nothing above, and an integral over a region neither
bool onlyBelow(const MathItem& i) { return i.type == Type::Big && (i.text == "lim" || (isIntegralSign(i) && i.text != "int" && (!i.parts[1] || i.parts[1]->items.empty()))); }
bool isIntegralSign(const MathItem& i) { return i.type == Type::Big && i.text.size() >= 3 && i.text.compare(i.text.size() - 3, 3, "int") == 0; }

bool isOperator(const MathItem& i) {
    if (i.type != Type::Symbol) return false;
    return i.text == "\\cdot" || i.text == "\\times" || i.text == "\\to" || i.text == "\\le" || i.text == "\\ge" || (i.text.size() == 1 && std::strchr("+-=<>,:", i.text[0]));
}

void MathField::set(const std::string& text) {
    root_ = std::make_unique<MathBlock>();
    const std::string s = symbolsToLatex(text);
    Reader(s).block(*root_);
    cursor_ = {root_.get(), size(*root_)};
    anchor_ = {};
}

std::string MathField::latex() const { return write(*root_, 0, size(*root_)); }

// ------------------------------------------------------------------ Cursor and selection

MathItem* MathField::before() const { return cursor_.at > 0 ? cursor_.block->items[cursor_.at - 1].get() : nullptr; }

void MathField::setCursor(MathCursor c, bool select) {
    if (!select) anchor_ = {};
    else if (!anchor_.block) anchor_ = cursor_;
    cursor_ = c;
}

bool MathField::selection(MathBlock*& block, int& first, int& last) const {
    if (!anchor_.block) return false;
    // Climb from both ends to the first block that contains the two
    struct Span { MathBlock* block; int first, last; };
    auto climb = [](MathCursor c) {
        std::vector<Span> out{{c.block, c.at, c.at}};
        while (const MathItem* parent = out.back().block->parent) { const int p = position(*parent); out.push_back({parent->block, p, p + 1}); }
        return out;
    };
    for (const Span& a : climb(anchor_))
        for (const Span& b : climb(cursor_))
            if (a.block == b.block) {
                block = a.block; first = std::min(a.first, b.first); last = std::max(a.last, b.last);
                return first < last;
            }
    return false;
}

std::string MathField::selectedLatex() const {
    MathBlock* b; int first, last;
    return selection(b, first, last) ? write(*b, first, last) : "";
}

void MathField::removeSelection() {
    MathBlock* b; int first, last;
    if (selection(b, first, last)) {
        remember();
        b->items.erase(b->items.begin() + first, b->items.begin() + last);
        cursor_ = {b, first};
        findWords(true);
    }
    anchor_ = {};
}

void MathField::selectAll() { anchor_ = {root_.get(), 0}; cursor_ = {root_.get(), size(*root_)}; }
void MathField::home(bool select) { setCursor({root_.get(), 0}, select); }
void MathField::end(bool select) { setCursor({root_.get(), size(*root_)}, select); }

void MathField::right(bool select) {
    MathBlock* b; int first, last;
    if (!select && selection(b, first, last)) { setCursor({b, last}, false); return; }
    MathCursor c = cursor_;
    if (c.at < size(*c.block)) {
        const MathItem& next = *c.block->items[c.at];
        const int order[2] = {next.type == Type::Script ? 1 : 0, next.type == Type::Script ? 0 : 1};
        MathBlock* inside = next.parts[order[0]] ? next.parts[order[0]].get() : next.parts[order[1]].get();
        if (next.type == Type::Matrix) inside = next.cells[0].get();
        c = inside && !select ? MathCursor{inside, 0} : MathCursor{c.block, c.at + 1};
    } else if (const int k = cellOf(*c.block); k >= 0 && k + 1 < (int)c.block->parent->cells.size()) c = {c.block->parent->cells[k + 1].get(), 0};
    else if (MathItem* parent = c.block->parent) {
        // The first value of a sum is followed by the last one. The rest go out, like in Desmos
        const bool more = !onlyBelow(*parent) && (parent->type == Type::Big || parent->type == Type::Root) && parent->parts[0].get() == c.block;
        if (parent->type == Type::Bracket) parent->open = false;
        c = more ? MathCursor{parent->parts[1].get(), 0} : MathCursor{parent->block, position(*parent) + 1};
    }
    setCursor(c, select);
}

void MathField::left(bool select) {
    MathBlock* b; int first, last;
    if (!select && selection(b, first, last)) { setCursor({b, first}, false); return; }
    MathCursor c = cursor_;
    if (c.at > 0) {
        const MathItem& previous = *c.block->items[c.at - 1];
        const int preferred = previous.type == Type::Fraction || previous.type == Type::Bracket ? 0 : 1;
        MathBlock* inside = previous.parts[preferred] ? previous.parts[preferred].get() : previous.parts[1 - preferred].get();
        if (previous.type == Type::Matrix) inside = previous.cells.back().get();
        if (inside && onlyBelow(previous)) inside = previous.parts[0].get();
        c = inside && !select ? MathCursor{inside, size(*inside)} : MathCursor{c.block, c.at - 1};
    } else if (const int k = cellOf(*c.block); k > 0) c = {c.block->parent->cells[k - 1].get(), size(*c.block->parent->cells[k - 1])};
    else if (MathItem* parent = c.block->parent) {
        const bool more = (parent->type == Type::Big || parent->type == Type::Root) && parent->parts[1].get() == c.block && parent->parts[0];
        c = more ? MathCursor{parent->parts[0].get(), size(*parent->parts[0])} : MathCursor{parent->block, position(*parent)};
    }
    setCursor(c, select);
}

// target: 0 or 1, the part that is above or below in each kind of item
bool MathField::vertical(int direction) {
    auto target = [&](const MathItem& i) -> MathBlock* {
        const bool two = i.type == Type::Fraction || i.type == Type::Script || i.type == Type::Big;
        const int up = i.type == Type::Fraction ? 0 : 1;
        if (i.text == "lim" && i.type == Type::Big && direction < 0) return nullptr;
        return two ? i.parts[direction < 0 ? up : 1 - up].get() : nullptr;
    };
    if (cursor_.at < size(*cursor_.block))
        if (MathBlock* t = target(*cursor_.block->items[cursor_.at])) { setCursor({t, 0}, false); return true; }
    if (const MathItem* i = before())
        if (MathBlock* t = target(*i)) { setCursor({t, size(*t)}, false); return true; }
    for (MathBlock* b = cursor_.block; b->parent; b = b->parent->block) {
        if (const int k = cellOf(*b); k >= 0) {
            const int next = k + direction * b->parent->cols;
            if (next < 0 || next >= (int)b->parent->cells.size()) continue;
            MathBlock* c = b->parent->cells[next].get();
            setCursor({c, size(*c)}, false);
            return true;
        }
        MathBlock* t = target(*b->parent);
        if (t && t != b) { setCursor({t, size(*t)}, false); return true; }
        const bool leaves = b->parent->type == Type::Script && b == b->parent->parts[direction < 0 ? 0 : 1].get();
        if (leaves) { setCursor({b->parent->block, position(*b->parent) + 1}, false); return true; }
    }
    return false;
}
bool MathField::up() { return vertical(-1); }
bool MathField::down() { return vertical(1); }

void MathField::tab(bool back) {
    if (!cursor_.block->parent) return;
    setCursor({cursor_.block, back ? 0 : size(*cursor_.block)}, false);
    MathItem& parent = *cursor_.block->parent;
    if (!back && parent.type == Type::Fraction && cursor_.block == parent.parts[0].get()) setCursor({parent.parts[1].get(), size(*parent.parts[1])}, false);
    else back ? left() : right();
}

// ------------------------------------------------------------------ Undo

std::vector<int> MathField::place(MathCursor c) const {
    std::vector<int> out{c.at};
    for (MathBlock* b = c.block; b->parent; b = b->parent->block) {
        const int k = cellOf(*b);
        out.push_back(k >= 0 ? k : b == b->parent->parts[1].get());
        out.push_back(position(*b->parent));
    }
    std::reverse(out.begin(), out.end());
    return out;
}

// The nearest place that exists: it can be the one of another formula, or empty when the formula had not been drawn
MathCursor MathField::find(const std::vector<int>& p) const {
    MathBlock* b = root_.get();
    if (p.empty()) return {b, size(*b)};
    for (size_t i = 0; i + 2 < p.size(); i += 2) {
        if (p[i] < 0 || p[i + 1] < 0 || p[i] >= size(*b)) return {b, size(*b)};
        MathItem& item = *b->items[p[i]];
        const int k = p[i + 1];
        MathBlock* next = item.type == Type::Matrix ? (k < (int)item.cells.size() ? item.cells[k].get() : nullptr) : k < 2 ? item.parts[k].get() : nullptr;
        if (!next) return {b, size(*b)};
        b = next;
    }
    return {b, std::clamp(p.back(), 0, size(*b))};
}

void MathField::remember() {
    const State now{latex(), place(cursor_)};
    if (undo_.empty() || undo_.back().text != now.text) undo_.push_back(now);
    if (undo_.size() > 200) undo_.erase(undo_.begin());
    redo_.clear();
}

bool MathField::undo() {
    const State now{latex(), place(cursor_)};
    while (!undo_.empty() && undo_.back().text == now.text) undo_.pop_back();
    if (undo_.empty()) return false;
    const State before = undo_.back();
    undo_.pop_back();
    redo_.push_back(now);
    set(before.text);
    cursor_ = find(before.place);
    return true;
}

bool MathField::redo() {
    if (redo_.empty()) return false;
    undo_.push_back({latex(), place(cursor_)});
    const State next = redo_.back();
    redo_.pop_back();
    set(next.text);
    cursor_ = find(next.place);
    return true;
}

// ------------------------------------------------------------------ Typing

MathItem* MathField::put(ItemPtr item) { return insertAt(*cursor_.block, cursor_.at++, std::move(item)); }
void MathField::symbol(const std::string& text) { put(make(Type::Symbol, text)); }

void MathField::type(const std::string& characters) {
    remember();
    for (const char c : characters) key(c);
}

void MathField::insert(const std::string& text) {
    remember();
    removeSelection();
    MathField other(text);
    const int count = size(*other.root_);
    moveItems(*other.root_, 0, count, *cursor_.block, cursor_.at);
    cursor_.at += count;
}

// A sign after x^2 goes out of the exponent. Subscripts are shorter, so almost everything goes out
void MathField::leaveScripts(bool superscript) {
    for (;;) {
        MathBlock& b = *cursor_.block;
        const bool leaves = isPart(b, Type::Script, 0) || (superscript && isPart(b, Type::Script, 1));
        if (!leaves || !size(b) || cursor_.at < size(b)) return;
        cursor_ = {b.parent->block, position(*b.parent) + 1};
    }
}

void MathField::key(char c) {
    if (c == '/') { fraction(); return; }
    if (c == '(' || c == '|' || c == '{') { openBracket(c); return; }
    removeSelection();
    if (c == '[') {
        leaveScripts(false);
        findWords(false, c);
        MathItem* m = put(make(Type::Matrix));
        cursor_ = {&cell(*m, 0), 0};
        return;
    }
    if ((c == ',' || c == ';' || c == ']') && (matrixKey(c) || c != ',')) return;
    if (isLetter(c)) letter(c);
    else if (isDigit(c)) digit(c);
    else if (c == ')' || c == '}') closeBracket(c);
    else if (c == '^' || c == '_') script(c == '^');
    else if (c == ' ') {
        // After the last value of a sum, a space goes to what is added
        if (isPart(*cursor_.block, Type::Big, 1) && size(*cursor_.block)) { right(); return; }
        if (leaveLimit()) return;
        const MathItem* i = before();
        if (i && !isOperator(*i) && i->type != Type::Word && i->type != Type::Big && i->text != "\\ ") symbol("\\ ");
    } else if (std::strchr("+-*=<>,:", c)) {
        leaveScripts(true);
        while (before() && before()->text == "\\ ") { cursor_.at--; cursor_.block->items.erase(cursor_.block->items.begin() + cursor_.at); }
        if (c == '=' && before() && (before()->text == "<" || before()->text == ">")) before()->text = before()->text == "<" ? "\\le" : "\\ge";
        else if (c == '>' && before() && before()->text == "-") {
            before()->text = "\\to";
            // The place already has "x ->" and somebody writes all of it again
            MathBlock& b = *cursor_.block;
            for (int i = 0; i + 1 < cursor_.at; i++) if (b.items[i]->text == "\\to") { b.items.erase(b.items.begin(), b.items.begin() + i + 1); cursor_.at -= i + 1; break; }
        }
        else symbol(c == '*' ? "\\cdot" : std::string(1, c));
    } else if (c > ' ' && c < 127 && !std::strchr("\\{}$%&#~", c)) symbol(std::string(1, c));
}

bool MathField::matrixKey(char c) {
    if (c != ']') leaveScripts(true);
    MathBlock* b = cursor_.block;
    if (c == ']') while (b->parent && cellOf(*b) < 0) b = b->parent->block;
    const int k = cellOf(*b);
    if (k < 0) return false;
    MathItem& m = *b->parent;
    const int cols = m.cols, rows = (int)m.cells.size() / cols, row = k / cols, column = k % cols;
    if (c == ']') { cursor_ = {m.block, position(m) + 1}; return true; }
    MathBlock* next;
    if (c == ',') {
        if (column + 1 == cols) {                              // a new column, for all the rows
            for (int r = rows; r-- > 0;) cell(m, (r + 1) * cols);
            m.cols++;
            next = m.cells[row * m.cols + column + 1].get();
        } else next = m.cells[k + 1].get();
        // What is after the cursor goes to the next place
        if (cursor_.at < size(*b)) moveItems(*b, cursor_.at, size(*b), *next, 0);
    } else {
        if (row + 1 == rows) for (int i = 0; i < cols; i++) cell(m, (int)m.cells.size());
        next = m.cells[(size_t)(row + 1) * cols].get();
    }
    cursor_ = {next, 0};
    return true;
}

void MathField::letter(char c) {
    symbol(std::string(1, c));
    if (isPart(*cursor_.block, Type::Script, 0)) return;       // a_max is a name
    // assume(n, integer): int is not an integral there
    const MathItem* around = cursor_.block->parent;
    const bool words = around && around->type == Type::Bracket && around->block && [&] {
        const auto& all = around->block->items;
        for (size_t i = 1; i < all.size(); i++) if (all[i].get() == around) return all[i - 1]->type == Type::Word && all[i - 1]->text == "assume";
        return false;
    }();
    if (words || !command()) findWords(true);
}

// Words that change at once: pi, sqrt, sum...
bool MathField::command() {
    std::string letters;
    for (int i = cursor_.at - 1; i >= 0 && isLetterItem(*cursor_.block->items[i]); i--) letters.insert(0, cursor_.block->items[i]->text);
    static const std::vector<std::string> others = {"sqrt", "cbrt", "nthroot", "sum", "prod", "int", "stem", "lim", "infty", "infinity", "iint", "iiint", "oint", "oiint", "nabla", "partial", "times"};
    std::string name;
    for (const auto* list : {&GREEK_LETTERS, &others})
        for (const std::string& word : *list)
            if (word.size() > name.size() && letters.size() >= word.size() && letters.compare(letters.size() - word.size(), word.size(), word) == 0) name = word;
    if (name.empty() || (name == "sum" && letters.size() > 4 && letters.compare(letters.size() - 5, 5, "assum") == 0)) return false;       // assume
    cursor_.at -= (int)name.size();
    cursor_.block->items.erase(cursor_.block->items.begin() + cursor_.at, cursor_.block->items.begin() + cursor_.at + name.size());
    if (name == "sqrt" || name == "cbrt" || name == "nthroot") {
        MathItem* root = put(make(Type::Root));
        part(*root, 1);
        if (name != "sqrt") part(*root, 0);
        if (name == "cbrt") append(*root->parts[0], make(Type::Symbol, "3"));
        cursor_ = {root->parts[name == "nthroot" ? 0 : 1].get(), 0};
    } else if (contains(BIG, name)) {
        MathItem* big = put(makeBig(name));
        if (name == "lim") for (const char* t : {"x", "\\to"}) append(*big->parts[0], make(Type::Symbol, t));
        else if (!isIntegralSign(*big)) for (const char* t : {"n", "="}) append(*big->parts[0], make(Type::Symbol, t));
        cursor_ = {big->parts[0].get(), size(*big->parts[0])};
    } else symbol(name == "infinity" ? "\\infty" : "\\" + name);
    return true;
}

// Looks for sin, abs... in the letters around the cursor, with the same rules as the parser. So what is drawn as a function is one.
// next: what is being written after them, or 0. Then the letters at the right are not part of the name
void MathField::findWords(bool after, char next) {
    MathBlock& b = *cursor_.block;
    if (isPart(b, Type::Script, 0)) return;                    // a_max is a name
    // The first letters of pinv were changed into the number pi
    auto isLetter = [&](int i, char c) { return i < size(b) && b.items[i]->type == Type::Symbol && b.items[i]->text == std::string(1, c); };
    auto pi = [&](int i) { return b.items[i]->text == "\\pi" && isLetter(i + 1, 'n') && isLetter(i + 2, 'v'); };
    auto part = [&](int i) { return isLetterItem(*b.items[i]) || b.items[i]->type == Type::Word || pi(i); };
    int first = cursor_.at, last = cursor_.at;
    while (first > 0 && part(first - 1)) first--;
    while (after && last < size(b) && part(last)) last++;
    if (first == last) return;
    if (!next && last < size(b)) {
        const MathItem& i = *b.items[last];
        next = i.type == Type::Bracket && i.text != "|" ? i.text[0] : i.type == Type::Matrix ? '[' : i.type == Type::Script && i.parts[1] && !i.parts[0] ? '^' : 0;
    }
    std::string letters;
    size_t caret = 0;
    for (int i = first; i < last; i++) {
        letters += b.items[i]->text.substr(pi(i) ? 1 : 0);
        if (i < cursor_.at) caret = letters.size();
    }
    const size_t count = letters.size();
    if (next) letters += next;
    std::vector<ItemPtr> items;
    int at = first;
    for (size_t i = 0; i < count;) {
        std::string word = knownWord(letters, i);
        const bool greek = isGreek(word);
        // The commands, such as sqrt, change when their last letter is typed
        if (contains(SHORT, word) || contains(BIG, word) || contains({"sqrt", "cbrt", "frac", "nabla", "infty", "infinity"}, word)) word.clear();
        if (i < caret) at++;
        items.push_back(word.empty() ? make(Type::Symbol, std::string(1, letters[i])) : greek ? make(Type::Symbol, "\\" + word) : make(Type::Word, word));
        i += std::max<size_t>(word.size(), 1);
    }
    b.items.erase(b.items.begin() + first, b.items.begin() + last);
    for (size_t i = 0; i < items.size(); i++) insertAt(b, first + (int)i, std::move(items[i]));
    cursor_.at = at;
}

void MathField::digit(char c) {
    const std::string text(1, c);
    MathItem* i = before();
    if (i && !isPart(*cursor_.block, Type::Script, 0)) {
        // x2 is a name, x_2. But j2 and pi2 are products
        const bool letter = isLetterItem(*i) && i->text != "j" && i->text != "e";
        const bool greek = i->type == Type::Symbol && i->text.size() > 2 && isGreek(i->text.substr(1)) && i->text != "\\pi";
        if (letter || greek) {
            append(part(*put(make(Type::Script)), 0), make(Type::Symbol, text));
            return;
        }
        const MathItem* base = cursor_.at > 1 ? cursor_.block->items[cursor_.at - 2].get() : nullptr;
        if (i->type == Type::Script && !i->parts[1] && isDigits(*i->parts[0]) && base && base->type == Type::Symbol) { append(*i->parts[0], make(Type::Symbol, text)); return; }
    }
    symbol(text);
}

void MathField::openBracket(char c) {
    MathBlock* b; int first, last;
    if (selection(b, first, last)) {                           // around what is selected
        anchor_ = {};
        auto bracket = make(Type::Bracket, std::string(1, c));
        moveItems(*b, first, last, part(*bracket, 0), 0);
        insertAt(*b, first, std::move(bracket));
        cursor_ = {b, first + 1};
        return;
    }
    anchor_ = {};
    if (c == '|') {
        // The second | closes the first one
        const MathItem* i = before();
        if (i && !isOperator(*i))
            for (MathBlock* up = cursor_.block; up->parent; up = up->parent->block)
                if (up->parent->type == Type::Bracket && up->parent->text == "|" && up->parent->open) { closeBracket(c); return; }
    }
    if (c == '(' && isPart(*cursor_.block, Type::Big, 0) && !size(*cursor_.block)) {   // sum_(n=1): it is not needed
        cursor_.block->parent->open = true;
        return;
    }
    leaveScripts(c == '{');                                    // x^2{0<x<5} limits all of it
    if (c == '(') findWords(false, c);                         // some words are functions only before a bracket
    MathItem* bracket = put(make(Type::Bracket, std::string(1, c)));
    bracket->open = true;
    MathBlock& inside = part(*bracket, 0);
    moveItems(*cursor_.block, cursor_.at, size(*cursor_.block), inside, 0);
    cursor_ = {&inside, 0};
}

// After the place of a limit comes its function
bool MathField::leaveLimit() {
    for (MathBlock* b = cursor_.block; b->parent; b = b->parent->block)
        if (isPart(*b, Type::Big, 0) && b->parent->text == "lim") {
            if (size(*b) < 3) return false;
            cursor_ = {b->parent->block, position(*b->parent) + 1};
            return true;
        }
    return false;
}

void MathField::closeBracket(char c) {
    const std::string text = c == ')' ? "(" : c == '}' ? "{" : "|";
    int at = cursor_.at;                                       // what stays inside, in each block
    for (MathBlock* b = cursor_.block; b->parent; at = position(*b->parent) + 1, b = b->parent->block) {
        MathItem& bracket = *b->parent;
        if (isPart(*b, Type::Big, 0) && bracket.open) { bracket.open = false; leaveLimit(); return; }
        if (bracket.type != Type::Bracket || bracket.text != text || !bracket.open) continue;
        bracket.open = false;
        const int after = position(bracket) + 1;
        moveItems(*b, at, size(*b), *bracket.block, after);
        cursor_ = {bracket.block, after};
        return;
    }
    for (MathBlock* b = cursor_.block; b->parent; b = b->parent->block) {
        if (leaveLimit() || isPart(*b, Type::Big, 0) || isPart(*b, Type::Big, 1)) return;
        if (b->parent->type == Type::Bracket && b->parent->text == text) { cursor_ = {b->parent->block, position(*b->parent) + 1}; return; }
    }
    if (before() && before()->type == Type::Bracket && before()->text == text) return;
    if (c == '}') return;
    auto bracket = make(Type::Bracket, text);                  // around everything at the left
    moveItems(*cursor_.block, 0, cursor_.at, part(*bracket, 0), 0);
    insertAt(*cursor_.block, 0, std::move(bracket));
    cursor_.at = 1;
}

void MathField::fraction() {
    MathBlock* b; int first, last;
    if (selection(b, first, last)) cursor_ = {b, last};
    else {
        leaveScripts(false);
        first = numeratorStart(*cursor_.block, cursor_.at);
    }
    anchor_ = {};
    auto f = makeFraction();
    MathBlock& from = *cursor_.block;
    moveItems(from, first, cursor_.at, *f->parts[0], 0);
    MathItem* fraction = insertAt(from, first, std::move(f));
    cursor_ = {fraction->parts[size(*fraction->parts[0]) ? 1 : 0].get(), 0};
}

void MathField::script(int upper) {
    // sum_(n=1)^10 also works: the cursor is already in the first value
    const bool below = isPart(*cursor_.block, Type::Big, 0), place = below && cursor_.block->parent->text == "lim";
    if (place && !upper && size(*cursor_.block) == 2 && cursor_.block->items[1]->text == "\\to") { cursor_.block->items.clear(); cursor_.at = 0; return; }
    if (below && !place) {                                     // in a limit, 0^+ is the side
        MathItem& big = *cursor_.block->parent;
        if (upper && !size(*big.parts[1])) cursor_ = {big.parts[1].get(), 0};
        if (upper || cursor_.at == size(*cursor_.block)) {
            const bool fresh = !upper && (size(*cursor_.block) == 0 || (size(*cursor_.block) == 2 && cursor_.block->items[1]->text == "="));
            if (fresh) { cursor_.block->items.clear(); cursor_.at = 0; }
            if (upper || fresh) return;
        }
    }
    leaveScripts(false);
    if (upper) findWords(false, '^');                          // erf^2(x)
    MathItem* target = before();
    if (!target || target->type != Type::Script) {
        const MathCursor c = cursor_;
        const bool follows = c.at < size(*c.block) && c.block->items[c.at]->type == Type::Script;
        target = follows ? c.block->items[c.at].get() : put(make(Type::Script));
    }
    MathBlock& p = part(*target, upper);
    cursor_ = {&p, size(p)};
}

void MathField::unwrap() {
    MathItem& parent = *cursor_.block->parent;
    if (parent.type == Type::Matrix) {
        const int k = cellOf(*cursor_.block), cols = parent.cols, count = (int)parent.cells.size(), rows = count / cols, row = k / cols, column = k % cols;
        const auto empty = [&](int first, int step, int n) { for (int i = 0; i < n; i++) if (size(*parent.cells[first + i * step])) return false; return true; };
        const auto enter = [&](int i) { MathBlock* b = parent.cells[std::max(i, 0)].get(); cursor_ = {b, size(*b)}; };
        if (cols > 1 && empty(column, cols, rows)) {
            for (int r = rows; r-- > 0;) parent.cells.erase(parent.cells.begin() + r * cols + column);
            parent.cols--;
            enter(row * parent.cols + column - 1);
        } else if (rows > 1 && empty(row * cols, 1, cols)) {
            parent.cells.erase(parent.cells.begin() + row * cols, parent.cells.begin() + (row + 1) * cols);
            enter(row * cols - 1);
        } else if (k > 0) enter(k - 1);
        else if (count == 1) {                                  // only what is inside
            MathBlock& outside = *parent.block;
            const int p = position(parent);
            ItemPtr item = std::move(outside.items[p]);
            outside.items.erase(outside.items.begin() + p);
            moveItems(*item->cells[0], 0, size(*item->cells[0]), outside, p);
            cursor_ = {&outside, p};
        } else cursor_ = {parent.block, position(parent)};
        return;
    }
    MathBlock& outside = *parent.block;
    const int p = position(parent);
    if (parent.type == Type::Script && parent.parts[0] && parent.parts[1]) {     // only this part
        const int which = parent.parts[1].get() == cursor_.block;
        const int count = size(*cursor_.block);
        moveItems(*cursor_.block, 0, count, outside, p + 1);
        parent.parts[which].reset();
        cursor_ = {&outside, p + 1};
        return;
    }
    ItemPtr item = std::move(outside.items[p]);
    outside.items.erase(outside.items.begin() + p);
    int at = p, caret = p;
    const bool limits = item->type == Type::Big;                // the values of a sum go away with it
    for (auto& inside : item->parts) {
        if (!inside || limits) continue;
        if (inside.get() == cursor_.block) caret = at;
        const int count = size(*inside);
        if (item->type == Type::Root && inside == item->parts[0] && inside.get() != cursor_.block) continue;
        moveItems(*inside, 0, count, outside, at);
        at += count;
    }
    cursor_ = {&outside, caret};
    findWords(true);
}

void MathField::backspace() {
    MathBlock* b; int first, last;
    if (selection(b, first, last)) { removeSelection(); return; }
    anchor_ = {};
    remember();
    MathItem* i = before();
    if (!i) {
        if (cursor_.block->parent) unwrap();
        return;
    }
    auto erase = [&] { cursor_.at--; cursor_.block->items.erase(cursor_.block->items.begin() + cursor_.at); };
    if (i->type == Type::Symbol) { erase(); findWords(true); return; }
    if (i->type == Type::Word) {
        const std::string text = i->text;
        erase();
        for (size_t k = 0; k + 1 < text.size(); k++) symbol(std::string(1, text[k]));
        findWords(true);
        return;
    }
    if (i->type == Type::Script && !i->parts[1]) {              // x_12 -> x_1 -> x
        if (size(*i->parts[0])) i->parts[0]->items.pop_back();
        if (!size(*i->parts[0])) erase();
        return;
    }
    if (i->type == Type::Bracket) i->open = true;
    MathBlock* inside = i->type == Type::Matrix ? i->cells.back().get() : i->parts[1] ? i->parts[1].get() : i->parts[0].get();
    if (isIntegralSign(*i) && !size(*inside)) inside = i->parts[0].get();
    cursor_ = {inside, size(*inside)};
}

void MathField::remove() {
    MathBlock* b; int first, last;
    if (selection(b, first, last)) { removeSelection(); return; }
    anchor_ = {};
    if (cursor_.at < size(*cursor_.block) && cursor_.block->items[cursor_.at]->type == Type::Symbol) {
        remember();
        cursor_.block->items.erase(cursor_.block->items.begin() + cursor_.at);
        findWords(true);
    } else if (cursor_.at < size(*cursor_.block) && cursor_.block->items[cursor_.at]->type == Type::Word) {
        cursor_.at++;
        backspace();
    } else right();
}
