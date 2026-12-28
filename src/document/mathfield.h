#ifndef MATHFIELD_H
#define MATHFIELD_H

#include <memory>
#include <string>
#include <vector>

// Editor of one formula. It keeps a tree, so a fraction is drawn while it is being typed.
// It follows the rules of the editor of Desmos (MathQuill). It does not draw: see math_view.h

struct MathItem;

struct MathBlock {                             // a row of items
    std::vector<std::unique_ptr<MathItem>> items;
    MathItem* parent = nullptr;                // null for the whole formula
    float x = 0, y = 0, width = 0, ascent = 0, descent = 0, size = 0;   // written by math_view; y is the baseline
};

struct MathItem {
    enum class Type {
        Symbol,     // a character, or a command such as \pi
        Word,       // sin, abs...
        Fraction,   // parts: numerator, denominator
        Root,       // order (or null), content
        Script,     // subscript, superscript (one can be null)
        Big,        // first value, last value; text is sum, prod, stem, int, iint, iiint, oint, oiint or lim, which only has the first one
        Bracket,    // content; text is ( or |
        Matrix      // cells, row by row
    };
    Type type = Type::Symbol;
    std::string text;
    std::unique_ptr<MathBlock> parts[2];
    std::vector<std::unique_ptr<MathBlock>> cells;   // only of a Matrix
    int cols = 1;
    MathBlock* block = nullptr;                // where it is
    bool open = false;                         // Bracket, or first value of a sum after "(", that the user has not closed yet
    float x = 0, width = 0, ascent = 0, descent = 0;
};

struct MathCursor { MathBlock* block = nullptr; int at = 0; };

class MathField {
public:
    explicit MathField(const std::string& text = "") { set(text); }

    void set(const std::string& text);         // LaTeX, or text such as x^2/3
    std::string latex() const;
    bool empty() const { return root_->items.empty(); }

    // Keyboard. All of them work at the cursor
    void type(const std::string& characters);  // one by one, as if they were typed
    void insert(const std::string& text);      // for the clipboard
    void backspace();
    void remove();                             // the key Delete
    void left(bool select = false);
    void right(bool select = false);
    bool up();                                 // false when there is nothing above
    bool down();
    void tab(bool back);                       // to the next empty place, or out of this one
    void home(bool select = false);
    void end(bool select = false);
    void selectAll();
    bool undo();
    bool redo();
    std::vector<int> place() const { return place(cursor_); }     // of the cursor, valid also after set
    void setPlace(const std::vector<int>& p) { setCursor(find(p), false); }

    std::string selectedLatex() const;
    void removeSelection();
    // The selected items are block->items[first, last). False without a selection
    bool selection(MathBlock*& block, int& first, int& last) const;

    MathBlock& root() { return *root_; }
    MathCursor cursor() const { return cursor_; }
    void setCursor(MathCursor c, bool select);

private:
    struct State { std::string text; std::vector<int> place; };
    std::unique_ptr<MathBlock> root_;
    MathCursor cursor_, anchor_;               // anchor: where the selection starts, without block when there is none
    std::vector<State> undo_, redo_;

    void key(char c);
    void letter(char c);
    void digit(char c);
    void openBracket(char c);
    void closeBracket(char c);
    bool leaveLimit();
    bool matrixKey(char c);                    // , ; and ] inside of a matrix
    void fraction();
    void script(int part);
    void leaveScripts(bool superscript);
    void findWords(bool after, char next = 0);
    bool command();
    MathItem* put(std::unique_ptr<MathItem> item);
    void symbol(const std::string& text);
    MathItem* before() const;                  // item at the left of the cursor
    void unwrap();                             // delete the parent and keep what is inside
    bool vertical(int part);
    std::vector<int> place(MathCursor c) const;
    MathCursor find(const std::vector<int>& place) const;
    void remember();
};

bool isIntegralSign(const MathItem& item);
bool isOperator(const MathItem& item);         // + - = < > , and the product

#endif // MATHFIELD_H
