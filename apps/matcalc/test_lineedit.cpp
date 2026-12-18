// Tests for the prompt's line editing and history (the logic, without a terminal).
#include "lineedit.hpp"
#include "check.hpp"

#include <cstdio>
#include <fstream>
#include <string>

using namespace matcalc;

namespace {

// Feeds the bytes a terminal would send and returns the editor's result for the last key.
LineEditor::Result type(LineEditor& ed, const std::string& bytes) {
    KeyDecoder dec;
    LineEditor::Result r = LineEditor::Result::Editing;
    for (unsigned char c : bytes)
        if (auto k = dec.feed(c)) r = ed.apply(*k);
    return r;
}

const std::string up = "\x1b[A", down = "\x1b[B", left = "\x1b[D", right = "\x1b[C";

} // namespace

TEST(lineedit_decodes_keys) {
    KeyDecoder d;
    auto keys = [&](const std::string& bytes) {
        std::vector<Key> out;
        for (unsigned char c : bytes)
            if (auto k = d.feed(c)) out.push_back(k->key);
        return out;
    };
    CHECK(keys("\x1b[A\x1b[B\x1b[C\x1b[D") == std::vector<Key>({Key::Up, Key::Down, Key::Right, Key::Left}));
    CHECK(keys("\x1bOA\x1bOH\x1bOF") == std::vector<Key>({Key::Up, Key::Home, Key::End})); // other terminals
    CHECK(keys("\x1b[H\x1b[F\x1b[1~\x1b[4~\x1b[3~") ==
          std::vector<Key>({Key::Home, Key::End, Key::Home, Key::End, Key::Delete}));
    CHECK(keys("\x1b[1;5D\x1b[1;5C\x1b" "b\x1b" "f") ==
          std::vector<Key>({Key::WordLeft, Key::WordRight, Key::WordLeft, Key::WordRight}));
    CHECK(keys("\r\n\x7f\x01\x05\x03\x04\x0b\x15\x17\x0c") ==
          std::vector<Key>({Key::Enter, Key::Enter, Key::Backspace, Key::Home, Key::End, Key::Interrupt,
                            Key::EndOfInput, Key::KillToEnd, Key::KillToStart, Key::KillWordBack,
                            Key::ClearScreen}));
    CHECK(keys("\x1b[5~\x1b[15~").empty()); // Page Up, F5: ignored
    CHECK(keys("\x1b[2;").empty() && d.pending()); // half a sequence waits for the rest
    d.reset();
    CHECK(!d.pending() && keys("a") == std::vector<Key>({Key::Char}));
}

TEST(lineedit_edits_the_line) {
    LineEditor ed;
    type(ed, "det(A)");
    CHECK(ed.text() == "det(A)" && ed.cursor() == 6);
    type(ed, left + left + "B");  // insert before ')' ... before 'A)'
    CHECK(ed.text() == "det(BA)");
    type(ed, "\x7f");             // Backspace
    CHECK(ed.text() == "det(A)" && ed.cursor() == 4);
    type(ed, "\x01inv");          // Ctrl+A, then type at the start
    CHECK(ed.text() == "invdet(A)" && ed.cursor() == 3);
    type(ed, "\x1b[3~\x1b[3~\x1b[3~"); // Delete x3
    CHECK(ed.text() == "inv(A)");
    type(ed, "\x05 + 1");         // Ctrl+E, type at the end
    CHECK(ed.text() == "inv(A) + 1");
    type(ed, "\x17");             // Ctrl+W deletes the last word
    CHECK(ed.text() == "inv(A) + ");
    type(ed, "\x01" + right + "\x0b"); // Ctrl+K deletes to the end
    CHECK(ed.text() == "i" && ed.cursor() == 1);
    type(ed, "\x15");             // Ctrl+U deletes to the start
    CHECK(ed.text().empty() && ed.cursor() == 0);
    type(ed, left + "\x7f" + "\x1b[3~"); // nothing to move or delete: no crash
    CHECK(ed.text().empty());
    type(ed, "a = 1; b = 2");
    type(ed, "\x1b[1;5D");        // Ctrl+Left: start of the word "2"
    CHECK(ed.cursor() == 11);
    type(ed, "\x1b[1;5D\x1b[1;5D");
    CHECK(ed.cursor() == 7);      // start of "b"
    type(ed, "\x1b[1;5C");
    CHECK(ed.cursor() == 8);      // end of "b"
}

TEST(lineedit_utf8_moves_by_character) {
    LineEditor ed;
    type(ed, "x\xc2\xb2" "y"); // "x²y": ² is two bytes
    CHECK(display_width(ed.text()) == 3);
    type(ed, left + left);
    CHECK(ed.cursor() == 1);   // before ², not in the middle of it
    type(ed, "\x1b[3~");       // Delete removes both bytes
    CHECK(ed.text() == "xy");
    type(ed, "\xc3\xa9");      // é
    type(ed, "\x7f");
    CHECK(ed.text() == "xy" && ed.cursor() == 1);
}

TEST(lineedit_enter_cancel_and_end) {
    LineEditor ed;
    CHECK(type(ed, "1+1") == LineEditor::Result::Editing);
    CHECK(type(ed, "\r") == LineEditor::Result::Done && ed.text() == "1+1");
    ed.start();
    CHECK(type(ed, "oops\x03") == LineEditor::Result::Cancelled); // Ctrl+C
    ed.start();
    CHECK(ed.text().empty());
    type(ed, "ab" + left);
    CHECK(type(ed, "\x04") == LineEditor::Result::Editing && ed.text() == "a"); // Ctrl+D with text: delete
    ed.start();
    CHECK(type(ed, "\x04") == LineEditor::Result::EndOfInput); // Ctrl+D on an empty line: leave
}

TEST(lineedit_history) {
    LineEditor ed;
    CHECK(ed.add_history("A = [1 2; 3 4]"));
    CHECK(ed.add_history("det(A)"));
    CHECK(!ed.add_history("det(A)")); // same as the previous line
    CHECK(!ed.add_history("   "));    // blank
    CHECK(ed.history().size() == 2);

    ed.start();
    type(ed, "inv");                  // start typing, then look back
    type(ed, up);
    CHECK(ed.text() == "det(A)" && ed.cursor() == 6);
    type(ed, up);
    CHECK(ed.text() == "A = [1 2; 3 4]");
    type(ed, up);                     // at the oldest line: stays
    CHECK(ed.text() == "A = [1 2; 3 4]");
    type(ed, down + down);
    CHECK(ed.text() == "inv");        // back to what was being typed
    type(ed, down);                   // at the newest: stays
    CHECK(ed.text() == "inv");

    // Editing a recalled line keeps the edit while moving, but not in the saved history.
    type(ed, up + "\x7f\x7f\x7f" "(B)"); // det(A) -> det -> det(B)
    CHECK(ed.text() == "det(B)");
    type(ed, up + down);
    CHECK(ed.text() == "det(B)");
    CHECK(type(ed, "\r") == LineEditor::Result::Done);
    CHECK(ed.add_history(ed.text()));
    CHECK(ed.history() == std::vector<std::string>({"A = [1 2; 3 4]", "det(A)", "det(B)"}));
    ed.start();
    type(ed, up);
    CHECK(ed.text() == "det(B)");
    type(ed, up);
    CHECK(ed.text() == "det(A)"); // the original line is still there

    // Only the newest lines are kept.
    LineEditor small(3);
    for (int k = 0; k < 10; ++k) small.add_history("x = " + std::to_string(k));
    CHECK(small.history() == std::vector<std::string>({"x = 7", "x = 8", "x = 9"}));
}

TEST(lineedit_history_file) {
    const std::string path = "matcalc_history_test.txt";
    std::remove(path.c_str());
    LineEditor a(5);
    load_history(a, path); // missing file: no history, no error
    CHECK(a.history().empty());
    for (const char* line : {"1 + 1", "det(A)", "det(A)", "inv(A)"})
        if (a.add_history(line)) append_history(path, line);

    LineEditor b(5);
    load_history(b, path);
    CHECK(b.history() == std::vector<std::string>({"1 + 1", "det(A)", "inv(A)"}));
    type(b, up);
    CHECK(b.text() == "inv(A)");

    // A file far past the limit is trimmed when read.
    for (int k = 0; k < 200; ++k) append_history(path, "x = " + std::to_string(k));
    LineEditor c(5);
    load_history(c, path);
    CHECK(c.history().size() == 5 && c.history().back() == "x = 199");
    std::ifstream f(path);
    int lines = 0;
    for (std::string s; std::getline(f, s);) ++lines;
    CHECK(lines == 5);
    f.close();
    std::remove(path.c_str());
}
