// Line editing with history for matcalc's prompt, as in a shell: Up and Down go through earlier
// lines, Left/Right/Home/End move in the line, and the history is kept between sessions.
//
// KeyDecoder and LineEditor are plain logic with no terminal code, so the tests can drive them.
// read_line() does the terminal part (POSIX raw mode and redrawing). On Windows, and when the
// terminal can't do it, read_line() falls back to std::getline; the Windows console has its own
// Up/Down history within a session.
#pragma once

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace matcalc {

enum class Key {
    None,
    Char,         // KeyEvent::ch is the byte to insert
    Enter,
    Backspace,
    Delete,       // the character under the cursor; Ctrl+D on a line with text
    Left,
    Right,
    Up,           // earlier line in the history
    Down,         // later line in the history
    Home,
    End,
    WordLeft,     // Ctrl+Left, Alt+B
    WordRight,    // Ctrl+Right, Alt+F
    KillToEnd,    // Ctrl+K
    KillToStart,  // Ctrl+U
    KillWordBack, // Ctrl+W
    Interrupt,    // Ctrl+C: abandon the line
    EndOfInput,   // Ctrl+D on an empty line
    ClearScreen,  // Ctrl+L
    Suspend,      // Ctrl+Z
};

struct KeyEvent {
    Key key = Key::None;
    char ch = 0;
};

/// Turns the bytes a terminal sends into key presses. Arrows and similar keys arrive as escape
/// sequences such as ESC [ A; feed() returns nothing until a sequence is complete.
class KeyDecoder {
public:
    std::optional<KeyEvent> feed(unsigned char c);
    /// Forget a half-read sequence (the Esc key pressed on its own).
    void reset() {
        state_ = State::Ground;
        params_.clear();
    }
    bool pending() const { return state_ != State::Ground; }

private:
    enum class State { Ground, Esc, Csi, Ss3 } state_ = State::Ground;
    std::string params_;
};

/// The line being typed, the cursor, and the history. Text is UTF-8; the cursor moves by whole
/// characters.
class LineEditor {
public:
    enum class Result { Editing, Done, Cancelled, EndOfInput };

    explicit LineEditor(std::size_t max_history = 1000) : max_(max_history) { start(); }

    /// Begin a new, empty line (history position back at the end).
    void start();
    /// Apply one key press. Done: the line is text(). ClearScreen and Suspend are left to the
    /// terminal code and change nothing here.
    Result apply(const KeyEvent& k);

    const std::string& text() const { return buf_; }
    std::size_t cursor() const { return cur_; } // byte offset into text()

    /// Remember a line that was entered. Empty lines and repeats of the previous line are skipped;
    /// returns whether it was added. The oldest lines go once there are more than max_history.
    bool add_history(const std::string& line);
    const std::vector<std::string>& history() const { return hist_; }

private:
    void set_line(const std::string& s);
    std::size_t prev_char(std::size_t i) const;
    std::size_t next_char(std::size_t i) const;
    std::size_t word_left(std::size_t i) const;
    std::size_t word_right(std::size_t i) const;

    std::size_t max_;
    std::vector<std::string> hist_;
    // While a line is edited: a copy of the history plus the new line at the end, so edits made
    // to a recalled line survive moving Up and Down (the saved history itself is not changed).
    std::vector<std::string> work_;
    std::size_t pos_ = 0;
    std::string buf_;
    std::size_t cur_ = 0;
};

/// Number of characters (not bytes) in UTF-8 text: the columns it takes, for the characters a
/// calculator uses.
std::size_t display_width(const std::string& s);

/// Shows the prompt and reads one line with editing and history. Returns nullopt at the end of
/// input (Ctrl+D on an empty line). Ctrl+C abandons the current line and starts a new one.
std::optional<std::string> read_line(LineEditor& ed, const std::string& prompt);

/// Where the history is kept: $MATCALC_HISTORY if set (set it empty to keep none), otherwise
/// ~/.matcalc_history. Empty when there is no home folder, and on Windows.
std::string history_path();
/// Reads a history file into the editor (a missing file is fine). Rewrites the file when it has
/// grown well past the editor's limit, so it does not grow forever.
void load_history(LineEditor& ed, const std::string& path);
/// Adds one line to the end of the history file.
void append_history(const std::string& path, const std::string& line);

} // namespace matcalc
