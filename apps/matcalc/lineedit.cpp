#include "lineedit.hpp"

#include <cerrno>
#include <cstdlib>
#include <fstream>
#include <iostream>

#ifndef _WIN32
#include <csignal>
#include <poll.h>
#include <sys/ioctl.h>
#include <termios.h>
#include <unistd.h>
#endif

namespace matcalc {

// ---------------------------------------------------------------------------------------------
// Key decoding

std::optional<KeyEvent> KeyDecoder::feed(unsigned char c) {
    auto key = [](Key k) { return std::optional<KeyEvent>(KeyEvent{k, 0}); };
    switch (state_) {
    case State::Ground:
        switch (c) {
        case 27: state_ = State::Esc; return std::nullopt;
        case '\r':
        case '\n': return key(Key::Enter);
        case 127:
        case 8: return key(Key::Backspace);
        case 1: return key(Key::Home);         // Ctrl+A
        case 2: return key(Key::Left);         // Ctrl+B
        case 3: return key(Key::Interrupt);    // Ctrl+C
        case 4: return key(Key::EndOfInput);   // Ctrl+D (the editor makes it Delete if the line has text)
        case 5: return key(Key::End);          // Ctrl+E
        case 6: return key(Key::Right);        // Ctrl+F
        case 11: return key(Key::KillToEnd);   // Ctrl+K
        case 12: return key(Key::ClearScreen); // Ctrl+L
        case 14: return key(Key::Down);        // Ctrl+N
        case 16: return key(Key::Up);          // Ctrl+P
        case 21: return key(Key::KillToStart); // Ctrl+U
        case 23: return key(Key::KillWordBack); // Ctrl+W
        case 26: return key(Key::Suspend);     // Ctrl+Z
        case '\t': return KeyEvent{Key::Char, ' '};
        default:
            if (c < 32) return std::nullopt; // other control keys do nothing
            return KeyEvent{Key::Char, static_cast<char>(c)};
        }
    case State::Esc:
        if (c == '[') {
            state_ = State::Csi;
            return std::nullopt;
        }
        if (c == 'O') {
            state_ = State::Ss3;
            return std::nullopt;
        }
        state_ = State::Ground; // Alt+key arrives as ESC key
        if (c == 'b') return key(Key::WordLeft);
        if (c == 'f') return key(Key::WordRight);
        if (c == 127 || c == 8) return key(Key::KillWordBack);
        return std::nullopt;
    case State::Csi:
        if (c >= 0x30 && c <= 0x3f) { // digits and ';' of e.g. ESC [ 1 ; 5 C
            if (params_.size() < 16) params_ += static_cast<char>(c);
            return std::nullopt;
        }
        if (c >= 0x40 && c <= 0x7e) { // the final letter
            const std::string p = params_;
            reset();
            // Ctrl or Alt held with an arrow: ESC [ 1 ; 5 C (Ctrl), ESC [ 1 ; 3 C (Alt), ESC [ 5 C.
            const bool ctrl = p == "1;5" || p == "5" || p == "1;3";
            switch (c) {
            case 'A': return key(Key::Up);
            case 'B': return key(Key::Down);
            case 'C': return key(ctrl ? Key::WordRight : Key::Right);
            case 'D': return key(ctrl ? Key::WordLeft : Key::Left);
            case 'H': return key(Key::Home);
            case 'F': return key(Key::End);
            case '~':
                if (p == "1" || p == "7") return key(Key::Home);
                if (p == "4" || p == "8") return key(Key::End);
                if (p == "3") return key(Key::Delete);
                return std::nullopt; // Insert, Page Up/Down, function keys
            default: return std::nullopt;
            }
        }
        if (c < 0x20 || c > 0x7e) reset(); // not a valid sequence
        return std::nullopt;
    case State::Ss3:
        reset();
        switch (c) {
        case 'A': return key(Key::Up);
        case 'B': return key(Key::Down);
        case 'C': return key(Key::Right);
        case 'D': return key(Key::Left);
        case 'H': return key(Key::Home);
        case 'F': return key(Key::End);
        default: return std::nullopt;
        }
    }
    return std::nullopt;
}

// ---------------------------------------------------------------------------------------------
// Editing

namespace {
bool continuation(char c) { return (static_cast<unsigned char>(c) & 0xC0) == 0x80; } // UTF-8 middle byte
bool space(char c) { return c == ' ' || c == '\t'; }
} // namespace

std::size_t display_width(const std::string& s) {
    std::size_t n = 0;
    for (char c : s) n += !continuation(c);
    return n;
}

void LineEditor::start() {
    work_ = hist_;
    work_.emplace_back();
    pos_ = work_.size() - 1;
    buf_.clear();
    cur_ = 0;
}

void LineEditor::set_line(const std::string& s) {
    buf_ = s;
    cur_ = buf_.size();
}

std::size_t LineEditor::prev_char(std::size_t i) const {
    if (i == 0) return 0;
    --i;
    while (i > 0 && continuation(buf_[i])) --i;
    return i;
}

std::size_t LineEditor::next_char(std::size_t i) const {
    if (i >= buf_.size()) return buf_.size();
    ++i;
    while (i < buf_.size() && continuation(buf_[i])) ++i;
    return i;
}

std::size_t LineEditor::word_left(std::size_t i) const {
    while (i > 0 && space(buf_[i - 1])) --i;
    while (i > 0 && !space(buf_[i - 1])) --i;
    return i;
}

std::size_t LineEditor::word_right(std::size_t i) const {
    while (i < buf_.size() && space(buf_[i])) ++i;
    while (i < buf_.size() && !space(buf_[i])) ++i;
    return i;
}

LineEditor::Result LineEditor::apply(const KeyEvent& k) {
    switch (k.key) {
    case Key::Char:
        buf_.insert(cur_, 1, k.ch);
        ++cur_;
        break;
    case Key::Enter: return Result::Done;
    case Key::Interrupt: return Result::Cancelled;
    case Key::EndOfInput:
        if (buf_.empty()) return Result::EndOfInput;
        [[fallthrough]];
    case Key::Delete:
        buf_.erase(cur_, next_char(cur_) - cur_);
        break;
    case Key::Backspace: {
        const std::size_t p = prev_char(cur_);
        buf_.erase(p, cur_ - p);
        cur_ = p;
        break;
    }
    case Key::Left: cur_ = prev_char(cur_); break;
    case Key::Right: cur_ = next_char(cur_); break;
    case Key::Home: cur_ = 0; break;
    case Key::End: cur_ = buf_.size(); break;
    case Key::WordLeft: cur_ = word_left(cur_); break;
    case Key::WordRight: cur_ = word_right(cur_); break;
    case Key::KillToEnd: buf_.erase(cur_); break;
    case Key::KillToStart:
        buf_.erase(0, cur_);
        cur_ = 0;
        break;
    case Key::KillWordBack: {
        const std::size_t p = word_left(cur_);
        buf_.erase(p, cur_ - p);
        cur_ = p;
        break;
    }
    case Key::Up:
        if (pos_ > 0) {
            work_[pos_] = buf_;
            set_line(work_[--pos_]);
        }
        break;
    case Key::Down:
        if (pos_ + 1 < work_.size()) {
            work_[pos_] = buf_;
            set_line(work_[++pos_]);
        }
        break;
    case Key::None:
    case Key::ClearScreen:
    case Key::Suspend: break;
    }
    return Result::Editing;
}

bool LineEditor::add_history(const std::string& line) {
    if (line.find_first_not_of(" \t") == std::string::npos) return false;
    if (!hist_.empty() && hist_.back() == line) return false;
    hist_.push_back(line);
    if (hist_.size() > max_) hist_.erase(hist_.begin(), hist_.begin() + static_cast<std::ptrdiff_t>(hist_.size() - max_));
    return true;
}

// ---------------------------------------------------------------------------------------------
// History file

std::string history_path() {
#ifdef _WIN32
    return {};
#else
    if (const char* p = std::getenv("MATCALC_HISTORY")) return p;
    const char* home = std::getenv("HOME");
    if (!home || !*home) return {};
    return std::string(home) + "/.matcalc_history";
#endif
}

void load_history(LineEditor& ed, const std::string& path) {
    std::ifstream f(path);
    if (!f) return;
    std::size_t lines = 0;
    for (std::string line; std::getline(f, line); ++lines) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        ed.add_history(line);
    }
    f.close();
    if (lines > 2 * ed.history().size() + 100) { // trim the file to what is kept
        std::ofstream out(path, std::ios::trunc);
        for (const auto& h : ed.history()) out << h << '\n';
    }
    ed.start();
}

void append_history(const std::string& path, const std::string& line) {
    std::ofstream f(path, std::ios::app);
    if (f) f << line << '\n';
}

// ---------------------------------------------------------------------------------------------
// Terminal

#ifdef _WIN32

std::optional<std::string> read_line(LineEditor&, const std::string& prompt) {
    std::cout << prompt << std::flush;
    std::string line;
    if (!std::getline(std::cin, line)) return std::nullopt;
    return line;
}

#else

namespace {

std::optional<std::string> plain_read(const std::string& prompt) {
    std::cout << prompt << std::flush;
    std::string line;
    if (!std::getline(std::cin, line)) return std::nullopt;
    return line;
}

class RawMode {
public:
    RawMode() {
        if (tcgetattr(STDIN_FILENO, &orig_) != 0) return;
        termios raw = orig_;
        raw.c_iflag &= ~tcflag_t(BRKINT | ICRNL | INPCK | ISTRIP | IXON);
        raw.c_cflag |= CS8;
        raw.c_lflag &= ~tcflag_t(ECHO | ICANON | IEXTEN | ISIG);
        raw.c_cc[VMIN] = 1;
        raw.c_cc[VTIME] = 0;
        ok_ = tcsetattr(STDIN_FILENO, TCSADRAIN, &raw) == 0;
    }
    ~RawMode() { restore(); }
    RawMode(const RawMode&) = delete;
    RawMode& operator=(const RawMode&) = delete;
    bool ok() const { return ok_; }
    void restore() {
        if (ok_) tcsetattr(STDIN_FILENO, TCSADRAIN, &orig_);
    }
    void again() {
        if (ok_) {
            termios raw;
            tcgetattr(STDIN_FILENO, &raw);
            raw.c_iflag &= ~tcflag_t(BRKINT | ICRNL | INPCK | ISTRIP | IXON);
            raw.c_lflag &= ~tcflag_t(ECHO | ICANON | IEXTEN | ISIG);
            tcsetattr(STDIN_FILENO, TCSADRAIN, &raw);
        }
    }

private:
    termios orig_{};
    bool ok_ = false;
};

void put(const std::string& s) {
    std::size_t done = 0;
    while (done < s.size()) {
        const ssize_t n = ::write(STDOUT_FILENO, s.data() + done, s.size() - done);
        if (n <= 0) return;
        done += static_cast<std::size_t>(n);
    }
}

std::size_t columns() {
    winsize ws{};
    if (ioctl(STDOUT_FILENO, TIOCGWINSZ, &ws) == 0 && ws.ws_col > 0) return ws.ws_col;
    return 80;
}

// Redraws the prompt and line, which may wrap over several rows. `row` is the row of the cursor,
// counted from the prompt's row, after the last draw; `at_end` puts the cursor after the text.
void redraw(const std::string& prompt, const LineEditor& ed, std::size_t& row, bool at_end = false) {
    const std::size_t width = columns();
    std::string out;
    if (row > 0) out += "\x1b[" + std::to_string(row) + "A";
    out += "\r\x1b[J" + prompt + ed.text();
    const std::size_t total = display_width(prompt) + display_width(ed.text());
    const std::size_t at = at_end ? total : display_width(prompt) + display_width(ed.text().substr(0, ed.cursor()));
    // At exactly the end of a row the terminal waits to wrap; move to the next row explicitly.
    if (total > 0 && total % width == 0) out += "\r\n";
    const std::size_t end_row = total / width, cur_row = at / width, cur_col = at % width;
    if (end_row > cur_row) out += "\x1b[" + std::to_string(end_row - cur_row) + "A";
    out += "\r";
    if (cur_col > 0) out += "\x1b[" + std::to_string(cur_col) + "C";
    row = cur_row;
    put(out);
}

} // namespace

std::optional<std::string> read_line(LineEditor& ed, const std::string& prompt) {
    const char* term = std::getenv("TERM");
    if (!isatty(STDIN_FILENO) || !isatty(STDOUT_FILENO) || !term || std::string(term) == "dumb")
        return plain_read(prompt);
    std::cout << std::flush;
    RawMode raw;
    if (!raw.ok()) return plain_read(prompt);

    ed.start();
    KeyDecoder dec;
    std::size_t row = 0;
    redraw(prompt, ed, row);
    while (true) {
        unsigned char c;
        const ssize_t n = ::read(STDIN_FILENO, &c, 1);
        if (n <= 0) {
            if (n < 0 && errno == EINTR) continue;
            put("\r\n");
            return std::nullopt; // the terminal went away
        }
        auto k = dec.feed(c);
        if (!k) {
            if (dec.pending() && c == 27) { // the Esc key on its own sends nothing more
                pollfd p{STDIN_FILENO, POLLIN, 0};
                if (poll(&p, 1, 50) == 0) dec.reset();
            }
            continue;
        }
        if (k->key == Key::ClearScreen) {
            put("\x1b[H\x1b[2J");
            row = 0;
            redraw(prompt, ed, row);
            continue;
        }
        if (k->key == Key::Suspend) {
            redraw(prompt, ed, row, true);
            put("\r\n");
            raw.restore();
            std::raise(SIGTSTP); // stops here until "fg"
            raw.again();
            row = 0;
            redraw(prompt, ed, row);
            continue;
        }
        switch (ed.apply(*k)) {
        case LineEditor::Result::Editing: redraw(prompt, ed, row); break;
        case LineEditor::Result::Done:
            redraw(prompt, ed, row, true);
            put("\r\n");
            return ed.text();
        case LineEditor::Result::Cancelled:
            redraw(prompt, ed, row, true);
            put("^C\r\n");
            ed.start();
            row = 0;
            redraw(prompt, ed, row);
            break;
        case LineEditor::Result::EndOfInput: put("\r\n"); return std::nullopt;
        }
    }
}

#endif

} // namespace matcalc
