// matcalc: interactive matrix calculator.
//
//   matcalc                 interactive (type help)
//   matcalc script.m        run the lines of a file
//   matcalc -e "det(magic)" run one line
//   ... | matcalc           run lines from a pipe
#include "interpreter.hpp"
#include "lineedit.hpp"

#include <fstream>
#include <iostream>
#include <string>

#ifdef _WIN32
#include <io.h>
static bool interactive() { return _isatty(_fileno(stdin)) != 0; }
#else
#include <unistd.h>
static bool interactive() { return isatty(STDIN_FILENO) != 0; }
#endif

// The interactive prompt: line editing, and Up/Down through earlier lines (kept between sessions).
static int run_terminal(matcalc::Interpreter& in) {
    matcalc::LineEditor ed;
    const std::string hist = matcalc::history_path();
    if (!hist.empty()) matcalc::load_history(ed, hist);
    while (auto line = matcalc::read_line(ed, ">> ")) {
        if (ed.add_history(*line) && !hist.empty()) matcalc::append_history(hist, *line);
        if (!in.run_line(*line, std::cout)) return 0;
    }
    return 0;
}

// Scripts and pipes: no prompt, and stop at the first error.
static int run_stream(matcalc::Interpreter& in, std::istream& is) {
    std::string line;
    while (std::getline(is, line)) {
        if (!in.run_line(line, std::cout)) return 0;
        if (in.had_error()) return 1;
    }
    return 0;
}

int main(int argc, char** argv) {
    matcalc::Interpreter in;
    if (argc == 3 && std::string(argv[1]) == "-e") {
        in.run_line(argv[2], std::cout);
        return in.had_error() ? 1 : 0;
    }
    if (argc == 2 && std::string(argv[1]) != "-h" && std::string(argv[1]) != "--help") {
        std::ifstream f(argv[1]);
        if (!f) {
            std::cerr << "matcalc: cannot open " << argv[1] << "\n";
            return 2;
        }
        return run_stream(in, f);
    }
    if (argc != 1) {
        std::cout << "usage: matcalc [script | -e \"line\"]\n";
        return argc == 2 ? 0 : 2;
    }
    const bool tty = interactive();
    if (tty)
        std::cout << "matcalc: matrix calculator. Type help for the list of operations, exit to leave.\n"
                     "Example:  A = [5 7; 9 4];  x = A \\ [6; 9]\n"
                     "Up and Down arrows recall earlier lines.\n\n";
    return tty ? run_terminal(in) : run_stream(in, std::cin);
}
