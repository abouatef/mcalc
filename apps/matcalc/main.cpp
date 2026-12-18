// matcalc: interactive matrix calculator.
//
//   matcalc                 interactive (type help)
//   matcalc script.m        run the lines of a file
//   matcalc -e "det(magic)" run one line
//   ... | matcalc           run lines from a pipe
#include "interpreter.hpp"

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

static int run_stream(matcalc::Interpreter& in, std::istream& is, bool prompt) {
    std::string line;
    while (true) {
        if (prompt) std::cout << ">> " << std::flush;
        if (!std::getline(is, line)) break;
        if (!in.run_line(line, std::cout)) return 0;
        if (in.had_error() && !prompt) return 1; // scripts stop at the first error
    }
    if (prompt) std::cout << "\n";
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
        return run_stream(in, f, false);
    }
    if (argc != 1) {
        std::cout << "usage: matcalc [script | -e \"line\"]\n";
        return argc == 2 ? 0 : 2;
    }
    const bool tty = interactive();
    if (tty)
        std::cout << "matcalc: matrix calculator. Type help for the list of operations, exit to leave.\n"
                     "Example:  A = [5 7; 9 4];  x = A \\ [6; 9]\n\n";
    return run_stream(in, std::cin, tty);
}
