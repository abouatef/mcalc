// matcalc: a small MATLAB-style matrix calculator on top of mcalc.
//
// Every value is a complex matrix (a number is 1 x 1). A line holds one or more statements,
// separated by ',' (show the result) or ';' (hide it):
//
//   A = [1 2; 3 4];  b = [5; 6];  x = A \ b
//   det(A), inv(A), A', A^3, eig(A), rank(A), rref_steps(A)
//
// Interpreter::run_line runs a line and prints to a stream; Interpreter::evaluate returns the
// value of one expression (for tests and other programs).
#pragma once

#include <mcalc/matrix.hpp>

#include <complex>
#include <cstddef>
#include <map>
#include <ostream>
#include <random>
#include <stdexcept>
#include <string>

namespace matcalc {

using cplx = std::complex<double>;
using Value = mc::Matrix<cplx>;

/// An error in what the user typed, with the character position it refers to (if known).
struct CalcError : std::runtime_error {
    std::size_t pos;
    explicit CalcError(const std::string& msg, std::size_t p = std::string::npos) : std::runtime_error(msg), pos(p) {}
};

class Interpreter {
public:
    Interpreter();

    /// Runs one line, printing results (and errors, with a marker under the position) to out.
    /// Returns false when the line was "exit" or "quit". Sets had_error() if the line failed.
    bool run_line(const std::string& line, std::ostream& out);
    bool had_error() const noexcept { return had_error_; }

    /// Value of one expression (no assignment, no printing); also stored in ans. Throws CalcError
    /// or mc::error.
    Value evaluate(const std::string& expr);

    void set(const std::string& name, Value v);
    const Value* get(const std::string& name) const;
    const std::map<std::string, Value>& variables() const noexcept { return vars_; }

    /// Significant digits shown ("format short": 5, "format long": 15).
    int digits() const noexcept { return digits_; }

    /// MATLAB-style display: "x = 5", or the name on its own line and the matrix below it.
    static std::string display(const std::string& name, const Value& v, int digits);

    /// Text for "help".
    static const char* help_text();

    std::mt19937_64& rng() noexcept { return rng_; }

private:
    bool run_command(const std::string& line, std::ostream& out, bool& keep_going);

    std::map<std::string, Value> vars_;
    int digits_ = 5;
    bool timing_ = false;
    bool had_error_ = false;
    std::mt19937_64 rng_{std::random_device{}()};
};

} // namespace matcalc
