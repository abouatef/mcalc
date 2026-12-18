#include "check.hpp"
#include "interpreter.hpp"

#include <sstream>

using namespace matcalc;

namespace {

Value eval(Interpreter& in, const std::string& s) { return in.evaluate(s); }

double diff(const Value& a, const Value& b) {
    if (a.rows() != b.rows() || a.cols() != b.cols()) return 1e300;
    double d = 0;
    for (std::size_t i = 0; i < a.rows(); ++i)
        for (std::size_t j = 0; j < a.cols(); ++j) d = std::max(d, std::abs(a(i, j) - b(i, j)));
    return d;
}

Value M(std::initializer_list<std::initializer_list<cplx>> rows) { return Value(rows); }

std::ostream& os_unused() {
    static std::ostringstream os;
    return os;
}

std::string run(Interpreter& in, const std::string& line) {
    std::ostringstream os;
    in.run_line(line, os);
    return os.str();
}

// Error message of a line, or "" if it succeeded.
std::string error_of(const std::string& line) {
    Interpreter in;
    std::ostringstream os;
    in.run_line(line, os);
    if (!in.had_error()) return "";
    const std::string s = os.str();
    const auto k = s.find("error: ");
    return k == std::string::npos ? s : s.substr(k + 7);
}

} // namespace

// The four examples on the old MatrixCalc welcome screen.
TEST(calc_legacy_examples) {
    Interpreter in;
    CHECK(diff(eval(in, "[1 2 3;4 5 6] + [1 2 3;4 5 6]"), M({{2, 4, 6}, {8, 10, 12}})) == 0);
    CHECK(diff(eval(in, "det([1 2+i;2 1+i])"), M({{cplx(-3, -1)}})) < 1e-15);
    CHECK(diff(eval(in, "[3 6;7 2]^2"), M({{51, 30}, {35, 46}})) == 0);
    // Cramer's example: the old program printed X1 = 2.665, X2 = -1.047 (wrong); correct is below.
    const Value x = eval(in, "[5 7;9 4] \\ [6;9]");
    CHECK(std::abs(x(0, 0) - 39.0 / 43.0) < 1e-15 && std::abs(x(1, 0) - 9.0 / 43.0) < 1e-15);
}

TEST(calc_numbers_and_precedence) {
    Interpreter in;
    CHECK(diff(eval(in, "1 + 2 * 3"), M({{7}})) == 0);
    CHECK(diff(eval(in, "(1 + 2) * 3"), M({{9}})) == 0);
    CHECK(diff(eval(in, "-2^2"), M({{-4}})) == 0);
    CHECK(diff(eval(in, "2^-1"), M({{0.5}})) == 0);
    CHECK(diff(eval(in, "2^3^2"), M({{64}})) == 0); // left to right, as MATLAB
    CHECK(diff(eval(in, "1e3 + 2.5E-1 + .5"), M({{1000.75}})) == 0);
    CHECK(diff(eval(in, "3i + 2j"), M({{cplx(0, 5)}})) == 0);
    CHECK(diff(eval(in, "i^2"), M({{-1}})) < 1e-15);
    CHECK(diff(eval(in, "i^2.75"), M({{std::pow(cplx(0, 1), 2.75)}})) < 1e-15); // old bug: gave 1
    CHECK(diff(eval(in, "10 / 4 \\ 5"), M({{2}})) < 1e-15); // (10/4) \ 5 = 5 / 2.5
    CHECK(diff(eval(in, "2.*3"), M({{6}})) == 0);
}

TEST(calc_matrix_literals) {
    Interpreter in;
    CHECK(diff(eval(in, "[1 -2]"), M({{1, -2}})) == 0);  // two elements
    CHECK(diff(eval(in, "[1 - 2]"), M({{-1}})) == 0);    // one
    CHECK(diff(eval(in, "[1 -2 + 3]"), M({{1, 1}})) == 0);
    CHECK(diff(eval(in, "[1  2]"), M({{1, 2}})) == 0);   // old bug: double space made 3 columns
    CHECK(diff(eval(in, "[1,2;3,4]"), M({{1, 2}, {3, 4}})) == 0);
    CHECK(diff(eval(in, "[1 2+3i; -i 4]"), M({{1, cplx(2, 3)}, {cplx(0, -1), 4}})) == 0);
    CHECK(diff(eval(in, "[[1;2] [3;4]]"), M({{1, 3}, {2, 4}})) == 0); // concatenation
    CHECK(diff(eval(in, "[[1 2]; [3 4]]"), M({{1, 2}, {3, 4}})) == 0);
    CHECK(diff(eval(in, "[1 2]'"), M({{1}, {2}})) == 0);
    CHECK(diff(eval(in, "[1 (2) 3]"), M({{1, 2, 3}})) == 0);
    CHECK(eval(in, "[]").rows() == 0);
    CHECK(diff(eval(in, "[1e-3 2E+2]"), M({{1e-3, 200}})) == 0);
    CHECK(error_of("[1 2; 3]").find("rows have different lengths") == 0);
    CHECK(error_of("[1 2").find("missing ]") == 0);
}

TEST(calc_variables_and_statements) {
    Interpreter in;
    std::string out = run(in, "A = [1 2; 3 4]; b = [5; 6]; x = A \\ b");
    CHECK(out.find("A =") == std::string::npos); // hidden by ;
    CHECK(out.find("x =") == 0);
    CHECK(diff(*in.get("x"), M({{-4}, {4.5}})) < 1e-14);
    run(in, "A * x - b");
    CHECK(diff(*in.get("ans"), M({{0}, {0}})) < 1e-14);
    CHECK(diff(eval(in, "ans + 1"), M({{1}, {1}})) < 1e-14);
    CHECK(run(in, "y = 3, z = y + 1").find("y = 3\nz = 4\n") == 0);
    CHECK(error_of("q + 1").find("unknown name 'q'") == 0);
    CHECK(error_of("pi = 3").find("built-in name") != std::string::npos);
    CHECK(error_of("1 2").find("missing operator") != std::string::npos);
}

TEST(calc_indexing_and_ranges) {
    Interpreter in;
    run(in, "A = [1 2 3; 4 5 6]");
    CHECK(diff(eval(in, "A(2, 3)"), M({{6}})) == 0);
    CHECK(diff(eval(in, "A(2)"), M({{4}})) == 0); // column by column
    CHECK(diff(eval(in, "A(:, 2)"), M({{2}, {5}})) == 0);
    CHECK(diff(eval(in, "A(1, :)"), M({{1, 2, 3}})) == 0);
    CHECK(diff(eval(in, "A(:, [3 1])"), M({{3, 1}, {6, 4}})) == 0);
    CHECK(diff(eval(in, "0:0.5:2"), M({{0, 0.5, 1, 1.5, 2}})) == 0);
    CHECK(diff(eval(in, "3:-1:1"), M({{3, 2, 1}})) == 0);
    CHECK(eval(in, "3:1").cols() == 0);
    CHECK(diff(eval(in, "sum(1:100)"), M({{5050}})) == 0);
    CHECK(error_of("A = [1 2]; A(3)").find("past the end") != std::string::npos);
    CHECK(error_of("A = [1 2]; A(0)").find("whole numbers from 1") != std::string::npos);
}

TEST(calc_linear_algebra) {
    Interpreter in;
    run(in, "A = [4 1 2; 1 5 3; 2 3 6]");
    CHECK(diff(eval(in, "A * inv(A)"), M({{1, 0, 0}, {0, 1, 0}, {0, 0, 1}})) < 1e-14);
    CHECK(std::abs(eval(in, "det(A)")(0, 0) - cplx(4 * (30 - 9) - (6 - 6) + 2 * (3 - 10))) < 1e-12);
    CHECK(diff(eval(in, "rank([1 2; 2 4])"), M({{1}})) == 0);
    CHECK(diff(eval(in, "rank([0 1; 0 2])"), M({{1}})) == 0); // old bug: said 2
    CHECK(diff(eval(in, "trace(A)"), M({{15}})) == 0);
    CHECK(diff(eval(in, "A^0"), M({{1, 0, 0}, {0, 1, 0}, {0, 0, 1}})) == 0);
    CHECK(diff(eval(in, "A^-1"), eval(in, "inv(A)")) < 1e-15);
    CHECK(diff(eval(in, "[1 2; 3 4] / [1 2; 3 4]"), M({{1, 0}, {0, 1}})) < 1e-14);
    // Least squares for a tall system: best line through (0,1), (1,3), (2,5) is exact: 1 + 2x.
    CHECK(diff(eval(in, "[1 0; 1 1; 1 2] \\ [1; 3; 5]"), M({{1}, {2}})) < 1e-14);
    // Eigenvalues: symmetric -> real; rotation -> +-i.
    const Value e = eval(in, "eig([2 0; 0 3])");
    CHECK(e.rows() == 2 && e.cols() == 1);
    CHECK(std::abs(e(0, 0) * e(1, 0) - cplx(6)) < 1e-14);
    CHECK(std::abs(eval(in, "norm(A * eigvec(A) - eigvec(A) * diag(eig(A)))")(0, 0)) < 1e-13);
    CHECK(diff(eval(in, "diag([1 2])"), M({{1, 0}, {0, 2}})) == 0);
    CHECK(diff(eval(in, "diag([1 2; 3 4])"), M({{1}, {4}})) == 0);
    CHECK(std::abs(eval(in, "norm([3 4])")(0, 0) - cplx(5)) < 1e-15);
    CHECK(std::abs(eval(in, "norm([1 2; 3 4])")(0, 0) - cplx(5.4649857042190426)) < 1e-12); // largest singular value
    CHECK(error_of("inv([1 2; 2 4])").find("singular") != std::string::npos);
    CHECK(error_of("det([1 2 3])").find("square") != std::string::npos);
    CHECK(error_of("[1 2] * [3 4]").find("inner sizes") != std::string::npos);
}

TEST(calc_rref_and_steps) {
    Interpreter in;
    CHECK(diff(eval(in, "rref([1 2 3; 4 5 6; 7 8 9])"), M({{1, 0, -1}, {0, 1, 2}, {0, 0, 0}})) < 1e-14);
    std::string out = run(in, "rref_steps([2 4; 1 3])");
    CHECK(out.find("Step 1: R1 = R1 / 2") == 0);
    CHECK(out.find("Step 2: R2 = R2 - R1") != std::string::npos);
    CHECK(out.find("ans =") != std::string::npos);
    CHECK(diff(*in.get("ans"), M({{1, 0}, {0, 1}})) < 1e-15);
}

TEST(calc_polynomials_and_fft) {
    Interpreter in;
    const Value r = eval(in, "roots([1 -3 2])");
    CHECK(r.rows() == 2 && std::abs(r(0, 0) * r(1, 0) - cplx(2)) < 1e-14 && std::abs(r(0, 0) + r(1, 0) - cplx(3)) < 1e-14);
    CHECK(diff(eval(in, "polyval([1 -3 2], [0 1 2 3])"), M({{2, 0, 0, 2}})) == 0);
    CHECK(diff(eval(in, "polyfit([0 1 2], [1 3 5], 1)"), M({{2, 1}})) < 1e-14);
    CHECK(diff(eval(in, "fft([1 0 0 0])"), M({{1, 1, 1, 1}})) < 1e-15);
    CHECK(diff(eval(in, "ifft(fft([1 2 3 4 5]))"), M({{1, 2, 3, 4, 5}})) < 1e-14);
    CHECK(diff(eval(in, "fft([1; 1])"), M({{2}, {0}})) < 1e-15);
}

TEST(calc_elementwise_and_functions) {
    Interpreter in;
    CHECK(diff(eval(in, "[1 2 3] .* [4 5 6]"), M({{4, 10, 18}})) == 0);
    CHECK(diff(eval(in, "[1 2 3] .^ 2"), M({{1, 4, 9}})) == 0);
    CHECK(diff(eval(in, "2 ./ [1 2 4]"), M({{2, 1, 0.5}})) == 0);
    CHECK(diff(eval(in, "[1 2] + 1"), M({{2, 3}})) == 0);
    CHECK(diff(eval(in, "abs([3+4i -2])"), M({{5, 2}})) == 0);
    CHECK(diff(eval(in, "[1+i 2]'"), M({{cplx(1, -1)}, {2}})) == 0);
    CHECK(diff(eval(in, "[1+i 2].'"), M({{cplx(1, 1)}, {2}})) == 0);
    CHECK(diff(eval(in, "size(zeros(2, 3))"), M({{2, 3}})) == 0);
    CHECK(diff(eval(in, "eye(2)"), M({{1, 0}, {0, 1}})) == 0);
    CHECK(diff(eval(in, "max([3 -7 5])"), M({{5}})) == 0);
    CHECK(diff(eval(in, "min([1 2; -3 4])"), M({{-3, 2}})) == 0);
    CHECK(diff(eval(in, "mean([1 2 3 4])"), M({{2.5}})) == 0);
    CHECK(diff(eval(in, "linspace(0, 1, 5)"), M({{0, 0.25, 0.5, 0.75, 1}})) == 0);
    CHECK(std::abs(eval(in, "exp(i*pi)")(0, 0) + 1.0) < 1e-15);
    const Value r = eval(in, "rand(3, 4)");
    CHECK(r.rows() == 3 && r.cols() == 4);
    CHECK(error_of("[1 2] + [1 2 3]").find("sizes do not match") == 0);
    CHECK(error_of("det(1, 2)").find("det takes 1 argument") == 0);
    CHECK(error_of("zeros(1e9)").find("too large") != std::string::npos);
}

TEST(calc_display) {
    CHECK(Interpreter::display("x", Value(1, 1, cplx(5)), 5) == "x = 5\n");
    CHECK(Interpreter::display("z", Value(1, 1, cplx(1, -2)), 5) == "z = 1 - 2i\n");
    CHECK(Interpreter::display("A", M({{1, 22}, {333, 4}}), 5) == "A =\n     1    22\n   333     4\n");
    CHECK(Interpreter::display("e", Value(0, 0), 5) == "e = [](0x0)\n");
    // Rounding noise in the imaginary part is shown as a real number.
    CHECK(Interpreter::display("v", Value(1, 1, cplx(2, 1e-17)), 5) == "v = 2\n");
}

TEST(calc_commands) {
    Interpreter in;
    run(in, "a = 1; b = [1 2]");
    CHECK(run(in, "vars").find("a  1x1") != std::string::npos);
    run(in, "clear a");
    CHECK(in.get("a") == nullptr && in.get("b") != nullptr);
    run(in, "format long");
    CHECK(run(in, "pi").find("3.14159265358979") != std::string::npos);
    run(in, "format short");
    CHECK(run(in, "pi") == "ans = 3.1416\n");
    // A command followed by more statements on the same line.
    CHECK(run(in, "format long, pi").find("3.14159265358979") != std::string::npos);
    CHECK(run(in, "format short; x = 2, timing off") == "x = 2\n");
    CHECK(in.get("x") != nullptr && in.digits() == 5);
    run(in, "clear = [1, 2]"); // a variable called clear, not the command
    CHECK(in.get("clear") != nullptr && in.get("clear")->cols() == 2);
    run(in, "clear clear");
    CHECK(in.get("clear") == nullptr);
    CHECK(!in.run_line("exit, 1", os_unused()));
    CHECK(run(in, "help").find("Operators") != std::string::npos);
    CHECK(run(in, "help det").find("determinant") != std::string::npos);
    std::ostringstream os;
    CHECK(!in.run_line("exit", os));
    CHECK(in.run_line("1 + 1", os));
    // Error marker under the right character.
    CHECK(run(in, "1 + * 2") == "1 + * 2\n    ^\nerror: unexpected '*'\n");
}
