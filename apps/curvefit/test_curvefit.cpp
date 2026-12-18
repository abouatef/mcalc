#include "check.hpp"
#include "curvefit.hpp"

#include <sstream>

using namespace curvefit;

TEST(curvefit_reads_points) {
    std::istringstream is("x,y\n# a comment\n0 1\n1, 3\n\n2;5\n  -1.5e1\t+2\n");
    const auto p = read_points(is);
    CHECK(p.size() == 4);
    CHECK(p[0].x == 0 && p[0].y == 1);
    CHECK(p[2].x == 2 && p[2].y == 5);
    CHECK(p[3].x == -15 && p[3].y == 2);
    std::istringstream bad("0 1\n1 2 3\n");
    CHECK_THROWS(read_points(bad), std::runtime_error);
    std::istringstream bad2("0 1\nfoo bar\n");
    CHECK_THROWS(read_points(bad2), std::runtime_error);
}

TEST(curvefit_round_trip_file) {
    std::vector<Point> p{{0.1, -2}, {1e-9, 3.25}, {1234.5, 7}};
    std::ostringstream os;
    write_points(os, p);
    std::istringstream is(os.str());
    const auto q = read_points(is);
    CHECK(q.size() == 3);
    for (std::size_t k = 0; k < 3; ++k) CHECK(q[k].x == p[k].x && q[k].y == p[k].y);
}

TEST(curvefit_fits) {
    // Through every point: a parabola y = x^2 - 2 through 3 points.
    auto f = fit({{-1, -1}, {0, -2}, {2, 2}}, -1);
    CHECK(bool(f) && f.degree == 2);
    CHECK_CLOSE(f.coeffs[0], -2.0, 1e-12);
    CHECK(std::abs(f.coeffs[1]) < 1e-12);
    CHECK_CLOSE(f.coeffs[2], 1.0, 1e-12);
    CHECK(equation(f.coeffs, 6).find("y = x^2") == 0);
    const auto r = real_roots(f.coeffs);
    CHECK(r.size() == 2 && std::abs(r[0] + std::sqrt(2.0)) < 1e-12 && std::abs(r[1] - std::sqrt(2.0)) < 1e-12);
    // Best line (the old program's second mode): slope and intercept by the textbook formula.
    auto line = fit({{0, 1.1}, {1, 2.9}, {2, 5.1}, {3, 6.9}, {4, 9.0}}, 1);
    CHECK(bool(line));
    CHECK_CLOSE(line.coeffs[1], 1.98, 1e-12);
    CHECK_CLOSE(line.coeffs[0], 1.04, 1e-12);
    // A single point: a constant.
    auto one = fit({{3, 4}}, -1);
    CHECK(bool(one) && one.coeffs.size() == 1 && one.coeffs[0] == 4);
}

TEST(curvefit_explains_failures) {
    CHECK(fit({}, -1).error.find("add at least one point") == 0);
    // The old program's "There are two Points with the same x".
    auto dup = fit({{1, 0}, {1, 2}, {3, 1}}, -1);
    CHECK(!dup && dup.error.find("same x (1)") != std::string::npos);
    CHECK(bool(fit({{1, 0}, {1, 2}, {3, 1}}, 1))); // a line through them is fine
    auto few = fit({{0, 0}, {1, 1}}, 3);
    CHECK(!few && few.error.find("needs at least 4 points") != std::string::npos);
}

TEST(curvefit_cleans_rounding_noise) {
    // Symmetric points: the exact fit has no odd terms; rounding leaves tiny ones.
    auto f = fit({{-6, -3}, {-3, 2.5}, {0, 1}, {3, 2.5}, {6, -3}}, -1);
    CHECK(bool(f));
    const auto c = clean_coefficients(f.coeffs, f.xmax);
    CHECK(c[1] == 0 && c[3] == 0);
    CHECK(c[0] != 0 && c[2] != 0 && c[4] != 0);
    CHECK(clean_coefficients({1, 1e-3}, 1)[1] == 1e-3); // a small but real term stays
}

TEST(curvefit_says_when_a_degree_adds_nothing) {
    // x symmetric around 0 and a lopsided part that is a straight line: the best cubic has no
    // x^3 term, which looked like "degree 3 gives the same parabola as degree 2".
    const std::vector<Point> sym{{-6, -3}, {-3, 2.5}, {0, 1}, {3, 3.5}, {6, -1}};
    auto f3 = fit(sym, 3);
    CHECK(bool(f3));
    auto c3 = clean_coefficients(f3.coeffs, f3.xmax);
    CHECK(c3[3] == 0 && c3[2] != 0);
    CHECK(lower_degree_note(c3, 3) ==
          "For these points the best degree-3 curve has no x^3 term, so it is the same as degree 2.");
    CHECK(lower_degree_note(c3, 2).empty());
    CHECK(real_roots(c3).size() == 2); // the raw coefficients' 1e-17 x^3 would add a root near 1e16
    CHECK(lower_degree_note({1, 2, 0, 0}, 3) ==
          "For these points the best degree-3 curve has no terms above x^1, so it is the same as degree 1.");
    CHECK(lower_degree_note({5, 0}, 1).find("degree 0 (a flat line)") != std::string::npos);

    // The window's starting example: every degree 0..5 uses its top term.
    const std::vector<Point> ex{{-6, -4}, {-4, 2}, {-1.5, 3}, {1, 0.5}, {3.5, 2.5}, {6, 1}};
    for (int d = 0; d <= 5; ++d) {
        auto f = fit(ex, d);
        CHECK(bool(f));
        CHECK(lower_degree_note(clean_coefficients(f.coeffs, f.xmax), f.degree).empty());
    }
}
