// curvefit: fit a polynomial to points from a file or a pipe.
//
//   curvefit points.csv              polynomial through every point
//   curvefit -d 2 points.csv         least-squares polynomial of degree 2
//   curvefit --line points.csv       least-squares straight line (degree 1)
//   curvefit -d 3 --at 2.5 points.csv   also the fitted value at x = 2.5
//   printf "0 1\n1 3\n2 5\n" | curvefit
//
// Points: one "x y" pair per line (spaces, tabs, commas or semicolons; # starts a comment).
#include "curvefit.hpp"

#include <charconv>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

int usage(int code) {
    std::fprintf(code ? stderr : stdout,
                 "usage: curvefit [-d DEGREE | --line] [--at X]... [--digits N] [points-file]\n"
                 "Fits a polynomial to the points (one \"x y\" pair per line) and prints it.\n"
                 "Without -d the polynomial passes through every point.\n");
    return code;
}

bool number(const std::string& s, double& v) {
    const auto r = std::from_chars(s.data(), s.data() + s.size(), v);
    return r.ec == std::errc() && r.ptr == s.data() + s.size();
}

} // namespace

int main(int argc, char** argv) {
    int degree = -1, digits = 6;
    std::vector<double> at;
    std::string file;
    for (int k = 1; k < argc; ++k) {
        const std::string a = argv[k];
        double v = 0;
        if ((a == "-d" || a == "--degree" || a == "--at" || a == "--digits") && k + 1 < argc) {
            if (!number(argv[++k], v)) {
                std::fprintf(stderr, "curvefit: %s needs a number\n", a.c_str());
                return 2;
            }
            if (a == "--at") at.push_back(v);
            else if (v < 0 || v != static_cast<int>(v) || v > 50) {
                std::fprintf(stderr, "curvefit: %s needs a whole number from 0 to 50\n", a.c_str());
                return 2;
            } else if (a == "--digits") digits = std::max(1, static_cast<int>(v));
            else degree = static_cast<int>(v);
        } else if (a == "--line") {
            degree = 1;
        } else if (a == "-h" || a == "--help") {
            return usage(0);
        } else if (!a.empty() && a[0] == '-' && a != "-") {
            return usage(2);
        } else if (file.empty()) {
            file = a;
        } else {
            return usage(2);
        }
    }

    std::vector<curvefit::Point> pts;
    try {
        if (file.empty() || file == "-") {
            pts = curvefit::read_points(std::cin);
        } else {
            std::ifstream f(file);
            if (!f) {
                std::fprintf(stderr, "curvefit: cannot open %s\n", file.c_str());
                return 2;
            }
            pts = curvefit::read_points(f);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "curvefit: %s\n", e.what());
        return 1;
    }

    const auto f = curvefit::fit(pts, degree);
    if (!f) {
        std::fprintf(stderr, "curvefit: %s\n", f.error.c_str());
        return 1;
    }
    std::printf("points:  %zu\n", pts.size());
    std::printf("degree:  %zu (%s)\n", f.degree,
                degree < 0 ? "through every point" : "least squares");
    const auto cleaned = curvefit::clean_coefficients(f.coeffs, f.xmax);
    std::printf("%s\n", curvefit::equation(cleaned, digits).c_str());
    if (const auto note = curvefit::lower_degree_note(cleaned, f.degree); !note.empty())
        std::printf("note: %s\n", note.c_str());
    std::printf("rms error: %.*g\n", digits, f.poly->rms_error());
    std::printf("coefficients, highest power first:");
    for (std::size_t k = cleaned.size(); k-- > 0;) std::printf(" %.*g", 17, cleaned[k]);
    std::printf("\n");
    const auto roots = curvefit::real_roots(cleaned); // not the raw ones: rounding noise in a top
                                                      // term would add a root near 1e16
    if (!roots.empty()) {
        std::printf("crosses y = 0 at x =");
        for (double r : roots) std::printf(" %.*g", digits, r);
        std::printf("\n");
    }
    for (double x : at) std::printf("y(%g) = %.*g\n", x, digits, f(x));
    return 0;
}
