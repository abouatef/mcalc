#include "check.hpp"
#include "util.hpp"

#include <mcalc/io.hpp>

using mc::cplx;
using mc::Matrix;
using mc::parse_matrix;

TEST(parse_basic) {
    CHECK((parse_matrix<double>("[1 2 3;4 5 6]") == Matrix<double>{{1, 2, 3}, {4, 5, 6}}));
    CHECK((parse_matrix<double>("1, 2; 3, 4") == Matrix<double>{{1, 2}, {3, 4}}));
    CHECK((parse_matrix<double>("[1 2\n 3 4]") == Matrix<double>{{1, 2}, {3, 4}}));
    CHECK((parse_matrix<double>("[ -1.5e-3  +2 ; 3. .5 ;]") == Matrix<double>{{-1.5e-3, 2}, {3, 0.5}}));
    CHECK(parse_matrix<double>("[]").empty());
    CHECK((parse_matrix<double>("42") == Matrix<double>{{42}}));
}

// Legacy bug 9: a doubled space added a phantom zero element.
TEST(legacy_extra_spaces) {
    auto A = parse_matrix<double>("[1  2   3]");
    CHECK(A.rows() == 1 && A.cols() == 3);
}

// Legacy bug 6: a first row over 100 elements overflowed the heap.
TEST(legacy_long_row) {
    std::string s = "[";
    for (int i = 0; i < 500; ++i) s += std::to_string(i) + " ";
    s += "]";
    auto A = parse_matrix<double>(s);
    CHECK(A.cols() == 500 && A(0, 499) == 499);
}

TEST(parse_complex_forms) {
    auto A = parse_matrix<cplx>("[1+2i 2-i -3j i; -i 3i+2 -2.5e1-1e-1j 4]");
    CHECK(A(0, 0) == cplx(1, 2));
    CHECK(A(0, 1) == cplx(2, -1));
    CHECK(A(0, 2) == cplx(0, -3));
    CHECK(A(0, 3) == cplx(0, 1));
    CHECK(A(1, 0) == cplx(0, -1));
    CHECK(A(1, 1) == cplx(2, 3));
    CHECK(A(1, 2) == cplx(-25, -0.1));
    CHECK(A(1, 3) == cplx(4, 0));
}

TEST(parse_errors) {
    CHECK_THROWS(parse_matrix<double>("[1 2;3]"), mc::parse_error);       // ragged rows
    CHECK_THROWS(parse_matrix<cplx>("[1 + 2i]"), mc::parse_error);        // spaces inside an element
    CHECK_THROWS(parse_matrix<double>("[1 2i]"), mc::parse_error);        // complex in a real matrix
    CHECK_THROWS(parse_matrix<double>("[1 abc]"), mc::parse_error);
    CHECK_THROWS(parse_matrix<double>("[1 2"), mc::parse_error);
    CHECK_THROWS(parse_matrix<cplx>("[1+2i+3]"), mc::parse_error);        // two real parts
    CHECK_THROWS(parse_matrix<cplx>("[2i3i]"), mc::parse_error);
    CHECK_THROWS(parse_matrix<double>("[--1]"), mc::parse_error);
    CHECK_THROWS(parse_matrix<double>("[1e999]"), mc::parse_error);
    try {
        parse_matrix<double>("[1 2; 3 x]");
        CHECK(false);
    } catch (const mc::parse_error& e) {
        CHECK(e.pos == 8);
    }
}

TEST(format_and_round_trip) {
    CHECK(mc::format_scalar(cplx(2, 3)) == "2+3i");
    CHECK(mc::format_scalar(cplx(2, -1)) == "2-i");
    CHECK(mc::format_scalar(cplx(0, 1)) == "i");
    CHECK(mc::format_scalar(cplx(0, -2.5)) == "-2.5i");
    CHECK(mc::format_scalar(-0.0) == "0");
    Matrix<cplx> A{{cplx(1, 2), cplx(0, -1)}, {3, cplx(-0.25, 1e-7)}};
    CHECK(mc::to_string(A) == "[1+2i -i; 3 -0.25+1e-07i]");
    CHECK(parse_matrix<cplx>(mc::to_string(A, 17)) == A);
    auto R = testutil::random_matrix<double>(5, 4);
    CHECK(parse_matrix<double>(mc::to_string(R, 17)) == R);
}
