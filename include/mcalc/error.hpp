// Exceptions thrown by mcalc. Everything derives from mc::error.
#pragma once

#include <cstddef>
#include <stdexcept>
#include <string>

namespace mc {

struct error : std::runtime_error {
    using std::runtime_error::runtime_error;
};

/// Operand sizes do not fit the operation (e.g. adding 2x3 to 3x2).
struct dimension_error : error {
    using error::error;
};

/// The matrix is singular (or numerically so) and the operation needs it not to be.
struct singular_error : error {
    using error::error;
};

/// Text could not be read as a matrix; pos is the 0-based offset of the problem.
struct parse_error : error {
    std::size_t pos;
    parse_error(const std::string& what, std::size_t position)
        : error(what + " (at character " + std::to_string(position + 1) + ")"), pos(position) {}
};

} // namespace mc
