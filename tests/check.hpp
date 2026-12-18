// Minimal test harness: TEST(name) { CHECK(...); } and a main() in test_main.cpp.
#pragma once

#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

namespace check {

struct Test {
    const char* name;
    void (*fn)();
};

inline std::vector<Test>& registry() {
    static std::vector<Test> r;
    return r;
}
inline int& failures() {
    static int f = 0;
    return f;
}
inline const char*& current() {
    static const char* c = "";
    return c;
}

struct Register {
    Register(const char* name, void (*fn)()) { registry().push_back({name, fn}); }
};

inline void fail(const char* file, int line, const std::string& msg) {
    ++failures();
    std::printf("  FAIL %s (%s:%d): %s\n", current(), file, line, msg.c_str());
}

} // namespace check

#define TEST(name)                                                                                                     \
    static void name();                                                                                                \
    static check::Register name##_reg(#name, name);                                                                    \
    static void name()

#define CHECK(cond)                                                                                                    \
    do {                                                                                                               \
        if (!(cond)) check::fail(__FILE__, __LINE__, #cond);                                                           \
    } while (0)

// |a - b| <= tol, for real or complex values.
#define CHECK_CLOSE(a, b, tol)                                                                                         \
    do {                                                                                                               \
        const auto ca_ = (a);                                                                                          \
        const auto cb_ = (b);                                                                                          \
        if (!(std::abs(ca_ - cb_) <= (tol)))                                                                           \
            check::fail(__FILE__, __LINE__,                                                                            \
                        std::string(#a " vs " #b ": difference ") + std::to_string(double(std::abs(ca_ - cb_))));      \
    } while (0)

#define CHECK_THROWS(expr, Exception)                                                                                  \
    do {                                                                                                               \
        bool thrown_ = false;                                                                                          \
        try {                                                                                                          \
            (void)(expr);                                                                                              \
        } catch (const Exception&) {                                                                                   \
            thrown_ = true;                                                                                            \
        } catch (...) {                                                                                                \
        }                                                                                                              \
        if (!thrown_) check::fail(__FILE__, __LINE__, #expr " did not throw " #Exception);                             \
    } while (0)
