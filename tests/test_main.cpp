#include "check.hpp"

#include <cstring>
#include <exception>

// Usage: mcalc_tests [substring]   runs the tests whose name contains substring (all by default).
int main(int argc, char** argv) {
    const char* filter = argc > 1 ? argv[1] : "";
    int run = 0;
    for (const auto& t : check::registry()) {
        if (!std::strstr(t.name, filter)) continue;
        check::current() = t.name;
        const int before = check::failures();
        try {
            t.fn();
        } catch (const std::exception& e) {
            check::fail(__FILE__, __LINE__, std::string("unexpected exception: ") + e.what());
        }
        std::printf("%s %s\n", check::failures() == before ? "  ok  " : "  FAIL", t.name);
        ++run;
    }
    std::printf("\n%d tests, %d failed checks\n", run, check::failures());
    return check::failures() == 0 && run > 0 ? 0 : 1;
}
