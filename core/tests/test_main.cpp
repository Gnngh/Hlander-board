#include <cstring>

#include "test.hpp"

namespace test {
std::vector<Case>& registry() {
    static std::vector<Case> r;
    return r;
}
int failures = 0;
}  // namespace test

int main(int argc, char** argv) {
    const char* filter = argc > 1 ? argv[1] : nullptr;
    int run = 0, failedCases = 0;
    for (const auto& c : test::registry()) {
        if (filter && !std::strstr(c.name, filter)) continue;
        std::printf("[ RUN  ] %s\n", c.name);
        const int before = test::failures;
        try {
            c.fn();
        } catch (const std::exception& e) {
            std::printf("    EXCEPTION: %s\n", e.what());
            ++test::failures;
        }
        const bool ok = test::failures == before;
        failedCases += !ok;
        std::printf("[ %s ] %s\n", ok ? " OK " : "FAIL", c.name);
        ++run;
    }
    std::printf("\n%d test cases, %d failed, %d failed checks\n", run, failedCases, test::failures);
    return test::failures == 0 ? 0 : 1;
}
