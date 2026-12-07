#pragma once
// Tiny dependency-free test harness.

#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

namespace test {

struct Case {
    const char* name;
    std::function<void()> fn;
};
std::vector<Case>& registry();
extern int failures;

struct Registrar {
    Registrar(const char* name, std::function<void()> fn) { registry().push_back({name, std::move(fn)}); }
};

}  // namespace test

#define TEST_CAT2(a, b) a##b
#define TEST_CAT(a, b) TEST_CAT2(a, b)
#define TEST_CASE(name)                                                                  \
    static void TEST_CAT(test_fn_, __LINE__)();                                         \
    static test::Registrar TEST_CAT(test_reg_, __LINE__)(name, TEST_CAT(test_fn_, __LINE__)); \
    static void TEST_CAT(test_fn_, __LINE__)()

#define CHECK(cond)                                                                       \
    do {                                                                                  \
        if (!(cond)) {                                                                    \
            std::printf("    FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);              \
            ++test::failures;                                                             \
        }                                                                                 \
    } while (0)

#define CHECK_NEAR(a, b, tol)                                                             \
    do {                                                                                  \
        double va_ = double(a), vb_ = double(b);                                          \
        if (!(std::fabs(va_ - vb_) <= double(tol))) {                                     \
            std::printf("    FAIL %s:%d: %s = %g, expected %g +- %g\n", __FILE__, __LINE__, \
                        #a, va_, vb_, double(tol));                                       \
            ++test::failures;                                                             \
        }                                                                                 \
    } while (0)
