// =============================================================================
// NPAt SKq benchmark, special case: a constant addend x1 + x2 + x2 + ...
// Author: Iouri Spiridonov
// Built on the NPAT concept: a number is an integer K with an explicit scale,
// not a normalized mantissa 1.M·2^e.
// =============================================================================
// The same sum on six sets of input data close to the earlier published results
// of this repository, 16384 x PASSES additions each:
//   HW double            — hardware FPU, the reference result;
//   NPAt SKq sum_const() — a speed-up possible only when one of the addends does
//                          not change: the aligned addend is computed once per binade.
// The general algorithm add() on such data is measured in npat_benchmark.cpp (test 1).
// All results must be bit-exact with the hardware FPU.
// Time is measured in processor cycles (rdtsc), median of RUNS runs.
// Build: MSVC Release x64 (or g++ -O2 -std=c++17).
// =============================================================================
#include "npat_skq.h"
#include <cstdio>
#include <cstring>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
#ifdef _MSC_VER
#include <intrin.h>
#include <windows.h>
#define NOINLINE __declspec(noinline)
#else
#include <x86intrin.h>
#define NOINLINE __attribute__((noinline))
#endif
// The compiler must not move or reuse the measured calls between the timer readings:
// inputs are re-read from volatile variables in every run, results go to a volatile sink.
#ifdef _MSC_VER
#define BARRIER() _ReadWriteBarrier()
#else
#define BARRIER() asm volatile("" ::: "memory")
#endif
static volatile double g_x1, g_x2, g_sink;

// ---------- [INPUT DATA] ----------
static const int     N = 16384;           // additions per set: N x PASSES
static const int     PASSES = 1000;
static const int     RUNS = 7;            // repetitions, the median is reported

using npatskq::Num;
static bool same_bits(double a, double b) { uint64_t x, y; memcpy(&x, &a, 8); memcpy(&y, &b, 8); return x == y; }
static double median(std::vector<double> v) { std::sort(v.begin(), v.end()); return v[v.size() / 2]; }

// ---------- x1 + x2 + x2 + ... ----------
NOINLINE static double hw_const(double x1, double x2, int64_t n) {
    double a = x1;
    for (int64_t i = 0; i < n; ++i) a += x2;
    return a;
}
NOINLINE static double skq_const_fast(double x1, double x2, int64_t n) {   // special case: sum_const()
    return npatskq::encode(npatskq::sum_const(npatskq::decode(x1), npatskq::decode(x2), n));
}

// cycles/values: [0] hardware FPU, [1] sum_const()
struct Result { double cycles[2]; double value[2]; };

static Result run_const(double X1v, double X2v) {
    const int64_t n = (int64_t)N * PASSES;
    g_x1 = X1v; g_x2 = X2v;
    std::vector<double> t[2]; Result r{};
    for (int k = 0; k < RUNS; ++k) {
        uint64_t t0, t1;
        double x1 = g_x1, x2 = g_x2;          // re-read every run: nothing can be computed in advance
        BARRIER(); t0 = __rdtsc(); r.value[0] = hw_const(x1, x2, n);       g_sink = r.value[0]; t1 = __rdtsc(); BARRIER(); t[0].push_back((double)(t1 - t0) / n);
        x1 = g_x1; x2 = g_x2;
        BARRIER(); t0 = __rdtsc(); r.value[1] = skq_const_fast(x1, x2, n); g_sink = r.value[1]; t1 = __rdtsc(); BARRIER(); t[1].push_back((double)(t1 - t0) / n);
    }
    for (int i = 0; i < 2; ++i) r.cycles[i] = median(t[i]);
    return r;
}
int main() {
#ifdef _MSC_VER
    SetThreadAffinityMask(GetCurrentThread(), 1);
    SetPriorityClass(GetCurrentProcess(), HIGH_PRIORITY_CLASS);
#endif
    printf("====================================================================\n");
    printf(" NPAt SKq, special case: constant addend, %d additions per set,\n", N * PASSES);
    printf(" median of %d runs\n", RUNS);
    printf("====================================================================\n");

    // ---------- Constant addend: the special case sum_const() ----------
    // The earlier version of this repository reported only this special case.
    // Input data close to the earlier published results.
    struct Case { const char* name; double x1, x2; };
    const Case cases[] = {
        { "x1 = 100, x2 = -0.1", 100.0, -0.1 },
        { "subnormal addend (x2 = -9.999e-312)", 1.00000000000000003e-300, -9.99999999999996945e-312 },
        { "normal fractional (0.125 / 0.625)", 0.125, 0.625 },
        { "large integers (e+06 / e+09)", 1234567.0, 987654321.0 },
        { "extreme magnitude (e+200)", -3.45678998765432109e200, 9.87654321234567852e200 },
        { "small normal, subtraction (1e-300/-3e-305)", 1e-300, -3e-305 },
    };
    printf("\nx1 + x2 + x2 + ...   time per addition, rdtsc ticks (less is faster)\n\n");
    printf("  %-43s %8s  %11s  %12s   %s\n", "",      "Hardware", "NPAt SKq",    "sum_const()", "same result");
    printf("  %-43s %8s  %11s  %12s   %s\n", "Input", "FPU",      "sum_const()", "vs FPU",      "as FPU");
    for (const Case& c : cases) {
        Result rc = run_const(c.x1, c.x2);
        bool all = same_bits(rc.value[0], rc.value[1]);
        printf("  %-43s %8.2f  %11.2f  %5.2fx faster   %s\n", c.name, rc.cycles[0], rc.cycles[1],
               rc.cycles[0] / rc.cycles[1], all ? "yes" : "NO");
    }
    printf("\n  Hardware FPU          - hardware double addition, the reference result.\n");
    printf("  NPAt SKq sum_const()  - speed-up possible only when one of the addends does\n");
    printf("                          not change: the aligned addend is computed once per binade.\n");
    printf("  sum_const() vs FPU    - how many times sum_const() is faster than the FPU.\n");
    printf("  same result as FPU    - all 64 bits of the sum_const() result equal the FPU result.\n");
    printf("  The general algorithm add() and addition in general: npat_benchmark.cpp.\n");
    printf("====================================================================\n");
    return 0;
}
