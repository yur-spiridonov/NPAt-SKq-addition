// =============================================================================
// NPAt SKq benchmark: a result bit-exact with IEEE 754 double addition,
// computed on the integer ALU
// Author: Iouri Spiridonov
// Built on the NPAT concept: a number is an integer K with an explicit scale,
// not a normalized mantissa 1.M·2^e.
// =============================================================================
// Contestants (all must give the same result bit for bit):
//   HW double       — hardware FPU, the reference result;
//   SoftFloat-lite  — software IEEE 754 addition, Berkeley SoftFloat 3e algorithm
//                     without NaN/infinity/flags/other rounding modes (sf_lite.h);
//   NPAt SKq        — npat_skq.h, numbers kept in the SKq format (E, Kx);
//   NPAt SKq (double inputs) — the same, but every input arrives as a double
//                     and is converted inside the loop.
// Three tests, each with the same number of additions (16384 x PASSES):
//   1. x1 + x2 + x2 + ... (the same addend every time), general add();
//   2. sum of an array of random addends;
//   3. heavy cancellation: every second addition nearly cancels the sum.
// The special case of a constant addend (function sum_const()) has its own
// benchmark: npat_benchmark_const.cpp.
// Time is measured in processor cycles (rdtsc), median of RUNS runs.
// Build: MSVC Release x64 (or g++ -O2 -std=c++17).
// =============================================================================
#include "npat_skq.h"
#include "sf_lite.h"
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
static const double  X1 = 100.0;          // test 1: initial value
static const double  X2 = -0.1;           // test 1: addend
static const int     N = 16384;           // tests 2, 3: array length
static const int     PASSES = 1000;       // passes over the array (tests 2, 3)
static const int     RUNS = 7;            // repetitions, the median is reported
static const uint64_t SEED = 7;           // random generator seed (tests 2, 3)

using npatskq::Num;
static bool same_bits(double a, double b) { uint64_t x, y; memcpy(&x, &a, 8); memcpy(&y, &b, 8); return x == y; }
static uint64_t bits(double x) { uint64_t u; memcpy(&u, &x, 8); return u; }
static double median(std::vector<double> v) { std::sort(v.begin(), v.end()); return v[v.size() / 2]; }

// ---------- Test 1: x1 + x2 + x2 + ... ----------
NOINLINE static double hw_const(double x1, double x2, int64_t n) {
    double a = x1;
    for (int64_t i = 0; i < n; ++i) a += x2;
    return a;
}
NOINLINE static double sfl_const(double x1, double x2, int64_t n) {
    uint64_t a = bits(x1), b = bits(x2);
    for (int64_t i = 0; i < n; ++i) a = sflite::add(a, b);
    double r; memcpy(&r, &a, 8); return r;
}
NOINLINE static double skq_const(double x1, double x2, int64_t n) {
    Num a = npatskq::decode(x1), b = npatskq::decode(x2);
    for (int64_t i = 0; i < n; ++i) a = npatskq::add(a, b);
    return npatskq::encode(a);
}

// ---------- Tests 2, 3: sum of an array ----------
NOINLINE static double hw_sum(const double* x, int n, int p) {
    double a = 0;
    for (int k = 0; k < p; ++k) for (int i = 0; i < n; ++i) a += x[i];
    return a;
}
NOINLINE static double sfl_sum(const uint64_t* x, int n, int p) {
    uint64_t a = 0;
    for (int k = 0; k < p; ++k) for (int i = 0; i < n; ++i) a = sflite::add(a, x[i]);
    double r; memcpy(&r, &a, 8); return r;
}
NOINLINE static double skq_sum(const Num* x, int n, int p) {
    Num a = npatskq::decode(0.0);
    for (int k = 0; k < p; ++k) for (int i = 0; i < n; ++i) a = npatskq::add(a, x[i]);
    return npatskq::encode(a);
}
NOINLINE static double skq_sum_dbl(const double* x, int n, int p) {     // inputs arrive as double
    Num a = npatskq::decode(0.0);
    for (int k = 0; k < p; ++k) for (int i = 0; i < n; ++i) a = npatskq::add(a, npatskq::decode(x[i]));
    return npatskq::encode(a);
}

struct Result { double cycles[4]; double value[4]; };
static const char* NAMES[4] = { "HW double (FPU)        ", "SoftFloat-lite         ",
                                "NPAt SKq               ", "NPAt SKq (double input)" };

static Result run_const(double X1v, double X2v) {
    const int64_t n = (int64_t)N * PASSES;
    g_x1 = X1v; g_x2 = X2v;
    std::vector<double> t[3]; Result r{};
    for (int k = 0; k < RUNS; ++k) {
        uint64_t t0, t1;
        double x1 = g_x1, x2 = g_x2;          // re-read every run: nothing can be computed in advance
        BARRIER(); t0 = __rdtsc(); r.value[0] = hw_const(x1, x2, n);  g_sink = r.value[0]; t1 = __rdtsc(); BARRIER(); t[0].push_back((double)(t1 - t0) / n);
        x1 = g_x1; x2 = g_x2;
        BARRIER(); t0 = __rdtsc(); r.value[1] = sfl_const(x1, x2, n); g_sink = r.value[1]; t1 = __rdtsc(); BARRIER(); t[1].push_back((double)(t1 - t0) / n);
        x1 = g_x1; x2 = g_x2;
        BARRIER(); t0 = __rdtsc(); r.value[2] = skq_const(x1, x2, n); g_sink = r.value[2]; t1 = __rdtsc(); BARRIER(); t[2].push_back((double)(t1 - t0) / n);
    }
    for (int i = 0; i < 3; ++i) r.cycles[i] = median(t[i]);
    r.cycles[3] = r.cycles[2]; r.value[3] = r.value[2];     // one constant addend: converted once
    return r;
}
static Result run_array(const std::vector<double>& x) {
    std::vector<uint64_t> u(N); std::vector<Num> s(N);
    for (int i = 0; i < N; ++i) { u[i] = bits(x[i]); s[i] = npatskq::decode(x[i]); }
    const double n = (double)N * PASSES;
    std::vector<double> t[4]; Result r{};
    for (int k = 0; k < RUNS; ++k) {
        uint64_t t0, t1;
        BARRIER(); t0 = __rdtsc(); r.value[0] = hw_sum(x.data(), N, PASSES);      g_sink = r.value[0]; t1 = __rdtsc(); BARRIER(); t[0].push_back((t1 - t0) / n);
        BARRIER(); t0 = __rdtsc(); r.value[1] = sfl_sum(u.data(), N, PASSES);     g_sink = r.value[1]; t1 = __rdtsc(); BARRIER(); t[1].push_back((t1 - t0) / n);
        BARRIER(); t0 = __rdtsc(); r.value[2] = skq_sum(s.data(), N, PASSES);     g_sink = r.value[2]; t1 = __rdtsc(); BARRIER(); t[2].push_back((t1 - t0) / n);
        BARRIER(); t0 = __rdtsc(); r.value[3] = skq_sum_dbl(x.data(), N, PASSES); g_sink = r.value[3]; t1 = __rdtsc(); BARRIER(); t[3].push_back((t1 - t0) / n);
    }
    for (int i = 0; i < 4; ++i) r.cycles[i] = median(t[i]);
    return r;
}
static void print(const char* title, const Result& r) {
    printf("\n%s\n", title);
    printf("  %s : %6.2f cycles/add   result %.17g\n", NAMES[0], r.cycles[0], r.value[0]);
    for (int i = 1; i < 4; ++i)
        printf("  %s : %6.2f cycles/add   bit-exact with HW: %s\n", NAMES[i], r.cycles[i], same_bits(r.value[0], r.value[i]) ? "yes" : "NO");
}

int main() {
#ifdef _MSC_VER
    SetThreadAffinityMask(GetCurrentThread(), 1);
    SetPriorityClass(GetCurrentProcess(), HIGH_PRIORITY_CLASS);
#endif
    printf("====================================================================\n");
    printf(" NPAt SKq vs IEEE 754: %d additions per test, median of %d runs\n", N * PASSES, RUNS);
    printf("====================================================================\n");

    // Test 2 data: random addends +-(1..2) * 2^k, k = -20..20
    std::mt19937_64 g(SEED);
    std::vector<double> xs(N), xc(N);
    for (int i = 0; i < N; ++i) {
        uint64_t r1 = g(), r2 = g(), r3 = g();
        xs[i] = ((r3 & 1) ? -1 : 1) * std::ldexp(1.0 + (double)(r1 >> 11) * (1.0 / 9007199254740992.0), (int)(r2 % 41) - 20);
    }
    // Test 3 data: odd steps nearly cancel the running sum
    double s = 0;
    for (int i = 0; i < N; ++i) {
        uint64_t r1 = g(), r2 = g();
        double t = std::ldexp(1.0 + (double)(r1 >> 11) * (1.0 / 9007199254740992.0), (int)(r2 % 21));
        if (i % 2) { uint64_t r3 = g(), r4 = g(), r5 = g();
                     t = std::ldexp(1.0 + (double)(r3 >> 11) * (1.0 / 9007199254740992.0), -(int)(r4 % 30)) * ((r5 & 1) ? -1 : 1) - s; }
        xc[i] = t; s += t;
    }

    Result r1 = run_const(X1, X2);  print("Test 1: x1 + x2 + x2 + ...  (x1 = 100, x2 = -0.1)", r1);
    Result r2 = run_array(xs);    print("Test 2: sum of an array of random addends", r2);
    Result r3 = run_array(xc);    print("Test 3: heavy cancellation (every second addition nearly cancels the sum)", r3);

    printf("\nAll three tests: mean cycles/add and speed relative to SoftFloat-lite (geometric mean)\n");
    for (int i = 0; i < 4; ++i) {
        double mean = (r1.cycles[i] + r2.cycles[i] + r3.cycles[i]) / 3;
        double gm = std::cbrt((r1.cycles[1] / r1.cycles[i]) * (r2.cycles[1] / r2.cycles[i]) * (r3.cycles[1] / r3.cycles[i]));
        printf("  %s : %6.2f   x%.2f\n", NAMES[i], mean, gm);
    }

    printf("====================================================================\n");
    return 0;
}
