// =============================================================================
// NPAt SKq — correctness test: bit-exact agreement with the hardware FPU
// Author: Iouri Spiridonov
// Built on the NPAT concept: a number is an integer K with an explicit scale,
// not a normalized mantissa 1.M·2^e.
// =============================================================================
// No timing: every result of NPAt SKq is compared with the hardware result
// on all 64 bits of the double (all 32 bits of the float).
//   1. 5,000,000 pairs a + b: random bits, subnormals, zero, nearly equal
//      numbers of opposite signs, close and distant exponents;
//   2. 1,500,000 additions in long chains with repeated cancellation;
//   3. 4,000,000 additions with t = 24 against the hardware float;
//   4. sum_const(): 300,000 random sets (x1, x2, n), including subnormals,
//      exact ties and sign changes, and the six sets of npat_benchmark_const.cpp
//      with 16,384,000 additions each.
// Finite numbers only (no NaN, infinities, overflow); zero is +0.
// Build: MSVC Release x64 (or g++ -O2 -std=c++17).
// =============================================================================
#include "npat_skq.h"
#include <cstdio>
#include <cstring>
#include <cstdint>
#include <cmath>
#include <random>
#include <vector>
#include <utility>

static uint64_t bits(double x) { uint64_t u; std::memcpy(&u, &x, 8); return u; }
static double   from_bits(uint64_t u) { double x; std::memcpy(&x, &u, 8); return x; }
static uint32_t fbits(float x) { uint32_t u; std::memcpy(&u, &x, 4); return u; }
static bool     same(double a, double b) { return bits(a) == bits(b); }

static std::mt19937_64 rng(12345);

// A random finite double, no negative zero.
static double random_double(int kind) {
    for (;;) {
        uint64_t u = rng();
        if (kind == 1) u &= 0x800FFFFFFFFFFFFFULL;                    // subnormal (exponent field 0)
        if (kind == 2) {                                              // moderate exponent: 2^-60 .. 2^60
            int e = 1023 + (int)(rng() % 121) - 60;
            u = (u & 0x800FFFFFFFFFFFFFULL) | ((uint64_t)e << 52);
        }
        double x = from_bits(u);
        if (!std::isfinite(x) || u == 0x8000000000000000ULL) continue;
        if (std::fabs(x) > 1e300) continue;                           // keep sums away from overflow
        return x;
    }
}

// ---------- 1. pairs ----------
static long test_pairs(long count) {
    long bad = 0;
    for (long i = 0; i < count; ++i) {
        double a, b;
        switch (i % 6) {
        case 0: a = random_double(0); b = random_double(0); break;                 // random bits
        case 1: a = random_double(1); b = random_double(1 + (int)(rng() % 2)); break;  // subnormals
        case 2: a = random_double(2); b = 0.0; if (rng() & 1) std::swap(a, b); break;  // zero
        case 3: {                                                                  // nearly equal, opposite signs
            a = random_double(2);
            uint64_t u = bits(a) ^ 0x8000000000000000ULL;
            u += (int64_t)(rng() % 9) - 4;                                         // a few ulps away
            b = from_bits(u); if (!std::isfinite(b)) b = -a;
            break; }
        case 4: {                                                                  // close exponents
            a = random_double(2);
            b = std::ldexp(random_double(2), 0);
            int ea = std::ilogb(a), eb = std::ilogb(b);
            b = std::ldexp(b, ea - eb + (int)(rng() % 7) - 3);
            break; }
        default: a = random_double(2); b = random_double(0); break;               // distant exponents
        }
        if (bits(a) == 0x8000000000000000ULL || bits(b) == 0x8000000000000000ULL) continue;
        double hw = a + b;
        if (!std::isfinite(hw)) continue;
        double sk = npatskq::encode(npatskq::add(npatskq::decode(a), npatskq::decode(b)));
        if (!same(hw, sk)) {
            if (bad < 5) std::printf("    mismatch: %.17g + %.17g: HW %.17g SKq %.17g\n", a, b, hw, sk);
            ++bad;
        }
    }
    return bad;
}

// ---------- 2. chains with cancellation ----------
static long test_chains(long chains, int length) {
    long bad = 0;
    for (long c = 0; c < chains; ++c) {
        double hw = random_double(2);
        npatskq::Num s = npatskq::decode(hw);
        for (int i = 0; i < length; ++i) {
            double x;
            if (rng() & 1) {                                  // nearly cancel the running sum
                x = -hw * (1.0 + std::ldexp((double)(rng() % 1000) - 500, -40));
                if (rng() & 1) x = std::nextafter(-hw, (rng() & 1) ? 1e300 : -1e300);
            } else {
                x = std::ldexp(random_double(2), (int)(rng() % 41) - 20);
            }
            if (!std::isfinite(x) || bits(x) == 0x8000000000000000ULL) x = 1.0;
            double h2 = hw + x;
            if (!std::isfinite(h2) || std::fabs(h2) > 1e300) break;
            hw = h2;
            s = npatskq::add(s, npatskq::decode(x));
            if (!same(hw, npatskq::encode(s))) { ++bad; break; }
        }
    }
    return bad;
}

// ---------- 3. t = 24 against float ----------
static long test_float(long count) {
    long bad = 0;
    float hf = 0.0f;
    npatskq::Num s = npatskq::decode<24>(0.0);
    for (long i = 0; i < count; ++i) {
        if (i % 1000 == 0) { hf = 0.0f; s = npatskq::decode<24>(0.0); }
        // random float +-(1..2) * 2^k, k = -20..20 (results stay in the normal float range)
        float x = std::ldexp(1.0f + (float)(rng() >> 41) / 8388608.0f, (int)(rng() % 41) - 20);
        if (rng() & 1) x = -x;
        if (rng() % 4 == 0) x = -hf + std::ldexp((float)(rng() % 16) - 8, -10);  // cancellation
        hf = hf + x;
        s = npatskq::add<24>(s, npatskq::decode<24>((double)x));
        float sk = (float)npatskq::encode(s);
        if (fbits(hf) != fbits(sk) && !(hf == 0.0f && sk == 0.0f)) ++bad;
    }
    return bad;
}

// ---------- 4. sum_const() ----------
static bool const_case(double x1, double x2, int64_t n) {
    double hw = x1;
    for (int64_t i = 0; i < n; ++i) hw += x2;
    double sk = npatskq::encode(npatskq::sum_const(npatskq::decode(x1), npatskq::decode(x2), n));
    return same(hw, sk);
}
static long test_sum_const(long count) {
    long bad = 0;
    for (long i = 0; i < count; ++i) {
        double x1, x2;
        switch (i % 5) {
        case 0: x1 = random_double(2); x2 = std::ldexp(random_double(2), (int)(rng() % 60) - 30); break;
        case 1: x1 = random_double(1); x2 = random_double(1); break;                       // subnormals
        case 2: x1 = std::ldexp(1.0, (int)(rng() % 20)); x2 = std::ldexp(1.0, -(int)(rng() % 60)) * 3; break;  // exact ties
        case 3: x1 = random_double(2); x2 = -x1 * std::ldexp(1.0, -(int)(rng() % 12)); break;  // sign change
        default: x1 = random_double(2); x2 = random_double(2); break;
        }
        if (bits(x1) == 0x8000000000000000ULL || bits(x2) == 0x8000000000000000ULL) continue;
        int64_t n = 1 + (int64_t)(rng() % 3000);
        if (std::fabs(x1) + n * std::fabs(x2) > 1e300) continue;
        if (!const_case(x1, x2, n)) {
            if (bad < 5) std::printf("    mismatch: x1 = %.17g, x2 = %.17g, n = %lld\n", x1, x2, (long long)n);
            ++bad;
        }
    }
    return bad;
}

int main() {
    std::printf("====================================================================\n");
    std::printf(" NPAt SKq correctness test: bit-exact agreement with the hardware FPU\n");
    std::printf("====================================================================\n");
    long total = 0, b;

    b = test_pairs(5000000);       total += b;
    std::printf("1. 5,000,000 pairs (random bits, subnormals, zero, near-cancellation): %ld mismatches\n", b);

    b = test_chains(1500, 1000);   total += b;
    std::printf("2. 1,500,000 additions in chains with cancellation:                   %ld mismatches\n", b);

    b = test_float(4000000);       total += b;
    std::printf("3. 4,000,000 additions with t = 24 against hardware float:            %ld mismatches\n", b);

    b = test_sum_const(300000);    total += b;
    std::printf("4a. sum_const(): 300,000 random sets (x1, x2, n):                      %ld mismatches\n", b);

    struct Case { const char* name; double x1, x2; };
    const Case cases[] = {
        { "x1 = 100, x2 = -0.1", 100.0, -0.1 },
        { "subnormal addend", 1.00000000000000003e-300, -9.99999999999996945e-312 },
        { "0.125 / 0.625", 0.125, 0.625 },
        { "1234567 / 987654321", 1234567.0, 987654321.0 },
        { "e+200", -3.45678998765432109e200, 9.87654321234567852e200 },
        { "1e-300 / -3e-305", 1e-300, -3e-305 },
    };
    long cb = 0;
    for (const Case& c : cases) if (!const_case(c.x1, c.x2, 16384000)) { ++cb; std::printf("    mismatch: %s\n", c.name); }
    total += cb;
    std::printf("4b. sum_const(): six sets of npat_benchmark_const.cpp, 16,384,000 each: %ld mismatches\n", cb);

    std::printf("--------------------------------------------------------------------\n");
    std::printf(" Total mismatches: %ld %s\n", total, total == 0 ? "(all results bit-exact)" : "");
    std::printf("====================================================================\n");
    return total == 0 ? 0 : 1;
}
