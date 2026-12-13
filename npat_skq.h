// =============================================================================
// NPAt SKq — floating-point addition on the integer ALU, bit-exact with IEEE 754
// Author: Iouri Spiridonov
// Built on the NPAT concept: a number is an integer K with an explicit scale,
// not a normalized mantissa 1.M·2^e.
// =============================================================================
//
// Name: S — sign (part of Kx), K — integer, q — flag "non-zero bits were shifted out".
//
// A number is stored as two fields:
//
//     E   — exponent, stored with a bias of 1074, so E >= 0 for every double
//     Kx  — signed 64-bit integer in two's complement, Kx = ±K·8: K shifted
//           left by 3 bits; the 3 low bits are the adder's working room,
//           q is written into the lowest of them during an addition
//
//     X = ±K · μ,  μ = 2^(E - 1074) — the scale (unit interval),
//     K = |Kx| / 8;   zero: Kx = 0, E = 0
//
// K and μ are the same quantities as in the NPAT concept; Kx is K with its
// sign, written into the adder register.
//
// The three low bits of Kx are zero in a stored number. They are simply the
// three low bits of Kx, the lowest of which is the extra flag q.
//
// One addition:
//   1. Alignment. The operand with the smaller exponent is shifted right by
//      the exponent difference d with an ARITHMETIC shift. For any sign this
//      gives the lower bound (floor) of the shifted value. q = 1 if any
//      non-zero bits were shifted out.
//   2. Sum. c = A + Bs (Bs = B shifted by d). Addition and subtraction are the same operation:
//      the sign is part of the number (two's complement), no magnitude
//      comparison, no sign logic. The exact sum lies in [c, c + 1).
//   3. Normalization. Carry: shift right by 1 (the lost bit goes to q).
//      Lost leading bits: shift left. Sign and magnitude are never separated.
//   4. Rounding to nearest-even, directly in two's complement:
//      c = c | q;  k0 = (c >> 3) & 1 (lowest bit of K);  K = (c + 3 + k0) >> 3:
//      K + 1 if the dropped part is > 1/2, or = 1/2 and K is odd.
//
// The operands of every addition are the already rounded results, exactly as
// in IEEE 754, so the result matches IEEE 754 double addition bit for bit.
//
// Precision: the template parameter t (bits of K, 4..53) defaults to 53
// (IEEE 754 double). For t = 24 the result matches IEEE 754 float for numbers
// in the float range. The exponent range is always that of double.
// Finite numbers only: no NaN, infinities or overflow.
// =============================================================================
#pragma once
#include <cstdint>
#include <cstring>
#include <cmath>
#ifdef _MSC_VER
#include <intrin.h>
#define SKQ_INLINE __forceinline
#else
#define SKQ_INLINE inline __attribute__((always_inline))
#endif

namespace npatskq {

constexpr int EBIAS = 1074;      // stored exponent E = e + 1074 >= 0
constexpr int EMIN  = 0;         // smallest exponent (subnormals and zero)
constexpr int EXTRA = 3;         // extra bits of the adder register

struct Num { int E; int64_t Kx; };

// Number of significant bits of x (x != 0).
SKQ_INLINE int bitlen(uint64_t x) {
#ifdef _MSC_VER
    unsigned long i; _BitScanReverse64(&i, x); return (int)i + 1;
#else
    return 64 - __builtin_clzll(x);
#endif
}

// double -> Num. For t < 53 the mantissa is rounded to t bits (nearest-even).
template <int t = 53>
SKQ_INLINE Num decode(double x) {
    static_assert(t >= 4 && t <= 53, "t must be 4..53");
    uint64_t b; std::memcpy(&b, &x, 8);
    const int ex = (int)((b >> 52) & 0x7FF);
    uint64_t M = b & ((1ULL << 52) - 1);
    int E;
    if (ex == 0) E = EMIN; else { M |= 1ULL << 52; E = ex - 1; }
    if (t < 53) {                                    // round 53 -> t bits
        const int sh = (t < 53) ? 53 - t : 1;        // (the 1 is never used: keeps the shifts valid for t = 53)
        M = (M + ((1ULL << (sh - 1)) - 1) + ((M >> sh) & 1)) >> sh;
        E += sh;
    }
    const int64_t v  = (int64_t)(M << EXTRA);
    const int64_t sg = -(int64_t)(b >> 63);           // 0 for +, -1 for -
    Num n; n.Kx = (v ^ sg) - sg;                      // two's complement, no branch
    n.E = (M == 0) ? EMIN : E;                       // zero always has the smallest exponent
    return n;
}

// Num -> double.
SKQ_INLINE double encode(const Num& a) {
    const int64_t s = a.Kx >> 63;
    const uint64_t K = (uint64_t)((a.Kx ^ s) - s) >> EXTRA;
    const double v = std::ldexp((double)K, a.E - EBIAS);
    return s ? -v : v;
}

// Alignment, sum and normalization, all in two's complement.
// Output: register c (t + 3 bits, normalized), its exponent Ec and the flag q.
// The exact sum is (c + f) · 2^(Ec - 1074), 0 <= f < 1, and f > 0 only if q = 1.
template <int t = 53>
SKQ_INLINE int64_t sum_core(int Ea, int64_t xa, int Eb, int64_t xb, int& Ec, uint64_t& q) {
    constexpr uint64_t HIDX = 1ULL << (t + EXTRA - 1);   // normalized: HIDX <= |c| < 2·HIDX
    if (Ea < Eb) {                                       // a = operand with the larger exponent
        int64_t tmp = xa; xa = xb; xb = tmp;
        int e = Ea; Ea = Eb; Eb = e;
    }
    const int d = Ea - Eb;
    Ec = Ea - EXTRA;
    int64_t bs;                                          // floor(B / 2^d) for any sign
    if (d < 64) { bs = xb >> d; q = ((uint64_t)xb & ((1ULL << d) - 1)) != 0; }
    else        { bs = xb >> 63; q = xb != 0; }
    int64_t c = xa + bs;                                 // addition and subtraction alike
    // Position of the leading significant bit in two's complement:
    // x = c XOR (sign of c) turns a negative c into the same bit pattern problem.
    const uint64_t x = (uint64_t)(c ^ (c >> 63));
    if (x >= HIDX * 2) {                                 // carry: one bit longer
        q |= (uint64_t)c & 1; c >>= 1; Ec++;             // arithmetic shift keeps the sign
    } else if (x < HIDX) {                               // leading bits lost
        int sh = (t + EXTRA) - bitlen(x | 1);
        const int room = Ec - (EMIN - EXTRA);            // not below the smallest exponent
        if (sh > room) sh = room;
        if (sh > 0) { c = (int64_t)((uint64_t)c << sh); Ec -= sh; }   // if q = 1, sh <= 1
    }
    return c;
}

// a + b with rounding to nearest-even after the addition, as in IEEE 754.
template <int t = 53>
SKQ_INLINE Num add(const Num& a, const Num& b) {
    int Ec; uint64_t q;
    int64_t c = sum_core<t>(a.E, a.Kx, b.E, b.Kx, Ec, q);
    c |= (int64_t)q;                                     // q goes into bit 0
    // c is the lower bound for any sign, so the rule is the same as for
    // positive numbers: K + 1 if the dropped part is > 1/2, or = 1/2 and K is odd.
    const int64_t F  = c >> EXTRA;                       // arithmetic shift
    const int64_t Kr = (c + 3 + (F & 1)) >> EXTRA;
    Num z;
    z.Kx = (int64_t)((uint64_t)Kr << EXTRA);
    z.E  = (Kr == 0) ? EMIN : Ec + EXTRA;                // exact zero: smallest exponent
    return z;
}

// -----------------------------------------------------------------------------
// Special case: the same addend many times,  a + b + b + ... (n additions of b).
// Every step is still a full IEEE 754 addition (bit-exact), but while the sum
// stays in one binade the alignment of b and its rounding are the same on every
// step, so they are computed once: each step becomes K += delta (an integer
// addition and a range check). When the sum leaves the binade, one general
// add() is done and the constants are recomputed.
// This is an optimization for repeated identical addends only; it is NOT the
// speed of addition in general (see add()).
// -----------------------------------------------------------------------------
template <int t = 53>
SKQ_INLINE Num sum_const(Num a, const Num& b, int64_t n) {
    const int64_t Kb = b.Kx >> EXTRA;                    // signed K of b
    while (n > 0) {
        const int64_t Ka = a.Kx >> EXTRA;
        const int d = a.E - b.E;
        if (Kb == 0) return a;
        if (Ka == 0 || d < 0) { a = add<t>(a, b); --n; continue; }   // b dominates: general step
        // b aligned to the scale of a: Kb / 2^d = fl + rem / 2^d, 0 <= rem < 2^d
        int64_t fl; uint64_t rem = 0, half = 0;
        if (d == 0)       { fl = Kb; }
        else if (d < 64)  { fl = Kb >> d; rem = (uint64_t)Kb & ((1ULL << d) - 1); half = 1ULL << (d - 1); }
        else              return a;                  // |b| < 2^-11 of a unit of a: absorbed, the sum never changes
        const bool tie = (d > 0 && rem == half);
        const int64_t up = (rem > half) ? 1 : 0;
        // Range of K that keeps the exponent of a: [2^(t-1), 2^t) in magnitude,
        // or anything below 2^t at the smallest exponent (subnormals).
        const int64_t top = (int64_t)1 << t, low = (a.E == EMIN) ? 0 : ((int64_t)1 << (t - 1));
        const int64_t lo = (Ka > 0) ? low : -(top - 1), hi = (Ka > 0) ? top - 1 : -low;
        int64_t K = Ka;
        if (!tie) {
            const int64_t delta = fl + up;
            if (delta == 0) return a;                    // b is absorbed: the sum never changes
            while (n > 0) {                              // the loop: one integer addition per step
                const int64_t Kn = K + delta;
                if (Kn < lo || Kn > hi) break;
                K = Kn; --n;
            }
        } else {
            while (n > 0) {                              // exact tie: to even
                const int64_t Kn = K + fl + ((K + fl) & 1);
                if (Kn < lo || Kn > hi) break;
                K = Kn; --n;
            }
        }
        a.Kx = (int64_t)((uint64_t)K << EXTRA);
        if (n > 0) { a = add<t>(a, b); --n; }            // leaving the binade: one general step
    }
    return a;
}

} // namespace npatskq
