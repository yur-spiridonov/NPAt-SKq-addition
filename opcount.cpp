// =============================================================================
// NPAt SKq vs SoftFloat-lite: operation count of the ALGORITHM itself
// Author: Iouri Spiridonov
// Built on the NPAT concept: a number is an integer K with an explicit scale,
// not a normalized mantissa 1.M·2^e.
// =============================================================================
// Independent of processor and compiler: every operation of the source algorithm
// is counted by hand-placed marks. The rules are the same for both algorithms:
//   OP — arithmetic or logical operation on a word (add, subtract, shift,
//        AND/OR/XOR, compare, leading-zero count, multiply);
//   BR — a yes/no decision (if, ?:, &&), however the compiler implements it;
//   LD — reading an addend from memory (the running sum stays in registers).
// Moves (assigning one variable to another) are not counted.
// Both instrumented copies are run on the data of npat_benchmark.cpp and their
// results are checked against hardware double (bit-exact).
// Estimate for a simple in-order processor: OP = 1 cycle, BR = 3, LD = 2.
// =============================================================================
#include "npat_skq.h"
#include "sf_lite.h"
#include <cstdio>
#include <cstring>
#include <vector>
#include <random>
#include <cmath>
#include <utility>
static long OPS, BRS, LDS;
#define OP(n) (OPS += (n))
#define BR(n) (BRS += (n))
#define LD(n) (LDS += (n))

// ---------------- SoftFloat-lite (the algorithm of sf_lite.h) ----------------
static inline int clz(uint64_t a) { return 64 - npatskq::bitlen(a); }   // number of leading zeros
static uint64_t sRJ(uint64_t a, uint32_t dist) {          // shiftRightJam64
    OP(1); BR(1);                                          // dist < 63 ?
    if (dist < 63) { OP(6); return (a >> dist) | ((uint64_t)(a << ((0u - dist) & 63)) != 0); }
    OP(1); return a != 0;
}
static uint64_t pk(bool s, int e, uint64_t g) { OP(4); return ((uint64_t)s << 63) + ((uint64_t)e << 52) + g; }
static uint64_t rPack(bool sign, int exp, uint64_t sig) {
    OP(1); unsigned rb = (unsigned)(sig & 0x3FF);
    OP(1); BR(1);
    if (exp < 0) { sig = sRJ(sig, (uint32_t)(-exp)); OP(2); exp = 0; rb = (unsigned)(sig & 0x3FF); }
    OP(2); sig = (sig + 0x200) >> 10;
    OP(4); sig &= ~(uint64_t)((rb ^ 0x200) == 0);
    OP(1); BR(1); if (!sig) exp = 0;
    return pk(sign, exp, sig);
}
static uint64_t nrPack(bool sign, int exp, uint64_t sig) {
    OP(2); int sd = clz(sig) - 1;
    OP(1); exp -= sd;
    OP(1); BR(1);
    if (10 <= sd) {
        OP(1); BR(1);
        if ((unsigned)exp < 0x7FD) { OP(1); BR(1); OP(2); return pk(sign, sig ? exp : 0, sig << (sd - 10)); }
    }
    OP(1); return rPack(sign, exp, sig << sd);
}
static uint64_t addM(uint64_t uiA, uint64_t uiB, bool signZ) {
    OP(6); int expA = (int)((uiA >> 52) & 0x7FF); uint64_t sigA = uiA & 0x000FFFFFFFFFFFFFULL;
           int expB = (int)((uiB >> 52) & 0x7FF); uint64_t sigB = uiB & 0x000FFFFFFFFFFFFFULL;
    OP(1); int expDiff = expA - expB, expZ; uint64_t sigZ;
    OP(1); BR(1);
    if (!expDiff) {
        OP(1); BR(1); if (!expA) { OP(1); return uiA + sigB; }
        expZ = expA; OP(2); sigZ = 0x0020000000000000ULL + sigA + sigB; OP(1); sigZ <<= 9;
    } else {
        OP(2); sigA <<= 9; sigB <<= 9;
        OP(1); BR(1);
        if (expDiff < 0) { expZ = expB; OP(1); BR(1); if (expA) { OP(1); sigA += 0x2000000000000000ULL; } else { OP(1); sigA <<= 1; }
                           OP(1); sigA = sRJ(sigA, (uint32_t)(-expDiff)); }
        else             { expZ = expA; OP(1); BR(1); if (expB) { OP(1); sigB += 0x2000000000000000ULL; } else { OP(1); sigB <<= 1; }
                           sigB = sRJ(sigB, (uint32_t)expDiff); }
        OP(2); sigZ = 0x2000000000000000ULL + sigA + sigB;
        OP(1); BR(1); if (sigZ < 0x4000000000000000ULL) { OP(2); --expZ; sigZ <<= 1; }
    }
    return rPack(signZ, expZ, sigZ);
}
static uint64_t subM(uint64_t uiA, uint64_t uiB, bool signZ) {
    OP(6); int expA = (int)((uiA >> 52) & 0x7FF); uint64_t sigA = uiA & 0x000FFFFFFFFFFFFFULL;
           int expB = (int)((uiB >> 52) & 0x7FF); uint64_t sigB = uiB & 0x000FFFFFFFFFFFFFULL;
    OP(1); int expDiff = expA - expB, expZ; uint64_t sigZ;
    OP(1); BR(1);
    if (!expDiff) {
        OP(1); int64_t sigDiff = (int64_t)sigA - (int64_t)sigB;
        OP(1); BR(1); if (!sigDiff) return 0;
        OP(1); BR(1); if (expA) { OP(1); --expA; }
        OP(1); BR(1); if (sigDiff < 0) { OP(2); signZ = !signZ; sigDiff = -sigDiff; }
        OP(2); int sd = clz((uint64_t)sigDiff) - 11;
        OP(1); expZ = expA - sd;
        OP(1); BR(1); if (expZ < 0) { sd = expA; expZ = 0; }
        OP(1); return pk(signZ, expZ, (uint64_t)sigDiff << sd);
    }
    OP(2); sigA <<= 10; sigB <<= 10;
    OP(1); BR(1);
    if (expDiff < 0) {
        OP(1); signZ = !signZ;
        OP(1); BR(1); OP(1); sigA += expA ? 0x4000000000000000ULL : sigA;
        OP(1); sigA = sRJ(sigA, (uint32_t)(-expDiff));
        OP(1); sigB |= 0x4000000000000000ULL;
        expZ = expB; OP(1); sigZ = sigB - sigA;
    } else {
        OP(1); BR(1); OP(1); sigB += expB ? 0x4000000000000000ULL : sigB;
        sigB = sRJ(sigB, (uint32_t)expDiff);
        OP(1); sigA |= 0x4000000000000000ULL;
        expZ = expA; OP(1); sigZ = sigA - sigB;
    }
    OP(1); return nrPack(signZ, expZ - 1, sigZ);
}
static uint64_t lite_add(uint64_t uiA, uint64_t uiB) {
    LD(1);                                                 // addend: one 64-bit word
    OP(2); bool signA = (uiA >> 63) != 0, signB = (uiB >> 63) != 0;
    OP(1); BR(1);
    return (signA == signB) ? addM(uiA, uiB, signA) : subM(uiA, uiB, signA);
}

// ---------------- NPAt SKq (the algorithm of add() in npat_skq.h) ----------------
// Signed mantissa in two's complement (Kx = ±K·8): sign and magnitude are never separated.
using npatskq::Num;
static Num skq_add(const Num& a, const Num& b) {
    using namespace npatskq;
    constexpr uint64_t HIDX = 1ULL << (53 + EXTRA - 1);
    LD(2);                                                 // addend: E, Kx
    int Ea = a.E, Eb = b.E; int64_t xa = a.Kx, xb = b.Kx;
    OP(1); BR(1);
    if (Ea < Eb) { std::swap(xa, xb); std::swap(Ea, Eb); } // swap: moves only
    OP(1); const int d = Ea - Eb;
    OP(1); int Ec = Ea - EXTRA;
    int64_t bs; uint64_t q;
    OP(1); BR(1);
    if (d < 64) { OP(5); bs = xb >> d; q = ((uint64_t)xb & ((1ULL << d) - 1)) != 0; } else { OP(2); bs = xb >> 63; q = xb != 0; }
    OP(1); int64_t c = xa + bs;
    OP(2); const uint64_t x = (uint64_t)(c ^ (c >> 63));
    OP(1); BR(1);
    if (x >= HIDX * 2) { OP(4); q |= (uint64_t)c & 1; c >>= 1; Ec++; }
    else {
        OP(1); BR(1);
        if (x < HIDX) {
            OP(4); int sh = (53 + EXTRA) - bitlen(x | 1); int room = Ec - (EMIN - EXTRA);
            OP(1); BR(1); if (sh > room) sh = room;
            OP(1); BR(1); if (sh > 0) { OP(2); c = (int64_t)((uint64_t)c << sh); Ec -= sh; }
        }
    }
    OP(1); c |= (int64_t)q;
    OP(1); const int64_t F = c >> 3;
    OP(4); const int64_t Kr = (c + 3 + (F & 1)) >> 3;
    Num z;
    OP(1); z.Kx = (int64_t)((uint64_t)Kr << 3);
    OP(2); BR(1); z.E = (Kr == 0) ? EMIN : Ec + EXTRA;
    return z;
}

int main() {
    // the data of npat_benchmark.cpp (seed 7); test 1: 1 000 000 steps, tests 2-3: one pass
    const int N = 16384;
    std::mt19937_64 g(7);
    std::vector<double> xs(N), xc(N);
    for (int i = 0; i < N; ++i) {
        uint64_t r1 = g(), r2 = g(), r3 = g();
        xs[i] = ((r3 & 1) ? -1 : 1) * std::ldexp(1.0 + (double)(r1 >> 11) * (1.0 / 9007199254740992.0), (int)(r2 % 41) - 20);
    }
    double s = 0;
    for (int i = 0; i < N; ++i) {
        uint64_t r1 = g(), r2 = g();
        double t = std::ldexp(1.0 + (double)(r1 >> 11) * (1.0 / 9007199254740992.0), (int)(r2 % 21));
        if (i % 2) { uint64_t r3 = g(), r4 = g(), r5 = g();
                     t = std::ldexp(1.0 + (double)(r3 >> 11) * (1.0 / 9007199254740992.0), -(int)(r4 % 30)) * ((r5 & 1) ? -1 : 1) - s; }
        xc[i] = t; s += t;
    }
    struct R { double op, br, ld; };
    auto run_lite = [&](const std::vector<double>& x, long reps, bool t1) {
        OPS = BRS = LDS = 0; long n = 0;
        double c0 = 100.0, mx = -0.1; uint64_t a, ub; memcpy(&a, &c0, 8); memcpy(&ub, &mx, 8);
        if (!t1) a = 0;
        double hw = t1 ? 100.0 : 0.0;
        for (long r = 0; r < reps; ++r) for (size_t i = 0; i < (t1 ? 1 : x.size()); ++i) {
            uint64_t u; if (t1) u = ub; else memcpy(&u, &x[i], 8);
            a = lite_add(a, u); n++; hw += t1 ? mx : x[i];
        }
        double r; memcpy(&r, &a, 8); if (r != hw) printf("SoftFloat-lite: NOT bit-exact!\n");
        return R{ (double)OPS / n, (double)BRS / n, (double)LDS / n }; };
    auto run_skq = [&](const std::vector<double>& x, long reps, bool t1) {
        OPS = BRS = LDS = 0; long n = 0;
        Num a = npatskq::decode(t1 ? 100.0 : 0.0), b = npatskq::decode(-0.1);
        double hw = t1 ? 100.0 : 0.0;
        for (long r = 0; r < reps; ++r) for (size_t i = 0; i < (t1 ? 1 : x.size()); ++i) {
            Num u = t1 ? b : npatskq::decode(x[i]);
            a = skq_add(a, u); n++; hw += t1 ? -0.1 : x[i];
        }
        if (npatskq::encode(a) != hw) printf("NPAt SKq: NOT bit-exact!\n");
        return R{ (double)OPS / n, (double)BRS / n, (double)LDS / n }; };
    R L[3] = { run_lite(xs, 1000000, true), run_lite(xs, 1, false), run_lite(xc, 1, false) };
    R G[3] = { run_skq(xs, 1000000, true),  run_skq(xs, 1, false),  run_skq(xc, 1, false) };
    const char* tn[3] = { "Test 1", "Test 2", "Test 3" };
    printf("Operations per addition (OP / BR / LD) and simple-CPU cycles (OP + 3*BR + 2*LD)\n\n");
    printf("%-8s | %-34s | %-34s\n", "", "SoftFloat-lite:  OP    BR   LD  cyc", "NPAt SKq:        OP    BR   LD  cyc");
    R sl{0,0,0}, sg{0,0,0};
    auto cyc = [](const R& r) { return r.op + 3 * r.br + 2 * r.ld; };
    for (int t = 0; t < 3; ++t) {
        printf("%-8s |      %6.1f %5.2f %4.1f %5.1f       |      %6.1f %5.2f %4.1f %5.1f\n", tn[t],
               L[t].op, L[t].br, L[t].ld, cyc(L[t]), G[t].op, G[t].br, G[t].ld, cyc(G[t]));
        sl.op += L[t].op / 3; sl.br += L[t].br / 3; sl.ld += L[t].ld / 3;
        sg.op += G[t].op / 3; sg.br += G[t].br / 3; sg.ld += G[t].ld / 3;
    }
    printf("%-8s |      %6.1f %5.2f %4.1f %5.1f       |      %6.1f %5.2f %4.1f %5.1f\n", "Average",
           sl.op, sl.br, sl.ld, cyc(sl), sg.op, sg.br, sg.ld, cyc(sg));
    return 0;
}
