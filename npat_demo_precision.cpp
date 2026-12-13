// =============================================================================
// NPAt SKq: the same algorithm at any precision t = 4..53 bits
// Author: Iouri Spiridonov
// Built on the NPAT concept: a number is an integer K with an explicit scale,
// not a normalized mantissa 1.M·2^e.
// =============================================================================
// Computes R = x1 + x2 + x2 + ... (Z - 1 additions of x2) with a t-bit integer K.
// The accumulation loop is identical for every t: only the template parameter
// changes. Inputs are rounded to t bits (nearest-even), every addition is
// rounded to t bits (nearest-even), the exponent range is that of double.
// Checks:
//   t = 53 — bit-exact with IEEE 754 double (hardware FPU);
//   t = 24 — bit-exact with IEEE 754 float  (hardware FPU).
// Build: MSVC Release x64 (or g++ -O2 -std=c++17).
// =============================================================================
#include "npat_skq.h"
#include <cstdio>
#include <cstring>
#include <cstdint>

// ---------- [INPUT DATA] ----------
static const double  X1 = -3.45678998765432109;   // initial value
static const double  X2 =  9.87654321234567852;   // addend
static const int64_t Z  = 1000;                   // number of terms (Z - 1 additions)

template <int t>
static double skq_sum(double x1, double x2, int64_t z) {
    npatskq::Num a = npatskq::decode<t>(x1), b = npatskq::decode<t>(x2);
    for (int64_t i = 2; i <= z; ++i) a = npatskq::add<t>(a, b);    // the same loop for every t
    return npatskq::encode(a);
}

template <int t>
static void row() {
    double r = skq_sum<t>(X1, X2, Z);
    printf("  %2d | %.17e", t, r);
    if (t == 53) {
        double h = X1; for (int64_t i = 2; i <= Z; ++i) h += X2;
        printf("   double (FPU): %s", r == h ? "bit-exact" : "DIFFERENT");
    }
    if (t == 24) {
        float h = (float)X1, x2 = (float)X2; for (int64_t i = 2; i <= Z; ++i) h += x2;
        printf("   float  (FPU): %s", (float)r == h ? "bit-exact" : "DIFFERENT");
    }
    printf("\n");
}

int main() {
    printf("====================================================================\n");
    printf(" NPAt SKq: variable precision demo\n");
    printf("====================================================================\n");
    printf(" X1 = %.17e\n X2 = %.17e\n Z  = %lld\n", X1, X2, (long long)Z);
    printf(" x1 + (Z-1)*x2 computed directly in double: %.17e\n", X1 + (double)(Z - 1) * X2);
    printf("--------------------------------------------------------------------\n");
    printf("   t | NPAt SKq result\n");
    printf("-----|--------------------------------------------------------------\n");
    row<4>(); row<8>(); row<12>(); row<16>(); row<24>(); row<32>(); row<40>(); row<48>(); row<53>();
    printf("====================================================================\n");
    return 0;
}
