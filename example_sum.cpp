// =============================================================================
// NPAt SKq — example of the summation module (npat_skq_sum.h)
// Author: Iouri Spiridonov
// =============================================================================
#include "npat_skq_sum.h"
#include <cstdio>
#include <cstring>
#include <cstdint>
#include <vector>

static bool same_bits(double a, double b) {           // all 64 bits equal
    uint64_t x, y; std::memcpy(&x, &a, 8); std::memcpy(&y, &b, 8); return x == y;
}

int main() {
    // 1. Sum of an array
    std::vector<double> v = { 100.0, -0.1, 3.25, 1e-300, -2.5e10, 7.0 / 3.0 };
    double s_skq = npatskq::sum(v.data(), v.size());
    double s_hw  = 0.0; for (double x : v) s_hw += x;
    std::printf("Array sum : SKq %.17e   double %.17e   %s\n",
                s_skq, s_hw, same_bits(s_skq, s_hw) ? "bit-exact" : "DIFFERENT");

    // 2. Running sum
    npatskq::Sum acc(100.0);
    double h = 100.0;
    for (int i = 0; i < 1000; ++i) { acc += -0.1; h += -0.1; }
    std::printf("Running   : SKq %.17e   double %.17e   %s\n",
                acc.value(), h, same_bits(acc.value(), h) ? "bit-exact" : "DIFFERENT");
    return 0;
}
