// =============================================================================
// NPAt SKq — ready-to-use summation module
// Author: Iouri Spiridonov
// Built on the NPAT concept: a number is an integer K with an explicit scale,
// not a normalized mantissa 1.M·2^e.
// =============================================================================
// Usage:
//     #include "npat_skq_sum.h"
//
//     double s = npatskq::sum(data, n);        // sum of an array
//
//     npatskq::Sum acc;                         // running sum
//     acc += 1.5;  acc += -0.25;
//     double r = acc.value();
//
// The result is bit-exact with the same additions done in IEEE 754 double
// (left to right, rounding to nearest-even after every addition), using the
// integer ALU only. Finite numbers only: no NaN, infinities or overflow.
// =============================================================================
#pragma once
#include "npat_skq.h"
#include <cstddef>

namespace npatskq {

// Running sum. The sum is kept in the SKq format between additions,
// so a double is converted only on input (decode) and on output (encode).
class Sum {
public:
    Sum() { s_.E = EMIN; s_.Kx = 0; }                  // starts at zero
    explicit Sum(double x) : s_(decode(x)) {}

    Sum& operator+=(double x) { s_ = add(s_, decode(x)); return *this; }
    Sum& operator-=(double x) { return *this += -x; }

    double value() const { return encode(s_); }        // the sum as a double
    void   reset()       { s_.E = EMIN; s_.Kx = 0; }

private:
    Num s_;
};

// Sum of n doubles: x[0] + x[1] + ... + x[n-1], left to right.
inline double sum(const double* x, std::size_t n) {
    if (n == 0) return 0.0;
    Num s = decode(x[0]);
    for (std::size_t i = 1; i < n; ++i) s = add(s, decode(x[i]));
    return encode(s);
}

} // namespace npatskq
