// =============================================================================
// SoftFloat-lite: double addition by the algorithm of Berkeley SoftFloat 3e
// (f64_add, softfloat_addMagsF64, softfloat_subMagsF64, softfloat_roundPackToF64,
// softfloat_normRoundPackToF64), reduced for a fair comparison with NPAt SKq:
//   * no infinities, NaN or overflow handling (exp == 0x7FF branches);
//   * only rounding to nearest-even;
//   * no exception flags (inexact, underflow, overflow, invalid).
// Subnormal numbers are handled as in the original. Functions are inlined and
// the leading-zero count uses the same processor instruction as NPAt SKq.
// Otherwise the algorithm is unchanged.
//
// Derived from Berkeley SoftFloat Release 3e by John R. Hauser.
// Original license:
//
// License for Berkeley SoftFloat Release 3e
//
// John R. Hauser
// 2018 January 20
//
// The following applies to the whole of SoftFloat Release 3e as well as to
// each source file individually.
//
// Copyright 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018 The Regents of the
// University of California.  All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are met:
//
//  1. Redistributions of source code must retain the above copyright notice,
//     this list of conditions, and the following disclaimer.
//
//  2. Redistributions in binary form must reproduce the above copyright
//     notice, this list of conditions, and the following disclaimer in the
//     documentation and/or other materials provided with the distribution.
//
//  3. Neither the name of the University nor the names of its contributors
//     may be used to endorse or promote products derived from this software
//     without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE REGENTS AND CONTRIBUTORS "AS IS", AND ANY
// EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
// WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE, ARE
// DISCLAIMED.  IN NO EVENT SHALL THE REGENTS OR CONTRIBUTORS BE LIABLE FOR ANY
// DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
// (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
// LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
// ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
// (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF
// THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
// =============================================================================
#pragma once
#include <cstdint>
#ifdef _MSC_VER
#include <intrin.h>
#define SFL_INLINE __forceinline
#else
#define SFL_INLINE inline __attribute__((always_inline))
#endif

namespace sflite {

SFL_INLINE int clz64(uint64_t a) {                 // number of leading zeros (a != 0)
#ifdef _MSC_VER
    unsigned long i; _BitScanReverse64(&i, a); return 63 - (int)i;
#else
    return __builtin_clzll(a);
#endif
}
SFL_INLINE uint64_t shiftRightJam64(uint64_t a, uint32_t dist) {
    return (dist < 63) ? (a >> dist) | ((uint64_t)(a << ((0u - dist) & 63)) != 0) : (a != 0);
}
SFL_INLINE uint64_t pack(bool sign, int exp, uint64_t sig) {
    return ((uint64_t)sign << 63) + ((uint64_t)exp << 52) + sig;
}

SFL_INLINE uint64_t roundPack(bool sign, int exp, uint64_t sig) {
    unsigned roundBits = (unsigned)(sig & 0x3FF);
    if (exp < 0) {                                  // subnormal result
        sig = shiftRightJam64(sig, (uint32_t)(-exp));
        exp = 0;
        roundBits = (unsigned)(sig & 0x3FF);
    }
    sig = (sig + 0x200) >> 10;
    sig &= ~(uint64_t)((roundBits ^ 0x200) == 0);   // exact tie: to even
    if (!sig) exp = 0;
    return pack(sign, exp, sig);
}

SFL_INLINE uint64_t normRoundPack(bool sign, int exp, uint64_t sig) {
    int shiftDist = clz64(sig) - 1;
    exp -= shiftDist;
    if (10 <= shiftDist && (unsigned)exp < 0x7FD)
        return pack(sign, sig ? exp : 0, sig << (shiftDist - 10));
    return roundPack(sign, exp, sig << shiftDist);
}

SFL_INLINE uint64_t addMags(uint64_t uiA, uint64_t uiB, bool signZ) {
    int expA = (int)((uiA >> 52) & 0x7FF); uint64_t sigA = uiA & 0x000FFFFFFFFFFFFFULL;
    int expB = (int)((uiB >> 52) & 0x7FF); uint64_t sigB = uiB & 0x000FFFFFFFFFFFFFULL;
    int expDiff = expA - expB, expZ; uint64_t sigZ;
    if (!expDiff) {
        if (!expA) return uiA + sigB;               // both subnormal
        expZ = expA;
        sigZ = 0x0020000000000000ULL + sigA + sigB;
        sigZ <<= 9;
    } else {
        sigA <<= 9; sigB <<= 9;
        if (expDiff < 0) {
            expZ = expB;
            if (expA) sigA += 0x2000000000000000ULL; else sigA <<= 1;
            sigA = shiftRightJam64(sigA, (uint32_t)(-expDiff));
        } else {
            expZ = expA;
            if (expB) sigB += 0x2000000000000000ULL; else sigB <<= 1;
            sigB = shiftRightJam64(sigB, (uint32_t)expDiff);
        }
        sigZ = 0x2000000000000000ULL + sigA + sigB;
        if (sigZ < 0x4000000000000000ULL) { --expZ; sigZ <<= 1; }
    }
    return roundPack(signZ, expZ, sigZ);
}

SFL_INLINE uint64_t subMags(uint64_t uiA, uint64_t uiB, bool signZ) {
    int expA = (int)((uiA >> 52) & 0x7FF); uint64_t sigA = uiA & 0x000FFFFFFFFFFFFFULL;
    int expB = (int)((uiB >> 52) & 0x7FF); uint64_t sigB = uiB & 0x000FFFFFFFFFFFFFULL;
    int expDiff = expA - expB, expZ; uint64_t sigZ;
    if (!expDiff) {
        int64_t sigDiff = (int64_t)sigA - (int64_t)sigB;
        if (!sigDiff) return 0;                      // exact zero, +0
        if (expA) --expA;
        if (sigDiff < 0) { signZ = !signZ; sigDiff = -sigDiff; }
        int shiftDist = clz64((uint64_t)sigDiff) - 11;
        expZ = expA - shiftDist;
        if (expZ < 0) { shiftDist = expA; expZ = 0; }
        return pack(signZ, expZ, (uint64_t)sigDiff << shiftDist);
    }
    sigA <<= 10; sigB <<= 10;
    if (expDiff < 0) {
        signZ = !signZ;
        sigA += expA ? 0x4000000000000000ULL : sigA;
        sigA = shiftRightJam64(sigA, (uint32_t)(-expDiff));
        sigB |= 0x4000000000000000ULL;
        expZ = expB; sigZ = sigB - sigA;
    } else {
        sigB += expB ? 0x4000000000000000ULL : sigB;
        sigB = shiftRightJam64(sigB, (uint32_t)expDiff);
        sigA |= 0x4000000000000000ULL;
        expZ = expA; sigZ = sigA - sigB;
    }
    return normRoundPack(signZ, expZ - 1, sigZ);
}

SFL_INLINE uint64_t add(uint64_t uiA, uint64_t uiB) {   // a + b on the bits of double
    bool signA = (uiA >> 63) != 0, signB = (uiB >> 63) != 0;
    return (signA == signB) ? addMags(uiA, uiB, signA) : subMags(uiA, uiB, signA);
}

} // namespace sflite
