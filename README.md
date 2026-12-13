# NPAt-algorithm

**IEEE 754 double addition on the integer ALU — bit-exact with the standard and with fewer operations than the software implementation of the IEEE 754 standard (Berkeley SoftFloat)**

NPAt SKq is an algorithm built on the NPAT concept. In this concept a number is an integer K with an explicitly given scale (unit interval) μ, not a normalized mantissa 1.M · 2^e as in the classical exponential representation. The concept lets arithmetic be done as integer operations on K and makes it more efficient. SKq is an algorithm based on the NPAT concept that produces a result bit-exact with the algorithm of the IEEE 754 standard.

This repository is part of the NPAt research project. A detailed description of the NPAT concept (integer K, scale μ, accuracy flags) and its theoretical foundation: [NPAt-Core-Research](https://github.com/yur-spiridonov/NPAt-Core-Research).

### What it is

**NPAt SKq** runs on the integer ALU only (no FPU instructions) and gives **exactly the same result as IEEE 754 double addition, bit for bit**.

## The NPAt SKq format

In SKq a number is X = ±K · μ, where K and μ are the same quantities as in the NPAT concept: K is an integer (53 bits), μ is the scale. It is stored as two integers: the exponent E gives μ, and the word Kx is the same K together with its sign, written into the adder register:

```
E   — exponent with a bias of 1074 (E >= 0 for every double): μ = 2^(E − 1074)
Kx  — signed 64-bit integer in two's complement: Kx = ±K · 8,
      i.e. ±K shifted left by 3 bits; the 3 low bits are the adder's working room,
      the flag q is written into the lowest of them during an addition

X = ±K · μ,   K = |Kx| / 8;    zero: Kx = 0, E = 0
```

The bias 1074 is chosen so that the smallest double in magnitude, 2^−1074, has E = 0; the exponent is then never negative. This smallest number is subnormal. In SKq subnormal numbers are numbers with equal rights, the same as all the others: they are integers K with the smallest scale μ = 2^−1074, and they are added by the same code, with no special case.

- **S** — sign. It is part of Kx — a signed integer in two's complement.
- **K** — integer, 53 bits (like the double mantissa); the leading one is stored explicitly.
- **q** — the only extra flag of the adder, kept in the lowest bit of Kx: "non-zero bits were shifted out during alignment".

The three low bits of Kx are the adder's working room, like the three extra guard bits of a hardware adder. In SKq they are simply the three low bits of the word Kx, the lowest of which is the extra flag q.

### One addition

A and B are the Kx words of the two addends: A of the addend with the larger exponent, B of the one with the smaller; E_A is the exponent of A; d is the difference of the exponents (d ≥ 0).

```
1. Alignment      Bs = B >> d            shift right by d bits, keeping the sign
                  q = 1 if the shifted-out bits are not all zero
                  E = E_A                the exponent of the sum is that of A
2. Sum            c = A + Bs             addition and subtraction are the same operation
3. Normalization  carry:                 c is shifted right by 1, E = E + 1
                                         (if the shifted-out bit is 1, then q = 1)
                  lost leading bits:     c is shifted left by s, E = E − s
                                         (s — by how many bits the leading one of c
                                         fell below its place; E does not go below 0)
4. Rounding       c = c | q              q is written into the lowest bit of c (bitwise OR)
                  k0 = (c >> 3) & 1      the lowest bit of K (bit number 3 of the word c)
                  K = (c + 3 + k0) >> 3  K + 1 if the dropped part is more than ½, or equal to ½ and K is odd
                  if K = 0, then E = 0   zero is always stored with the smallest exponent
```

A shift that keeps the sign (arithmetic shift) always rounds down, to the smaller integer, for positive and negative B alike. So the exact value is B / 2^d = Bs + f, where 0 ≤ f < 1, and f > 0 only if q = 1. For example, with d = 2: B = 13 → 13 / 4 = 3.25, Bs = 3, q = 1; B = −13 → −3.25, Bs = −4, q = 1 (−4 + 0.75). Thanks to this, the sum and the rounding that follow are the same for either sign.

At rounding, the three low bits of c are the part being dropped, in eighths of the lowest bit of K: 100 is exactly ½, 101…111 is more than ½, 000…011 is less than ½. If non-zero bits were shifted out during alignment (q = 1), the operation c | q turns 100 into 101: slightly more than a half is no longer "exactly ½". Adding 3 gives a carry into K, i.e. K + 1, for 101 and above; adding k0 also gives a carry for exactly 100 when K is odd (rounding to even). The shift by 3 drops the working bits. If rounding up gives K = 2^53, the exponent is not changed: the value K · μ is the same, and normalization takes place at the next addition.

Step 4 is there for compatibility with the standard: in IEEE 754 the result of an addition is rounded to the double format, and SKq rounds it the same way to match the standard bit for bit. The NPAT concept itself does not require this.

Everything is done in two's complement: sign and magnitude are never separated, there is no sign logic, no magnitude comparison, no packing or unpacking of the IEEE 754 bit format. The operands of every addition are the already rounded results, as in IEEE 754, so every result matches the hardware.

Source code: npat\_skq.h (one header; the general addition is about 85 lines of code).

### Usage

A ready-to-use summation module is npat\_skq\_sum.h (it includes npat\_skq.h). Addends and the result are ordinary `double` values; the SKq format is used only inside. Here are two ways to add the numbers 1.5 and −0.25:

```cpp
#include "npat_skq_sum.h"

// Way 1: sum of an array
double data[] = { 1.5, -0.25 };      // an array of two addends
double s = npatskq::sum(data, 2);    // s = 1.25

// Way 2: running sum — addends are added one at a time
npatskq::Sum acc;                    // running sum, starts at 0
acc += 1.5;                          // acc = 1.5
acc += -0.25;                        // acc = 1.25
double r = acc.value();              // the sum as a double: r = 1.25
```

Way 1 is convenient when all addends are already in an array; way 2 when they arrive one at a time (in a loop, from a file, from a sensor). In both cases the result is bit-exact with the same additions in IEEE 754 double. An example with a check: example\_sum.cpp.

### Precision parameter t

The precision is set by the preset template parameter `t` (4 to 53 bits, default 53). The summation loop is the same for any t. The exponent range is always that of double. In this implementation t is a template parameter for speed: the compiler substitutes ready constants. The algorithm itself does not depend on t, so t can also be an ordinary variable and be changed while the program runs.

| t | Corresponds to | Check |
| --- | --- | --- |
| 53 | IEEE 754 double | bit-exact with the hardware FPU |
| 24 | IEEE 754 float | bit-exact with the hardware FPU (in the float range) |
| 4…53 | any | — |

## Comparison

The purpose of the comparison is to show how much one addition costs in NPAt SKq compared with the algorithm of the IEEE 754 standard. The standard's algorithm is one, but it is implemented by different means: in hardware (FPU) and in software (SoftFloat). NPAt SKq is a different algorithm that gives the same result. The result is the same in all cases, bit for bit; only the cost of getting it is compared.

The cost is measured in two ways:

- **by the number of operations** in the text of the algorithm — this measure depends neither on the processor nor on the compiler and shows the algorithm itself (Part 3);
- **by the time in cycles** on a modern processor — this measure is practical, but depends on the processor and the compiler (Part 1).

All algorithms get the same data, and every result is checked against the hardware FPU on all 64 bits.

NPAt SKq is compared with:

- the **hardware FPU** (the reference result);
- **SoftFloat-lite** — the IEEE 754 addition algorithm of Berkeley SoftFloat 3e (the standard software implementation of IEEE 754), reduced to the same task: no NaN, infinities or overflow, no exception flags (the flags by which IEEE 754 reports an inexact result, overflow, etc.), only one rounding mode — to nearest-even.

NPAt SKq has the same limitations, so the comparison is made under equal conditions.

|  | Result | Operations per addition\* | Cycles on a modern processor\*\* |
| --- | --- | --- | --- |
| Hardware FPU | reference | 1 instruction | 2.3 |
| SoftFloat-lite | bit-exact | 39.5 | 16.2 |
| **NPAt SKq** | **bit-exact** | **24.3** (38% fewer than SoftFloat-lite) | **9.9** (1.6 times faster than SoftFloat-lite) |

\* Operations are counted from the text of the algorithm itself and do not depend on the processor or compiler. The count is done by the program opcount.cpp in this repository (see Part 3). Only arithmetic and logical operations are counted; with yes/no decisions and memory reads added, NPAt SKq takes 31% fewer cycles than SoftFloat-lite on a simple processor (Part 3). \*\* Time is measured with the processor counter rdtsc. It runs at a constant rate, independent of the working frequency of the processor, so the absolute values change from run to run while the ratio between the algorithms is kept: in different runs NPAt SKq was 1.58–1.67 times faster than SoftFloat-lite. Mean over the three tests, measured by the program npat\_benchmark.cpp in this repository, built with MSVC (Release x64) (see Part 1).

A software implementation of addition cannot, in general, outrun the hardware FPU, where addition is a single instruction. What matters for the algorithm is the comparison with a software implementation of the same standard on the same integer hardware.

**Special case — the same addend many times** (`x1 + x2 + x2 + ...`): the function `sum_const()` computes the alignment and rounding of the addend once for each binary exponent of the sum (while the sum stays between two neighbouring powers of two), and every step becomes one integer addition. The result is still bit-exact with the standard, and the speed is about 1 cycle per step, faster than the hardware FPU. But only in this special case (see Part 2).

## Build and run

All programs use the header npat\_skq.h; npat\_benchmark.cpp and opcount.cpp also use sf\_lite.h, the example example\_sum.cpp uses npat\_skq\_sum.h. The headers, the `.cpp` files and the project files are in one folder.

Download the repository (on GitHub: **Code → Download ZIP**) and unpack it.

**Visual Studio 2022** — the projects are already set up:

1. Open the file `NPAt_algorithm.sln` (double-click).
2. Choose the program: right-click the project (`npat_benchmark`, `npat_benchmark_const`, `opcount`, `npat_test`, `npat_demo_precision` or `example_sum`) → **Set as Startup Project**.
3. Select **Release** and **x64**, press **Ctrl+F5**.

The built programs appear in the folder `bin\Release`.

**Important:** for measurements be sure to select **Release**. When the solution is opened for the first time, Visual Studio selects Debug; there optimization is off, all programs run several times slower, and the ratio between the algorithms is distorted. The results themselves stay correct. For stable numbers, a laptop is better plugged in, with other programs closed.

**GCC / Clang (CMake):**

```bash
cmake -S . -B build
cmake --build build
```

## Part 1 — Benchmark

Source code: npat\_benchmark.cpp. The program runs three tests:

1. `x1 + x2 + x2 + ...` — the same addend (x1 = 100, x2 = −0.1), 16,384,000 additions, computed by the general function `add()`;
2. sum of an array of 16,384 random addends ±(1…2)·2^k, k = −20…20; the array is passed 1000 times — 16,384 × 1000 = 16,384,000 additions;
3. heavy cancellation — every second addition nearly cancels the sum; an array of 16,384 addends is passed 1000 times — 16,384,000 additions.

Every result is checked bit for bit against the hardware FPU. The row *NPAt SKq (double input)* is the case where the addends arrive as ordinary `double` numbers and are converted to the SKq format inside the loop.

Results (Intel Core i5-11320H, MSVC Release x64, cycles per addition):

|  | Test 1 | Test 2 | Test 3 | Mean | Relative to SoftFloat-lite |
| --- | --- | --- | --- | --- | --- |
| Hardware FPU | 2.44 | 2.31 | 2.25 | 2.33 | ×6.88 |
| SoftFloat-lite | 14.28 | 19.43 | 14.86 | 16.19 | ×1.00 |
| **NPAt SKq** | **9.06** | **8.95** | **11.72** | **9.91** | **×1.63** |
| NPAt SKq (double input) | 9.06 | 8.83 | 13.36 | 10.42 | ×1.57 |

All results are bit-exact with the hardware FPU.

The measurements were made on an Intel Core i5-11320H processor (3.20 GHz), MSVC compiler (Visual Studio 2022), Release x64. The absolute cycle counts will differ on another processor, but the ratio between the algorithms is kept, because both run on the same integer ALU. For example, on an Intel Xeon 2.1 GHz with the GCC 13 compiler NPAt SKq is 1.65 times faster than SoftFloat-lite (here, 1.63 times). A modern processor guesses in advance which way a yes/no condition will go and starts executing that branch without waiting for the check. If the guess is right, time is saved; if it is wrong, the work already started is thrown away and 15–20 cycles are lost. NPAt SKq has fewer such conditions, and they depend less on the data (for example, on the signs of the addends), so it loses less on wrong guesses. This is a property of the algorithm itself, not a measurement error. The gain that does not depend on the processor or compiler is shown by the operation count in Part 3.

## Part 2 — Special case: a constant addend

Source code: npat\_benchmark\_const.cpp — a separate benchmark for this special case; the function `sum_const()` is in npat\_skq.h. `sum_const()` is a speed-up possible only when one of the addends does not change. The general algorithm `add()` on such data (x1 = 100, x2 = −0.1) is measured in Part 1, test 1: it is slower than the FPU. So the speed above the FPU comes only from `sum_const()`.

For `x1 + x2 + x2 + ...` every step is still a full IEEE 754 addition with rounding, and the result is bit-exact with the standard.

The inputs below are close to the data on which the results published earlier in this repository were obtained. For each set 16,384,000 additions are done; the table gives the mean number of cycles per addition (Intel Core i5-11320H, MSVC Release x64):

| Inputs | Hardware FPU | **NPAt SKq, sum\_const()** | sum\_const() relative to FPU |
| --- | --- | --- | --- |
| x1 = 100, x2 = −0.1 | 2.36 | **0.89** | 2.67 times faster |
| subnormal addend (x2 = −9.999e−312) | 2.48 | **1.02** | 2.42 times faster |
| fractional (0.125 / 0.625) | 2.36 | **0.88** | 2.68 times faster |
| large integers (e+06 / e+09) | 2.34 | **1.51** | 1.55 times faster |
| extreme magnitudes (e+200) | 2.28 | **0.88** | 2.59 times faster |
| small normal, subtraction (1e−300 / −3e−305) | 2.36 | **0.91** | 2.61 times faster |

All results are bit-exact with the hardware FPU (MSVC Release x64).

`sum_const()` is faster than the hardware FPU because an integer addition takes 1 cycle, while a floating-point addition has a latency of 3–4 cycles, and every step waits for the result of the previous one. **This is a property of the special case, not of floating-point addition in general**: for different addends the speed of NPAt SKq is the one shown in Part 1.

## Part 3 — Operation count

Source code: opcount.cpp. Every operation of both algorithms is counted by marks placed by hand under the same rules: **OP** — arithmetic or logical operation, **BR** — a yes/no decision, **LD** — reading an addend from memory. The marked copies of the algorithms run on the benchmark data and are checked bit for bit.

| Per addition | OP | BR | LD | Cycles of a simple processor (OP + 3·BR + 2·LD) |
| --- | --- | --- | --- | --- |
| SoftFloat-lite | 39.5 | 7.7 | 1 | 64.5 |
| **NPAt SKq** | **24.3** | **5.3** | **2** | **44.3** (31% fewer than SoftFloat-lite) |

A simple processor is a model in which instructions are executed one at a time, with no parallel execution and no branch prediction (as in many microcontrollers, for example): an operation takes 1 cycle, a branch 3 cycles, a memory read 2 cycles.

## Part 4 — Addition at different precisions t

Source code: npat\_demo\_precision.cpp. The program computes the same sum `x1 + x2 + x2 + ...` (x1 = −3.45678998765432109, x2 = 9.87654321234567852, 999 additions in all) with the same function `add<t>()` at different precisions t — from 4 to 53 bits. This is the same general function `add()`, only with the precision given explicitly: `add()` without angle brackets means `add<53>()`. It shows how the result approaches the exact value as t grows. At t = 24 the result is bit-exact with the hardware float, at t = 53 with the hardware double: the same code gives both standard formats and any precision in between.

```
   t | NPAt SKq result
-----|--------------------------------------------------------------
   4 | 2.56000000000000000e+02
   8 | 4.09600000000000000e+03
  12 | 9.62400000000000000e+03
  16 | 9.88300000000000000e+03
  24 | 9.86323437500000000e+03   float  (FPU): bit-exact
  32 | 9.86321005630493164e+03
  40 | 9.86320987729728222e+03
  48 | 9.86320987913873978e+03
  53 | 9.86320987914554098e+03   double (FPU): bit-exact
```

## Verification

The benchmarks measure speed and also check agreement with the FPU, but only on their own data. To check the correctness of the algorithm itself, without timing, NPAt SKq was checked against the hardware FPU by the program npat\_test.cpp on much more varied data:

- 5 million pairs built from random bits (normal and subnormal numbers, zero, nearly equal numbers of opposite signs);
- 1.5 million additions in long chains with repeated cancellation;
- 4 million additions with t = 24 against the hardware `float`;
- `sum_const()`: 300,000 random sets (x1, x2, n), including subnormal numbers, exact ties and sign changes, and the six sets of Part 2 with 16,384,000 additions each.

No mismatches were found. Agreement was checked on all 64 bits of the double (all 32 bits of the float).

## Changes from the previous version

The previous version of this repository (and the materials published on its basis) showed that NPAt adds numbers about twice as fast as the hardware FPU and is bit-exact with IEEE 754. The new check shows what this conclusion applies to.

- **For the special case the conclusion is confirmed.** All previous programs computed `x1 + (Z − 1) · x2` — the same addend at every step. For this case the speed-up is real: the function `sum_const()` on close input data is 1.4–2.7 times faster than the hardware FPU (Part 2) — the earlier publications reported 1.46–2.26 times — and is bit-exact with the standard.
- **The conclusion does not extend to addition in general.** With different addends NPAt SKq is about 1.6 times faster than the software implementation of IEEE 754 and about 4 times slower than the hardware FPU (Part 1).
- **The previous program was not always bit-exact with the standard.** It aligned the addend x2 once, before the loop, and did not recompute the alignment when the sum crossed a power of two. On 20,000 random sets (x1, x2, Z) it differed from the hardware result in 7.5% of cases. `sum_const()` recomputes the alignment at every such crossing and is bit-exact with the standard in all checks.

## Files

| File | Contents |
| --- | --- |
| npat\_skq.h | NPAt SKq: decode, add, encode; sum\_const for a constant addend |
| npat\_skq\_sum.h | Ready-to-use summation module: sum() for an array and the running sum Sum |
| example\_sum.cpp | Example of using the module, with a bit-exact check |
| sf\_lite.h | SoftFloat-lite (the Berkeley SoftFloat 3e algorithm, BSD license) |
| npat\_benchmark.cpp | Speed and bit-exactness: FPU, SoftFloat-lite, NPAt SKq |
| npat\_benchmark\_const.cpp | Special case: a constant addend, sum\_const() against FPU |
| opcount.cpp | Operation count of the algorithms |
| npat\_test.cpp | Bit-exactness check on varied data (no timing) |
| npat\_demo\_precision.cpp | Variable precision t = 4…53 |
| README\_ru.md | This description in Russian |
| NPAt\_algorithm.sln, \*.vcxproj | Visual Studio 2022 solution and projects |
| CMakeLists.txt | Build with GCC / Clang via CMake |

## Related repository

| Repository | Description |
| --- | --- |
| [NPAt-Core-Research](https://github.com/yur-spiridonov/NPAt-Core-Research) | Full theoretical foundation of the NPAT concept |

*Released for research and evaluation. NPAt SKq is a variant of an algorithm for adding finite floating-point numbers (including subnormals), based on the NPAT concept, that gives a result bit-exact with a reduced algorithm of the IEEE 754 standard — without checks for NaN, infinities, overflow and the other special cases of the standard. It is not the NPAt arithmetic covered by U.S. patent application (USPTO № 19/254,239). The file sf\_lite.h is derived from Berkeley SoftFloat 3e and is distributed under its BSD license.*
