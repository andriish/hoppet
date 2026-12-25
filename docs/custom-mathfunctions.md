# Custom log(log(x)) and exp(exp(x))

HOPPET tabulates PDFs in `lnlnQ = log(log(Q/lambda))`. Each table lookup needs one such conversion, and setting up a table needs the inverse. With `-DHOPPET_USE_CUSTOM_MATHFUNCTIONS=ON` (default `OFF`) both use the functions in `src/custom_mathfunctions.f90` instead of the standard library.

They are written in Fortran and need no C or C++ code and no other library.

## What it gains

Looking up one flavour in a table takes about 20% less time (26 instead of 33 ns). How much a program gains depends on how much of its time it spends in such lookups: Z production in the Sherpa event generator, with parton shower and without PDF variations, became 1% faster.

## Method

The standard way needs two logarithms, the second waiting for the first. Here the result is computed in one step: the leading bits of `x` select one of many short intervals, and a polynomial of degree 7 around its centre gives the value. There is no division, and FMA instructions are not required.

| | `loglog(x)` | `expexp(x)` |
|---|---|---|
| Tabulated range | 4 to 2^30, 16 intervals per power of 2 | -0.5 to 3, 128 intervals per unit |
| Largest error | 7e-15 absolute, 2e-15 for x > 8 | 3e-15 relative |
| Table size | 28 kB | 32 kB |

- Outside these ranges the standard functions are used.
- The coefficients are computed when the first PDF table is allocated, which takes about 0.1 ms.
- Results differ from the standard library in the last digits.
- The coefficients are shared by all threads and only read after they have been computed. Allocate the first PDF table in one thread, before others start.

The approaches used, all in `src/custom_mathfunctions.f90`:

- **Table lookup by leading bits.** For `loglog`, the exponent and the first 4 bits of the mantissa are the number of the interval. For `expexp`, adding a large constant rounds `x` to the nearest multiple of 1/128 and leaves its number in the last bits.
- **Taylor series.** The series of the inner function around the centre of the interval is known. That of the outer one follows from it term by term, using `b' = a'/a` for `b = log(a)` and `b' = a'*b` for `b = exp(a)`. Terms up to degree 11 are kept.
- **Chebyshev economisation.** Subtracting multiples of Chebyshev polynomials lowers the degree from 11 to 7 and spreads the error evenly over the interval.
- **Estrin's scheme.** The polynomial is evaluated in pairs of terms, so that the processor can compute independent parts at the same time.

Time per call on a Core Ultra 7 255H with gfortran 16, `-O3`:

| | Standard | Custom |
|---|---|---|
| `log(log(x))`, each call waiting for the previous one | 18.8 ns | 10.4 ns |
| `log(log(x))`, independent calls | 4.5 ns | 2.0 ns |
| `exp(exp(x))`, each call waiting for the previous one | 14.8 ns | 10.4 ns |
| `exp(exp(x))`, independent calls | 4.3 ns | 2.0 ns |

The tests `check-loglog-expexp` (accuracy) and `check-lnlnQ-lookup` (lookups near thresholds and at the ends of a table) run in `ctest` whether or not the option is on.

## Calling the functions directly

The module `custom_mathfunctions` is always compiled, also when the option is off. Call `init_custom_mathfunctions` once before the first use:

```fortran
use custom_mathfunctions
call init_custom_mathfunctions()
y = loglog(x)                    ! log(log(x))
x = expexp(y)                    ! exp(exp(y))
```

From C and C++ the names are `hoppet_init_custom_mathfunctions`, `hoppet_loglog` and `hoppet_expexp`. They are not declared in `hoppet.h`; see `unit-tests/check-loglog-expexp.cc` for the declarations.
