# Custom log(log(x)) and exp(exp(x))

HOPPET tabulates PDFs in `lnlnQ = log(log(Q/lambda))`, so each table lookup needs this conversion. With `-DHOPPET_USE_CUSTOM_MATHFUNCTIONS=ON` (default `OFF`), HOPPET uses the functions in `src/custom_mathfunctions.f90` for it and its inverse. Looking up one flavour then takes about 20% less time.

The leading bits of `x` select a short interval, in which a polynomial of degree 7 gives the result in one step. Its coefficients come from the Taylor series, reduced from degree 11 with Chebyshev polynomials.

| | `loglog(x)` | `expexp(x)` |
|---|---|---|
| Range (outside: standard functions) | 4 to 2^30 | -0.5 to 3 |
| Largest error | 7e-15 absolute | 3e-15 relative |
| Time per call, standard / custom | 18.8 / 10.4 ns | 14.8 / 10.4 ns |

(Core Ultra 7 255H, gfortran 16, `-O3`, each call waiting for the previous one.)

The coefficients are computed when the first PDF table is allocated. With threads, allocate that table before the others start.

To call the functions directly:

```fortran
use custom_mathfunctions
call init_custom_mathfunctions()   ! once, before the first use
y = loglog(x)
x = expexp(y)
```
