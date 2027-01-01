"""MAP-16: `tpsa ^ n` and `ctpsa ^ n` narrow integer exponents beyond signed 32-bit range

Raising a real or complex GTPSA to an integer power n below −2³¹ or above 2³¹ − 1 silently uses n
reduced modulo 2³² to the signed 32-bit range. The operator accepts integers up to 2⁵² in magnitude
but passes them to a C function whose exponent is a 32-bit `int`. For (1 + x)ⁿ with n = 3000000000,
the coefficient of x is −1294967296 instead of n, and with n = 4294967301 = 2³² + 5 it is 5. For the
constant term 1 + 10⁻⁹, the power n = 3000000000 gives 0.2739 instead of 20.09, which the same power
of a plain or complex number returns. Exponents within the 32-bit range are handled correctly.

The script raises 1 + x and i(1 + x) to integer powers, whose coefficients of x are n and n·iⁿ, and a
series with constant term 1 + 10⁻⁹ to the powers 10⁹ and 3×10⁹. The expected constant term is
exp(n log(1 + 10⁻⁹)). The exponents 2³¹ − 1 and −2³¹ and the same powers of a number and of a complex
number are the control cases.
"""

import math
import sys

import _madng

INSIDE = [2**31 - 1, -(2**31)]
BEYOND = [2**31, 3 * 10**9, 2**32 + 5, -(2**32) - 5]
BASE = 1 + 1e-9

SCRIPT = r"""
local gtpsad, tpsa, ctpsa, complex in MAD
local powi in MAD.gmath
local printf in MAD.utility
local d = gtpsad(1,1)
local r, c = tpsa(d):setvar(1,1), ctpsa(d):set('0',1i):set('1',1i)
for i,n in ipairs{EXPONENTS} do
  local z = (c^n):get'1'
  printf("r%d = %.17g\nc%d.re = %.17g\nc%d.im = %.17g\n", i, (r^n):get'1', i, z.re, i, z.im)
end
local a = 1 + 1e-9
local t, u = tpsa(d):setvar(a,1), ctpsa(d):setvar(a,1)
for k,n in pairs{small=1e9, large=3e9} do
  printf("%s_tpsa = %.17g\n%s_ctpsa = %.17g\n", k, (t^n):get0(), k, (u^n):get0().re)
  printf("%s_number = %.17g\n%s_complex = %.17g\n", k, powi(a,n), k, (complex(a,0)^n).re)
end
"""


def main() -> None:
    print(_madng.mad_version())
    exponents = INSIDE + BEYOND
    script = SCRIPT.replace("EXPONENTS", ", ".join(map(str, exponents)))
    o = _madng.parse_kv(_madng.run_mad(script)["stdout"])
    controls, cases = [], []
    for i, n in enumerate(exponents, start=1):
        # [x] (1 + x)^n = n and [x] (i(1 + x))^n = n i^n; the integers are exact in double precision.
        phase = (1, 1j, -1, -1j)[n % 4]
        z = complex(o[f"c{i}.re"], o[f"c{i}.im"])
        rows = controls if n in INSIDE else cases
        rows.append(
            (f"tpsa, n = {n}, x coefficient / n", o[f"r{i}"] / n, 1, "binomial coefficient n")
        )
        rows.append((f"ctpsa, n = {n}, x coefficient / (n iⁿ)", (z / (n * phase)).real, 1, "n iⁿ"))
    for key, n in (("small", 10**9), ("large", 3 * 10**9)):
        value = math.exp(n * math.log1p(BASE - 1))
        for kind in ("number", "complex", "tpsa", "ctpsa"):
            row = (f"(1+1e-9)^{n}, {kind}", o[f"{key}_{kind}"], value, "exp(n log(1+1e-9))")
            (cases if key == "large" and "tpsa" in kind else controls).append(row)
    print("Control cases:")
    if _madng.report(controls, rtol=1e-7, atol=0):
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
    print("Exponents outside the signed 32-bit range:")
    defect = _madng.report(cases, rtol=1e-7, atol=0)
    for i, n in enumerate(exponents, start=1):
        if n in BEYOND:
            print(f"x coefficient of (1 + x)^{n}: {o[f'r{i}']:.0f}")
    _madng.verdict(defect)


if __name__ == "__main__":
    main()
