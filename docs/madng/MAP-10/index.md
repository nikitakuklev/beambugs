---
title: "MAP-10: mat:msqrt, mlog and macosh falsely converge to wrong finite matrices on negative real eigenvalues"
hide:
  - toc
---

# MAP-10 — `mat:msqrt`, `mlog` and `macosh` falsely converge to wrong finite matrices on negative real eigenvalues

| | |
|---|---|
| Code | [MAD-NG](../index.md) · GTPSA, maps and normal forms |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`mad_mfun.c#L144-L183`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_mfun.c#L144-L183)<br>[`mad_mfun.c#L176`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_mfun.c#L176)<br>[`mad_mfun.c#L214-L234`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_mfun.c#L214-L234)<br>[`madl_matrix.mad#L1410-L1422`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_matrix.mad#L1410-L1422)<br>[`madl_matrix.mad#L1467-L1470`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_matrix.mad#L1467-L1470)<br>[`mad_mod_linalg.rst#L656-L659`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_linalg.rst#L656-L659) |

`mat:msqrt`, `mat:mlog` and `mat:macosh` return wrong finite matrices without a warning
for some real matrices with negative real eigenvalues. Their square-root iteration cannot converge
there, but rounding can make two successive iterates agree, which is taken for convergence and skips
the documented fallback `mat:mfun`. For A = [[−5, 2], [2, −5]], with eigenvalues −3 and −7, the
square of `msqrt(A)` and the exponential of `mlog(A)` both differ from A by 1.805‖A‖ (Frobenius
norm), and the hyperbolic cosine of `macosh(A)` by 0.6828‖A‖; `mfun` reproduces A to rounding.
`msqrt` is wrong for 368 of 820 symmetric negative definite 2×2 matrices, and for none of their
positive definite counterparts.

Run `python MAP-10.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: MAP-10.py"

    [Download MAP-10.py](MAP-10.py)

    ```python
    """MAP-10: `mat:msqrt`, `mlog` and `macosh` falsely converge to wrong finite matrices on negative real eigenvalues

    `mat:msqrt`, `mat:mlog` and `mat:macosh` return wrong finite matrices without a warning for some
    real matrices with negative real eigenvalues. Their square-root iteration cannot converge there, but
    rounding can make two successive iterates agree, which is taken for convergence and skips the
    documented fallback `mat:mfun`. For A = [[−5, 2], [2, −5]], with eigenvalues −3 and −7, the square
    of `msqrt(A)` and the exponential of `mlog(A)` both differ from A by 1.805‖A‖ (Frobenius norm), and
    the hyperbolic cosine of `macosh(A)` by 0.6828‖A‖; `mfun` reproduces A to rounding. `msqrt` is wrong
    for 368 of 820 symmetric negative definite 2×2 matrices, and for none of their positive definite
    counterparts.

    The script evaluates the three functions and `mat:mfun` on A and on −A, and `msqrt` on the matrices
    [[±i, j], [j, ±i]]/8 with 0 ≤ j < i ≤ 40. Each result Y is checked by the inverse function computed
    in Python (Y², the matrix exponential and the matrix hyperbolic cosine), as the residual relative to
    the norm of the input. `mfun` and the positive definite matrices are the control cases.
    """

    import sys

    import _madng
    import numpy as np
    from scipy.linalg import coshm, expm

    A = np.array([[-5.0, 2.0], [2.0, -5.0]])  # eigenvalues -3 and -7 on (1,1) and (1,-1)

    SCRIPT = r"""
    local matrix in MAD
    local printf in MAD.utility
    local sqrt, log, acosh in MAD.gmath
    local function out (k, m)
      for i=1,2 do for j=1,2 do
        local v = m:get(i,j) + 0i
        printf("%s_%d%d.re = %.17g\n%s_%d%d.im = %.17g\n", k, i, j, v.re, k, i, j, v.im)
      end end
    end
    local A = matrix{{-5,2},{2,-5}}
    local fun = {msqrt=sqrt, mlog=log, macosh=acosh}
    for name,f in pairs(fun) do
      out(name..'_neg' , A[name](A))
      out(name..'_pos' , A[name](-A))
      out(name..'_mfun', A:mfun(f))
    end
    local n, bad = 0, {neg=0, pos=0}
    for i=1,40 do for j=0,i-1 do
      n = n+1
      for k,s in pairs{neg=-1, pos=1} do
        local X = matrix{{s*i/8, j/8},{j/8, s*i/8}}
        local Y = X:msqrt()
        if not ((Y*Y - X):norm() <= 1e-10*X:norm()) then bad[k] = bad[k]+1 end
      end
    end end
    printf("grid = %d\ngrid_neg = %d\ngrid_pos = %d\n", n, bad.neg, bad.pos)
    """


    def main() -> None:
        print(_madng.mad_version())
        run = _madng.run_mad(SCRIPT)
        o = _madng.parse_kv(run["stdout"])
        inverse = {"msqrt": lambda y: y @ y, "mlog": expm, "macosh": coshm}

        def residual(name: str, case: str) -> float:
            y = np.array(
                [
                    [
                        complex(o[f"{name}_{case}_{i}{j}.re"], o[f"{name}_{case}_{i}{j}.im"])
                        for j in "12"
                    ]
                    for i in "12"
                ]
            )
            target = -A if case == "pos" else A
            return float(np.linalg.norm(inverse[name](y) - target) / np.linalg.norm(A))

        text = {"msqrt": "Y² = X", "mlog": "exp(Y) = X", "macosh": "cosh(Y) = X"}
        print("Control cases (relative residuals):")
        controls = [(f"A:mfun, {name[1:]}", residual(name, "mfun"), 0, text[name]) for name in text]
        controls += [(f"{name}(−A)", residual(name, "pos"), 0, text[name]) for name in text]
        controls.append(
            ("wrong msqrt, positive definite grid", o["grid_pos"], 0, f"{o['grid']:.0f} matrices")
        )
        if _madng.report(controls, rtol=0, atol=1e-12):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Negative definite matrices (relative residuals):")
        cases = [(f"{name}(A)", residual(name, "neg"), 0, text[name]) for name in text]
        cases.append(
            ("wrong msqrt, negative definite grid", o["grid_neg"], 0, f"{o['grid']:.0f} matrices")
        )
        defect = _madng.report(cases, rtol=0, atol=1e-12)
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

