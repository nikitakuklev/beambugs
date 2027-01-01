---
title: "MAP-04: is_symp() returns true for matrices with NaN entries"
hide:
  - toc
---

# MAP-04 — `is_symp()` returns true for matrices with NaN entries

| | |
|---|---|
| Code | [MAD-NG](../index.md) · GTPSA, maps and normal forms |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`mad_mat.c#L871-L906`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_mat.c#L871-L906)<br>[`mad_mat.c#L899-L902`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_mat.c#L899-L902)<br>[`mad_mat.c#L908-L947`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_mat.c#L908-L947)<br>[`mad_mat.c#L940-L943`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_mat.c#L940-L943)<br>[`madl_matrix.mad#L461-L475`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_matrix.mad#L461-L475)<br>[`mad_mod_linalg.rst#L339-L342`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_linalg.rst#L339-L342) |

`matrix:is_symp` and `cmatrix:is_symp` return `true` when the matrix contains NaN
entries (or an Inf entry whose product with zero produces NaN in the symplectic deviation
D = MᵀJM − J, with Mᴴ for complex matrices). Both C checks reject a matrix only when
`fabs(r[i]) > tol` or `cabs(r[i]) > tol`, which evaluates to false for NaN at every tolerance,
including `tol = 0`. A NaN matrix fails the defining condition |Dᵢⱼ| ≤ tol, and `symperr()` on the
same matrix returns `nan`. On a 4×4 symplectic matrix with one entry set to NaN, `is_symp()` and
`is_symp(0)` return `true` where `false` is required. Finite matrices and internal normal-form
checks using `symperr() <= tol` are unaffected.

Run `python MAP-04.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: MAP-04.py"

    [Download MAP-04.py](MAP-04.py)

    ```python
    """MAP-04: `is_symp()` returns true for matrices with NaN entries

    `matrix:is_symp` and `cmatrix:is_symp` return `true` when the matrix contains NaN entries (or an Inf
    entry whose product with zero produces NaN in the symplectic deviation D = MᵀJM − J, with Mᴴ for
    complex matrices). Both C checks reject a matrix only when `fabs(r[i]) > tol` or `cabs(r[i]) > tol`,
    which evaluates to false for NaN at every tolerance, including `tol = 0`. A NaN matrix fails the
    defining condition |Dᵢⱼ| ≤ tol, and `symperr()` on the same matrix returns `nan`. On a 4×4
    symplectic matrix with one entry set to NaN, `is_symp()` and `is_symp(0)` return `true` where
    `false` is required. Finite matrices and internal normal-form checks using `symperr() <= tol` are
    unaffected.

    The script evaluates `is_symp()`, `is_symp(0)`, `is_symp(1e-6)`, and `symperr()` on real and complex
    matrices with a NaN entry, a 2×2 matrix with an Inf entry producing NaN in D = MᵀJM − J, and a 4D
    damap linear part with a NaN coefficient. Controls verify a finite symplectic 4×4 rotation matrix
    (`true`), a perturbed non-symplectic matrix (`false`), and a finite 4×4 complex identity (`true`).
    """

    import math
    import sys

    import _madng

    SCRIPT = r"""
    local matrix, cmatrix, damap in MAD
    local printf in MAD.utility
    local function out (k, v)
      if type(v) == 'boolean' then v = v and 1 or 0 end
      printf("%s = %.17g\n", k, v)
    end

    local nan, inf = 0/0, 1/0
    local c, s = math.cos(0.4), math.sin(0.4)
    local symp4 = matrix {
      { c, s, 0, 0 },
      {-s, c, 0, 0 },
      { 0, 0, 1, 0 },
      { 0, 0, 0, 1 },
    }

    -- Controls
    local nonsymp4 = symp4:copy() ; nonsymp4:set(3, 3, 1.001)
    local csymp4 = cmatrix(4):eye()
    out('ctl_symp_err', symp4:symperr())
    out('ctl_symp', symp4:is_symp(1e-12))
    out('ctl_nonsymp_err', nonsymp4:symperr())
    out('ctl_nonsymp', nonsymp4:is_symp(1e-6))
    out('ctl_csymp', csymp4:is_symp())

    -- 4x4 symplectic matrix with one off-diagonal entry set to NaN
    local m_off = symp4:copy() ; m_off:set(1, 3, nan)
    out('off_err', m_off:symperr())
    out('off_def', m_off:is_symp())
    out('off_0', m_off:is_symp(0))
    out('off_1e6', m_off:is_symp(1e-6))

    -- 4x4 symplectic matrix with one diagonal entry set to NaN
    local m_diag = symp4:copy() ; m_diag:set(2, 2, nan)
    out('diag_err', m_diag:symperr())
    out('diag_def', m_diag:is_symp())
    out('diag_0', m_diag:is_symp(0))

    -- 2x2 identity with M[1,2] = Inf (Inf * 0 -> NaN in D = M^T J M - J)
    local m_inf = matrix { {1, inf}, {0, 1} }
    out('inf_err', m_inf:symperr())
    out('inf_def', m_inf:is_symp())

    -- 4x4 complex identity with M[3,4] = 0 + NaN*i
    local cm = cmatrix(4):eye() ; cm:set(3, 4, MAD.complex(0, nan))
    out('cm_err', cm:symperr())
    out('cm_def', cm:is_symp())
    out('cm_0', cm:is_symp(0))

    -- 4D damap linear part with a NaN coefficient
    local dm = damap { nv=4, mo=1 } ; dm.x:set('0100', 0, nan)
    local dm1 = dm:get1()
    out('dm_err', dm1:symperr())
    out('dm_def', dm1:is_symp())
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"], finite=False)

        print("Control cases:")
        controls = _madng.report(
            [
                ("4x4 symplectic rotation symperr()", o["ctl_symp_err"], 0.0, "exact rotation"),
                ("4x4 symplectic rotation is_symp(1e-12)", o["ctl_symp"], 1.0, "symplectic (true=1)"),
                (
                    "4x4 perturbed matrix is_symp(1e-6)",
                    o["ctl_nonsymp"],
                    0.0,
                    "not symplectic (false=0)",
                ),
                ("4x4 complex identity is_symp()", o["ctl_csymp"], 1.0, "symplectic (true=1)"),
            ],
            rtol=0,
            atol=1e-12,
        )
        for err_key in ("off_err", "diag_err", "inf_err", "cm_err", "dm_err"):
            if not math.isnan(o[err_key]):
                sys.exit(f"Expected symperr() = nan for {err_key}, got {o[err_key]}")
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")

        print("NaN-deviation cases (all have symperr() = nan; false = 0 expected):")
        defect = _madng.report(
            [
                ("4x4 M[1,3]=NaN is_symp()", o["off_def"], 0.0, "|Dᵢⱼ| ≤ tol fails for NaN"),
                ("4x4 M[1,3]=NaN is_symp(0)", o["off_0"], 0.0, "|Dᵢⱼ| ≤ 0 fails for NaN"),
                ("4x4 M[1,3]=NaN is_symp(1e-6)", o["off_1e6"], 0.0, "|Dᵢⱼ| ≤ 1e-6 fails for NaN"),
                ("4x4 M[2,2]=NaN is_symp()", o["diag_def"], 0.0, "|Dᵢⱼ| ≤ tol fails for NaN"),
                ("4x4 M[2,2]=NaN is_symp(0)", o["diag_0"], 0.0, "|Dᵢⱼ| ≤ 0 fails for NaN"),
                ("2x2 M[1,2]=Inf is_symp()", o["inf_def"], 0.0, "Inf*0 produces NaN in D"),
                ("4x4 cmatrix M[3,4]=NaN*i is_symp()", o["cm_def"], 0.0, "|Dᵢⱼ| ≤ tol fails for NaN"),
                ("4x4 cmatrix M[3,4]=NaN*i is_symp(0)", o["cm_0"], 0.0, "|Dᵢⱼ| ≤ 0 fails for NaN"),
                ("4D damap get1() with NaN is_symp()", o["dm_def"], 0.0, "|Dᵢⱼ| ≤ tol fails for NaN"),
            ],
            rtol=0,
            atol=0,
        )
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

