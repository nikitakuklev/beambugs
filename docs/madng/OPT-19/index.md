---
title: "OPT-19: LD_JACOBIAN and LD_LMDIF accept an inequality equal to −∞ as satisfied"
hide:
  - toc
---

# OPT-19 — `LD_JACOBIAN` and `LD_LMDIF` accept an inequality equal to −∞ as satisfied

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_match.mad#L574-L581`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_match.mad#L574-L581)<br>[`mad_cmd_match.rst#L741`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_match.rst#L741) |

In `match`, the manual specifies that a NaN or infinite constraint marks the trial
point as invalid, returning status `FAILURE` when no valid point is reached. The least-squares
methods `LD_JACOBIAN` and `LD_LMDIF` do not apply this rule to an inequality c ≤ 0 with c = −∞,
counting it as satisfied instead. With the single inequality log(0) ≤ 0, both return the success
status `FMIN` with a penalty of 0. The same inequality with +∞ gives `FAILURE`.

Run `python OPT-19.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-19.py"

    [Download OPT-19.py](OPT-19.py)

    ```python
    """OPT-19: `LD_JACOBIAN` and `LD_LMDIF` accept an inequality equal to −∞ as satisfied

    In `match`, the manual specifies that a NaN or infinite constraint marks the trial point as invalid,
    returning status `FAILURE` when no valid point is reached. The least-squares methods `LD_JACOBIAN`
    and `LD_LMDIF` do not apply this rule to an inequality c ≤ 0 with c = −∞, counting it as satisfied
    instead. With the single inequality log(0) ≤ 0, both return the success status `FMIN` with a penalty
    of 0. The same inequality with +∞ gives `FAILURE`.

    The script runs `match` with one constraint whose value is the same at every point, for the methods
    `LD_JACOBIAN` and `LD_LMDIF`, and reads the returned status. The expected status is `FAILURE` for
    every non-finite value, by the rule of the manual. The controls are the inequalities at +∞ and NaN,
    the equality at −∞, and a finite satisfied inequality, which must return `FMIN`.
    """

    from __future__ import annotations

    import sys

    import _madng

    METHODS = ("LD_JACOBIAN", "LD_LMDIF")

    SCRIPT = r"""
    local match in MAD
    local printf in MAD.utility
    local log = math.log
    local function run (key, kind, expr)
      for _,method in ipairs{'LD_JACOBIAN', 'LD_LMDIF'} do
        local x = 0
        local status, penalty = match {
          variables = { { name='x', get=\ -> x, set=\v -> do x = v end, min=0, max=1 } },
          [kind] = { { expr=expr } }, objective={ method=method }, maxcall=10, info=0 }
        printf("%s_%s_failure = %d\n", key, method, status == 'FAILURE' and 1 or 0)
        printf("%s_%s_success = %d\n", key, method, status == 'FMIN' and 1 or 0)
        printf("status %s, %s: %s, penalty %g\n", key, method, status, penalty)
      end
    end
    local k = 0 -- log(k) is -inf
    run('le_finite', 'inequalities', \ -> log(1e-300))
    run('le_plus'  , 'inequalities', \ -> -log(k))
    run('le_nan'   , 'inequalities', \ -> 0*log(k))
    run('eq_minus' , 'equalities'  , \ -> log(k))
    run('le_minus' , 'inequalities', \ -> log(k))
    """


    def main() -> None:
        print(_madng.mad_version())
        out = _madng.run_mad(SCRIPT)["stdout"]
        o = _madng.parse_kv(out)

        def failure(key: str, name: str) -> list[tuple[str, float, float, str]]:
            return [
                (f"{m}, {name}, status FAILURE", o[f"{key}_{m}_failure"], 1, "non-finite constraint")
                for m in METHODS
            ]

        print("Control cases:")
        controls: list[tuple[str, float, float, str]] = [
            (f"{m}, inequality log(1e-300), status FMIN", o[f"le_finite_{m}_success"], 1, "satisfied")
            for m in METHODS
        ]
        controls += failure("le_plus", "inequality +inf") + failure("le_nan", "inequality NaN")
        controls += failure("eq_minus", "equality -inf")
        if _madng.report(controls, rtol=0, atol=0):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Inequality log(0) = -inf at every point:")
        defect = _madng.report(failure("le_minus", "inequality -inf"), rtol=0, atol=0)
        print("\n".join(line for line in out.splitlines() if line.startswith("status le_minus")))
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

