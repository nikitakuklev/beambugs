---
title: "OPT-11: Variable weights rescale physical maximum steps"
hide:
  - toc
---

# OPT-11 — Variable weights rescale physical maximum steps

| | |
|---|---|
| Code | [Xsuite](../index.md) · Optics and matching |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on xdeps release [v0.11.2](https://github.com/xsuite/xdeps/tree/v0.11.2) (`6f713ea`) |
| Source | [MeritFunctionForMatch._clip_to_max_steps, optimize.py:417–425](https://github.com/xsuite/xdeps/blob/73147cf7d9f1fc7b0f49ddb55c0ce037b70b7353/xdeps/optimize/optimize.py#L417-L425)<br>[_x_to_knobs, optimize.py:220](https://github.com/xsuite/xdeps/blob/73147cf7d9f1fc7b0f49ddb55c0ce037b70b7353/xdeps/optimize/optimize.py#L220)<br>[Vary.max_step contract](https://github.com/xsuite/xtrack/blob/ad5e808cdc5b9a881eac2f41e32a0b7d11cc7028/xtrack/match.py#L461-L462) |

Giving a matching variable in `Line.match()` a `weight` other than one rescales its effective `max_step` in physical variable units by that weight. Because the solver steps in weighted coordinates `x = k/w` for variable value `k` and weight `w`, applying `max_step` directly in solver coordinates yields a physical bound of `w · max_step` instead of `max_step`. For a single dimensionless variable starting at 3, targeting 20, and limited to `max_step` = 0.2, one accepted iteration changes it by 2.000 with weight 10 and by 0.02000 with weight 0.1 instead of 0.2000. With unit weight, the accepted change matches 0.2000.

Run `python OPT-11.py` with [_matching.py](../helpers/_matching.py), [_prebuilt.py](../helpers/_prebuilt.py) and [_common.py](../helpers/_common.py) in the same directory.

??? example "Reproducer: OPT-11.py"

    [Download OPT-11.py](OPT-11.py)

    ```python
    """OPT-11: Variable weights rescale physical maximum steps

    Giving a matching variable in `Line.match()` a `weight` other than one rescales its effective
    `max_step` in physical variable units by that weight. Because the solver steps in weighted
    coordinates `x = k/w` for variable value `k` and weight `w`, applying `max_step` directly in solver
    coordinates yields a physical bound of `w · max_step` instead of `max_step`. For a single
    dimensionless variable starting at 3, targeting 20, and limited to `max_step` = 0.2, one accepted
    iteration changes it by 2.000 with weight 10 and by 0.02000 with weight 0.1 instead of 0.2000. With
    unit weight, the accepted change matches 0.2000.

    The script takes one accepted `Line.match()` iteration on an empty line with a single variable, read
    back as the target by a tracking-free action, for weights w = 0.1, 1 and 10. Solver coordinates x
    relate to the variable k by k = w·x, so the bound in solver units is `max_step`/w; the script checks
    that conversion and shows that the physical change is w × 0.2 instead. Unit weight is the control.
    """

    from _matching import optimizer
    from _prebuilt import identity, np

    identity()
    print("EXECUTION Python only; no tracking kernels invoked")
    for weight in (0.1, 1.0, 10.0):
        line, opt = optimizer({"k": 3.0}, {"k": 20.0}, {"k": 0.2}, weights={"k": weight})
        opt.step(1)
        physical_change = line["k"] - 3.0
        print(
            "weight",
            weight,
            "physical_change",
            f"{physical_change:.17g}",
            "max_step",
            0.2,
            "solver_change",
            opt.solver._last_xstep,
        )
        np.testing.assert_allclose(physical_change, weight * 0.2, rtol=0, atol=1e-14)
        if weight > 1:
            assert physical_change > 0.2 + 1e-12
        # Independent unit conversion: k=w*x implies |dx| <= max_step/w.
        np.testing.assert_allclose(opt._err._x_to_knobs([0.2 / weight]), [0.2], rtol=1e-15, atol=0)
    print("DEFECT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | xdeps 0.10.21 (`73147cf7d9f1`), installed wheels, Python only (no tracking kernels), CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | xdeps 0.10.21 (`73147cf7d9f1`), installed wheels, Python only (no tracking kernels), CPU, serial |

