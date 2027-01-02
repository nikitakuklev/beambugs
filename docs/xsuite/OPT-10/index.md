---
title: "OPT-10: Sequential step clipping exceeds earlier variable bounds"
hide:
  - toc
---

# OPT-10 — Sequential step clipping exceeds earlier variable bounds

| | |
|---|---|
| Code | [Xsuite](../index.md) · Optics and matching |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on xdeps release [v0.11.2](https://github.com/xsuite/xdeps/tree/v0.11.2) (`6f713ea`) |
| Source | [MeritFunctionForMatch._clip_to_max_steps, optimize.py:417–425](https://github.com/xsuite/xdeps/blob/73147cf7d9f1fc7b0f49ddb55c0ce037b70b7353/xdeps/optimize/optimize.py#L417-L425)<br>[Vary.max_step contract](https://github.com/xsuite/xtrack/blob/ad5e808cdc5b9a881eac2f41e32a0b7d11cc7028/xtrack/match.py#L461-L462) |

`Line.match()` can accept an iteration whose change in an earlier variable exceeds its `Vary.max_step`, because sequential clipping rescales the already-clipped step vector using a later variable's ratio and enlarges it. A single common scaling factor satisfies every active bound simultaneously and is independent of variable order. For dimensionless variables a and b starting at 0, with targets 6 and 12, unit weights, and maximum steps 0.2 and 0.8, one accepted iteration changes them by 0.4000 and 0.8000 instead of 0.2000 and 0.4000. Reversing the variable order to (b, a) satisfies both bounds and produces 0.2000 and 0.4000.

Run `python OPT-10.py` with [_matching.py](../helpers/_matching.py), [_prebuilt.py](../helpers/_prebuilt.py) and [_common.py](../helpers/_common.py) in the same directory.

??? example "Reproducer: OPT-10.py"

    [Download OPT-10.py](OPT-10.py)

    ```python
    """OPT-10: Sequential step clipping exceeds earlier variable bounds

    `Line.match()` can accept an iteration whose change in an earlier variable exceeds its
    `Vary.max_step`, because sequential clipping rescales the already-clipped step vector using a later
    variable's ratio and enlarges it. A single common scaling factor satisfies every active bound
    simultaneously and is independent of variable order. For dimensionless variables a and b starting at
    0, with targets 6 and 12, unit weights, and maximum steps 0.2 and 0.8, one accepted iteration
    changes them by 0.4000 and 0.8000 instead of 0.2000 and 0.4000. Reversing the variable order to
    (b, a) satisfies both bounds and produces 0.2000 and 0.4000.

    The script sets up `Line.match()` on an empty line with two unit-weight variables that a
    tracking-free action reads back as targets. It compares the internal clipping of the requested step
    (6, 12) and one accepted iteration with the common scale factor min(0.2/6, 0.8/12) = 1/30, which
    gives changes 0.2 and 0.4. Both variable orders run; the order (b, a) is the control.
    """

    from _matching import optimizer
    from _prebuilt import identity, np

    identity()
    print("EXECUTION Python only; no tracking kernels invoked")
    for order in (("a", "b"), ("b", "a")):
        line, opt = optimizer(
            {"a": 0.0, "b": 0.0}, {"a": 6.0, "b": 12.0}, {"a": 0.2, "b": 0.8}, order=order
        )
        # Common scale factor: min_i(max_step_i / abs(step_i)) = 1/30.
        requested = np.array([{"a": 6.0, "b": 12.0}[n] for n in order])
        clipped = opt._err._clip_to_max_steps(requested)
        expected = requested / 30
        print("order", order, "direct_clip", clipped, "expected common-scale clip", expected)
        opt.step(1)
        actual = np.array([line["a"], line["b"]])
        print("order", order, "accepted a,b", actual, "allowed", [0.2, 0.8])
        if order == ("a", "b"):
            np.testing.assert_allclose(clipped, [0.4, 0.8], rtol=1e-15, atol=0)
            np.testing.assert_allclose(actual, [0.4, 0.8], rtol=0, atol=2e-12)
            assert actual[0] > 0.2 + 1e-12
        else:
            np.testing.assert_allclose(clipped, expected, rtol=1e-15, atol=0)
            np.testing.assert_allclose(actual, [0.2, 0.4], rtol=0, atol=2e-12)
    print("DEFECT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | xdeps 0.10.21 (`73147cf7d9f1`), installed wheels, Python only (no tracking kernels), CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | xdeps 0.10.21 (`73147cf7d9f1`), installed wheels, Python only (no tracking kernels), CPU, serial |

