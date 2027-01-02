---
title: "COL-03: wakeconvolution.w_t_rf has the wrong functional form"
hide:
  - toc
---

# COL-03 — `wakeconvolution.w_t_rf` has the wrong functional form

| | |
|---|---|
| Code | [ImpactX](../index.md) · Collective effects |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Source | [`WakeConvolution.cpp#L36-L49`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/wakefields/WakeConvolution.cpp#L36-L49)<br>[`WakeConvolution.H#L57-L68`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/wakefields/WakeConvolution.H#L57-L68)<br>[`src/python/WakeConvolution.cpp#L38`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/WakeConvolution.cpp#L38) |

The Python helper `impactx.wakeconvolution.w_t_rf`, the short-range dipole wake W⊥(s) of a periodic accelerating structure at distance s behind the source, uses the bracket u·e⁻ᵘ with u = √(s/s₀) (s₀ a fitted length), where Bane's cited model (SLAC-PUB-9663, 2003, Eqs. 15–16) has 1 − (1 + u)·e⁻ᵘ. Bane's wake rises linearly in s at short range, whereas the implemented form starts as √s. For a Next Linear Collider-like cell (iris radius 4.92 mm, gap 6.89 mm, period 8.75 mm), the wake is 19.34 times too large at s/s₀ = 0.01 and 1.392 times at s/s₀ = 1. Its documentation also labels it a resistive-wall wake in V/m/pC/mm, although it returns SI units. Built-in tracking does not call it.

Run `python COL-03.py`.

??? example "Reproducer: COL-03.py"

    [Download COL-03.py](COL-03.py)

    ```python
    """COL-03: `wakeconvolution.w_t_rf` has the wrong functional form

    The Python helper `impactx.wakeconvolution.w_t_rf`, the short-range dipole wake W⊥(s) of a periodic
    accelerating structure at distance s behind the source, uses the bracket u·e⁻ᵘ with u = √(s/s₀) (s₀
    a fitted length), where Bane's cited model (SLAC-PUB-9663, 2003, Eqs. 15–16) has 1 − (1 + u)·e⁻ᵘ.
    Bane's wake rises linearly in s at short range, whereas the implemented form starts as √s. For a
    Next Linear Collider-like cell (iris radius 4.92 mm, gap 6.89 mm, period 8.75 mm), the wake is
    19.34 times too large at s/s₀ = 0.01 and 1.392 times at s/s₀ = 1. Its documentation also labels it
    a resistive-wall wake in V/m/pC/mm, although it returns SI units. Built-in tracking does not call
    it.

    The script evaluates `w_t_rf` for that cell at s/s₀ = 0.01 and 1, with s₀ from the same fit the code
    uses. It compares the result with Bane's formula evaluated with the free-space impedance Z₀ = 377 Ω
    that ImpactX uses.
    """
    import numpy as np
    from impactx import wakeconvolution

    Z0 = 377.0  # value used by ImpactX
    c = 299792458.0
    a, g, L = 4.92e-3, 6.89e-3, 8.75e-3  # NLC-like cell, inside the fit's range
    s0 = 0.169 * a**1.79 * g**0.38 / L**1.17
    bad = False
    for x in (0.01, 1.0):
        s = x * s0
        u = np.sqrt(x)
        # Bane, SLAC-PUB-9663 (2003), Eqs. 15-16; short-range limit 2 Z0 c s / (pi a^4), linear in s.
        expected = 4 * Z0 * c * s0 / (np.pi * a**4) * (1 - (1 + u) * np.exp(-u))
        observed = wakeconvolution.w_t_rf(s, a, g, L)
        print(f"s/s0 = {x:g}: observed {observed:.4g}, expected {expected:.4g}, ratio {observed / expected:.4g}")
        bad |= abs(observed / expected - 1) > 1e-6
    print("DEFECT REPRODUCED" if bad else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-27</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-27</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |

