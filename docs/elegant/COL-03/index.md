---
title: "COL-03: Round nonlinear space charge omits the integrating length and optics weighting"
hide:
  - toc
---

# COL-03 — Round nonlinear space charge omits the integrating length and optics weighting

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-04 on Elegant commit [`0355dd6`](https://github.com/rtsoliday/elegant/commit/0355dd6aca12), committed 2026-11-03 |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f) (head build) |
| Commit | [[gh:https://github.com/rtsoliday/elegant/commit/5a44799b9223836c2bc052bbcbe1f11aeeab26ab]], fix, opened by others from this evidence |
| Source | [round-beam branch, insertSCeffects.cc:551–562](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/insertSCeffects.cc#L551-L562)<br>[elliptical weights, insertSCeffects.cc:780–787](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/insertSCeffects.cc#L780-L787)<br>[weight accumulation, insertSCeffects.cc:1065–1084](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/insertSCeffects.cc#L1065-L1084)<br>[prefactor, insertSCeffects.cc:942–943](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/insertSCeffects.cc#L942-L943)<br>[nonlinear force, scmult.tex:24–39](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/scmult.tex#L24-L39)<br>[scmult.tex:44–47](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/scmult.tex#L44-L47) |

With `insert_sceffects` and `nonlinear=1`, SCMULT omits the integrating length and optical weights from the kick of a round Gaussian beam. The branch is selected when the rms sizes σₓ and σᵧ satisfy |σₓ − σᵧ|/σₓ < 10⁻⁶; an unsliced Gaussian control with σᵧ/σₓ = 1 + 10⁻⁵ agrees with an independent integrated-field calculation. In a symmetric ring with 1 nC of electrons at 10 mₑc and σₓ = σᵧ = 1 mm, the round kick is 4.000 times the correct value after a 0.25 m drift and 1.333 times it after a 0.75 m drift.

Run `python COL-03.py` with [_elegant.py](../helpers/_elegant.py) and [_scring.py](../helpers/_scring.py) in the same directory.

??? example "Reproducer: COL-03.py"

    [Download COL-03.py](COL-03.py)

    ```python
    """COL-03: Round nonlinear space charge omits the integrating length and optics weighting

    With `insert_sceffects` and `nonlinear=1`, SCMULT omits the integrating length and optical
    weights from the kick of a round Gaussian beam. The branch is selected when the rms sizes σₓ and
    σᵧ satisfy |σₓ − σᵧ|/σₓ < 10⁻⁶; an unsliced Gaussian control with σᵧ/σₓ = 1 + 10⁻⁵ agrees with
    an independent integrated-field calculation. In a symmetric ring with 1 nC of electrons at 10
    mₑc and σₓ = σᵧ = 1 mm, the round kick is 4.000 times the correct value after a 0.25 m drift and
    1.333 times it after a 0.75 m drift.

    The script tracks 512 electrons through one drift of a closed four-bend ring, with an SCMULT after
    the drift, and reads each particle's slope kick. It compares the kicks with the Gaussian field
    obtained from the Poisson integral, integrated over the drift with the effective length from the
    matched beta functions, for drifts of 0.25 m and 0.75 m. The control is a beam with a size ratio
    of 1.00001, just outside the round-beam branch.
    """

    import sys

    import numpy as np
    from _elegant import modes, verdict
    from _scring import beam, compare, kick, levels, track

    SIGMA = 1e-3  # m, rms horizontal size
    TIMES = 1e-10 * levels(8)  # s, arrival times of unit-rms Gaussian quantile levels, sigma_t = 0.1 ns
    RTOL = 1e-10  # the near-round control agrees to 2.3e-12

    defect = False
    for mode in modes():
        for length in (0.25, 0.75):
            name = f"{mode} L={length}"
            near = beam(SIGMA, 1.00001 * SIGMA, TIMES)
            observed, leff = track(mode, length, near)
            if compare(
                f"{name} near-round, sy/sx=1.00001", observed, kick(near, leff, nonlinear=True), RTOL
            ):
                sys.exit("The near-round control disagrees with the Gaussian field.")
            round_beam = beam(SIGMA, SIGMA, TIMES)
            observed, leff = track(mode, length, round_beam)
            expected = kick(round_beam, leff, nonlinear=True)
            wrong = compare(f"{name} round, sy/sx=1", observed, expected, RTOL)
            # The kick for a 1 m effective length: a slope change in rad, with no L and no optics.
            per_metre = kick(round_beam, np.ones(2), nonlinear=True)
            omits_length = not compare(
                f"{name} round, kick for 1 m effective length", observed, per_metre, RTOL
            )
            ratio = observed / expected
            print(
                f"{name} round: observed/expected={ratio.min():.10f}..{ratio.max():.10f}, "
                f"1/L_eff={1 / leff[0]:.10f}, {1 / leff[1]:.10f}"
            )
            if wrong and not omits_length:
                sys.exit("The round kick is wrong, but not by the omitted effective length.")
            defect |= wrong
    print(f"comparison: rtol={RTOL:g}")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-15</span> | 2026.4.0 (`d177ff5347c7`), source with SDDS 3fa650ee9a1c, CPU, serial |
| Found<br><small class="bb-scope">integrating length</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-15</span> | 2026.4.0 (`d177ff5347c7`), source with SDDS 3fa650ee9a1c, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-15</span> | 2026.4.0 (`d177ff5347c7`), source with SDDS 3fa650ee9a1c, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | high | <span class="bb-nowrap">2026-10-25</span> | master (`75a2e1a1a58b`), source with SDDS a60b9bbed7cc, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | high | <span class="bb-nowrap">2026-10-25</span> | master (`75a2e1a1a58b`), source with SDDS a60b9bbed7cc, CPU, serial and 3-rank Pelegant |

