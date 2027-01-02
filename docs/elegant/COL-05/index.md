---
title: "COL-05: Uniform nonlinear space charge is too weak by √12"
hide:
  - toc
---

# COL-05 — Uniform nonlinear space charge is too weak by √12

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-04 on Elegant commit [`0355dd6`](https://github.com/rtsoliday/elegant/commit/0355dd6aca12), committed 2026-11-03 |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f) (head build) |
| Commit | [[gh:https://github.com/rtsoliday/elegant/commit/5a44799b9223836c2bc052bbcbe1f11aeeab26ab]], fix, opened by others from this evidence |
| Source | [uniform prefactor, insertSCeffects.cc:544](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/insertSCeffects.cc#L544)<br>[linear uniform prefactor, insertSCeffects.cc:700](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/insertSCeffects.cc#L700)<br>[Gaussian prefactor, insertSCeffects.cc:735](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/insertSCeffects.cc#L735)<br>[switch description, elegant.tex:4503–4504](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/doc/elegant.tex#L4503-L4504)<br>[scmult.tex:24–39](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/scmult.tex#L24-L39) |

With `insert_sceffects`, `nonlinear=1` and `uniform_distribution=1`, SCMULT's unsliced coasting-beam prefactor is 1/√12 = 0.2887 of its correct value for both round and elliptical beams. An independent Gaussian transverse-field integral with uniform number density N/(√12 σₛ), where N is the particle population and σₛ the rms longitudinal length, establishes the missing normalization. In an 8 m ring with 1 nC of electrons at 10 mₑc and 1 mm rms transverse sizes, a sampled round-beam particle after a 1 m drift receives −3.558×10⁻⁷ rad instead of −1.233×10⁻⁶ rad, a 71.13% reduction. Linear controls match their analytical force, and the 1 m effective length isolates this error from the round-beam integration-weight omission.

Run `python COL-05.py` with [_elegant.py](../helpers/_elegant.py) and [_scring.py](../helpers/_scring.py) in the same directory.

??? example "Reproducer: COL-05.py"

    [Download COL-05.py](COL-05.py)

    ```python
    """COL-05: Uniform nonlinear space charge is too weak by √12

    With `insert_sceffects`, `nonlinear=1` and `uniform_distribution=1`, SCMULT's unsliced coasting-beam prefactor is 1/√12 = 0.2887 of its correct value for both round and elliptical beams. An independent Gaussian transverse-field integral with uniform number density N/(√12 σₛ), where N is the particle population and σₛ the rms longitudinal length, establishes the missing normalization. In an 8 m ring with 1 nC of electrons at 10 mₑc and 1 mm rms transverse sizes, a sampled round-beam particle after a 1 m drift receives −3.558×10⁻⁷ rad instead of −1.233×10⁻⁶ rad, a 71.13% reduction. Linear controls match their analytical force, and the 1 m effective length isolates this error from the round-beam integration-weight omission.

    The script tracks 512 electrons through one drift of a closed four-bend ring, with an SCMULT after
    the drift, and reads each particle's slope kick. The electrons are spread uniformly in time over
    one revolution. It compares the kicks of round and 2:1 elliptical beams with the Gaussian field
    from the Poisson integral and the uniform line density, and flags any nonlinear mismatch that equals
    that expectation divided by √12, exiting on any other error. The controls are the same beams with
    the linear force, and a 1 m drift, whose effective length of 1 m is checked and gives a round beam
    its correct integration weight.
    """

    import sys

    import numpy as np
    from _elegant import modes, verdict
    from _scring import BETA, C, beam, circumference, compare, kick, levels, track

    SIGMA = 1e-3  # m, rms horizontal size
    LENGTH = 1.0  # m, drift with the SCMULT; its effective length of 1 m is what a round beam is given
    # A coasting beam fills the ring: its arrival times are uniform over one revolution, whose
    # duration is circumference/(beta c), so that sqrt(12) sigma_z equals the circumference.
    TIMES = circumference(LENGTH) / (BETA * C) * levels(8, uniform=True) / np.sqrt(12)
    RTOL = 1e-6  # the elliptical nonlinear field is accurate to 8e-8, see the Gaussian field entry

    defect_cases = []
    for mode in modes():
        for ratio in (1.0, 2.0):
            particles_in = beam(SIGMA, ratio * SIGMA, TIMES)
            for nonlinear in (0, 1):
                observed, leff = track(mode, LENGTH, particles_in, nonlinear=nonlinear, uniform=1)
                if not np.allclose(leff, LENGTH, rtol=1e-9, atol=0):
                    sys.exit(f"The effective lengths {leff} differ from {LENGTH} m.")
                expected = kick(particles_in, leff, nonlinear=bool(nonlinear), uniform=True)
                name = f"{mode} {'nonlinear' if nonlinear else 'linear'} uniform sy/sx={ratio:g}"
                bad = compare(name, observed, expected, RTOL)
                quotient = observed / expected
                print(
                    f"{name}: observed/expected={quotient.min():.10f}..{quotient.max():.10f}, "
                    f"1/sqrt(12)={1 / np.sqrt(12):.10f}"
                )
                if nonlinear:
                    # The defect is the extra factor 1/sqrt(12); verify any mismatch follows that scaling.
                    scaled = np.allclose(observed, expected / np.sqrt(12), rtol=RTOL, atol=1e-18)
                    if bad and not scaled:
                        sys.exit("A nonlinear kick is wrong, but not by the factor 1/sqrt(12).")
                    defect_cases.append(bad)
                elif bad:
                    sys.exit("The linear control disagrees with the physical kick.")
    print(f"comparison: rtol={RTOL:g}")
    verdict(any(defect_cases))

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | high | <span class="bb-nowrap">2026-10-25</span> | master (`75a2e1a1a58b`), source with SDDS a60b9bbed7cc, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | high | <span class="bb-nowrap">2026-10-25</span> | master (`75a2e1a1a58b`), source with SDDS a60b9bbed7cc, CPU, serial and 3-rank Pelegant |

