---
title: "TRK-32: CCBEND with ETILT as its only error skips the entrance misalignment transform"
hide:
  - toc
---

# TRK-32 — CCBEND with ETILT as its only error skips the entrance misalignment transform

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`track_through_ccbend_impl`, ccbend.c:611–622](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L611-L622)<br>[ccbend.c:729–734](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L729-L734)<br>[parameter table, track_data.c:3820–3825](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3820-L3825)<br>[manual, ccbend.tex:95–101](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ccbend.tex#L95-L101) |

A CCBEND whose only error is the roll ETILT, with DX, DY, DZ, EPITCH and EYAW all zero, applies the misalignment transform at the exit but not at the entrance, leaving coordinates rolled by roughly −ETILT and introducing false x–y coupling. Any nonzero DX, DY, DZ, EPITCH or EYAW, even DX = 10⁻¹⁶ m, restores the full transform. For a 0.9 m, 0.12 rad bend rolled by 2 mrad, an on-axis electron leaves at vertical position y = 8.262×10⁻¹⁹ m and slope y′ = −1.199×10⁻⁴ instead of y = −1.079×10⁻⁴ m and y′ = −2.390×10⁻⁴, the DX → 0 limit confirmed by rolled-dipole estimates, and matrix_output reports R13 = −1.982×10⁻³ instead of 1.43×10⁻⁵.

Run `python TRK-32.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-32.py"

    [Download TRK-32.py](TRK-32.py)

    ```python
    """TRK-32: CCBEND with ETILT as its only error skips the entrance misalignment transform

    A CCBEND whose only error is the roll ETILT, with DX, DY, DZ, EPITCH and EYAW all zero, applies the
    misalignment transform at the exit but not at the entrance, leaving coordinates rolled by roughly
    −ETILT and introducing false x–y coupling. Any nonzero DX, DY, DZ, EPITCH or EYAW, even DX = 10⁻¹⁶
    m, restores the full transform. For a 0.9 m, 0.12 rad bend rolled by 2 mrad, an on-axis electron
    leaves at vertical position y = 8.262×10⁻¹⁹ m and slope y′ = −1.199×10⁻⁴ instead of y =
    −1.079×10⁻⁴ m and y′ = −2.390×10⁻⁴, the DX → 0 limit confirmed by rolled-dipole estimates, and
    matrix_output reports R13 = −1.982×10⁻³ instead of 1.43×10⁻⁵.

    The script tracks on-axis electrons through a CCBEND whose only error is ETILT and through the same
    magnet with an added displacement DX = ±10⁻¹⁶ m and 10⁻¹⁰ m, which cannot change a finite roll
    response. The two-sided limit at DX = 0 is the expected exit orbit; a small-angle estimate for a
    rolled dipole checks its size, and the ETILT = 0 runs are the control.
    """

    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 6000.0  # reference momentum in m_e c (3.066 GeV electrons)
    LENGTH, ANGLE, SLICES = 0.9, 0.12, 64
    N = 12  # identical on-axis particles, so that every MPI worker tracks some
    # DX = +1e-16 and -1e-16 agree to about 1e-18 m; a displacement of 1e-16 m can move the exit orbit
    # by at most about that much, so the limit is known far better than TOL.
    TOL = 1e-12
    COLS = ("x", "xp", "y", "yp")


    def fmt(values):
        return "[" + ", ".join(f"{v:.12g}" for v in np.atleast_1d(values)) + "]"


    def exit_orbit(mode, etilt, dx):
        """Exit (x, xp, y, yp) of on-axis electrons through one CCBEND with default settings."""
        lattice = (
            f"B: CCBEND,L={LENGTH!r},ANGLE={ANGLE!r},N_SLICES={SLICES},ETILT={etilt!r},DX={dx!r}\n"
            "BL: LINE=(B)\n"
        )
        commands = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0!r}, output=out.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        beam = {"p": np.full(N, P0)}
        out = particles(
            run({"lattice.lte": lattice, "run.ele": commands}, mode, {"beam.sdds": beam})["out.sdds"]
        )
        if len(out["p"]) != N:
            sys.exit(f"{mode}: particles were lost")
        q = np.array([out[c] for c in COLS])
        if np.max(np.abs(q - q[:, :1])) > 0:
            sys.exit(f"{mode}: identical particles leave with different coordinates")
        return q[:, 0]


    defect = []
    print(f"columns: {', '.join(COLS)} at the exit; L={LENGTH} m, ANGLE={ANGLE} rad, p0={P0:g} m_e c")
    for mode in modes():
        for etilt in (0.002, -0.002, 0.0):
            plus, minus = exit_orbit(mode, etilt, 1e-16), exit_orbit(mode, etilt, -1e-16)
            if np.max(np.abs(plus - minus)) > TOL:
                sys.exit(f"{mode} ETILT={etilt}: the two sides of DX=0 disagree: invalid")
            # The response is continuous in DX, so the limit DX -> 0 from both sides is the expected
            # exit orbit at DX = 0.
            expected = (plus + minus) / 2
            tiny = exit_orbit(mode, etilt, 1e-10)
            if np.max(np.abs(tiny - expected)) > 1e-9:
                sys.exit(f"{mode} ETILT={etilt}: DX=1e-10 is not continuous with the limit: invalid")
            observed = exit_orbit(mode, etilt, 0.0)
            diff = float(np.max(np.abs(observed - expected)))
            label = f"{mode} ETILT={etilt:g}"
            print(f"{label} DX=+-1e-16 (expected): {fmt(plus)} / {fmt(minus)}")
            print(f"{label} DX=1e-10: {fmt(tiny)}")
            print(
                f"{label} DX=0: observed={fmt(observed)} expected={fmt(expected)} max|diff|={diff:.4g}"
            )
            if etilt == 0.0:
                if diff > TOL:
                    sys.exit(f"{label}: the error-free control depends on DX: invalid")
                continue
            # Size check: a dipole rolled by e about its axis bends the orbit vertically by -ANGLE*e
            # spread over the magnet, so to leading order y = -L*ANGLE*e/2 and yp = -ANGLE*e.
            estimate = np.array([-LENGTH * ANGLE * etilt / 2, -ANGLE * etilt])
            if np.max(np.abs(expected[2:] / estimate - 1)) > 0.01:
                sys.exit(f"{label}: the limit disagrees with the rolled-dipole estimate: invalid")
            print(f"{label} rolled-dipole estimate (y, yp): {fmt(estimate)}")
            defect.append(diff > TOL)
    print(f"comparison: abs tolerance {TOL:g} on x, xp, y, yp")
    verdict(any(defect))

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gemini-4-argon-medium`</span> |  | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |
| Found<br><small class="bb-scope">entrance-transform omission and rolled-dipole comparison</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |

