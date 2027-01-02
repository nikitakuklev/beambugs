---
title: "OPT-60: Higher-order chromaticity samples δ off-centre, biasing third-order chromaticity at the default five points"
hide:
  - toc
---

# OPT-60 — Higher-order chromaticity samples δ off-centre, biasing third-order chromaticity at the default five points

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`computeHigherOrderChromaticities` call, src/twiss.cc:2299–2304](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L2299-L2304)<br>[`computeHigherOrderChromaticities` delta grid, src/chrom.c:928–929](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/chrom.c#L928-L929)<br>[`computeHigherOrderChromaticities` polynomial fit, src/chrom.c:948–956](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/chrom.c#L948-L956)<br>[`lsfn` degree definition, mdbcommon/lsfn.c:34–48](https://github.com/rtsoliday/SDDS/blob/49c8c828c60ed4ca5ff80848a8c944c052b7619f/mdbcommon/lsfn.c#L34-L48)<br>[defaults, doc/elegant.tex:8342–8344](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8342-L8344)<br>[`higher_order_chromaticity`, doc/elegant.tex:8433–8442](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8433-L8442) |

Elegant's `twiss_output` with `higher_order_chromaticity=1` computes its momentum-offset grid δ as `(p − (N/2 + 1)) Δδ` for `p = 0, …, N − 1`, shifting all nodes one step below zero. At the default `N = 5` points over `higher_order_chromaticity_range` R, the nodes span −0.75 R to +0.25 R, so the cubic trace fit aliases the quartic term into third-order chromaticity d³ν/dδ³ (betatron tune ν) with a bias linear in R. On an eight-cell second-order map ring with exact d³νₓ/dδ³ = −0.6270, five points give −0.6003 (−4.252%) at R = 4.000×10⁻⁴, −0.3833 (−38.86%) at R = 4.000×10⁻³, and +0.5845 at R = 0.02000. Seven points match −0.6270.

Run `python OPT-60.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-60.py"

    [Download OPT-60.py](OPT-60.py)

    ```python
    """OPT-60: Higher-order chromaticity samples δ off-centre, biasing third-order chromaticity at the default five points

    Elegant's `twiss_output` with `higher_order_chromaticity=1` computes its momentum-offset grid δ as
    `(p − (N/2 + 1)) Δδ` for `p = 0, …, N − 1`, shifting all nodes one step below zero. At the default
    `N = 5` points over `higher_order_chromaticity_range` R, the nodes span −0.75 R to +0.25 R, so the
    cubic trace fit aliases the quartic term into third-order chromaticity d³ν/dδ³ (betatron tune ν)
    with a bias linear in R. On an eight-cell second-order map ring with exact d³νₓ/dδ³ = −0.6270, five
    points give −0.6003 (−4.252%) at R = 4.000×10⁻⁴, −0.3833 (−38.86%) at R = 4.000×10⁻³, and +0.5845
    at R = 0.02000. Seven points match −0.6270.

    The script runs `twiss_output` (`higher_order_chromaticity=1`, `concat_order=2`) in serial Elegant
    (and with `--mpi`, 3-rank Pelegant) on an eight-cell ring of identical second-order `EMATRIX` thin
    lenses with drifts, whose exact off-momentum cell trace is linear in δ so the exact chromaticities
    are closed-form derivatives of 8 arccos(1 − kL(1 − δ)/2) / (2π). It compares Elegant's d³νₓ/dδ³ at
    five points over four ranges against the exact analytic value and against least-squares trace fits
    on the off-centre and centred node grids, using seven points and the linear and quadratic
    chromaticities as controls.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, run, verdict

    NCELLS = 8
    L_CELL = 1.0
    KX, KY = 1.35, 0.45  # cell half-trace 1 - k L (1 - delta) / 2

    LATTICE = (
        f"E: EMATRIX,L={L_CELL},C5={L_CELL},ORDER=2,"
        f"R11={1 - KX * L_CELL},R12={L_CELL},R21={-KX},R22=1,T161={KX * L_CELL},T261={KX},"
        f"R33={1 - KY * L_CELL},R34={L_CELL},R43={-KY},R44=1,T363={KY * L_CELL},T463={KY},"
        "R55=1,R66=1\n"
        f"RING: LINE=({NCELLS}*E)\n"
    )


    def exact_chrom(k: float, length: float, ncells: int) -> tuple[float, float, float, float]:
        """Exact tune and first three chromaticities for N cells of cos(mu(delta)) = 1 - kL(1-delta)/2.

        Let c(delta) = c0 + c1 * delta with c0 = 1 - kL/2 and c1 = kL/2, and s0 = sqrt(1 - c0^2).
        Differentiating mu = arccos(c(delta)) gives:
          mu'   = -c1 / s0,
          mu''  = -c0 * c1^2 / s0^3,
          mu''' = -(1 + 2 c0^2) * c1^3 / s0^5.
        """
        c0 = 1.0 - 0.5 * k * length
        c1 = 0.5 * k * length
        s0 = math.sqrt(1.0 - c0 * c0)
        scale = ncells / (2.0 * math.pi)
        nu0 = scale * math.acos(c0)
        d1 = -scale * c1 / s0
        d2 = -scale * c0 * c1**2 / s0**3
        d3 = -scale * (1.0 + 2.0 * c0**2) * c1**3 / s0**5
        return nu0, d1, d2, d3


    def fit_c3(points: int, span: float, centred: bool, nu0: float) -> float:
        """Emulate computeHigherOrderChromaticities' trace fit on off-centre or centred delta nodes."""
        step = span / (points - 1)
        shift = points // 2 if centred else points // 2 + 1
        deltas = np.array([(p - shift) * step for p in range(points)], dtype=float)
        # Exact one-turn trace of N identical cells: 2 cos(N arccos(c(delta))).
        traces = np.array(
            [2.0 * math.cos(NCELLS * math.acos(1.0 - 0.5 * KX * L_CELL * (1.0 - d))) for d in deltas]
        )
        order = min(points - 2, 5)
        # Vandermonde least squares matching lsfn(delta, trace, NULL, points, order, ...).
        design = np.vander(deltas, order + 1, increasing=True)
        coef, *_ = np.linalg.lstsq(design, traces, rcond=None)
        s0 = math.sin(2.0 * math.pi * nu0)
        c0 = math.cos(2.0 * math.pi * nu0)
        c1 = -coef[1] / (4.0 * math.pi * s0)
        c2 = (2.0 * coef[2] + 8.0 * math.pi**2 * c1**2 * c0) / (-4.0 * math.pi * s0)
        c3 = (
            6.0 * coef[3]
            - 16.0 * (math.pi * c1) ** 3 * s0
            + 24.0 * math.pi**2 * c1 * c2 * c0
        ) / (-4.0 * math.pi * s0)
        return float(c3)


    def run_chrom(points: int, span: float, mode: str) -> tuple[float, float, float]:
        commands = (
            "&run_setup lattice=lattice.lte, use_beamline=RING, p_central=1000, default_order=2 &end\n"
            "&run_control &end\n"
            f"&twiss_output filename=twiss.sdds, matched=1, concat_order=2,"
            f" higher_order_chromaticity=1, higher_order_chromaticity_points={points},"
            f" higher_order_chromaticity_range={span} &end\n"
        )
        tw = run({"lattice.lte": LATTICE, "run.ele": commands}, mode, outputs=("twiss.sdds",))[
            "twiss.sdds"
        ]
        return float(tw["dnux/dp"][0]), float(tw["dnux/dp2"][0]), float(tw["dnux/dp3"][0])


    nu0, ex_c1, ex_c2, ex_c3 = exact_chrom(KX, L_CELL, NCELLS)
    print(
        f"exact 8-cell EMATRIX: nux={nu0:.6f}, dnu/ddelta={ex_c1:.8f}, "
        f"d2nu/ddelta2={ex_c2:.8f}, d3nu/ddelta3={ex_c3:.8f}"
    )

    defect = True
    for mode in modes():
        # Control: 7 points fit a degree-5 polynomial, resolving the quartic trace term cleanly.
        c1_7, c2_7, c3_7 = run_chrom(7, 4e-3, mode)
        err_7 = (c3_7 - ex_c3) / ex_c3
        print(
            f"{mode} control (points=7, range=4e-3): "
            f"observed=[{c1_7:.8f}, {c2_7:.8f}, {c3_7:.8f}] "
            f"expected=[{ex_c1:.8f}, {ex_c2:.8f}, {ex_c3:.8f}] (c3 rel err={err_7:+.3e})"
        )
        if (
            abs(c1_7 - ex_c1) > 1e-7
            or abs(c2_7 - ex_c2) > 1e-5
            or abs(err_7) > 1e-4
        ):
            sys.exit(f"{mode} 7-point control failed: invalid.")

        # Defect: 5 points sample [-3, -2, -1, 0, +1] * (R / 4), aliasing the quartic trace term.
        mode_defect = True
        for span in (4e-4, 1e-3, 4e-3, 2e-2):
            c1, c2, c3 = run_chrom(5, span, mode)
            off_pred = fit_c3(5, span, centred=False, nu0=nu0)
            cen_pred = fit_c3(5, span, centred=True, nu0=nu0)
            rel_err = (c3 - ex_c3) / ex_c3
            cen_err = (cen_pred - ex_c3) / ex_c3
            print(
                f"{mode} points=5 range={span:g}: d3nux/dp3 observed={c3:.8f} "
                f"expected={ex_c3:.8f} (rel err={rel_err:+.3%}; "
                f"off-centre fit={off_pred:.8f}, centred fit={cen_pred:.8f} [{cen_err:+.3%}])"
            )
            if abs(c1 - ex_c1) > 1e-7:
                sys.exit(f"{mode} linear chromaticity control failed at range={span}: invalid.")
            # Require both a large bias against exact and agreement with the off-centre fit prediction.
            mode_defect &= abs(rel_err) > 0.03 and abs(c3 - off_pred) < 0.01 * abs(ex_c3)
        defect &= mode_defect

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

