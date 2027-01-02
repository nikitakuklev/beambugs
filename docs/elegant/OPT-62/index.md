---
title: "OPT-62: moments_output sums GKICKMAP quantum diffusion over its 13 probe particles"
hide:
  - toc
---

# OPT-62 — moments_output sums GKICKMAP quantum diffusion over its 13 probe particles

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`determineRadiationMatrix1` setup, src/analyze.c:2255–2273](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L2255-L2273)<br>[`T_KICKMAP` call, src/analyze.c:2334–2336](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L2334-L2336)<br>[`D66` assignment, src/analyze.c:2385](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L2385)<br>[`trackKickMap` radiation accumulation, src/kickmap.c:96–114](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/kickmap.c#L96-L114)<br>[`addCorrectorRadiationKick`, src/csbend.c:7079–7080](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L7079-L7080)<br>[`multipole_tracking2`, src/multipole.c:1266–1267](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1266-L1267)<br>[`GWigSymplecticPass`, src/GWigSymplecticPass.c:593–594](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/GWigSymplecticPass.c#L593-L594)<br>[`GKICKMAP` moments support, doc/gkickmap.tex:23](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/gkickmap.tex#L23) |

In `moments_output` with `radiation=1`, Elegant computes each element's quantum-diffusion entry D₆₆ by tracking 13 probe particles and averaging their momentum-variance increments `sigmaDelta2`. `GKICKMAP` sums `sigmaDelta2` over all 13 probe particles without dividing by the particle count, making D₆₆ 13 times too large and rms momentum-spread growth √13 ≈ 3.606 times too large. For a 0.5000 m uniform `GKICKMAP` with kick 0.01000 rad at reference momentum p₀ = 20000 mₑc, the Sands formula gives D₆₆ = 1.843×10⁻¹¹ and fractional loss C₆ = −3.006×10⁻⁶; Elegant matches C₆ but writes D₆₆ = 2.396×10⁻¹⁰ (ratio 13.00) for both 1 and 4 kicks. An equivalent `HKICK` matches both to 10⁻⁵.

Run `python OPT-62.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-62.py"

    [Download OPT-62.py](OPT-62.py)

    ```python
    """OPT-62: moments_output sums GKICKMAP quantum diffusion over its 13 probe particles

    In `moments_output` with `radiation=1`, Elegant computes each element's quantum-diffusion entry D₆₆
    by tracking 13 probe particles and averaging their momentum-variance increments `sigmaDelta2`.
    `GKICKMAP` sums `sigmaDelta2` over all 13 probe particles without dividing by the particle count,
    making D₆₆ 13 times too large and rms momentum-spread growth √13 ≈ 3.606 times too large. For a
    0.5000 m uniform `GKICKMAP` with kick 0.01000 rad at reference momentum p₀ = 20000 mₑc, the Sands
    formula gives D₆₆ = 1.843×10⁻¹¹ and fractional loss C₆ = −3.006×10⁻⁶; Elegant matches C₆ but writes
    D₆₆ = 2.396×10⁻¹⁰ (ratio 13.00) for both 1 and 4 kicks. An equivalent `HKICK` matches both to 10⁻⁵.

    The script runs `moments_output` (`matched=0`, `equilibrium=0`, `radiation=1`) in serial Elegant
    (and with `--mpi`, 3-rank Pelegant) through a uniform 0.5 m `GKICKMAP` (`xpFactor=0.01`,
    `ypFactor=0`, `SYNCH_RAD=1`, `ISR=1`) at p₀ = 20000 mₑc for `N_KICKS=1` and `4`, reading C₆, D₆₆
    from `matrix_output` and the variance growth Δ(s₆²) from the moments file. It compares these against
    the analytic classical loss and Sands quantum-diffusion formulas and validates the setup with an
    equivalent `HKICK` control.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, run, verdict

    P0 = 20000.0  # reference momentum beta*gamma (10.22 GeV electrons)
    GAMMA = math.hypot(1.0, P0)
    LENGTH = 0.5
    KICK = 0.01  # uniform horizontal deflection (rad); curvature 1/rho = KICK / LENGTH = 0.02 m^-1
    RE = 2.8179403205e-15  # classical electron radius (m), CODATA 2022
    LAMBDA_C = 3.8615926744e-13  # reduced Compton wavelength of the electron (m), CODATA 2022
    RTOL = 1e-3

    INV_RHO = KICK / LENGTH
    # Classical fractional loss -(2/3) r_e gamma^3 L / rho^2 and Sands variance (55/(24 sqrt 3)) r_e lambda_c gamma^5 L / rho^3.
    C6_EXACT = -(2.0 / 3.0) * RE * GAMMA**3 * LENGTH * INV_RHO**2
    D66_EXACT = (55.0 / (24.0 * math.sqrt(3.0))) * RE * LAMBDA_C * GAMMA**5 * LENGTH * INV_RHO**3


    def uniform_kickmap(kick: float) -> str:
        rows = [
            f"{x:g} {y:g} {kick:g} 0"
            for y in (-0.02, -0.01, 0.0, 0.01, 0.02)
            for x in (-0.02, -0.01, 0.0, 0.01, 0.02)
        ]
        return (
            "SDDS1\n"
            "&column name=x, units=m, type=double &end\n"
            "&column name=y, units=m, type=double &end\n"
            "&column name=xpFactor, type=double &end\n"
            "&column name=ypFactor, type=double &end\n"
            "&data mode=ascii &end\n"
            f"{len(rows)}\n" + "\n".join(rows) + "\n"
        )


    def run_moments(elem_def: str, mode: str) -> tuple[float, float, float]:
        lattice = f"M0: MARK\n{elem_def}\nBL: LINE=(M0,E)\n"
        commands = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0!r}, default_order=2 &end\n"
            "&run_control &end\n"
            "&twiss_output matched=0, beta_x=10, beta_y=10 &end\n"
            "&moments_output filename=mom.sdds, matrix_output=mat.sdds, matched=0, equilibrium=0,"
            " radiation=1, beta_x=10, beta_y=10, beta_z=10,"
            " emit_x=1e-16, emit_y=1e-16, emit_z=1e-18, n_slices=10 &end\n"
            "&bunched_beam &end\n&track &end\n"
        )
        res = run(
            {"lattice.lte": lattice, "run.ele": commands, "gk.sdds": uniform_kickmap(KICK)},
            mode,
            outputs=("mat.sdds", "mom.sdds"),
        )
        mat, mom = res["mat.sdds"], res["mom.sdds"]
        c6 = float(np.asarray(mat[0, "C6"], float)[0])
        d66 = float(np.asarray(mat[0, "D66"], float)[0])
        s6 = np.asarray(mom[0, "s6"], float)
        ds6_sq = float(s6[-1] ** 2 - s6[0] ** 2)
        return c6, d66, ds6_sq


    print(
        f"analytic (p0={P0:g} m_e c, L={LENGTH} m, kick={KICK} rad): "
        f"C6={C6_EXACT:.6e}, D66={D66_EXACT:.6e}"
    )

    defect = True
    for mode in modes():
        # Control: HKICK with the same length and deflection matches both C6 and D66.
        hc6, hd66, hds6 = run_moments(
            f"E: HKICK,L={LENGTH},KICK={KICK},SYNCH_RAD=1,ISR=1", mode
        )
        print(
            f"{mode} control HKICK: observed=[C6={hc6:.6e}, D66={hd66:.6e}, ds6^2={hds6:.6e}] "
            f"expected=[{C6_EXACT:.6e}, {D66_EXACT:.6e}] (D66 ratio={hd66 / D66_EXACT:.6f})"
        )
        if (
            abs(hc6 - C6_EXACT) > RTOL * abs(C6_EXACT)
            or abs(hd66 - D66_EXACT) > RTOL * D66_EXACT
            or abs(hds6 - D66_EXACT) > RTOL * D66_EXACT
        ):
            sys.exit(f"{mode} HKICK control disagrees with analytic radiation: invalid.")

        mode_defect = True
        for nkicks in (1, 4):
            c6, d66, ds6 = run_moments(
                f'E: GKICKMAP,L={LENGTH},INPUT_FILE="gk.sdds",N_KICKS={nkicks},SYNCH_RAD=1,ISR=1',
                mode,
            )
            ratio = d66 / D66_EXACT
            print(
                f"{mode} GKICKMAP N_KICKS={nkicks}: "
                f"observed=[C6={c6:.6e}, D66={d66:.6e}, ds6^2={ds6:.6e}] "
                f"expected=[{C6_EXACT:.6e}, {D66_EXACT:.6e}] (D66 ratio={ratio:.6f})"
            )
            # C6 matches classical loss while D66 and propagated variance growth are 13x too large.
            if abs(c6 - C6_EXACT) > RTOL * abs(C6_EXACT):
                sys.exit(f"{mode} GKICKMAP C6 disagrees with classical loss: invalid.")
            mode_defect &= abs(ratio - 13.0) < 0.01 and abs(ds6 / D66_EXACT - 13.0) < 0.01
        defect &= mode_defect

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

