---
title: "TRK-107: GKICKMAP radiation scales particle slopes up by the momentum loss"
hide:
  - toc
---

# TRK-107 — GKICKMAP radiation scales particle slopes up by the momentum loss

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [entrance drift, src/kickmap.c:71–73](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/kickmap.c#L71-L73)<br>[exit drift, src/kickmap.c:117–119](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/kickmap.c#L117-L119)<br>[radiation block, src/kickmap.c:96–114](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/kickmap.c#L96-L114)<br>[`addCorrectorRadiationKick`, src/csbend.c:7060–7078](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L7060-L7078)<br>[`integrate_kick_multipole_ordn`, src/multipole.c:1537–1561](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1537-L1561)<br>[parameter table, src/track_data.c:3472](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3472) |

With `SYNCH_RAD=1`, `GKICKMAP` multiplies particle slopes x′ and y′ by (1 + δ₀)/(1 + δ₁) after each radiation kick, where δ₀ and δ₁ are the momentum deviations before and after the loss. Collinear synchrotron emission scales all momentum components equally, leaving slopes invariant and producing transverse damping when an RF cavity restores longitudinal energy. For a 1.000 m uniform horizontal `GKICKMAP` with kick 0.02000 rad at reference momentum p₀ = 20000 mₑc, classical loss is Δδ = −6.012×10⁻⁶; an electron with vertical slope y′ = 2.000 mrad exits with y′ raised by 12.02 nrad (relative gain 6.012×10⁻⁶). Restoring energy in a thin crest RF cavity gives Δy′/y′ = −2.673×10⁻⁹ against −6.014×10⁻⁶ for `HKICK`.

Run `python TRK-107.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-107.py"

    [Download TRK-107.py](TRK-107.py)

    ```python
    """TRK-107: GKICKMAP radiation scales particle slopes up by the momentum loss

    With `SYNCH_RAD=1`, `GKICKMAP` multiplies particle slopes x′ and y′ by (1 + δ₀)/(1 + δ₁) after
    each radiation kick, where δ₀ and δ₁ are the momentum deviations before and after the loss.
    Collinear synchrotron emission scales all momentum components equally, leaving slopes invariant and
    producing transverse damping when an RF cavity restores longitudinal energy. For a 1.000 m uniform
    horizontal `GKICKMAP` with kick 0.02000 rad at reference momentum p₀ = 20000 mₑc, classical loss is
    Δδ = −6.012×10⁻⁶; an electron with vertical slope y′ = 2.000 mrad exits with y′ raised by
    12.02 nrad (relative gain 6.012×10⁻⁶). Restoring energy in a thin crest RF cavity gives
    Δy′/y′ = −2.673×10⁻⁹ against −6.014×10⁻⁶ for `HKICK`.

    The script tracks electrons with initial slopes x′ = 1 mrad and y′ = 2 mrad through a uniform
    1.0 m horizontal `GKICKMAP` (`xpFactor = 0.02`, `ypFactor = 0`, `N_KICKS = 4`, `SYNCH_RAD = 1`,
    `ISR = 0`) at p₀ = 20000 mₑc, alone and followed by a thin crest `RFCA` that restores the lost
    energy. It compares exit slopes and post-RF damping against collinear radiation invariance, a
    radiation-off `GKICKMAP` control, and an equivalent radiating `HKICK` control.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 20000.0  # reference momentum (m_e c), 10.22 GeV electrons
    GAMMA0 = math.hypot(1.0, P0)
    LENGTH = 1.0  # m
    KICK = 0.02  # uniform horizontal deflection (rad); 1/rho = 0.02 m^-1
    N_KICKS = 4
    XP0 = 1.0e-3
    YP0 = 2.0e-3
    COPIES = 6

    # CODATA 2022 classical electron radius (m) and rest energy (eV).
    RE = 2.8179403205e-15
    ME_EV = 0.51099895069e6
    INV_RHO = KICK / LENGTH
    # Analytic classical loss -(2/3) r_e gamma^3 L / rho^2 (small-angle baseline).
    DP_ANALYTIC = -(2.0 / 3.0) * RE * GAMMA0**3 * LENGTH * INV_RHO**2
    SLOPE_ATOL = 1e-13
    RTOL = 1e-3


    def uniform_kickmap(kick: float) -> str:
        grid = (-0.05, -0.025, 0.0, 0.025, 0.05)
        rows = [f"{x:g} {y:g} {kick:g} 0" for y in grid for x in grid]
        return (
            "SDDS1\n"
            '&column name=x, units="m", type=double &end\n'
            '&column name=y, units="m", type=double &end\n'
            '&column name=xpFactor, units="", type=double &end\n'
            '&column name=ypFactor, units="", type=double &end\n'
            "&data mode=ascii &end\n"
            f"{len(rows)}\n" + "\n".join(rows) + "\n"
        )


    def track_line(elem_def: str, mode: str, *, rf_volt: float = 0.0) -> dict[str, np.ndarray]:
        if rf_volt:
            lattice = (
                f"E: {elem_def}\n"
                f"RF: RFCA,L=0,VOLT={rf_volt:.12e},FREQ=5e8,PHASE=90,CHANGE_P0=0\n"
                "BL: LINE=(E,RF)\n"
            )
        else:
            lattice = f"E: {elem_def}\nBL: LINE=(E)\n"
        commands = (
            "&change_particle name=electron &end\n"
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0!r}, "
            "output=out.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        beam = {
            "xp": np.full(COPIES, XP0),
            "yp": np.full(COPIES, YP0),
            "p": np.full(COPIES, P0),
        }
        res = run(
            {"lattice.lte": lattice, "run.ele": commands, "gk.sdds": uniform_kickmap(KICK)},
            mode,
            beams={"beam.sdds": beam},
        )
        out = particles(res["out.sdds"])
        if len(out["p"]) != COPIES:
            sys.exit(f"{mode} {elem_def}: lost particles")
        return out


    def slice_model(rescale_slopes: bool) -> tuple[float, float, float]:
        """Slice-by-slice GKICKMAP recurrence with or without the (1+dp_old)/(1+dp_new) slope scaling."""
        rad_coef = (2.0 / 3.0) * RE * P0**3
        h = LENGTH / N_KICKS
        xp, yp, dp = XP0, YP0, 0.0
        for _ in range(N_KICKS):
            dxp = KICK / ((1.0 + dp) * N_KICKS)
            xp += dxp
            f2 = ((1.0 + dp) * dxp / h) ** 2
            dp_old = dp
            dp -= rad_coef * (1.0 + dp_old) ** 2 * f2 * h * math.sqrt(1.0 + xp * xp + yp * yp)
            if rescale_slopes:
                scale = (1.0 + dp_old) / (1.0 + dp)
                xp *= scale
                yp *= scale
        return xp, yp, dp


    exp_xp, exp_yp, exp_dp = slice_model(rescale_slopes=False)
    bug_xp, bug_yp, bug_dp = slice_model(rescale_slopes=True)
    RF_VOLT_HK = -DP_ANALYTIC * P0 * ME_EV
    RF_VOLT_GK = -exp_dp * P0 * ME_EV
    print(
        f"analytic (p0={P0:g} m_e c, L={LENGTH} m, kick={KICK} rad): "
        f"dp={DP_ANALYTIC:.6e}, expected yp={YP0:.12e}"
    )

    defect = False
    for mode in modes():
        # Control 1: GKICKMAP with SYNCH_RAD=0 preserves y' and momentum.
        gk0 = track_line(
            f'GKICKMAP,L={LENGTH},INPUT_FILE="gk.sdds",N_KICKS={N_KICKS},SYNCH_RAD=0,ISR=0', mode
        )
        dp0 = gk0["p"] / P0 - 1.0
        print(
            f"{mode} control GKICKMAP SYNCH_RAD=0: "
            f"observed=[dp={dp0[0]:.3e}, dyp={gk0['yp'][0] - YP0:.3e}] expected=[0, 0]"
        )
        if not (
            np.allclose(dp0, 0.0, rtol=0, atol=1e-15)
            and np.allclose(gk0["yp"], YP0, rtol=0, atol=1e-15)
        ):
            sys.exit(f"{mode} GKICKMAP SYNCH_RAD=0 control failed.")

        # Control 2: HKICK with SYNCH_RAD=1 keeps y' invariant; restoring energy with RFCA damps y' by dp.
        hk = track_line(f"HKICK,L={LENGTH},KICK={KICK},SYNCH_RAD=1,ISR=0", mode)
        hk_rf = track_line(
            f"HKICK,L={LENGTH},KICK={KICK},SYNCH_RAD=1,ISR=0", mode, rf_volt=RF_VOLT_HK
        )
        hk_dp = hk["p"] / P0 - 1.0
        hk_dyp = hk["yp"] - YP0
        hk_damp = float(hk_rf["yp"][0] / YP0 - 1.0)
        print(
            f"{mode} control HKICK SYNCH_RAD=1: "
            f"observed=[dp={hk_dp[0]:.6e}, dyp={hk_dyp[0]:.3e}, rf_dyp/yp={hk_damp:.6e}] "
            f"expected=[{DP_ANALYTIC:.6e}, 0, {DP_ANALYTIC:.6e}]"
        )
        if not (
            np.allclose(hk_dp, DP_ANALYTIC, rtol=RTOL, atol=0)
            and np.allclose(hk_dyp, 0.0, rtol=0, atol=1e-15)
            and abs(hk_damp / DP_ANALYTIC - 1.0) < RTOL
        ):
            sys.exit(f"{mode} HKICK SYNCH_RAD=1 control failed.")

        # Defect: GKICKMAP with SYNCH_RAD=1 inflates y' and x' by (1 + delta_old)/(1 + delta_new),
        # which cancels transverse damping when an RF cavity restores the lost momentum.
        gk = track_line(
            f'GKICKMAP,L={LENGTH},INPUT_FILE="gk.sdds",N_KICKS={N_KICKS},SYNCH_RAD=1,ISR=0', mode
        )
        gk_rf = track_line(
            f'GKICKMAP,L={LENGTH},INPUT_FILE="gk.sdds",N_KICKS={N_KICKS},SYNCH_RAD=1,ISR=0',
            mode,
            rf_volt=RF_VOLT_GK,
        )
        gk_dp = gk["p"] / P0 - 1.0
        gk_dyp = gk["yp"] - YP0
        gk_dxp_err = gk["xp"] - exp_xp
        rel_yp_gain = float(gk_dyp[0]) / YP0
        gk_damp = float(gk_rf["yp"][0] / YP0 - 1.0)
        # Exact telescoping slope factor for the observed momentum loss: 1 / (1 + dp) - 1.
        expected_bug_dyp = YP0 * (1.0 / (1.0 + gk_dp) - 1.0)
        print(
            f"{mode} GKICKMAP SYNCH_RAD=1: "
            f"observed=[dp={gk_dp[0]:.6e}, yp={gk['yp'][0]:.12e}, dyp={gk_dyp[0]:.6e}, "
            f"dxp_err={gk_dxp_err[0]:.6e}, rf_dyp/yp={gk_damp:.3e}] "
            f"expected=[{exp_dp:.6e}, {exp_yp:.12e}, 0, 0, {exp_dp:.6e}] "
            f"(dyp/yp={rel_yp_gain:.6e})"
        )
        if not np.allclose(gk_dp, exp_dp, rtol=RTOL, atol=0):
            sys.exit(f"{mode} GKICKMAP classical momentum loss disagrees with analytic formula.")
        wrong_yp = not np.allclose(gk_dyp, 0.0, rtol=0, atol=SLOPE_ATOL)
        wrong_xp = not np.allclose(gk_dxp_err, 0.0, rtol=0, atol=SLOPE_ATOL)
        if wrong_yp or wrong_xp:
            if not (
                np.allclose(gk_dyp, expected_bug_dyp, rtol=1e-6, atol=1e-15)
                and np.allclose(gk["xp"], bug_xp, rtol=1e-9, atol=1e-14)
            ):
                sys.exit(
                    f"{mode} GKICKMAP slope discrepancy does not match (1+delta_0)/(1+delta_1) scaling."
                )
            defect = True

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

