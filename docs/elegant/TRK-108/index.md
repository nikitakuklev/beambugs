---
title: "TRK-108: GKICKMAP quantum excitation scales with one power of 1+delta instead of two"
hide:
  - toc
---

# TRK-108 — GKICKMAP quantum excitation scales with one power of 1+delta instead of two

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`trackKickMap` radiation block, src/kickmap.c:96–114](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/kickmap.c#L96-L114)<br>[`addCorrectorRadiationKick`, src/csbend.c:7064–7071](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L7064-L7071)<br>[`integrate_kick_multipole_ordn`, src/multipole.c:1541–1556](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1541-L1556)<br>[`trackUndulatorKickMap`, src/ukickmap.c:186–191](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ukickmap.c#L186-L191)<br>[`GKICKMAP` manual, doc/gkickmap.tex:9–12](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/gkickmap.tex#L9-L12)<br>[doc/gkickmap.tex:23](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/gkickmap.tex#L23)<br>[parameter table, src/track_data.c:3473](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3473) |

In `GKICKMAP` with `ISR=1`, incoherent synchrotron radiation kicks scale with one power of 1 + δ, where δ is the fractional momentum deviation. In a fixed transverse field B⊥, Sands energy variance scales with Lorentz factor γ as γ⁴ B⊥³, so rms momentum spread normalized to reference momentum p₀ scales as (1 + δ)²; classical loss in the same element scales as (1 + δ)². For 120000 electrons at p₀ = 20000 mₑc in a 0.5000 m uniform `GKICKMAP` (kick 0.02000 rad), rms spread ratios to δ = 0 are 0.8000 at δ = −0.2000 and 1.200 at δ = +0.2000, against 0.6400 and 1.440 from theory and `HKICK`. Particles at δ = 0 are unaffected.

Run `python TRK-108.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-108.py"

    [Download TRK-108.py](TRK-108.py)

    ```python
    """TRK-108: GKICKMAP quantum excitation scales with one power of 1+delta instead of two

    In `GKICKMAP` with `ISR=1`, incoherent synchrotron radiation kicks scale with one power of 1 + δ,
    where δ is the fractional momentum deviation. In a fixed transverse field B⊥, Sands energy variance
    scales with Lorentz factor γ as γ⁴ B⊥³, so rms momentum spread normalized to reference momentum p₀
    scales as (1 + δ)²; classical loss in the same element scales as (1 + δ)². For 120000 electrons at
    p₀ = 20000 mₑc in a 0.5000 m uniform `GKICKMAP` (kick 0.02000 rad), rms spread ratios to δ = 0 are
    0.8000 at δ = −0.2000 and 1.200 at δ = +0.2000, against 0.6400 and 1.440 from theory and `HKICK`.
    Particles at δ = 0 are unaffected.

    The script tracks 120000 electrons at momentum offsets δ = −0.20, 0 and +0.20 through a uniform
    0.5 m `GKICKMAP` (`xpFactor = 0.02`, `N_KICKS = 1`) with `ISR = 1` (both with `SYNCH_RAD = 1` and
    `SYNCH_RAD = 0`) at p₀ = 20000 mₑc. It compares the off-momentum-to-reference rms momentum-spread
    ratios against the analytic (1 + δ)² law, verifying the classical loss ratio in the same runs and
    running an equivalent `HKICK` control.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 20000.0  # reference momentum (m_e c), 10.22 GeV electrons
    GAMMA0 = math.hypot(1.0, P0)
    LENGTH = 0.5  # m
    KICK = 0.02  # uniform horizontal deflection (rad); 1/rho_0 = 0.04 m^-1
    N_PART = 120_000
    SEED = 987654321
    GAUSS_LIMIT = 3.0  # Elegant default sr_gaussian_limit

    RE = 2.8179403205e-15  # classical electron radius (m), CODATA 2022
    LAMBDA_C = 3.8615926744e-13  # reduced Compton wavelength (m), CODATA 2022
    INV_RHO0 = KICK / LENGTH

    # Truncated standard normal rms for |Z| <= GAUSS_LIMIT:
    # sqrt(1 - 2 * L * phi(L) / (2 * Phi(L) - 1)).
    _PHI = math.exp(-0.5 * GAUSS_LIMIT**2) / math.sqrt(2.0 * math.pi)
    _MASS = math.erf(GAUSS_LIMIT / math.sqrt(2.0))
    TRUNC_RMS = math.sqrt(1.0 - 2.0 * GAUSS_LIMIT * _PHI / _MASS)

    CL_LOSS_0 = -(2.0 / 3.0) * RE * GAMMA0**3 * LENGTH * INV_RHO0**2
    ISR_RMS_0 = TRUNC_RMS * math.sqrt(
        (55.0 / (24.0 * math.sqrt(3.0))) * RE * LAMBDA_C * GAMMA0**5 * LENGTH * INV_RHO0**3
    )
    STAT_RTOL = 0.015  # 1.5% tolerance (~7.5x sampling std error 1/sqrt(2*N) = 0.20%)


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


    def track_ensemble(elem_def: str, delta0: float, mode: str) -> tuple[float, float]:
        """Return (mean delta change, std of delta) over N_PART particles starting at delta0."""
        lattice = f"E: {elem_def}\nBL: LINE=(E)\n"
        commands = (
            "&change_particle name=electron &end\n"
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0!r}, "
            f"random_number_seed={SEED}, output=out.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        beam = {"p": np.full(N_PART, P0 * (1.0 + delta0))}
        res = run(
            {"lattice.lte": lattice, "run.ele": commands, "gk.sdds": uniform_kickmap(KICK)},
            mode,
            beams={"beam.sdds": beam},
        )
        out = particles(res["out.sdds"])
        if len(out["p"]) != N_PART:
            sys.exit(f"{mode} {elem_def} delta={delta0}: lost particles")
        dd = out["p"] / P0 - (1.0 + delta0)
        return float(np.mean(dd)), float(np.std(dd, ddof=1))


    print(
        f"analytic at delta=0 (p0={P0:g} m_e c, L={LENGTH} m, kick={KICK} rad, "
        f"3-sigma trunc={TRUNC_RMS:.6f}): mean_dd={CL_LOSS_0:.6e}, isr_rms={ISR_RMS_0:.6e}"
    )

    defect = False
    for mode in modes():
        # Control: HKICK with SYNCH_RAD=1, ISR=1 scales both classical loss and ISR rms as (1+delta)^2.
        hk_m0, hk_s0 = track_ensemble(f"HKICK,L={LENGTH},KICK={KICK},SYNCH_RAD=1,ISR=1", 0.0, mode)
        hk_mp, hk_sp = track_ensemble(f"HKICK,L={LENGTH},KICK={KICK},SYNCH_RAD=1,ISR=1", 0.2, mode)
        hk_cl_ratio = hk_mp / hk_m0
        hk_isr_ratio = hk_sp / hk_s0
        print(
            f"{mode} control HKICK delta=+0.2/0: "
            f"observed=[rms0={hk_s0:.6e}, cl_ratio={hk_cl_ratio:.5f}, isr_ratio={hk_isr_ratio:.5f}] "
            f"expected=[{ISR_RMS_0:.6e}, 1.44000, 1.44000]"
        )
        if (
            abs(hk_s0 / ISR_RMS_0 - 1.0) > STAT_RTOL
            or abs(hk_cl_ratio / 1.44 - 1.0) > STAT_RTOL
            or abs(hk_isr_ratio / 1.44 - 1.0) > STAT_RTOL
        ):
            sys.exit(f"{mode} HKICK ISR scaling control failed.")

        # Defect: GKICKMAP with SYNCH_RAD=1, ISR=1 at delta = 0, -0.20, +0.20.
        gk_elem = f'GKICKMAP,L={LENGTH},INPUT_FILE="gk.sdds",N_KICKS=1,SYNCH_RAD=1,ISR=1'
        gk_m0, gk_s0 = track_ensemble(gk_elem, 0.0, mode)
        if abs(gk_m0 / CL_LOSS_0 - 1.0) > STAT_RTOL or abs(gk_s0 / ISR_RMS_0 - 1.0) > STAT_RTOL:
            sys.exit(f"{mode} GKICKMAP delta=0 baseline disagrees with analytic formula.")

        for delta0 in (-0.2, 0.2):
            gk_md, gk_sd = track_ensemble(gk_elem, delta0, mode)
            cl_ratio = gk_md / gk_m0
            isr_ratio = gk_sd / gk_s0
            exp_ratio = (1.0 + delta0) ** 2
            lin_ratio = 1.0 + delta0
            print(
                f"{mode} GKICKMAP SYNCH_RAD=1,ISR=1 delta={delta0:+.1f}/0: "
                f"observed=[cl_ratio={cl_ratio:.5f}, isr_ratio={isr_ratio:.5f}] "
                f"expected=[{exp_ratio:.5f}, {exp_ratio:.5f}] (linear={lin_ratio:.5f})"
            )
            if abs(cl_ratio / exp_ratio - 1.0) > STAT_RTOL:
                sys.exit(f"{mode} GKICKMAP classical loss ratio unexpected at delta={delta0:+.1f}.")
            if abs(isr_ratio / exp_ratio - 1.0) > STAT_RTOL:
                if abs(isr_ratio / lin_ratio - 1.0) > STAT_RTOL:
                    sys.exit(f"{mode} GKICKMAP ISR ratio matches neither (1+d)^2 nor (1+d).")
                defect = True

        # Confirm ISR-only (SYNCH_RAD=0, ISR=1) has the same (1+delta) scaling.
        isr_only = f'GKICKMAP,L={LENGTH},INPUT_FILE="gk.sdds",N_KICKS=1,SYNCH_RAD=0,ISR=1'
        _, io_s0 = track_ensemble(isr_only, 0.0, mode)
        _, io_sp = track_ensemble(isr_only, 0.2, mode)
        io_ratio = io_sp / io_s0
        print(
            f"{mode} GKICKMAP SYNCH_RAD=0,ISR=1 delta=+0.2/0: "
            f"observed=[rms0={io_s0:.6e}, isr_ratio={io_ratio:.5f}] "
            f"expected=[{ISR_RMS_0:.6e}, 1.44000] (linear=1.20000)"
        )
        if abs(io_s0 / ISR_RMS_0 - 1.0) > STAT_RTOL:
            sys.exit(f"{mode} GKICKMAP ISR-only delta=0 baseline disagrees with analytic formula.")
        if abs(io_ratio / 1.44 - 1.0) > STAT_RTOL:
            if abs(io_ratio / 1.20 - 1.0) > STAT_RTOL:
                sys.exit(f"{mode} GKICKMAP ISR-only ratio matches neither 1.44 nor 1.20.")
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

