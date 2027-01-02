---
title: "TRK-112: BOFFAXE radiation scales with one power of 1+delta instead of two"
hide:
  - toc
---

# TRK-112 — BOFFAXE radiation scales with one power of 1+delta instead of two

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">experimental</span> [?](../../methodology.md#tags) |
| Source | [radiation coefficients, src/magneticFieldOffAxisExpansion.c:199–202](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/magneticFieldOffAxisExpansion.c#L199-L202)<br>[radiation block, src/magneticFieldOffAxisExpansion.c:381–394](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/magneticFieldOffAxisExpansion.c#L381-L394)<br>[`BGGEXP` symplectic loop, src/magneticFieldFromGeneralizedGradient.c:763–764](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/magneticFieldFromGeneralizedGradient.c#L763-L764)<br>[`BGGEXP` non-symplectic loop, src/magneticFieldFromGeneralizedGradient.c:1039–1040](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/magneticFieldFromGeneralizedGradient.c#L1039-L1040)<br>[parameter table, src/track_data.c:3882–3883](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3882-L3883)<br>[`BOFFAXE` manual, doc/boffaxe.tex:1–3](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/boffaxe.tex#L1-L3) |

In the experimental `BOFFAXE` element with `SYNCH_RAD=1`, classical loss and incoherent synchrotron radiation (`ISR=1`) both scale as 1+δ, where δ is the fractional momentum deviation. In a fixed transverse field B⊥, classical energy loss scales with Lorentz factor γ as γ²B⊥² and Sands variance as γ⁴B⊥³, so fractional loss Δδ and rms spread normalized to reference momentum p₀ both scale as (1+δ)². For electrons at x = 5.000 mm and p₀ = 20000 mₑc in a 0.1000 m, 80.00 T/m `BOFFAXE` quadrupole, classical loss ratios to δ = 0 are 0.8015 (δ = −0.2000) and 1.198 (δ = +0.2000) against 0.6413 and 1.438 from `KQUAD`. For 60000 particles at δ = +0.2000, the ISR spread ratio is 1.199 against 1.439.

Run `python TRK-112.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-112.py"

    [Download TRK-112.py](TRK-112.py)

    ```python
    """TRK-112: BOFFAXE radiation scales with one power of 1+delta instead of two

    In the experimental `BOFFAXE` element with `SYNCH_RAD=1`, classical loss and incoherent
    synchrotron radiation (`ISR=1`) both scale as 1+δ, where δ is the fractional momentum deviation.
    In a fixed transverse field B⊥, classical energy loss scales with Lorentz factor γ as γ²B⊥² and
    Sands variance as γ⁴B⊥³, so fractional loss Δδ and rms spread normalized to reference momentum p₀
    both scale as (1+δ)². For electrons at x = 5.000 mm and p₀ = 20000 mₑc in a 0.1000 m, 80.00 T/m
    `BOFFAXE` quadrupole, classical loss ratios to δ = 0 are 0.8015 (δ = −0.2000) and 1.198
    (δ = +0.2000) against 0.6413 and 1.438 from `KQUAD`. For 60000 particles at δ = +0.2000, the ISR
    spread ratio is 1.199 against 1.439.

    The script tracks off-axis electrons (`x = 5 mm`) at momentum offsets δ = −0.20, 0 and +0.20
    through a 0.10 m constant-gradient `BOFFAXE` quadrupole (`80 T/m`, `ORDER = 1`, `SYNCH_RAD = 1`)
    at p₀ = 20000 mₑc, measuring both classical momentum loss (`ISR = 0`, 6 particles) and quantum
    excitation rms spread (`ISR = 1`, 60000 particles). It compares the off-momentum-to-reference
    ratios against orbit-integrated (1 + δ)² radiation integrals and an equivalent `KQUAD` control.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 20000.0  # reference momentum (m_e c), 10.22 GeV electrons
    GAMMA0 = math.hypot(1.0, P0)
    LENGTH = 0.10  # m
    NZ = 101  # 100 steps of 1 mm
    GRAD = 80.0  # T/m; at x = 5 mm, B_y = 0.40 T
    X0 = 5.0e-3  # m
    N_CL = 6
    N_ISR = 60_000
    SEED = 987654321
    GAUSS_LIMIT = 3.0

    # CODATA 2022 constants.
    RE = 2.8179403205e-15  # m
    LAMBDA_C = 3.8615926744e-13  # m
    ME_EV = 0.51099895069e6  # eV
    C_LIGHT = 299792458.0  # m/s
    BRHO = P0 * ME_EV / C_LIGHT
    K1_MAG = GRAD / BRHO  # magnitude of focusing/defocusing strength (m^-2)

    # Truncated normal rms factor for |Z| <= 3.0.
    _PHI = math.exp(-0.5 * GAUSS_LIMIT**2) / math.sqrt(2.0 * math.pi)
    _MASS = math.erf(GAUSS_LIMIT / math.sqrt(2.0))
    TRUNC_RMS = math.sqrt(1.0 - 2.0 * GAUSS_LIMIT * _PHI / _MASS)

    CL_RTOL = 0.005
    ISR_RTOL = 0.02  # ~7x sampling std error 1/sqrt(2*60000) = 0.29%


    def grad_table() -> str:
        zs = np.linspace(0.0, LENGTH, NZ)
        rows = [f"{z:.8f} {GRAD:.6f}" for z in zs]
        return (
            "SDDS1\n"
            '&column name=z, units="m", type=double &end\n'
            '&column name=Gradient, units="T/m", type=double &end\n'
            "&data mode=ascii &end\n"
            f"{len(rows)}\n" + "\n".join(rows) + "\n"
        )


    def orbit_radiation(delta0: float) -> tuple[float, float]:
        """RK4 paraxial orbit and radiation integrals in BOFFAXE (x'' = +K1*x/(1+delta)).

        Returns (classical delta loss, 3-sigma-truncated ISR delta rms) under the physical (1+delta)^2
        law for fixed magnetic field B_y(z) = GRAD * x(z).
        """
        steps = 1000
        dz = LENGTH / steps
        k_eff = K1_MAG / (1.0 + delta0)

        def rhs(st: np.ndarray) -> np.ndarray:
            x, xp = float(st[0]), float(st[1])
            h0 = K1_MAG * x  # reference-momentum curvature e*By / p0
            ds_dz = math.hypot(1.0, xp)
            return np.array([xp, k_eff * x, h0 * h0 * ds_dz, abs(h0) ** 3 * ds_dz], dtype=float)

        st = np.array([X0, 0.0, 0.0, 0.0], dtype=float)
        for _ in range(steps):
            k1 = rhs(st)
            k2 = rhs(st + 0.5 * dz * k1)
            k3 = rhs(st + 0.5 * dz * k2)
            k4 = rhs(st + dz * k3)
            st = st + (dz / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

        cl = -(2.0 / 3.0) * RE * GAMMA0**3 * (1.0 + delta0) ** 2 * float(st[2])
        isr_rms = (
            TRUNC_RMS
            * (1.0 + delta0) ** 2
            * math.sqrt((55.0 / (24.0 * math.sqrt(3.0))) * RE * LAMBDA_C * GAMMA0**5 * float(st[3]))
        )
        return cl, isr_rms


    def track_stats(elem_def: str, delta0: float, npart: int, mode: str) -> tuple[float, float]:
        lattice = f"E: {elem_def}\nBL: LINE=(E)\n"
        commands = (
            "&change_particle name=electron &end\n"
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0!r}, "
            f"random_number_seed={SEED}, output=out.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        beam = {"x": np.full(npart, X0), "p": np.full(npart, P0 * (1.0 + delta0))}
        res = run(
            {"lattice.lte": lattice, "run.ele": commands, "boa.sdds": grad_table()},
            mode,
            beams={"beam.sdds": beam},
        )
        out = particles(res["out.sdds"])
        if len(out["p"]) != npart:
            sys.exit(f"{mode} {elem_def} delta={delta0}: lost particles")
        dd = out["p"] / P0 - (1.0 + delta0)
        return float(np.mean(dd)), float(np.std(dd, ddof=1))


    EXP_CL_0, EXP_ISR_0 = orbit_radiation(0.0)
    EXP_CL_M, EXP_ISR_M = orbit_radiation(-0.2)
    EXP_CL_P, EXP_ISR_P = orbit_radiation(0.2)
    EXP_CL_RATIO_M = EXP_CL_M / EXP_CL_0
    EXP_CL_RATIO_P = EXP_CL_P / EXP_CL_0
    EXP_ISR_RATIO_P = EXP_ISR_P / EXP_ISR_0

    print(
        f"analytic at delta=0 (p0={P0:g} m_e c, L={LENGTH} m, G={GRAD} T/m, x={X0} m): "
        f"cl={EXP_CL_0:.6e}, isr_rms={EXP_ISR_0:.6e}; "
        f"expected ratios: cl(-0.2/0)={EXP_CL_RATIO_M:.5f}, cl(+0.2/0)={EXP_CL_RATIO_P:.5f}, "
        f"isr(+0.2/0)={EXP_ISR_RATIO_P:.5f}"
    )

    # Negative K1 in KQUAD defocuses horizontally, matching BOFFAXE positive Gradient (By = +G*x).
    KQ_CL = f"KQUAD,L={LENGTH},K1={-K1_MAG:.12g},N_SLICES=100,SYNCH_RAD=1,ISR=0"
    KQ_ISR = f"KQUAD,L={LENGTH},K1={-K1_MAG:.12g},N_SLICES=100,SYNCH_RAD=1,ISR=1"
    BOA_CL = f'BOFFAXE,L={LENGTH},FILENAME="boa.sdds",FIELD_COLUMN="Gradient",ORDER=1,SYNCH_RAD=1,ISR=0'
    BOA_ISR = f'BOFFAXE,L={LENGTH},FILENAME="boa.sdds",FIELD_COLUMN="Gradient",ORDER=1,SYNCH_RAD=1,ISR=1'

    defect = False
    for mode in modes():
        # Control: KQUAD classical loss and ISR spread both follow the orbit-integrated (1+delta)^2 law.
        km0, _ = track_stats(KQ_CL, 0.0, N_CL, mode)
        kmp, _ = track_stats(KQ_CL, 0.2, N_CL, mode)
        _, ks0 = track_stats(KQ_ISR, 0.0, N_ISR, mode)
        _, ksp = track_stats(KQ_ISR, 0.2, N_ISR, mode)
        kq_cl_r = kmp / km0
        kq_isr_r = ksp / ks0
        print(
            f"{mode} control KQUAD delta=+0.2/0: "
            f"observed=[cl0={km0:.6e}, cl_ratio={kq_cl_r:.5f}, isr0={ks0:.6e}, isr_ratio={kq_isr_r:.5f}] "
            f"expected=[{EXP_CL_0:.6e}, {EXP_CL_RATIO_P:.5f}, {EXP_ISR_0:.6e}, {EXP_ISR_RATIO_P:.5f}]"
        )
        if (
            abs(km0 / EXP_CL_0 - 1.0) > CL_RTOL
            or abs(kq_cl_r / EXP_CL_RATIO_P - 1.0) > CL_RTOL
            or abs(ks0 / EXP_ISR_0 - 1.0) > ISR_RTOL
            or abs(kq_isr_r / EXP_ISR_RATIO_P - 1.0) > ISR_RTOL
        ):
            sys.exit(f"{mode} KQUAD control failed.")

        # Defect 1: BOFFAXE classical loss scales as (1+delta) instead of (1+delta)^2.
        # BOFFAXE's integrator drops the final step's radiation update (99/100 here), which cancels in ratios.
        bm0, _ = track_stats(BOA_CL, 0.0, N_CL, mode)
        if abs(bm0 / EXP_CL_0 - 1.0) > 0.02:
            sys.exit(f"{mode} BOFFAXE delta=0 classical loss unexpected ({bm0:.6e} vs {EXP_CL_0:.6e}).")
        for delta0, exp_r in ((-0.2, EXP_CL_RATIO_M), (0.2, EXP_CL_RATIO_P)):
            bmd, _ = track_stats(BOA_CL, delta0, N_CL, mode)
            obs_r = bmd / bm0
            lin_r = exp_r / (1.0 + delta0)
            print(
                f"{mode} BOFFAXE classical delta={delta0:+.1f}/0: "
                f"observed=[cl={bmd:.6e}, ratio={obs_r:.5f}] "
                f"expected=[ratio={exp_r:.5f}] (one-power={lin_r:.5f})"
            )
            if abs(obs_r / exp_r - 1.0) > CL_RTOL:
                if abs(obs_r / lin_r - 1.0) > CL_RTOL:
                    sys.exit(f"{mode} BOFFAXE classical ratio matches neither (1+d)^2 nor (1+d).")
                defect = True

        # Defect 2: BOFFAXE ISR rms spread also scales as (1+delta) instead of (1+delta)^2.
        _, bs0 = track_stats(BOA_ISR, 0.0, N_ISR, mode)
        _, bsp = track_stats(BOA_ISR, 0.2, N_ISR, mode)
        boa_isr_r = bsp / bs0
        lin_isr_r = EXP_ISR_RATIO_P / 1.2
        print(
            f"{mode} BOFFAXE ISR delta=+0.2/0: "
            f"observed=[isr0={bs0:.6e}, isr_p={bsp:.6e}, ratio={boa_isr_r:.5f}] "
            f"expected=[ratio={EXP_ISR_RATIO_P:.5f}] (one-power={lin_isr_r:.5f})"
        )
        if abs(bs0 / EXP_ISR_0 - 1.0) > 0.03:
            sys.exit(f"{mode} BOFFAXE delta=0 ISR baseline unexpected ({bs0:.6e} vs {EXP_ISR_0:.6e}).")
        if abs(boa_isr_r / EXP_ISR_RATIO_P - 1.0) > ISR_RTOL:
            if abs(boa_isr_r / lin_isr_r - 1.0) > ISR_RTOL:
                sys.exit(f"{mode} BOFFAXE ISR ratio matches neither (1+d)^2 nor (1+d).")
            defect = True

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

