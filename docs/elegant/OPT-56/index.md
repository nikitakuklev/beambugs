---
title: "OPT-56: moments_output with USE_RAD_DIST=1 on CSBEND has zero quantum diffusion and seed-dependent transport matrices"
hide:
  - toc
---

# OPT-56 — moments_output with USE_RAD_DIST=1 on CSBEND has zero quantum diffusion and seed-dependent transport matrices

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`T_CSBEND` setup, src/analyze.c:1773–1784](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L1773-L1784)<br>[`T_CSBEND` call, src/analyze.c:2278–2282](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L2278-L2282)<br>[matrix assembly, src/analyze.c:2370–2385](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L2370-L2385)<br>[sign convention, src/csbend.c:1341–1345](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L1341-L1345)<br>[exact branch, src/csbend.c:2136–2176](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L2136-L2176)<br>[expanded branch, src/csbend.c:2391–2426](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L2391-L2426)<br>[Gaussian branch, src/csbend.c:6473–6485](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L6473-L6485)<br>[photon branch, src/csbend.c:6486–6535](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L6486-L6535)<br>[`radiation` option, doc/elegant.tex:5885–5889](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L5885-L5889)<br>[notes, doc/elegant.tex:5972–5977](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L5972-L5977)<br>[`USE_RAD_DIST`, doc/csbend.tex:107–115](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/csbend.tex#L107-L115) |

When `moments_output` runs with `radiation=1` on a `CSBEND` with `USE_RAD_DIST=1`, the distribution-based radiation routine emits random Poisson photons onto the probe particles used to determine the transport matrix and omits the quantum diffusion accumulator. Consequently, the momentum diffusion entry D₆₆ is zero, while the centroid shift C₆, transport matrix Rᵢⱼ and propagated moments depend on `random_number_seed`, even with `ISR=0`. For a 1.000 m, 0.1000 rad bend at reference momentum p₀ = 6000 mₑc, Sands' formulas give C₆ = −4.058×10⁻⁶, 1 − R₆₆ = 8.122×10⁻⁶ and D₆₆ = 1.120×10⁻¹¹; `USE_RAD_DIST=1` writes D₆₆ = 0, C₆ of −5.044×10⁻⁶ and −8.702×10⁻⁶, and 1 − R₆₆ of −5.581×10⁻³ and 0.2874 across two seeds. With `USE_RAD_DIST=0`, all three match Sands' formulas independently of seed.

Run `python OPT-56.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-56.py"

    [Download OPT-56.py](OPT-56.py)

    ```python
    """OPT-56: moments_output with USE_RAD_DIST=1 on CSBEND has zero quantum diffusion and seed-dependent transport matrices

    When `moments_output` runs with `radiation=1` on a `CSBEND` with `USE_RAD_DIST=1`, the
    distribution-based radiation routine emits random Poisson photons onto the probe particles used to
    determine the transport matrix and omits the quantum diffusion accumulator. Consequently, the
    momentum diffusion entry D₆₆ is zero, while the centroid shift C₆, transport matrix Rᵢⱼ and
    propagated moments depend on `random_number_seed`, even with `ISR=0`. For a 1.000 m, 0.1000 rad
    bend at reference momentum p₀ = 6000 mₑc, Sands' formulas give C₆ = −4.058×10⁻⁶,
    1 − R₆₆ = 8.122×10⁻⁶ and D₆₆ = 1.120×10⁻¹¹; `USE_RAD_DIST=1` writes D₆₆ = 0, C₆ of −5.044×10⁻⁶ and
    −8.702×10⁻⁶, and 1 − R₆₆ of −5.581×10⁻³ and 0.2874 across two seeds. With `USE_RAD_DIST=0`, all
    three match Sands' formulas independently of seed.

    The script runs `moments_output` with `radiation=1`, `matched=0`, `equilibrium=0` and
    `matrix_output` on a 1 m, 0.1 rad `CSBEND` followed by a 0.5 m drift at p₀ = 6000 mₑc across two
    random seeds (987654321 and 123456789) in serial Elegant (and 3-rank Pelegant with `--mpi`), for
    `USE_RAD_DIST=1` with `ISR=1` and `ISR=0`. It compares C₆, 1 − R₆₆, D₆₆, R₁₁ and the propagated
    momentum spread σδ against Sands' analytic radiation integrals and the `USE_RAD_DIST=0` control.
    """

    from __future__ import annotations

    import sys

    import numpy as np
    from _elegant import modes, run, verdict

    P0 = 6000.0
    L = 1.0
    ANGLE = 0.1
    RHO = L / ANGLE
    RE = 2.8179403205e-15  # classical electron radius (m), CODATA 2022
    LAMBDA_C = 3.8615926744e-13  # reduced Compton wavelength (m), CODATA 2022
    SEEDS = (987654321, 123456789)
    RTOL_CTRL = 1e-3
    RTOL_DEFECT = 1e-2


    def sands_expected() -> tuple[float, float, float]:
        """Expected C6, 1 - R66 and D66 for a uniform sector bend from Sands' formulas.

        Classical fractional momentum loss per meter on the reference orbit is
        rad_coef = (2/3) r_e p0^3 / rho^2, giving C6 = -rad_coef * L.
        For an off-momentum ray delta, x(s) = rho * delta * (1 - cos(s/rho)) lengthens the path
        factor (1 + x/rho), so d(loss)/d(delta) at delta = 0 gives
        1 - R66 = rad_coef * (3 L - rho sin(angle)).
        Quantum diffusion is D66 = (55 / (24 sqrt(3))) r_e lambda_c p0^5 L / rho^3.
        """
        rad_coef = (2.0 / 3.0) * RE * P0**3 / (RHO * RHO)
        c6 = -rad_coef * L
        one_m_r66 = rad_coef * (3.0 * L - RHO * np.sin(ANGLE))
        d66 = (55.0 / (24.0 * np.sqrt(3.0))) * RE * LAMBDA_C * P0**5 * (L / RHO**3)
        return float(c6), float(one_m_r66), float(d66)


    def run_moments(mode: str, use_rad_dist: int, isr: int, seed: int) -> dict[str, float]:
        lte = (
            f"B: CSBEND,L={L!r},ANGLE={ANGLE!r},N_SLICES=20,"
            f"SYNCH_RAD=1,ISR={isr},USE_RAD_DIST={use_rad_dist}\n"
            "D: DRIF,L=0.5\n"
            "BL: LINE=(B,D)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0!r}, "
            f"random_number_seed={seed} &end\n"
            "&run_control &end\n"
            "&moments_output filename=mom.sdds, matrix_output=mat.sdds, matched=0, equilibrium=0, "
            "radiation=1, beta_x=10, beta_y=10, beta_z=10, emit_x=1e-12, emit_y=1e-12, "
            "emit_z=1e-6, n_slices=20 &end\n"
            "&bunched_beam n_particles_per_bunch=12 &end\n"
            "&track &end\n"
        )
        res = run(
            {"lattice.lte": lte, "run.ele": ele},
            mode,
            outputs=("mat.sdds", "mom.sdds"),
        )
        mat, mom = res["mat.sdds"], res["mom.sdds"]
        return {
            "C6": float(mat[0, "C6"][0]),
            "1-R66": 1.0 - float(mat[0, "R66"][0]),
            "D66": float(mat[0, "D66"][0]),
            "R11": float(mat[0, "R11"][0]),
            "R16": float(mat[0, "R16"][0]),
            "s6_in": float(mom[0, "s6"][0]),
            "s6_out": float(mom[0, "s6"][1]),
        }


    def main() -> None:
        defect = False
        exp_c6, exp_1mr66, exp_d66 = sands_expected()
        exp_vec = np.array([exp_c6, exp_1mr66, exp_d66])
        print(
            f"p0={P0:g} m_e c, L={L} m, ANGLE={ANGLE} rad; "
            f"Sands expected [C6, 1-R66, D66]=[{exp_c6:.6e}, {exp_1mr66:.6e}, {exp_d66:.6e}]"
        )

        for mode in modes():
            # Control: USE_RAD_DIST=0 matches Sands' formulas and is independent of seed.
            ctrl = [run_moments(mode, use_rad_dist=0, isr=1, seed=s) for s in SEEDS]
            for seed, rec in zip(SEEDS, ctrl, strict=True):
                obs = np.array([rec["C6"], rec["1-R66"], rec["D66"]])
                print(
                    f"{mode} control USE_RAD_DIST=0 ISR=1 seed={seed}: "
                    f"[C6, 1-R66, D66]=[{obs[0]:.6e}, {obs[1]:.6e}, {obs[2]:.6e}] "
                    f"R11={rec['R11']:.6f} s6={rec['s6_in']:.6e}->{rec['s6_out']:.6e}"
                )
                if not np.allclose(obs, exp_vec, rtol=RTOL_CTRL, atol=0.0):
                    sys.exit(f"{mode}: USE_RAD_DIST=0 control disagrees with Sands' formulas")
            if not np.allclose(
                [ctrl[0]["C6"], ctrl[0]["1-R66"], ctrl[0]["D66"], ctrl[0]["R11"]],
                [ctrl[1]["C6"], ctrl[1]["1-R66"], ctrl[1]["D66"], ctrl[1]["R11"]],
                rtol=1e-14,
                atol=0.0,
            ):
                sys.exit(f"{mode}: USE_RAD_DIST=0 control depends on random_number_seed")

            # Defect cases: USE_RAD_DIST=1 across two seeds (ISR=1) and ISR=0.
            dist_recs = [run_moments(mode, use_rad_dist=1, isr=1, seed=s) for s in SEEDS]
            isr0_rec = run_moments(mode, use_rad_dist=1, isr=0, seed=SEEDS[0])
            for label, rec in [
                (f"USE_RAD_DIST=1 ISR=1 seed={SEEDS[0]}", dist_recs[0]),
                (f"USE_RAD_DIST=1 ISR=1 seed={SEEDS[1]}", dist_recs[1]),
                (f"USE_RAD_DIST=1 ISR=0 seed={SEEDS[0]}", isr0_rec),
            ]:
                obs = np.array([rec["C6"], rec["1-R66"], rec["D66"]])
                print(
                    f"{mode} {label}: "
                    f"[C6, 1-R66, D66]=[{obs[0]:.6e}, {obs[1]:.6e}, {obs[2]:.6e}] "
                    f"R11={rec['R11']:.6f} s6={rec['s6_in']:.6e}->{rec['s6_out']:.6e}"
                )
                defect |= not np.allclose(obs, exp_vec, rtol=RTOL_DEFECT, atol=0.0)

            seed_diff = abs(dist_recs[0]["1-R66"] - dist_recs[1]["1-R66"])
            print(f"{mode} USE_RAD_DIST=1 seed-to-seed |delta(1-R66)|={seed_diff:.6e} expected=0")
            defect |= seed_diff > 1e-12

        print(
            f"comparison: USE_RAD_DIST=0 control rtol={RTOL_CTRL:g}; "
            f"defect if USE_RAD_DIST=1 misses Sands oracle by >{RTOL_DEFECT:g} relative or varies with seed"
        )
        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

