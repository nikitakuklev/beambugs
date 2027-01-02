---
title: "SCT-28: Random-method IBSCATTER inflates transverse emittance by (1+α²) times the requested growth and double-counts dispersion"
hide:
  - toc
---

# SCT-28 — Random-method IBSCATTER inflates transverse emittance by (1+α²) times the requested growth and double-counts dispersion

| | |
|---|---|
| Code | [Elegant](../index.md) · Scattering and pressure |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [random-kick sigmas and application, ibs_tracking.c:522–546](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibs_tracking.c#L522-L546)<br>[`SMOOTH`, track_data.c:2516](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2516)<br>[IBSCATTER, ibscatter.tex:5–8](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ibscatter.tex#L5-L8) |

In random-kick mode (SMOOTH=0), IBSCATTER sizes each transverse kick from the projected slope variance ⟨x′²⟩ or ⟨y′²⟩ instead of the fixed-position variance ε/β, where ε is geometric emittance and β is the beta function. An uncorrelated kick of that variance inflates emittance growth by about 1 + α², where α is the Twiss correlation function. Where horizontal dispersion ηx is nonzero, the random momentum kick also adds first-order betatron growth already counted in the horizontal Bjorken–Mtingwa rate. At αx = −3 for a 2.000% request, SMOOTH=0 grows horizontal emittance by 18.28% (9.140×) while SMOOTH=1 gives 2.000%; in a ring with ηx = 14.29 m and αx = 0, a 1.000% request gives 1.943%.

Run `python SCT-28.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: SCT-28.py"

    [Download SCT-28.py](SCT-28.py)

    ```python
    """SCT-28: Random-method IBSCATTER inflates transverse emittance by (1+α²) times the requested growth and double-counts dispersion

    In random-kick mode (SMOOTH=0), IBSCATTER sizes each transverse kick from the projected slope
    variance ⟨x′²⟩ or ⟨y′²⟩ instead of the fixed-position variance ε/β, where ε is geometric emittance
    and β is the beta function. An uncorrelated kick of that variance inflates emittance growth by
    about 1 + α², where α is the Twiss correlation function. Where horizontal dispersion ηx is nonzero,
    the random momentum kick also adds first-order betatron growth already counted in the horizontal
    Bjorken–Mtingwa rate. At αx = −3 for a 2.000% request, SMOOTH=0 grows horizontal emittance by
    18.28% (9.140×) while SMOOTH=1 gives 2.000%; in a ring with ηx = 14.29 m and αx = 0, a 1.000%
    request gives 1.943%.

    The script runs IBSCATTER in two parts with a 200000-particle beam (serial and three-rank Pelegant
    with `--mpi`). First, with `DO_X=1, DO_Y=0, DO_Z=0` and zero dispersion slope (`ηx′=0`), it
    measures horizontal betatron emittance growth at `αx = −3` (`1+αx² = 10`) and `αx = 0` (control),
    comparing `SMOOTH=0` against `SMOOTH=1` (control) and the analytic `(1+α²)` model with the 3σ
    truncation factor. Second, in a matched bending ring (`αx = 0`, `ηx = 14.29 m`, `ηx′ = 0`), it
    compares `SMOOTH=0` with `DO_Z=1` alone and with all planes on against `SMOOTH=1` to measure the
    extra first-order dispersive emittance growth.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    C = 299792458.0
    COUNT = 200_000
    # Variance reduction factor of a standard normal truncated to [-3, 3], matching gauss_rn_lim(..., 3.0).
    # f3 = 1 - 2 * 3 * phi(3) / (2 * Phi(3) - 1)
    PHI_3 = math.exp(-4.5) / math.sqrt(2.0 * math.pi)
    CDF_3 = 0.5 * (1.0 + math.erf(3.0 / math.sqrt(2.0)))
    F3 = 1.0 - 6.0 * PHI_3 / (2.0 * CDF_3 - 1.0)


    def orthonormal_normal(seed: int, n: int) -> np.ndarray:
        rng = np.random.default_rng(seed)
        z = rng.normal(size=(n, 6))
        z -= z.mean(axis=0)
        # Cholesky whitening is O(n) and gives exact identity covariance.
        cov = (z.T @ z) / n
        chol = np.linalg.cholesky(cov)
        return np.linalg.solve(chol, z.T).T


    def betatron_emittance_x(out: dict[str, np.ndarray], p0: float, etax: float, etapx: float = 0.0) -> tuple[float, float]:
        """Dispersion-subtracted horizontal geometric emittance and Twiss alpha_x."""
        delta = out["p"] / p0 - 1.0
        xb = out["x"] - etax * delta
        xpb = out["xp"] - etapx * delta
        xb = xb - xb.mean()
        xpb = xpb - xpb.mean()
        s00 = float(np.mean(xb * xb))
        s11 = float(np.mean(xpb * xpb))
        s01 = float(np.mean(xb * xpb))
        eps = math.sqrt(max(s00 * s11 - s01 * s01, 0.0))
        alpha = -s01 / eps if eps > 0 else 0.0
        return eps, alpha


    def run_alpha_case(
        mode: str,
        z: np.ndarray,
        alpha_x: float,
        smooth: int,
        factor: float,
        planes: tuple[int, int, int],
    ) -> tuple[dict[str, np.ndarray], float]:
        p0 = 200.0
        bx0, by0, ay0 = 10.0, 8.0, 0.0
        etax, etay = 0.06, 0.06
        ex, ey, sd, sz = 1e-9, 1e-9, 1e-3, 1e-3
        d = sd * z[:, 5]
        beam = {
            "x": math.sqrt(ex * bx0) * z[:, 0] + etax * d,
            "xp": math.sqrt(ex / bx0) * (z[:, 1] - alpha_x * z[:, 0]),
            "y": math.sqrt(ey * by0) * z[:, 2] + etay * d,
            "yp": math.sqrt(ey / by0) * (z[:, 3] - ay0 * z[:, 2]),
            "t": sz / C * z[:, 4],
            "p": p0 * (1.0 + d),
        }
        # Short drifts (1 mm total) keep alpha_x at the element equal to alpha_x to 4 digits.
        lte = (
            "Q: CHARGE,TOTAL=1e-9\n"
            "D: DRIF,L=0.0005\n"
            f"I: IBSCATTER,ISRING=0,BUNCHED_BEAM_MODE=0,SMOOTH={smooth},FORCE_MATCHED_TWISS=1,"
            f"FACTOR={factor!r},DO_X={planes[0]},DO_Y={planes[1]},DO_Z={planes[2]},"
            'FILENAME="ibs.sdds"\n'
            "BL: LINE=(Q,D,D,I)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={p0!r},"
            "output=out.sdds,random_number_seed=2801 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            f"&twiss_output matched=0,beta_x={bx0!r},alpha_x={alpha_x!r},eta_x={etax!r},"
            f"beta_y={by0!r},alpha_y={ay0!r},eta_y={etay!r} &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        outs = ("out.sdds",) if factor == 0 else ("out.sdds", "ibs.sdds")
        res = run({"lattice.lte": lte, "run.ele": ele}, mode, {"beam.sdds": beam}, outputs=outs)
        out = particles(res["out.sdds"])
        if len(out["p"]) != COUNT:
            sys.exit(f"{mode}: particle loss in alpha case")
        gx_dt = 0.0
        if factor > 0:
            ibs = res["ibs.sdds"]
            gx_dt = float(ibs["dt"].data[0]) * float(ibs["xGrowthRate"].data[0])
        return out, gx_dt


    def run_ring_case(
        mode: str,
        z: np.ndarray,
        smooth: int,
        factor: float,
        planes: tuple[int, int, int],
    ) -> tuple[dict[str, np.ndarray], float, float]:
        p0 = 800.0
        radius, k1 = 10.0, -0.003
        kx, ky = 1.0 / radius**2 + k1, -k1
        bx, by = 1.0 / math.sqrt(kx), 1.0 / math.sqrt(ky)
        etax = (1.0 / radius) / kx
        ex, ey, sd, sz = 2e-9, 2e-12, 5e-5, 4e-3
        d = sd * z[:, 5]
        beam = {
            "x": math.sqrt(ex * bx) * z[:, 0] + etax * d,
            "xp": math.sqrt(ex / bx) * z[:, 1],
            "y": math.sqrt(ey * by) * z[:, 2],
            "yp": math.sqrt(ey / by) * z[:, 3],
            "t": sz / C * z[:, 4],
            "p": p0 * (1.0 + d),
        }
        lte = (
            "Q: CHARGE,TOTAL=1e-9\n"
            f"B: SBEN,L={2 * math.pi * radius / 16!r},ANGLE={2 * math.pi / 16!r},K1={k1!r},E1=0,E2=0\n"
            f"I: IBSCATTER,ISRING=1,BUNCHED_BEAM_MODE=0,SMOOTH={smooth},FORCE_MATCHED_TWISS=1,"
            f"FACTOR={factor!r},DO_X={planes[0]},DO_Y={planes[1]},DO_Z={planes[2]},"
            'FILENAME="ibs.sdds"\n'
            "BL: LINE=(Q,16*B,I)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={p0!r},"
            "output=out.sdds,random_number_seed=2802 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&twiss_output matched=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        outs = ("out.sdds",) if factor == 0 else ("out.sdds", "ibs.sdds")
        res = run({"lattice.lte": lte, "run.ele": ele}, mode, {"beam.sdds": beam}, outputs=outs)
        out = particles(res["out.sdds"])
        if len(out["p"]) != COUNT:
            sys.exit(f"{mode}: particle loss in ring case")
        gx_dt, gz_dt = 0.0, 0.0
        if factor > 0:
            ibs = res["ibs.sdds"]
            dt = float(ibs["dt"].data[0])
            gx_dt = dt * float(ibs["xGrowthRate"].data[0])
            gz_dt = dt * float(ibs["zGrowthRate"].data[0])
        return out, gx_dt, gz_dt


    def main() -> None:
        z = orthonormal_normal(2801, COUNT)
        defect = False

        # Choose FACTOR so requested G_x is ~0.02 (2%) in Part 1 and ~0.01 (1%) in Part 2.
        _, gx_unit_a = run_alpha_case("serial", z, -3.0, 1, 1.0, (1, 1, 1))
        factor_a = 0.02 / gx_unit_a
        _, gx_unit_0 = run_alpha_case("serial", z, 0.0, 1, 1.0, (1, 1, 1))
        factor_0 = 0.02 / gx_unit_0
        _, gx_unit_r, _ = run_ring_case("serial", z, 1, 1.0, (1, 1, 1))
        factor_r = 0.01 / gx_unit_r

        radius, k1 = 10.0, -0.003
        kx = 1.0 / radius**2 + k1
        bx_r = 1.0 / math.sqrt(kx)
        etax_r = (1.0 / radius) / kx
        h_r = etax_r**2 / bx_r

        for mode in modes():
            # --- Part 1: (1 + alpha^2) inflation with DO_X=1, DO_Y=0, DO_Z=0 ---
            ref_a, _ = run_alpha_case(mode, z, -3.0, 1, 0.0, (1, 1, 1))
            ex_ref_a, ax_at_ibs = betatron_emittance_x(ref_a, 200.0, 0.06)

            out_sm_a, gx_req_a = run_alpha_case(mode, z, -3.0, 1, factor_a, (1, 1, 1))
            ex_sm_a, _ = betatron_emittance_x(out_sm_a, 200.0, 0.06)
            grow_sm_a = ex_sm_a / ex_ref_a - 1.0

            out_rn_a, _ = run_alpha_case(mode, z, -3.0, 0, factor_a, (1, 0, 0))
            ex_rn_a, _ = betatron_emittance_x(out_rn_a, 200.0, 0.06)
            grow_rn_a = ex_rn_a / ex_ref_a - 1.0
            # Exact prediction for random x' kick with variance f3*(2G+G^2)*<x'^2> = f3*(2G+G^2)*(1+alpha^2)*eps/beta
            pred_a = math.sqrt(1.0 + F3 * (2.0 * gx_req_a + gx_req_a**2) * (1.0 + ax_at_ibs**2)) - 1.0

            ref_0, _ = run_alpha_case(mode, z, 0.0, 1, 0.0, (1, 1, 1))
            ex_ref_0, _ = betatron_emittance_x(ref_0, 200.0, 0.06)
            out_rn_0, gx_req_0 = run_alpha_case(mode, z, 0.0, 0, factor_0, (1, 0, 0))
            ex_rn_0, _ = betatron_emittance_x(out_rn_0, 200.0, 0.06)
            grow_rn_0 = ex_rn_0 / ex_ref_0 - 1.0
            pred_0 = math.sqrt(1.0 + F3 * (2.0 * gx_req_0 + gx_req_0**2)) - 1.0

            print(
                f"{mode} alpha=-3 SMOOTH=1 control (d_ex/ex): "
                f"observed={grow_sm_a:.6g} expected={gx_req_a:.6g}"
            )
            print(
                f"{mode} alpha=0 SMOOTH=0 DO_X=1 control (d_ex/ex): "
                f"observed={grow_rn_0:.6g} expected={gx_req_0:.6g} (3-sigma truncated={pred_0:.6g})"
            )
            print(
                f"{mode} alpha=-3 SMOOTH=0 DO_X=1 (d_ex/ex): "
                f"observed={grow_rn_a:.6g} expected={gx_req_a:.6g} "
                f"((1+alpha^2) model={pred_a:.6g}, ratio={grow_rn_a / gx_req_a:.5g})"
            )
            if not np.isclose(grow_sm_a, gx_req_a, rtol=1e-2, atol=0.0):
                sys.exit(f"{mode}: SMOOTH=1 alpha=-3 control failed ({grow_sm_a} vs {gx_req_a})")
            if abs(grow_rn_0 / gx_req_0 - 1.0) > 0.08:
                sys.exit(f"{mode}: SMOOTH=0 alpha=0 control failed ({grow_rn_0} vs {gx_req_0})")

            # --- Part 2: Dispersive double-counting in matched ring (alpha=0, eta=14.29 m, eta'=0) ---
            ref_r, _, _ = run_ring_case(mode, z, 1, 0.0, (1, 1, 1))
            ex_ref_r, _ = betatron_emittance_x(ref_r, 800.0, etax_r)
            sd_ref_r = float(np.std(ref_r["p"] / 800.0 - 1.0))

            out_sm_r, gx_req_r, gz_req_r = run_ring_case(mode, z, 1, factor_r, (1, 1, 1))
            ex_sm_r, _ = betatron_emittance_x(out_sm_r, 800.0, etax_r)
            grow_sm_r = ex_sm_r / ex_ref_r - 1.0

            out_rn_z, _, _ = run_ring_case(mode, z, 0, factor_r, (0, 0, 1))
            ex_rn_z, _ = betatron_emittance_x(out_rn_z, 800.0, etax_r)
            grow_rn_z = ex_rn_z / ex_ref_r - 1.0
            # Uncorrelated delta kick adds H * var(d_delta) to eps_x^2 / eps_x.
            pred_disp_z = math.sqrt(
                1.0 + (h_r * sd_ref_r**2 / ex_ref_r) * F3 * (2.0 * gz_req_r + gz_req_r**2)
            ) - 1.0

            out_rn_all, _, _ = run_ring_case(mode, z, 0, factor_r, (1, 1, 1))
            ex_rn_all, _ = betatron_emittance_x(out_rn_all, 800.0, etax_r)
            grow_rn_all = ex_rn_all / ex_ref_r - 1.0
            pred_disp_all = math.sqrt(
                1.0
                + F3 * (2.0 * gx_req_r + gx_req_r**2)
                + (h_r * sd_ref_r**2 / ex_ref_r) * F3 * (2.0 * gz_req_r + gz_req_r**2)
            ) - 1.0

            print(
                f"{mode} ring eta=14.29 m SMOOTH=1 control (d_ex/ex): "
                f"observed={grow_sm_r:.6g} expected={gx_req_r:.6g}"
            )
            print(
                f"{mode} ring eta=14.29 m SMOOTH=0 DO_Z=1 only (d_ex/ex): "
                f"observed={grow_rn_z:.6g} expected=0 (dispersive-kick model={pred_disp_z:.6g})"
            )
            print(
                f"{mode} ring eta=14.29 m SMOOTH=0 all planes (d_ex/ex): "
                f"observed={grow_rn_all:.6g} expected={gx_req_r:.6g} "
                f"(double-counted model={pred_disp_all:.6g}, ratio={grow_rn_all / gx_req_r:.5g})"
            )
            if not np.isclose(grow_sm_r, gx_req_r, rtol=5e-2, atol=0.0):
                sys.exit(f"{mode}: SMOOTH=1 ring control failed ({grow_sm_r} vs {gx_req_r})")

            alpha_bad = grow_rn_a > 2.0 * gx_req_a
            disp_bad = grow_rn_all > 1.5 * gx_req_r
            defect |= alpha_bad or disp_bad

        print(
            "comparison: SMOOTH=1 alpha=-3 within 1%, ring within 5%, alpha=0 within 8%; "
            "defect if alpha=-3 exceeds 2x or dispersive all-planes exceeds 1.5x requested growth"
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

