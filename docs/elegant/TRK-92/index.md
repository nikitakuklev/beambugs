---
title: "TRK-92: DQCOR error multipoles are computed once and never refreshed when K1 changes or a new step starts"
hide:
  - toc
---

# TRK-92 — DQCOR error multipoles are computed once and never refreshed when K1 changes or a new step starts

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`setupDqcorErrorMultipoles`, src/multipole.c:786–810](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L786-L810)<br>[`reset_special_elements`, src/compute_matrices.c:2284–2285](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L2284-L2285)<br>[multipole reset cases, src/compute_matrices.c:2397–2416](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L2397-L2416)<br>[`dqcor_param`, src/track_data.c:4122–4125](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4122-L4125)<br>[multipole error specification, doc/kquad.tex:16–36](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/kquad.tex#L16-L36) |

In multi-step runs, `DQCOR` computes its error multipoles once on the first step and never refreshes them when the quadrupole gradient K₁ changes or a new step begins. Varying K₁ from 0.5000 to 1.500 m⁻² across a 0.2500 m `DQCOR` with a sextupole table (5.000% normal, −3.000% skew at reference radius 25.00 mm) leaves the step-3 multipole horizontal kick on a 500.0 mₑc electron at (5.000, 3.000) mm frozen at 0.7542 µrad instead of 2.270 µrad, with beam slope errors up to 19.79 µrad. With random multipoles, three steps repeat identical exit slopes rather than redrawing per step. Fresh runs, Lorentz integration and `KQUAD` controls establish the expected behavior.

Run `python TRK-92.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-92.py"

    [Download TRK-92.py](TRK-92.py)

    ```python
    """TRK-92: DQCOR error multipoles are computed once and never refreshed when K1 changes or a new step starts

    In multi-step runs, `DQCOR` computes its error multipoles once on the first step and never refreshes them when the quadrupole gradient K₁ changes or a new step begins. Varying K₁ from 0.5000 to 1.500 m⁻² across a 0.2500 m `DQCOR` with a sextupole table (5.000% normal, −3.000% skew at reference radius 25.00 mm) leaves the step-3 multipole horizontal kick on a 500.0 mₑc electron at (5.000, 3.000) mm frozen at 0.7542 µrad instead of 2.270 µrad, with beam slope errors up to 19.79 µrad. With random multipoles, three steps repeat identical exit slopes rather than redrawing per step. Fresh runs, Lorentz integration and `KQUAD` controls establish the expected behavior.

    The script runs a three-step `vary_element` scan of `K1` from 0.5 to 1.5 m⁻² on a `DQCOR` with `QUADRUPOLE_SYSTEMATIC_MULTIPOLES` and compares step 3 against a fresh single-step run, a bare no-multipole run, an independent SciPy DOP853 Lorentz integration and an identical `KQUAD` control. It also runs three steps with `QUADRUPOLE_RANDOM_MULTIPOLES` and a fixed seed, contrasting the unchanging `DQCOR` exit slopes with the per-step redraws of a `KQUAD` control.
    """

    from __future__ import annotations

    import sys
    from math import factorial

    import numpy as np
    from _elegant import modes, particles, run, verdict
    from scipy.integrate import solve_ivp

    P0 = 500.0  # reference momentum, units of m_e c
    LENGTH = 0.25  # m
    RADIUS = 0.025  # m, multipole reference radius
    ORDER = 2  # sextupole error harmonic
    A2 = 0.05  # normal fractional multipole at referenceRadius
    B2 = -0.03  # skew fractional multipole at referenceRadius
    K1_STEPS = (0.5, 1.0, 1.5)  # m^-2
    SEED = 9201
    N_PART = 6
    TOL = 1e-11


    def make_beam() -> dict[str, np.ndarray]:
        """Six electrons distributed across transverse phase space (enough for 3-rank MPI)."""
        return {
            "x": np.array([5e-3, -4e-3, 3e-3, -2e-3, 4e-3, 0.0]),
            "xp": np.array([0.0, 1e-4, -1e-4, 2e-4, -2e-4, 0.0]),
            "y": np.array([3e-3, -2e-3, 4e-3, -3e-3, 1e-3, 0.0]),
            "yp": np.array([0.0, -1e-4, 1e-4, -1e-4, 2e-4, 0.0]),
            "t": np.zeros(N_PART),
            "p": np.full(N_PART, P0),
            "particleID": np.arange(1, N_PART + 1),
        }


    def mult_table(normal: float, skew: float) -> str:
        return (
            "SDDS1\n"
            '&parameter name=referenceRadius, type=double, units="m" &end\n'
            "&column name=order, type=long &end\n"
            "&column name=normal, type=double &end\n"
            "&column name=skew, type=double &end\n"
            "&data mode=ascii &end\n"
            f"{RADIUS!r}\n1\n{ORDER} {normal!r} {skew!r}\n"
        )


    def integrate_quad_with_sext_error(
        beam: dict[str, np.ndarray], k1: float, a2: float, b2: float
    ) -> np.ndarray:
        """Independent DOP853 Lorentz integration of quadrupole K1 plus scaled sextupole error.

        With main order m=1 and error order n=2 at reference radius R:
        K2 = a2 * (2!/R^2) * (K1 * R / 1!) = 2 * a2 * K1 / R,  J2 = 2 * b2 * K1 / R.
        Complex field By + i Bx = B_rho * [K1 z + (K2 + i J2) z^2 / 2!], z = x + i y.
        """
        k2 = a2 * factorial(ORDER) / RADIUS**ORDER * (k1 * RADIUS)
        j2 = b2 * factorial(ORDER) / RADIUS**ORDER * (k1 * RADIUS)
        ratio = beam["p"] / P0
        qs0 = ratio / np.sqrt(1.0 + beam["xp"] ** 2 + beam["yp"] ** 2)
        y0 = np.stack((beam["x"], beam["y"], qs0 * beam["xp"], qs0 * beam["yp"])).ravel()

        def rhs(_, flat):
            x, y, qx, qy = flat.reshape(4, N_PART)
            z = x + 1j * y
            field = k1 * z + (k2 - 1j * j2) * z**2 / 2.0
            qs = np.sqrt(ratio**2 - qx**2 - qy**2)
            return np.stack((qx / qs, qy / qs, -field.real, field.imag)).ravel()

        sol = solve_ivp(rhs, (0.0, LENGTH), y0, method="DOP853", rtol=3e-13, atol=1e-16)
        if not sol.success:
            raise RuntimeError(f"DOP853 integration failed: {sol.message}")
        x, y, qx, qy = sol.y[:, -1].reshape(4, N_PART)
        qs = np.sqrt(ratio**2 - qx**2 - qy**2)
        return np.column_stack((x, qx / qs, y, qy / qs))


    def coords_array(data: dict[str, np.ndarray]) -> np.ndarray:
        return np.column_stack([data[k] for k in ("x", "xp", "y", "yp")])


    def run_systematic_vary(mode: str, elem_type: str, beam: dict[str, np.ndarray], with_mult: bool):
        if elem_type == "DQCOR":
            mult_attr = ',QUADRUPOLE_SYSTEMATIC_MULTIPOLES="sys.sdds"' if with_mult else ""
        else:
            mult_attr = ',SYSTEMATIC_MULTIPOLES="sys.sdds"' if with_mult else ""
        lte = (
            f"Q: {elem_type},L={LENGTH},K1={K1_STEPS[0]},N_SLICES=32,INTEGRATION_ORDER=6"
            f"{mult_attr}\nBL: LINE=(Q)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0}, output=out.sdds &end\n"
            "&run_control n_indices=1, n_passes=1 &end\n"
            f"&vary_element name=Q, item=K1, initial={K1_STEPS[0]}, final={K1_STEPS[-1]}, "
            f"index_number=0, index_limit={len(K1_STEPS)} &end\n"
            "&sdds_beam input=beam.sdds, reuse_bunch=1 &end\n"
            "&track &end\n"
        )
        files = {"lattice.lte": lte, "run.ele": ele}
        if with_mult:
            files["sys.sdds"] = mult_table(A2, B2)
        sdds = run(files, mode, {"beam.sdds": beam})["out.sdds"]
        return [coords_array(particles(sdds, page=i)) for i in range(len(K1_STEPS))]


    def run_systematic_fresh(mode: str, elem_type: str, beam: dict[str, np.ndarray], k1: float):
        if elem_type == "DQCOR":
            mult_attr = ',QUADRUPOLE_SYSTEMATIC_MULTIPOLES="sys.sdds"'
        else:
            mult_attr = ',SYSTEMATIC_MULTIPOLES="sys.sdds"'
        lte = (
            f"Q: {elem_type},L={LENGTH},K1={k1},N_SLICES=32,INTEGRATION_ORDER=6"
            f"{mult_attr}\nBL: LINE=(Q)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0}, output=out.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        files = {"lattice.lte": lte, "run.ele": ele, "sys.sdds": mult_table(A2, B2)}
        return coords_array(particles(run(files, mode, {"beam.sdds": beam})["out.sdds"], page=0))


    def run_random_steps(mode: str, elem_type: str, beam: dict[str, np.ndarray], n_steps: int = 3):
        if elem_type == "DQCOR":
            mult_attr = ',QUADRUPOLE_RANDOM_MULTIPOLES="rand.sdds"'
        else:
            mult_attr = ',RANDOM_MULTIPOLES="rand.sdds"'
        lte = (
            f"Q: {elem_type},L={LENGTH},K1=1.0,N_SLICES=32,INTEGRATION_ORDER=6"
            f"{mult_attr}\nBL: LINE=(Q)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0}, "
            f"random_number_seed={SEED}, output=out.sdds &end\n"
            f"&run_control n_steps={n_steps}, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds, reuse_bunch=1 &end\n"
            "&track &end\n"
        )
        files = {"lattice.lte": lte, "run.ele": ele, "rand.sdds": mult_table(A2, abs(B2))}
        sdds = run(files, mode, {"beam.sdds": beam})["out.sdds"]
        return [coords_array(particles(sdds, page=i)) for i in range(n_steps)]


    def main() -> None:
        beam = make_beam()
        oracle_k1_hi = integrate_quad_with_sext_error(beam, K1_STEPS[-1], A2, B2)
        oracle_k1_hi_bare = integrate_quad_with_sext_error(beam, K1_STEPS[-1], 0.0, 0.0)
        failures: list[bool] = []

        for mode in modes():
            # Fresh single-step runs at K1 = 1.5 establish the expected multi-step step-3 result.
            dq_fresh = run_systematic_fresh(mode, "DQCOR", beam, K1_STEPS[-1])
            kq_fresh = run_systematic_fresh(mode, "KQUAD", beam, K1_STEPS[-1])
            if np.max(np.abs(dq_fresh - oracle_k1_hi)) > TOL:
                sys.exit(f"{mode}: fresh DQCOR disagrees with DOP853 oracle")
            if np.max(np.abs(kq_fresh - oracle_k1_hi)) > TOL:
                sys.exit(f"{mode}: fresh KQUAD disagrees with DOP853 oracle")

            # Systematic vary_element scan: K1 = 0.5 -> 1.0 -> 1.5.
            dq_vary = run_systematic_vary(mode, "DQCOR", beam, with_mult=True)
            dq_bare = run_systematic_vary(mode, "DQCOR", beam, with_mult=False)
            kq_vary = run_systematic_vary(mode, "KQUAD", beam, with_mult=True)

            kq_ctrl_err = float(np.max(np.abs(kq_vary[-1] - kq_fresh)))
            if kq_ctrl_err > TOL:
                sys.exit(f"{mode}: KQUAD systematic vary control failed: err={kq_ctrl_err:.4g}")
            bare_ctrl_err = float(np.max(np.abs(dq_bare[-1] - oracle_k1_hi_bare)))
            if bare_ctrl_err > TOL:
                sys.exit(f"{mode}: bare DQCOR control failed: err={bare_ctrl_err:.4g}")

            dq_sys_err = float(np.max(np.abs(dq_vary[-1] - dq_fresh)))
            mult_obs_xp = float(dq_vary[-1][0, 1] - dq_bare[-1][0, 1])
            mult_exp_xp = float(dq_fresh[0, 1] - dq_bare[-1][0, 1])
            ratio_xp = mult_obs_xp / mult_exp_xp
            sys_defect = dq_sys_err > TOL
            failures.append(sys_defect)
            print(
                f"{mode} DQCOR systematic vary K1=0.5->1.5 (ray 0): "
                f"xp={dq_vary[-1][0, 1]:.10g} expected={dq_fresh[0, 1]:.10g} "
                f"(fresh run & DOP853={oracle_k1_hi[0, 1]:.10g}); "
                f"multipole delta_xp={mult_obs_xp:.6g} vs expected={mult_exp_xp:.6g} "
                f"(ratio={ratio_xp:.6g}, expected 1); max_err={dq_sys_err:.4g}"
            )
            print(
                f"{mode} KQUAD systematic vary control K1=0.5->1.5: "
                f"xp={kq_vary[-1][0, 1]:.10g} expected={kq_fresh[0, 1]:.10g}; "
                f"max_err={kq_ctrl_err:.4g}"
            )

            # Random multipoles over 3 steps: KQUAD redraws each step; DQCOR stays frozen.
            dq_rand = run_random_steps(mode, "DQCOR", beam, n_steps=3)
            kq_rand = run_random_steps(mode, "KQUAD", beam, n_steps=3)

            kq_spread = float(
                max(
                    np.max(np.abs(kq_rand[i] - kq_rand[j]))
                    for i in range(3)
                    for j in range(i + 1, 3)
                )
            )
            if kq_spread < 1e-8:
                sys.exit(f"{mode}: KQUAD random control did not vary across steps: {kq_spread:.4g}")

            dq_spread = float(
                max(
                    np.max(np.abs(dq_rand[i] - dq_rand[j]))
                    for i in range(3)
                    for j in range(i + 1, 3)
                )
            )
            rand_defect = dq_spread == 0.0
            failures.append(rand_defect)
            print(
                f"{mode} DQCOR random 3 steps (ray 0 xp): "
                f"{[float(f'{s[0, 1]:.10g}') for s in dq_rand]} "
                f"max_step_diff={dq_spread:.4g} (expected nonzero per-step redraw)"
            )
            print(
                f"{mode} KQUAD random 3 steps control (ray 0 xp): "
                f"{[float(f'{s[0, 1]:.10g}') for s in kq_rand]} "
                f"max_step_diff={kq_spread:.4g}"
            )

        verdict(any(failures))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

