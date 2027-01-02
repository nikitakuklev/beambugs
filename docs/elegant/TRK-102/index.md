---
title: "TRK-102: Forward KQUAD tracking references PITCH and YAW to LEFFECTIVE instead of the insertion length"
hide:
  - toc
---

# TRK-102 — Forward KQUAD tracking references PITCH and YAW to LEFFECTIVE instead of the insertion length

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [length setup, src/multipole.c:924–940](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L924-L940)<br>[entrance transform and drift, src/multipole.c:1171–1175](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1171-L1175)<br>[exit drift and transform, src/multipole.c:1281–1286](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1281-L1286)<br>[analytic matrix misalignment, src/compute_matrices.c:1686–1689](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L1686-L1689)<br>[GPU packing, src/gpu/gpu_stub.c:16660–16679](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/gpu/gpu_stub.c#L16660-L16679)<br>[KQUAD GPU init, src/gpu/gpu_stub.c:16809–16816](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/gpu/gpu_stub.c#L16809-L16816)<br>[length specification, doc/kquad.tex:75–83](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/kquad.tex#L75-L83)<br>[misalignment modes, doc/malign_method.tex:8–20](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/malign_method.tex#L8-L20) |

When a `KQUAD` sets positive `LEFFECTIVE` differing from insertion length `L`, forward tracking passes `LEFFECTIVE` to the `MALIGN_METHOD` 1–4 transforms while running both end drifts (L−LEFFECTIVE)/2 inside the misaligned frame. The transforms assume length `LEFFECTIVE` over travel `L`, disagreeing with rigid-body geometry and `KQUAD`'s matrix. For L = 0.8000 m, `LEFFECTIVE` = 0.5000 m, and 2.000 mrad `YAW` or `PITCH` at gradient K₁ = 0, methods 1–4 shift exit x by −600.0 µm or y by +600.0 µm from a drift. At K₁ = 1.400 m⁻² with 2.000 mrad `YAW`, method 3 gives x = −411.0 µm (against +189.0 µm from rigid-body integration and `matrix_output`), and method 4 gives slope x′ = +207.9 µrad (against +9.972 µrad); `LEFFECTIVE=0` agrees.

Run `python TRK-102.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-102.py"

    [Download TRK-102.py](TRK-102.py)

    ```python
    """TRK-102: Forward KQUAD tracking references PITCH and YAW to LEFFECTIVE instead of the insertion length

    When a `KQUAD` sets positive `LEFFECTIVE` differing from insertion length `L`, forward tracking
    passes `LEFFECTIVE` to the `MALIGN_METHOD` 1–4 transforms while running both end drifts
    (L−LEFFECTIVE)/2 inside the misaligned frame. The transforms assume length `LEFFECTIVE` over
    travel `L`, disagreeing with rigid-body geometry and `KQUAD`'s matrix. For L = 0.8000 m,
    `LEFFECTIVE` = 0.5000 m, and 2.000 mrad `YAW` or `PITCH` at gradient K₁ = 0, methods 1–4 shift
    exit x by −600.0 µm or y by +600.0 µm from a drift. At K₁ = 1.400 m⁻² with 2.000 mrad `YAW`,
    method 3 gives x = −411.0 µm (against +189.0 µm from rigid-body integration and `matrix_output`),
    and method 4 gives slope x′ = +207.9 µrad (against +9.972 µrad); `LEFFECTIVE=0` agrees.

    The script tracks four rays through a 0.8 m `KQUAD` (`LEFFECTIVE=0.5`, 2 mrad `YAW` and `PITCH`,
    `MALIGN_METHOD` 1–4) in serial Elegant (and 3-rank Pelegant with `--mpi`) at K₁ = 0 against exact
    free-space drift, and at K₁ = 1.4 m⁻² (methods 3 and 4) against an independent rigid-body 3D
    drift–quad–drift RK4 integration and `matrix_output`. The same cases with `LEFFECTIVE=0` serve as
    controls.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 2000.0
    L_INS = 0.8
    L_EFF = 0.5
    ERR = 2e-3  # 2 mrad yaw or pitch
    K1_ACTIVE = 1.4
    DRIFT_TOL_LIN = 1e-7
    DRIFT_TOL_EXACT = 1e-14
    ACTIVE_TOL = 1e-6


    def rot_y(ay: float) -> np.ndarray:
        c, s = math.cos(ay), math.sin(ay)
        return np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])


    def rigid_yawed_quad_map(
        x0: float, xp0: float, k1: float, l_ins: float, l_eff: float, yaw: float, body_centered: bool
    ) -> tuple[float, float]:
        """Exact 2D (x, x') map of a rigid drift-quad-drift assembly yawed by `yaw` in the lab frame.

        The insertion of length l_ins is pivoted at z=0 (entrance-centered, method 3) or z=l_ins/2
        (body-centered, method 4) with orientation R_y(yaw). Between the rotated entrance plane
        (Z=0) and exit plane (Z=l_ins), the particle drifts l_end=(l_ins-l_eff)/2, passes a hard-edge
        quadrupole of length l_eff and gradient k1 (integrated by 400-step RK4 of exact Lorentz
        equations), and drifts l_end, then projects to the lab plane z=l_ins.
        """
        r = rot_y(yaw)
        z_pivot = 0.5 * l_ins if body_centered else 0.0
        p_pivot = np.array([0.0, 0.0, z_pivot])
        # Magnet entrance origin in lab frame: O_in = p_pivot - R @ [0, 0, z_pivot].
        o_in = p_pivot - r @ np.array([0.0, 0.0, z_pivot])
        # Incoming lab ray: r(t) = [x0, 0, 0] + t * u_lab, u_lab = [xp0, 0, 1] / sqrt(1 + xp0^2).
        u_lab = np.array([xp0, 0.0, 1.0]) / math.hypot(xp0, 1.0)
        # Transform ray into magnet frame: r_m = R^T (r_lab - o_in), u_m = R^T u_lab.
        r0_m = r.T @ (np.array([x0, 0.0, 0.0]) - o_in)
        u_m = r.T @ u_lab
        # Project onto magnet entrance plane Z = 0.
        t_in = -r0_m[2] / u_m[2]
        x_m = r0_m[0] + t_in * u_m[0]
        xp_m = u_m[0] / u_m[2]

        # Drift l_end -> exact quadrupole of length l_eff -> drift l_end.
        l_end = 0.5 * (l_ins - l_eff)
        x_m += l_end * xp_m
        if k1 > 0.0:
            # Track the quadrupole body by fine RK4 of exact Lorentz x'' = -k1 * x * (1 + x'^2)^(3/2)
            # so the reference includes full kinematic nonlinearity, not just paraxial cos/sin.
            n_steps = 400
            h = l_eff / n_steps

            def rhs(xv: float, xpv: float) -> tuple[float, float]:
                return xpv, -k1 * xv * (1.0 + xpv * xpv) ** 1.5

            for _ in range(n_steps):
                k1x, k1p = rhs(x_m, xp_m)
                k2x, k2p = rhs(x_m + 0.5 * h * k1x, xp_m + 0.5 * h * k1p)
                k3x, k3p = rhs(x_m + 0.5 * h * k2x, xp_m + 0.5 * h * k2p)
                k4x, k4p = rhs(x_m + h * k3x, xp_m + h * k3p)
                x_m += (h / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
                xp_m += (h / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
        else:
            x_m += l_eff * xp_m
        x_m += l_end * xp_m

        # Exit point and direction in lab frame, projected onto lab exit plane z = l_ins.
        r_exit_lab = o_in + r @ np.array([x_m, 0.0, l_ins])
        u_exit_m = np.array([xp_m, 0.0, 1.0]) / math.hypot(xp_m, 1.0)
        u_exit_lab = r @ u_exit_m
        t_out = (l_ins - r_exit_lab[2]) / u_exit_lab[2]
        x_out = r_exit_lab[0] + t_out * u_exit_lab[0]
        xp_out = u_exit_lab[0] / u_exit_lab[2]
        return float(x_out), float(xp_out)


    def run_kquad(
        mode: str,
        k1: float,
        l_eff: float,
        method: int,
        *,
        yaw: float = 0.0,
        pitch: float = 0.0,
        rays: np.ndarray,
        want_matrix: bool = False,
    ) -> tuple[np.ndarray, tuple[float, float] | None]:
        n = len(rays)
        beam = {
            "x": rays[:, 0],
            "xp": rays[:, 1],
            "y": rays[:, 2],
            "yp": rays[:, 3],
            "t": np.zeros(n),
            "p": np.full(n, P0),
            "particleID": np.arange(1, n + 1),
        }
        lte = (
            f"Q: KQUAD,L={L_INS!r},LEFFECTIVE={l_eff!r},K1={k1!r},N_SLICES=32,INTEGRATION_ORDER=6,"
            f"MALIGN_METHOD={method},YAW={yaw!r},PITCH={pitch!r},SYNCH_RAD=0,ISR=0\n"
            "BL: LINE=(Q)\n"
        )
        mat_cmd = "&matrix_output SDDS_output=mat.sdds,SDDS_output_order=1 &end\n" if want_matrix else ""
        ele = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},output=out.sdds &end\n"
            f"{mat_cmd}"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        outputs = ("out.sdds", "mat.sdds") if want_matrix else ("out.sdds",)
        res = run({"lattice.lte": lte, "run.ele": ele}, mode, {"beam.sdds": beam}, outputs=outputs)
        out = particles(res["out.sdds"])
        if len(out["p"]) != n:
            sys.exit(f"{mode}: particles were lost")
        coords = np.column_stack([out["x"], out["xp"], out["y"], out["yp"]])
        mat_c = None
        if want_matrix:
            m = res["mat.sdds"]
            mat_c = (float(m[0, "C1"][-1]), float(m[0, "C2"][-1]))
        return coords, mat_c


    def main() -> None:
        defect = False
        # Four off-axis rays so every MPI worker tracks particles.
        drift_rays = np.array(
            [
                [1e-4, 3e-4, -2e-4, 1e-4],
                [-2e-4, 1e-4, 3e-4, -2e-4],
                [0.0, 0.0, 0.0, 0.0],
                [3e-4, -2e-4, 1e-4, 2e-4],
            ]
        )
        drift_expected = np.column_stack(
            [
                drift_rays[:, 0] + L_INS * drift_rays[:, 1],
                drift_rays[:, 1],
                drift_rays[:, 2] + L_INS * drift_rays[:, 3],
                drift_rays[:, 3],
            ]
        )
        on_axis = np.zeros((4, 4))
        pred_shift = (L_INS - L_EFF) * ERR
        print(
            f"KQUAD L={L_INS} m, LEFFECTIVE={L_EFF} m, YAW/PITCH={ERR * 1e3:g} mrad, "
            f"(L - LEFFECTIVE)*angle={pred_shift * 1e6:.2f} um"
        )

        for mode in modes():
            # Controls: K1=0 with LEFFECTIVE=0 acts as an exact drift of length L_INS.
            for method in (1, 2, 3, 4):
                tol = DRIFT_TOL_EXACT if method >= 3 else DRIFT_TOL_LIN
                obs, _ = run_kquad(mode, 0.0, 0.0, method, yaw=ERR, rays=drift_rays)
                err = float(np.max(np.abs(obs - drift_expected)))
                if err > tol:
                    sys.exit(f"{mode} control LEFFECTIVE=0 method={method}: drift residual={err:.3e}")
            print(f"{mode} control K1=0 LEFFECTIVE=0 methods 1-4: exact drift holds within tolerances")

            # Defect part 1: K1=0 with LEFFECTIVE=0.5 shifts x (YAW) or y (PITCH) by -/+(L - l_eff)*angle.
            for method in (1, 2, 3, 4):
                obs_y, _ = run_kquad(mode, 0.0, L_EFF, method, yaw=ERR, rays=drift_rays)
                dx_err = float(obs_y[0, 0] - drift_expected[0, 0])
                obs_p, _ = run_kquad(mode, 0.0, L_EFF, method, pitch=ERR, rays=drift_rays)
                dy_err = float(obs_p[0, 2] - drift_expected[0, 2])
                print(
                    f"{mode} K1=0 LEFFECTIVE={L_EFF} method={method}: "
                    f"YAW dx={dx_err * 1e6:+.2f} um (expected 0, -(L-l_eff)*yaw=-{pred_shift * 1e6:.2f} um); "
                    f"PITCH dy={dy_err * 1e6:+.2f} um (expected 0, +(L-l_eff)*pitch=+{pred_shift * 1e6:.2f} um)"
                )
                defect |= abs(dx_err) > 1e-6 or abs(dy_err) > 1e-6

            # Defect part 2: active quadrupole K1=1.4 against rigid-body 3D model and matrix_output.
            for method, body_centered in ((3, False), (4, True)):
                # Control: LEFFECTIVE=0 matches rigid-body model and analytic matrix.
                ctrl_obs, ctrl_mat = run_kquad(
                    mode, K1_ACTIVE, 0.0, method, yaw=ERR, rays=on_axis, want_matrix=True
                )
                ctrl_ref = rigid_yawed_quad_map(0.0, 0.0, K1_ACTIVE, L_INS, L_INS, ERR, body_centered)
                assert ctrl_mat is not None
                if (
                    abs(ctrl_obs[0, 0] - ctrl_ref[0]) > 1e-9
                    or abs(ctrl_obs[0, 1] - ctrl_ref[1]) > 1e-9
                    or abs(ctrl_mat[0] - ctrl_ref[0]) > 2e-7
                ):
                    sys.exit(
                        f"{mode} control K1={K1_ACTIVE} LEFFECTIVE=0 method={method} disagrees: "
                        f"track={ctrl_obs[0, :2]} ref={ctrl_ref} mat={ctrl_mat}"
                    )

                obs, mat = run_kquad(
                    mode, K1_ACTIVE, L_EFF, method, yaw=ERR, rays=on_axis, want_matrix=True
                )
                ref = rigid_yawed_quad_map(0.0, 0.0, K1_ACTIVE, L_INS, L_EFF, ERR, body_centered)
                assert mat is not None
                print(
                    f"{mode} K1={K1_ACTIVE} LEFFECTIVE={L_EFF} method={method}: "
                    f"tracking (x, x')=({obs[0, 0] * 1e6:+.2f} um, {obs[0, 1] * 1e6:+.3f} urad), "
                    f"rigid-body model=({ref[0] * 1e6:+.2f} um, {ref[1] * 1e6:+.3f} urad), "
                    f"matrix_output=({mat[0] * 1e6:+.2f} um, {mat[1] * 1e6:+.3f} urad)"
                )
                defect |= abs(obs[0, 0] - ref[0]) > ACTIVE_TOL or abs(obs[0, 1] - ref[1]) > ACTIVE_TOL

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

