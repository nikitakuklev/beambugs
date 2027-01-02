---
title: "TRK-99: CSBEND edge model 5 exit edge is not symplectic at EDGE_ORDER=2"
hide:
  - toc
---

# TRK-99 — CSBEND edge model 5 exit edge is not symplectic at EDGE_ORDER=2

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [exit substep, src/csbend.c:7439–7443](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L7439-L7443)<br>[entrance substep, src/csbend.c:7379–7383](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L7379-L7383)<br>[GPU exit substep, src/gpu/gpu_cuda_runtime.cu:13191–13197](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/gpu/gpu_cuda_runtime.cu#L13191-L13197)<br>[model 5 specification, doc/csbend.tex:96–99](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/csbend.tex#L96-L99) |

In `CSBEND` with `EDGE2_EFFECTS=5` and `EDGE_ORDER=2`, the exit fringe's final horizontal substep scales canonical momentum by (1−ax₁)(1+ax₁), whereas symplecticity for x₂ = x₁/(1−ax₁) requires (1−ax₁)², with a = tan²(E₂)/(2ρ(1+δ)), bend radius ρ, exit angle E₂, momentum offset δ, and horizontal offset x₁. The transverse Jacobian determinant det J therefore deviates from unity by 2ax₁/(1−ax₁). For a 0.6000 m, 0.2400 rad bend with E₂ = 0.3500 rad on momentum, det J − 1 is +2.071×10⁻⁴ at entrance x₀ = +4.000 mm, −2.071×10⁻⁴ at −4.000 mm, and +5.177×10⁻⁵ at +1.000 mm, reversing sign for negative bend angle. Entrance model 5, `EDGE_ORDER=1`, and model 3 are symplectic to 1.806×10⁻¹⁰.

Run `python TRK-99.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-99.py"

    [Download TRK-99.py](TRK-99.py)

    ```python
    """TRK-99: CSBEND edge model 5 exit edge is not symplectic at EDGE_ORDER=2

    In `CSBEND` with `EDGE2_EFFECTS=5` and `EDGE_ORDER=2`, the exit fringe's final horizontal substep
    scales canonical momentum by (1−ax₁)(1+ax₁), whereas symplecticity for x₂ = x₁/(1−ax₁) requires
    (1−ax₁)², with a = tan²(E₂)/(2ρ(1+δ)), bend radius ρ, exit angle E₂, momentum offset δ, and
    horizontal offset x₁. The transverse Jacobian determinant det J therefore deviates from unity by
    2ax₁/(1−ax₁). For a 0.6000 m, 0.2400 rad bend with E₂ = 0.3500 rad on momentum, det J − 1 is
    +2.071×10⁻⁴ at entrance x₀ = +4.000 mm, −2.071×10⁻⁴ at −4.000 mm, and +5.177×10⁻⁵ at +1.000 mm,
    reversing sign for negative bend angle. Entrance model 5, `EDGE_ORDER=1`, and model 3 are
    symplectic to 1.806×10⁻¹⁰.

    The script computes the central-difference 4×4 transverse canonical Jacobian in (x, pₓ, y, pᵧ) at
    δ = 0 for a 0.6 m, ±0.24 rad `CSBEND` with 0.35 rad pole-face angle in serial Elegant (and 3-rank
    Pelegant with `--mpi`). It evaluates det J − 1 and ‖Jᵀ S J − S‖∞ for exit edge model 5 at
    `EDGE_ORDER=2`, checking them against zero and against the analytic sign-flip prediction
    2 a x₁/(1 − a x₁) from the body-exit position x₁. Entrance model 5 (`EDGE_ORDER=2`), exit model 5
    (`EDGE_ORDER=1`), and exit model 3 serve as symplectic controls.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 4000.0
    LENGTH = 0.6
    ANGLE = 0.24
    EDGE_ANGLE = 0.35
    N_SLICES = 32
    STEP = 1e-5
    CTRL_TOL = 1e-9
    DEFECT_TOL = 1e-7
    # Canonical 4x4 symplectic matrix J_4 for (x, px, y, py).
    SYMPLECTIC_J = np.array(
        [
            [0.0, 1.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 0.0, -1.0, 0.0],
        ]
    )


    def canonical_to_slopes(px: np.ndarray, py: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        pz = np.sqrt(1.0 - px * px - py * py)
        return px / pz, py / pz


    def slopes_to_canonical(xp: np.ndarray, yp: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        inv_norm = 1.0 / np.sqrt(1.0 + xp * xp + yp * yp)
        return xp * inv_norm, yp * inv_norm


    def track_canonical(
        mode: str,
        angle: float,
        edge1: int,
        edge2: int,
        e1: float,
        e2: float,
        order: int,
        points: np.ndarray,
    ) -> np.ndarray:
        """Track canonical (x, px, y, py) rows at delta=0 through one CSBEND."""
        xp, yp = canonical_to_slopes(points[:, 1], points[:, 3])
        n = len(points)
        beam = {
            "x": points[:, 0],
            "xp": xp,
            "y": points[:, 2],
            "yp": yp,
            "t": np.zeros(n),
            "p": np.full(n, P0),
            "particleID": np.arange(1, n + 1),
        }
        lte = (
            f"B: CSBEND,L={LENGTH!r},ANGLE={angle!r},E1={e1!r},E2={e2!r},"
            f"N_SLICES={N_SLICES},INTEGRATION_ORDER=4,"
            f"EDGE1_EFFECTS={edge1},EDGE2_EFFECTS={edge2},EDGE_ORDER={order},"
            "SYNCH_RAD=0,ISR=0\n"
            "BL: LINE=(B)\n"
        )
        ele = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},output=out.sdds &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        out = particles(
            run({"lattice.lte": lte, "run.ele": ele}, mode, {"beam.sdds": beam})["out.sdds"]
        )
        if len(out["p"]) != n:
            sys.exit(f"{mode}: particles were lost")
        px_out, py_out = slopes_to_canonical(out["xp"], out["yp"])
        return np.column_stack([out["x"], px_out, out["y"], py_out])


    def jacobian_metrics(
        mode: str,
        angle: float,
        edge1: int,
        edge2: int,
        e1: float,
        e2: float,
        order: int,
        base: np.ndarray,
    ) -> tuple[float, float, np.ndarray]:
        """Central-difference 4x4 canonical Jacobian determinant minus 1 and ||J^T S J - S||_inf."""
        pts = [base]
        for i in range(4):
            d = np.zeros(4)
            d[i] = STEP
            pts.append(base + d)
            pts.append(base - d)
        out = track_canonical(mode, angle, edge1, edge2, e1, e2, order, np.asarray(pts))
        jac = np.empty((4, 4))
        for i in range(4):
            jac[:, i] = (out[1 + 2 * i] - out[2 + 2 * i]) / (2.0 * STEP)
        det_err = float(np.linalg.det(jac) - 1.0)
        symp_err = float(np.max(np.abs(jac.T @ SYMPLECTIC_J @ jac - SYMPLECTIC_J)))
        return det_err, symp_err, out[0]


    def predicted_det_err(angle: float, e2: float, x_body: float) -> float:
        """Analytic det(J) - 1 for the exit substep in curvedDipoleFringe.

        With a = tan(e)^2 / (2 rho), the substep sets x2 = x1 / (1 - a x1) and
        px2 = px1 (1 - a x1)(1 + a x1) instead of px1 (1 - a x1)^2, giving Jacobian determinant
        (1 - a^2 x1^2) / (1 - a x1)^2 = (1 + a x1) / (1 - a x1), hence det - 1 = 2 a x1 / (1 - a x1).
        For ANGLE < 0 with MALIGN_METHOD=0, CSBEND internally rolls by pi (negating x1) and uses
        positive rho = L / |ANGLE| with e = -E2, so tan(e)^2 is unchanged and x1 flips sign.
        """
        rho = LENGTH / abs(angle)
        x1 = -x_body if angle < 0 else x_body
        a = 0.5 * math.tan(e2) ** 2 / rho
        return (2.0 * a * x1) / (1.0 - a * x1)


    def main() -> None:
        defect = False
        print(
            f"L={LENGTH} m, |ANGLE|={ANGLE} rad (rho={LENGTH / ANGLE:g} m), "
            f"edge angle={EDGE_ANGLE} rad, p0={P0:g} m_e c, delta=0"
        )
        for mode in modes():
            # Controls: entrance model 5 (order 2), exit model 5 (order 1), exit model 3.
            base_ctrl = np.array([4e-3, 1e-3, 2e-3, -5e-4])
            controls = [
                ("control entrance model 5 EDGE_ORDER=2", ANGLE, 5, 0, EDGE_ANGLE, 0.0, 2),
                ("control exit model 5 EDGE_ORDER=1", ANGLE, 0, 5, 0.0, EDGE_ANGLE, 1),
                ("control exit model 3", ANGLE, 0, 3, 0.0, EDGE_ANGLE, 2),
            ]
            for label, ang, ed1, ed2, e1, e2, order in controls:
                det_err, symp_err, _ = jacobian_metrics(mode, ang, ed1, ed2, e1, e2, order, base_ctrl)
                print(
                    f"{mode} {label}: det(J)-1={det_err:+.3e} ||J^T S J - S||={symp_err:.3e} expected=0"
                )
                if abs(det_err) > CTRL_TOL or symp_err > CTRL_TOL:
                    sys.exit(f"{mode} {label}: symplectic control failed")

            # Defect cases: exit model 5 at EDGE_ORDER=2 across positive/negative x0 and bend signs.
            cases = [
                ("exit model 5 EDGE_ORDER=2 x0=+4mm", ANGLE, 4e-3),
                ("exit model 5 EDGE_ORDER=2 x0=-4mm", ANGLE, -4e-3),
                ("exit model 5 EDGE_ORDER=2 x0=+1mm", ANGLE, 1e-3),
                ("exit model 5 EDGE_ORDER=2 ANGLE=-0.24 x0=+4mm", -ANGLE, 4e-3),
            ]
            for label, ang, x0 in cases:
                # Midplane base point (y0=py0=0) so x1 entering the exit substep equals the
                # body-only exit horizontal coordinate x_body (all fringe integrals are zero).
                base = np.array([x0, 0.0, 0.0, 0.0])
                _, _, body_exit = jacobian_metrics(mode, ang, 0, 0, 0.0, 0.0, 2, base)
                pred = predicted_det_err(ang, EDGE_ANGLE, float(body_exit[0]))
                det_err, symp_err, _ = jacobian_metrics(mode, ang, 0, 5, 0.0, EDGE_ANGLE, 2, base)
                print(
                    f"{mode} {label}: det(J)-1={det_err:+.6e} ||J^T S J - S||={symp_err:.6e} "
                    f"expected=0 (sign-flip prediction det-1={pred:+.6e}, x1={body_exit[0]:+.6e} m)"
                )
                bad = abs(det_err) > DEFECT_TOL or symp_err > DEFECT_TOL
                if bad and abs(det_err - pred) > 1e-8:
                    sys.exit(f"{mode} {label}: det(J)-1 does not match the sign-flip prediction")
                defect |= bad

        print(f"comparison: symplectic control tol={CTRL_TOL:g}; defect if |det-1| or ||J^T S J - S|| > {DEFECT_TOL:g}")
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

