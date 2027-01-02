---
title: "TRK-96: CCBEND global coordinates apply the fitted centering offset with the wrong sign and mishandle the pi roll of negative bends"
hide:
  - toc
---

# TRK-96 — CCBEND global coordinates apply the fitted centering offset with the wrong sign and mishandle the pi roll of negative bends

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [centering offset subtraction, src/ccbend.c:623–624](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L623-L624)<br>[negative-angle π roll, src/ccbend.c:522–534](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L522-L534)<br>[`T_CCBEND` global conversion, src/floor.c:1123–1133](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/floor.c#L1123-L1133)<br>[slice centroid call, src/ccbend.c:1111–1122](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L1111-L1122)<br>[exit centroid call, src/ccbend.c:1408–1419](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L1408-L1419)<br>[aperture loss and obstruction calls, src/ccbend.c:1143–1161](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L1143-L1161)<br>[exit aperture and obstruction calls, src/ccbend.c:1346–1364](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L1346-L1364)<br>[obstruction de-rotation, src/obstructionData.c:396–401](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/obstructionData.c#L396-L401)<br>[`CENTROID_OUTPUT_FILE`, src/track_data.c:3861](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3861) |

The `CCBEND` global coordinate converter subtracts the fitted centering offset from an internal coordinate that already has it subtracted, and mishandles the π roll of negative bends. In a 1.200 m, ±0.1800 rad uniform dipole (sagitta 26.98 mm), default `CENTROID_OUTPUT_FILE` output for a positive bend starts at X = −26.87 mm instead of 0 and misses the circular orbit by −26.98 mm; a negative bend also flips vertical centroid CY and shifts `MAXAMP` global losses by 60.00 mm. Under `obstruction_data`, a positive bend with default fits loses particle 6 instead of the obstructed particle 3, and a mirrored negative bend reports heading `thetaX` off by 13.55 mrad. Exact circular geometry and positive `OPTIMIZE_DX=0` controls establish the expected values.

Run `python TRK-96.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-96.py"

    [Download TRK-96.py](TRK-96.py)

    ```python
    """TRK-96: CCBEND global coordinates apply the fitted centering offset with the wrong sign and mishandle the pi roll of negative bends

    The `CCBEND` global coordinate converter subtracts the fitted centering offset from an internal coordinate that already has it subtracted, and mishandles the π roll of negative bends. In a 1.200 m, ±0.1800 rad uniform dipole (sagitta 26.98 mm), default `CENTROID_OUTPUT_FILE` output for a positive bend starts at X = −26.87 mm instead of 0 and misses the circular orbit by −26.98 mm; a negative bend also flips vertical centroid CY and shifts `MAXAMP` global losses by 60.00 mm. Under `obstruction_data`, a positive bend with default fits loses particle 6 instead of the obstructed particle 3, and a mirrored negative bend reports heading `thetaX` off by 13.55 mrad. Exact circular geometry and positive `OPTIMIZE_DX=0` controls establish the expected values.

    The script tests all three global-coordinate paths of a 1.2 m, ±0.18 rad uniform-field `CCBEND` against exact circular-orbit geometry and positive-angle `OPTIMIZE_DX=0` controls: `CENTROID_OUTPUT_FILE` trajectories (including vertical offset y = 2 mm), `MAXAMP` interior loss coordinates with `losses_include_global_coordinates=1`, and a seven-ray `obstruction_data` test checking both particle survival and mirrored exit heading `thetaX`.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 1000.0  # reference momentum, units of m_e c
    LENGTH = 1.2  # arc length, m
    ANGLE = 0.18  # bend angle magnitude, rad
    RHO = LENGTH / ANGLE  # nominal bending radius, m
    SAGITTA = RHO * (1.0 - math.cos(ANGLE / 2.0))  # exact uniform-dipole sagitta, m
    N_SLICES = 200
    CONTROL_TOL = 2e-4  # m, finite-slice residual on passing controls
    DEFECT_TOL = 1e-3  # m, tens-of-mm error on faulty paths
    HEADING_TOL = 5e-4  # rad


    def circle_center(angle: float, x0: float = 0.0, xp0: float = 0.0) -> tuple[float, float]:
        """Global (Z_c, X_c) center of the exact circular orbit in a uniform dipole starting at (0, x0)."""
        rho_s = LENGTH / angle
        alpha0 = math.atan(xp0)
        return rho_s * math.sin(alpha0), x0 - rho_s * math.cos(alpha0)


    def circle_radial_residual(
        z: np.ndarray, x: np.ndarray, angle: float, x0: float = 0.0, xp0: float = 0.0
    ) -> np.ndarray:
        """Signed radial offset from the exact circular orbit (positive = toward +X for angle > 0)."""
        zc, xc = circle_center(angle, x0, xp0)
        rho = abs(LENGTH / angle)
        sign = 1.0 if angle > 0 else -1.0
        return sign * (np.hypot(z - zc, x - xc) - rho)


    def obstruction_sdds(xmin: float, xmax: float, zmin: float, zmax: float) -> str:
        return (
            "SDDS1\n"
            "&parameter name=ZCenter,type=double,units=m,fixed_value=0 &end\n"
            "&parameter name=XCenter,type=double,units=m,fixed_value=0 &end\n"
            "&parameter name=Superperiodicity,type=long,fixed_value=1 &end\n"
            "&column name=Z,type=double,units=m &end\n"
            "&column name=X,type=double,units=m &end\n"
            "&data mode=ascii &end\n"
            f"5\n{zmin:.17g} {xmin:.17g}\n{zmax:.17g} {xmin:.17g}\n"
            f"{zmax:.17g} {xmax:.17g}\n{zmin:.17g} {xmax:.17g}\n{zmin:.17g} {xmin:.17g}\n"
        )


    def run_centroid(
        mode: str, angle: float, *, opt_dx: int, y0: float = 2.0e-3
    ) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
        """Run CCBEND with CENTROID_OUTPUT_FILE and floor_coordinates; return (cen, floor)."""
        n_part = 6
        beam = {
            "x": np.zeros(n_part),
            "xp": np.zeros(n_part),
            "y": np.full(n_part, y0),
            "yp": np.zeros(n_part),
            "t": np.zeros(n_part),
            "p": np.full(n_part, P0),
            "particleID": np.arange(1, n_part + 1),
        }
        lte = (
            f"B: CCBEND,L={LENGTH},ANGLE={angle},K1=0,N_SLICES={N_SLICES},INTEGRATION_ORDER=4,"
            f"EDGE_ORDER=0,OPTIMIZE_FSE=1,OPTIMIZE_DX={opt_dx},REFERENCE_CORRECTION=0,"
            'CENTROID_OUTPUT_FILE="cen.sdds"\n'
            "BL: LINE=(B)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0}, output=out.sdds &end\n"
            "&floor_coordinates filename=floor.sdds, X0=0, Z0=0, theta0=0 &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        res = run(
            {"lattice.lte": lte, "run.ele": ele},
            mode,
            {"beam.sdds": beam},
            outputs=("cen.sdds", "floor.sdds"),
        )
        cen_sdds = res["cen.sdds"]
        flr_sdds = res["floor.sdds"]
        # optimizeCcbendIfNeeded tracks its internal reference particle with optimized=1, writing a
        # leading page before the actual beam page; read the final page for the tracked beam.
        beam_page = cen_sdds.n_pages - 1
        cen = {c.name: np.asarray(cen_sdds[beam_page, c.name]) for c in cen_sdds.columns}
        flr = {c.name: np.asarray(flr_sdds[0, c.name]) for c in flr_sdds.columns}
        return cen, flr


    def run_aperture_loss(
        mode: str, angle: float, *, opt_fse: int, opt_dx: int, x0: float = 0.005, xp0: float = 0.035
    ) -> dict[str, np.ndarray]:
        """Track rays through MAXAMP + CCBEND; ray 1 hits MAXAMP interior and records global (X, Z)."""
        # Give ray 1 an outward offset and slope so it hits MAXAMP inside the magnet body; rays 2-6 survive.
        sgn = 1.0 if angle > 0 else -1.0
        beam = {
            "x": np.array([sgn * x0, 0.0, 0.0, 0.0, 0.0, 0.0]),
            "xp": np.array([sgn * xp0, 0.0, 0.0, 0.0, 0.0, 0.0]),
            "y": np.zeros(6),
            "yp": np.zeros(6),
            "t": np.zeros(6),
            "p": np.full(6, P0),
            "particleID": np.arange(1, 7),
        }
        lte = (
            "A: MAXAMP,X_MAX=0.030,Y_MAX=0.05\n"
            f"B: CCBEND,L={LENGTH},ANGLE={angle},K1=0,N_SLICES={N_SLICES},INTEGRATION_ORDER=4,"
            f"EDGE_ORDER=0,OPTIMIZE_FSE={opt_fse},OPTIMIZE_DX={opt_dx},REFERENCE_CORRECTION=0\n"
            "BL: LINE=(A,B)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0}, "
            "output=out.sdds, losses=lost.sdds, losses_include_global_coordinates=1 &end\n"
            "&floor_coordinates filename=floor.sdds, X0=0, Z0=0, theta0=0 &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        res = run(
            {"lattice.lte": lte, "run.ele": ele},
            mode,
            {"beam.sdds": beam},
            outputs=("lost.sdds",),
        )
        return particles(res["lost.sdds"])


    def run_obstruction_case(
        mode: str,
        angle: float,
        *,
        opt_fse: int,
        opt_dx: int,
        x_rays: np.ndarray,
        xp0: float,
        bounds: tuple[float, float, float, float],
    ) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
        beam = {
            "x": x_rays.copy(),
            "xp": np.full(len(x_rays), xp0),
            "y": np.zeros(len(x_rays)),
            "yp": np.zeros(len(x_rays)),
            "t": np.zeros(len(x_rays)),
            "p": np.full(len(x_rays), P0),
            "particleID": np.arange(1, len(x_rays) + 1),
        }
        lte = (
            f"B: CCBEND,L={LENGTH},ANGLE={angle},K1=0,N_SLICES={N_SLICES},INTEGRATION_ORDER=4,"
            f"EDGE_ORDER=0,OPTIMIZE_FSE={opt_fse},OPTIMIZE_DX={opt_dx},REFERENCE_CORRECTION=0\n"
            "BL: LINE=(B)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0}, "
            "output=out.sdds, losses=lost.sdds, losses_include_global_coordinates=1 &end\n"
            "&floor_coordinates filename=floor.sdds, X0=0, Z0=0, theta0=0 &end\n"
            "&obstruction_data input=obs.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        res = run(
            {"lattice.lte": lte, "run.ele": ele, "obs.sdds": obstruction_sdds(*bounds)},
            mode,
            {"beam.sdds": beam},
            outputs=("lost.sdds", "out.sdds"),
        )
        return particles(res["lost.sdds"]), particles(res["out.sdds"])


    def main() -> None:
        failures: list[bool] = []
        # Exact floor exit for uniform +ANGLE dipole: Z = rho*sin(theta), X = -rho*(1 - cos(theta)).
        z_exit_exact = RHO * math.sin(ANGLE)
        x_exit_exact = -RHO * (1.0 - math.cos(ANGLE))

        for mode in modes():
            # 1. CENTROID_OUTPUT_FILE vs exact circular orbit.
            cen_ctrl, flr = run_centroid(mode, +ANGLE, opt_dx=0)
            flr_err = math.hypot(float(flr["Z"][-1]) - z_exit_exact, float(flr["X"][-1]) - x_exit_exact)
            if flr_err > 1e-12:
                sys.exit(f"{mode}: floor_coordinates exit disagrees with exact circle: {flr_err:.4g}")

            res_ctrl = circle_radial_residual(cen_ctrl["Z"], cen_ctrl["CX"], +ANGLE)
            if float(np.max(np.abs(res_ctrl))) > CONTROL_TOL or abs(float(cen_ctrl["CY"][0]) - 2e-3) > 1e-9:
                sys.exit(
                    f"{mode}: +ANGLE OPTIMIZE_DX=0 centroid control failed: "
                    f"max_r_err={np.max(np.abs(res_ctrl)):.4g}, CY={cen_ctrl['CY'][0]:.4g}"
                )
            print(
                f"{mode} centroid control (+ANGLE, OPTIMIZE_DX=0): "
                f"max |r_err|={np.max(np.abs(res_ctrl)) * 1e3:.4g} mm, CY={cen_ctrl['CY'][0] * 1e3:.4g} mm "
                "(expected 0 mm, +2 mm)"
            )

            for label, angle, opt_dx in (
                ("+ANGLE default fits", +ANGLE, 1),
                ("-ANGLE OPTIMIZE_DX=0", -ANGLE, 0),
                ("-ANGLE default fits", -ANGLE, 1),
            ):
                cen, _ = run_centroid(mode, angle, opt_dx=opt_dx)
                r_err = circle_radial_residual(cen["Z"], cen["CX"], angle)
                mid = len(r_err) // 2
                max_abs = float(np.max(np.abs(r_err)))
                cy_err = abs(float(cen["CY"][mid]) - 2e-3)
                failures.append(max_abs > DEFECT_TOL or cy_err > 1e-6)
                print(
                    f"{mode} centroid {label}: X(0)={cen['CX'][0] * 1e3:.6g} mm (expected 0), "
                    f"r_err(0)={r_err[0] * 1e3:.6g} mm, r_err(mid)={r_err[mid] * 1e3:.6g} mm, "
                    f"CY(mid)={cen['CY'][mid] * 1e3:.4g} mm (expected +2 mm; exact circle sagitta={SAGITTA * 1e3:.6g} mm)"
                )

            # 2. Aperture loss global (X, Z) with MAXAMP (X_MAX=30 mm, interior hit).
            x_ap, xp_ap = 0.005, 0.035
            lost_ctrl = run_aperture_loss(mode, +ANGLE, opt_fse=1, opt_dx=0, x0=x_ap, xp0=xp_ap)
            r_ap_ctrl = float(
                circle_radial_residual(lost_ctrl["Z"], lost_ctrl["X"], +ANGLE, +x_ap, +xp_ap)[0]
            )
            if abs(r_ap_ctrl) > CONTROL_TOL:
                sys.exit(f"{mode}: +ANGLE OPTIMIZE_DX=0 MAXAMP control failed: r_err={r_ap_ctrl:.4g}")
            print(
                f"{mode} aperture-loss control (+ANGLE, OPTIMIZE_DX=0): "
                f"Z={lost_ctrl['Z'][0] * 1e3:.6g} mm, r_err={r_ap_ctrl * 1e3:.4g} mm (expected 0 mm)"
            )

            for label, angle, opt_fse, opt_dx in (
                ("+ANGLE default fits", +ANGLE, 1, 1),
                ("-ANGLE default fits", -ANGLE, 1, 1),
                ("-ANGLE fits off", -ANGLE, 0, 0),
            ):
                lost = run_aperture_loss(mode, angle, opt_fse=opt_fse, opt_dx=opt_dx, x0=x_ap, xp0=xp_ap)
                sgn = 1.0 if angle > 0 else -1.0
                r_ap = float(
                    circle_radial_residual(lost["Z"], lost["X"], angle, sgn * x_ap, sgn * xp_ap)[0]
                )
                failures.append(abs(r_ap) > DEFECT_TOL)
                print(
                    f"{mode} aperture-loss {label}: X={lost['X'][0] * 1e3:.6g} mm, "
                    f"Z={lost['Z'][0] * 1e3:.6g} mm, r_err={r_ap * 1e3:.6g} mm (expected 0 mm)"
                )

            # 3. Global obstruction survival and heading (thetaX).
            # Seven parallel rays at x0 = [-9, 0, 9, 18, 27, 36, 45] mm with xp0 = +5 mrad for +ANGLE
            # (mirrored x0 -> -x0, xp0 = -5 mrad for -ANGLE). Place a tight rectangle on particle 3
            # (x0 = +9 mm) at mid-magnet (away from the on-axis design orbit so the CCBEND optimizer
            # is unaffected); geometrically only particle 3 hits it.
            x_rays = np.array([-9e-3, 0.0, 9e-3, 18e-3, 27e-3, 36e-3, 45e-3])
            xp_obs = 5.0e-3
            x_hit0 = 9.0e-3
            alpha0 = math.atan(xp_obs)
            zc, xc = circle_center(+ANGLE, x_hit0, +xp_obs)
            phi_mid = ANGLE / 2.0
            z_mid = zc + RHO * math.sin(phi_mid - alpha0)
            x_mid = xc + RHO * math.cos(phi_mid - alpha0)
            theta_mid_expected = alpha0 - phi_mid
            box_pos = (x_mid - 3.0e-3, x_mid + 3.0e-3, z_mid - 0.015, z_mid + 0.015)
            box_neg = (-box_pos[1], -box_pos[0], box_pos[2], box_pos[3])

            lost_obs_ctrl, _ = run_obstruction_case(
                mode, +ANGLE, opt_fse=1, opt_dx=0, x_rays=x_rays, xp0=+xp_obs, bounds=box_pos
            )
            ctrl_ids = lost_obs_ctrl["particleID"].astype(int).tolist()
            if ctrl_ids != [3]:
                sys.exit(f"{mode}: +ANGLE OPTIMIZE_DX=0 obstruction control lost {ctrl_ids}, expected [3]")
            theta_pos_ctrl = float(lost_obs_ctrl["thetaX"][0])

            lost_obs_pos, _ = run_obstruction_case(
                mode, +ANGLE, opt_fse=1, opt_dx=1, x_rays=x_rays, xp0=+xp_obs, bounds=box_pos
            )
            pos_ids = lost_obs_pos["particleID"].astype(int).tolist()
            failures.append(pos_ids != [3])

            lost_obs_neg, _ = run_obstruction_case(
                mode, -ANGLE, opt_fse=1, opt_dx=1, x_rays=-x_rays, xp0=-xp_obs, bounds=box_neg
            )
            neg_ids = lost_obs_neg["particleID"].astype(int).tolist()
            theta_neg_obs = float(lost_obs_neg["thetaX"][0])
            heading_mirror_err = abs(theta_neg_obs - (-theta_pos_ctrl))
            failures.append(heading_mirror_err > HEADING_TOL)
            print(
                f"{mode} obstruction survival (+ANGLE): "
                f"OPTIMIZE_DX=0 control lost={ctrl_ids}, default fits lost={pos_ids} (expected [3])"
            )
            print(
                f"{mode} obstruction heading (particle 3, mirror of +ANGLE): "
                f"+ANGLE control thetaX={theta_pos_ctrl:.6g} rad (analytic mid={theta_mid_expected:.6g}), "
                f"-ANGLE default fits lost={neg_ids} thetaX={theta_neg_obs:.6g} rad "
                f"expected={-theta_pos_ctrl:.6g} rad (|err|={heading_mirror_err * 1e3:.4g} mrad)"
            )

        verdict(any(failures))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

