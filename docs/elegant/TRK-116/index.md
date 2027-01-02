---
title: "TRK-116: CSBEND with MALIGN_METHOD=0 omits the exit-frame spin rotation for ETILT"
hide:
  - toc
---

# TRK-116 — CSBEND with MALIGN_METHOD=0 omits the exit-frame spin rotation for ETILT

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [negative-angle/tilt setup, src/csbend.c:1270–1288](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L1270-L1288)<br>[`ttilt` and `computeEtiltCentroidOffset`, src/csbend.c:1416–1440](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L1416-L1440)<br>[entrance roll, src/csbend.c:1545–1568](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L1545-L1568)<br>[`computeEtiltCentroidOffset`, src/csbend.c:6322–6375](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L6322-L6375)<br>[exit transform, src/csbend.c:1860–1883](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L1860-L1883)<br>[GPU `CSBEND` exit, src/gpu/gpu_cuda_runtime.cu:13698–13726](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/gpu/gpu_cuda_runtime.cu#L13698-L13726)<br>[`spin_tracking`, doc/elegant.tex:7573–7574](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7573-L7574)<br>[`MALIGN_METHOD=0`, doc/malign_method_bends.tex:4–7](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/malign_method_bends.tex#L4-L7) |

In `CSBEND` with default `MALIGN_METHOD=0` and roll error `ETILT` (φ), spin tracking rolls spin by +φ at entrance and −φ about the local longitudinal axis at exit, omitting the φ sin θ turn about x into the design exit frame (bend angle θ). `computeEtiltCentroidOffset` maps the orbit there, leaving spin and orbit in different bases. For vertical spin in a 1.000 m, 0.05000 rad bend with φ = 2.000 mrad, exit longitudinal spin is short by 9.996×10⁻⁵ (8.360% at momentum p₀ = 10000 mₑc, 98.85% at 10 mₑc). At p₀ = 1 mₑc with longitudinal spin, the spin–velocity angle is 1.292×10⁻⁴ rad against the Thomas–BMT invariant aγθ = 8.200×10⁻⁵ rad (anomaly a, Lorentz factor γ); `CCBEND` matches.

Run `python TRK-116.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-116.py"

    [Download TRK-116.py](TRK-116.py)

    ```python
    """TRK-116: CSBEND with MALIGN_METHOD=0 omits the exit-frame spin rotation for ETILT

    In `CSBEND` with default `MALIGN_METHOD=0` and roll error `ETILT` (φ), spin tracking rolls spin by +φ at entrance and −φ about the local longitudinal axis at exit, omitting the φ sin θ turn about x into the design exit frame (bend angle θ). `computeEtiltCentroidOffset` maps the orbit there, leaving spin and orbit in different bases. For vertical spin in a 1.000 m, 0.05000 rad bend with φ = 2.000 mrad, exit longitudinal spin is short by 9.996×10⁻⁵ (8.360% at momentum p₀ = 10000 mₑc, 98.85% at 10 mₑc). At p₀ = 1 mₑc with longitudinal spin, the spin–velocity angle is 1.292×10⁻⁴ rad against the Thomas–BMT invariant aγθ = 8.200×10⁻⁵ rad (anomaly a, Lorentz factor γ); `CCBEND` matches.

    The script tracks six identical on-axis electrons with `EDGE1_EFFECTS=0` and `EDGE2_EFFECTS=0` through a 1 m, 0.05 rad `CSBEND` with `MALIGN_METHOD=0` and `ETILT=2 mrad` across momenta p₀ = 10000, 1000, 10, and 1 mₑc, plus `TILT=π/2`, `ANGLE=−0.05`, and `ETILT=−2 mrad`. It compares exit orbit slopes and spins against exact 3D laboratory Thomas–BMT rotation projected onto the design exit frame (cross-checked against a DOP853 Cartesian ODE integration) and checks the coordinate-free angle between exit spin and exit velocity for an initially longitudinal spin. Zero-`ETILT` `CSBEND` and `MALIGN_METHOD=0` `CCBEND` (with `DX=10⁻¹⁵` to avoid the `ETILT`-only entrance skip) are controls.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict
    from scipy.integrate import solve_ivp

    A_E = 0.00115965218128  # src/track_data.c:27, electron anomalous magnetic moment (g-2)/2
    LENGTH = 1.0  # m
    THETA = 0.05  # rad
    ETILT = 2.0e-3  # rad
    COPIES = 6

    ORBIT_TOL = 1.0e-12
    CONTROL_TOL = 1.0e-10
    REPAIR_TOL = 1.0e-10
    DEFECT_TOL = 1.0e-7


    def rot_axis(axis: np.ndarray | list[float], angle: float) -> np.ndarray:
        """Active 3x3 Rodrigues rotation matrix about `axis` by `angle` (right-handed)."""
        u = np.asarray(axis, dtype=float)
        u = u / np.linalg.norm(u)
        ux, uy, uz = u
        k_mat = np.array([[0.0, -uz, uy], [uz, 0.0, -ux], [-uy, ux, 0.0]])
        return np.eye(3) + math.sin(angle) * k_mat + (1.0 - math.cos(angle)) * (k_mat @ k_mat)


    def exact_lab_reference(
        p0: float,
        theta: float,
        etilt: float,
        s0: np.ndarray,
        tilt: float = 0.0,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Exact exit (v_hat, S) in the design exit FS frame, plus the missing exit spin matrix.

        In Elegant's coordinates for a bend of design TILT and ANGLE=theta:
        - Positive ANGLE bends +z toward -x in the tilted bend plane (active rotation by -theta
          about the bend's +y axis).
        - Positive TILT/ETILT rolls the magnet frame so x_m = cos(a) x + sin(a) y and
          y_m = -sin(a) x + cos(a) y (active rotation of the basis vectors by +a about +z).
        - For an on-axis particle entering along +z, the uniform magnetic field along y_m is
          perpendicular to the velocity everywhere, so in the lab frame:
            v_lab = Rot(y_m, -theta) @ e_z
            S_lab = Rot(y_m, -(1 + a*gamma)*theta) @ S0.
        - In CSBEND MALIGN_METHOD=0, the design exit coordinates remain oriented along the design
          exit tangent, with lab basis columns R_design = R_z(tilt) @ R_y(-theta) @ R_z(-tilt).
        - The magnet's own exit FS frame has lab basis columns
          R_m_exit = R_z(tilt + etilt) @ R_y(-theta).
        - Converting from magnet exit FS to design exit FS requires R_design^T @ R_m_exit,
          whereas CSBEND applies only R_z(tilt + etilt) (i.e. rotateSpinCoordinateSystem(..., cos, -sin)).
        """
        gam = math.hypot(p0, 1.0)
        ttilt = tilt + etilt
        # Active rotation matrix whose columns are the basis vectors rolled by alpha about +z:
        # e_x' = (cos a, sin a, 0), e_y' = (-sin a, cos a, 0), e_z' = (0, 0, 1).
        r_z_t = rot_axis([0.0, 0.0, 1.0], tilt)
        r_z_tt = rot_axis([0.0, 0.0, 1.0], ttilt)
        r_y_mth = rot_axis([0.0, 1.0, 0.0], -theta)

        y_m = r_z_tt[:, 1]
        r_design = r_z_t @ r_y_mth @ r_z_t.T
        r_m_exit = r_z_tt @ r_y_mth

        v_lab = rot_axis(y_m, -theta) @ np.array([0.0, 0.0, 1.0])
        s_lab = rot_axis(y_m, -(1.0 + A_E * gam) * theta) @ np.asarray(s0, dtype=float)

        v_design = r_design.T @ v_lab
        s_design = r_design.T @ s_lab
        # Elegant takes S_m_exit -> R_z(ttilt) @ S_m_exit; exact exit takes S_m_exit -> R_design^T @ R_m_exit @ S_m_exit.
        # Therefore applying T_missing = R_design^T @ R_m_exit @ R_z(ttilt)^T to Elegant's S_obs recovers S_design.
        t_missing = r_design.T @ r_m_exit @ r_z_tt.T
        return v_design, s_design, t_missing


    def ode_crosscheck(p0: float, theta: float, etilt: float, s0: np.ndarray) -> np.ndarray:
        """Independent DOP853 Cartesian ODE integration of Lorentz + Thomas-BMT in the rolled field."""
        gam = math.hypot(p0, 1.0)
        rho = LENGTH / theta
        y_m = np.array([-math.sin(etilt), math.cos(etilt), 0.0])
        b_vec = y_m / rho  # (q/p_SI)*B_lab so dv/dl = v x b_vec bends +z toward -x_m

        def rhs(_l: float, state: np.ndarray) -> np.ndarray:
            v, s = state[0:3], state[3:6]
            vdotb = float(np.dot(v, b_vec))
            omega = -((1.0 + A_E * gam) * b_vec - A_E * (gam - 1.0) * vdotb * v)
            return np.concatenate([np.cross(v, b_vec), np.cross(omega, s)])

        sol = solve_ivp(
            rhs,
            (0.0, LENGTH),
            np.concatenate([[0.0, 0.0, 1.0], s0]),
            method="DOP853",
            rtol=1e-13,
            atol=1e-15,
        )
        if not sol.success:
            sys.exit("ODE crosscheck failed")
        r_design = rot_axis([0.0, 1.0, 0.0], -theta)
        s_des = r_design.T @ sol.y[3:6, -1]
        return s_des / np.linalg.norm(s_des)


    def track_bend(
        mode: str,
        elem_def: str,
        p0: float,
        s0: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Track COPIES identical on-axis particles and return (exit_v_hat, exit_spin)."""
        lattice = f"B: {elem_def}\nBL: LINE=(B)\n"
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            "&change_particle name=electron &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={p0!r},"
            "output=out.sdds,spin_tracking=1 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        beam = {
            "x": np.zeros(COPIES),
            "xp": np.zeros(COPIES),
            "y": np.zeros(COPIES),
            "yp": np.zeros(COPIES),
            "t": np.zeros(COPIES),
            "p": np.full(COPIES, p0),
            "spx": np.full(COPIES, float(s0[0])),
            "spy": np.full(COPIES, float(s0[1])),
            "spz": np.full(COPIES, float(s0[2])),
            "particleID": np.arange(1, COPIES + 1, dtype=np.int32),
        }
        out = particles(run({"lattice.lte": lattice, "run.ele": commands}, mode, {"beam.sdds": beam})["out.sdds"])
        if len(out["p"]) != COPIES:
            sys.exit(f"{mode}: particles were lost")
        v = np.array([float(out["xp"][0]), float(out["yp"][0]), 1.0])
        v /= np.linalg.norm(v)
        s = np.array([float(out["spx"][0]), float(out["spy"][0]), float(out["spz"][0])])
        return v, s


    def main() -> None:
        # First cross-check closed-form lab reference against independent DOP853 ODE.
        _, s_closed, _ = exact_lab_reference(10000.0, THETA, ETILT, np.array([0.0, 1.0, 0.0]))
        s_ode = ode_crosscheck(10000.0, THETA, ETILT, np.array([0.0, 1.0, 0.0]))
        if float(np.max(np.abs(s_closed - s_ode))) > 1e-11:
            sys.exit("Closed-form Thomas-BMT reference disagrees with DOP853 ODE")

        defect = False
        for mode in modes():
            # Control 1: CSBEND with ETILT=0.
            _, s_ctrl = track_bend(
                mode,
                f"CSBEND,L={LENGTH!r},ANGLE={THETA!r},ETILT=0,MALIGN_METHOD=0,"
                "N_SLICES=64,INTEGRATION_ORDER=4,EDGE1_EFFECTS=0,EDGE2_EFFECTS=0,SYNCH_RAD=0,ISR=0",
                10000.0,
                np.array([0.0, 0.0, 1.0]),
            )
            _, s_ref0, _ = exact_lab_reference(10000.0, THETA, 0.0, np.array([0.0, 0.0, 1.0]))
            if float(np.max(np.abs(s_ctrl - s_ref0))) > CONTROL_TOL:
                sys.exit(f"{mode}: CSBEND ETILT=0 control failed")
            print(
                f"{mode} control CSBEND ETILT=0 p0=10000: "
                f"max|S_obs - S_ref|={float(np.max(np.abs(s_ctrl - s_ref0))):.3e}"
            )

            # Control 2: CCBEND MALIGN_METHOD=0 (with DX=1e-15 to bypass the ETILT-only entrance skip)
            # preserves the coordinate-free spin-velocity angle a*gamma*theta at p0=1.
            v_cc, s_cc = track_bend(
                mode,
                f"CCBEND,L={LENGTH!r},ANGLE={THETA!r},ETILT={ETILT!r},DX=1e-15,MALIGN_METHOD=0,"
                "N_SLICES=64,INTEGRATION_ORDER=4,EDGE_ORDER=0,OPTIMIZE_FSE=0,OPTIMIZE_DX=0,SYNCH_RAD=0,ISR=0",
                1.0,
                np.array([0.0, 0.0, 1.0]),
            )
            ang_cc = math.acos(float(np.clip(np.dot(s_cc, v_cc), -1.0, 1.0)))
            inv_p1 = A_E * math.hypot(1.0, 1.0) * THETA
            if abs(ang_cc - inv_p1) > CONTROL_TOL:
                sys.exit(f"{mode}: CCBEND method 0 frame-free control failed ({ang_cc!r} vs {inv_p1!r})")
            print(
                f"{mode} control CCBEND MALIGN_METHOD=0 p0=1 S0=(0,0,1): "
                f"observed angle(S,v)={ang_cc:.9e} rad, expected a*gamma*theta={inv_p1:.9e} rad"
            )

            # Defect checks: vertical spin across momenta (p0 = 10000, 1000, 10),
            # plus TILT=pi/2, ANGLE=-0.05, and ETILT=-2e-3.
            cases = (
                ("p0=10000 vertical", 10000.0, THETA, ETILT, 0.0, np.array([0.0, 1.0, 0.0])),
                ("p0=1000 vertical", 1000.0, THETA, ETILT, 0.0, np.array([0.0, 1.0, 0.0])),
                ("p0=10 vertical", 10.0, THETA, ETILT, 0.0, np.array([0.0, 1.0, 0.0])),
                ("p0=10000 TILT=pi/2", 10000.0, THETA, ETILT, math.pi / 2.0, np.array([1.0, 0.0, 0.0])),
                ("p0=10000 ANGLE=-0.05", 10000.0, -THETA, ETILT, 0.0, np.array([0.0, 1.0, 0.0])),
                ("p0=10000 ETILT=-2e-3", 10000.0, THETA, -ETILT, 0.0, np.array([0.0, 1.0, 0.0])),
            )
            for label, p0, th, et, tilt, s0 in cases:
                elem = (
                    f"CSBEND,L={LENGTH!r},ANGLE={th!r},TILT={tilt!r},ETILT={et!r},MALIGN_METHOD=0,"
                    "N_SLICES=64,INTEGRATION_ORDER=4,EDGE1_EFFECTS=0,EDGE2_EFFECTS=0,SYNCH_RAD=0,ISR=0"
                )
                v_obs, s_obs = track_bend(mode, elem, p0, s0)
                v_ref, s_ref, t_missing = exact_lab_reference(p0, th, et, s0, tilt=tilt)
                orb_err = float(np.max(np.abs(v_obs - v_ref)))
                if orb_err > ORBIT_TOL:
                    sys.exit(f"{mode} {label}: orbit velocity disagrees with 3D reference ({orb_err!r})")
                sz_err = float(s_obs[2] - s_ref[2])
                s_err = float(np.max(np.abs(s_obs - s_ref)))
                repair_err = float(np.max(np.abs(t_missing @ s_obs - s_ref)))
                print(
                    f"{mode} CSBEND {label}: observed Sz={s_obs[2]:+.9e}, expected Sz={s_ref[2]:+.9e}, "
                    f"dSz={sz_err:+.6e} (orbit err={orb_err:.2e}, with missing exit rot err={repair_err:.2e})"
                )
                if s_err > DEFECT_TOL:
                    if repair_err > REPAIR_TOL:
                        sys.exit(f"{mode} {label}: missing exit rotation does not explain spin error")
                    defect = True

            # Coordinate-free invariant check at p0=1 with S0 = (0, 0, 1) along incoming velocity.
            v_p1, s_p1 = track_bend(
                mode,
                f"CSBEND,L={LENGTH!r},ANGLE={THETA!r},ETILT={ETILT!r},MALIGN_METHOD=0,"
                "N_SLICES=64,INTEGRATION_ORDER=4,EDGE1_EFFECTS=0,EDGE2_EFFECTS=0,SYNCH_RAD=0,ISR=0",
                1.0,
                np.array([0.0, 0.0, 1.0]),
            )
            ang_p1 = math.acos(float(np.clip(np.dot(s_p1, v_p1), -1.0, 1.0)))
            print(
                f"{mode} CSBEND p0=1 S0=(0,0,1) frame-free: "
                f"observed angle(S,v)={ang_p1:.9e} rad, expected a*gamma*theta={inv_p1:.9e} rad"
            )
            if abs(ang_p1 - inv_p1) > DEFECT_TOL:
                defect = True

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, double, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, double, serial and 3-rank Pelegant |

