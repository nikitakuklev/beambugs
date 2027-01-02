---
title: "TRK-117: CSBEND, CCBEND and LGBEND apply the longitudinal fringe-field spin roll with the same sign at entrance and exit"
hide:
  - toc
---

# TRK-117 — CSBEND, CCBEND and LGBEND apply the longitudinal fringe-field spin roll with the same sign at entrance and exit

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`CSBEND` entrance spin kick, src/csbend.c:1659–1667](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L1659-L1667)<br>[`CSBEND` exit spin kick, src/csbend.c:1848–1856](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L1848-L1856)<br>[`applyFringeSpinKick`, src/ccbend.c:55–62](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L55-L62)<br>[`CCBEND` fringe spin call, src/ccbend.c:1661–1670](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L1661-L1670)<br>[`LGBEND` fringe spin call, src/lgbend.c:1080–1094](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L1080-L1094)<br>[`LGBEND` segment flags, src/mad_parse.c:1705–1706](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mad_parse.c#L1705-L1706)<br>[`spin_tracking`, doc/elegant.tex:7573–7574](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7573-L7574) |

With spin tracking, `CSBEND`, `CCBEND`, and `LGBEND` apply the longitudinal fringe-field spin roll −(1+a)y/ρ (anomaly a, vertical offset y, bend radius ρ) with the same sign at entrance and exit. Because ∇×B = 0 reverses B_s ≈ y ∂B_y/∂s between faces, the rolls nearly cancel; repeating the sign creates a 2(1+a)y/ρ error, and `LGBEND`'s per-segment `has2 = 1` also rolls spins at interior uniform-field faces. For a 1000 mₑc electron at y = 2.000 mm in a 1.000 m, 0.2000 rad bend with spin (0.3, 0.8, 0.5)/√0.98, exit spin differs from 3D soft-edge Thomas–BMT integration by 6.471×10⁻⁴ (`CSBEND`), 6.237×10⁻⁴ (`CCBEND`), and 9.417×10⁻⁴ (two-segment `LGBEND`). Midplane (y = 0) and entrance-only controls agree to 10⁻⁷.

Run `python TRK-117.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-117.py"

    [Download TRK-117.py](TRK-117.py)

    ```python
    """TRK-117: CSBEND, CCBEND and LGBEND apply the longitudinal fringe-field spin roll with the same sign at entrance and exit

    With spin tracking, `CSBEND`, `CCBEND`, and `LGBEND` apply the longitudinal fringe-field spin roll −(1+a)y/ρ (anomaly a, vertical offset y, bend radius ρ) with the same sign at entrance and exit. Because ∇×B = 0 reverses B_s ≈ y ∂B_y/∂s between faces, the rolls nearly cancel; repeating the sign creates a 2(1+a)y/ρ error, and `LGBEND`'s per-segment `has2 = 1` also rolls spins at interior uniform-field faces. For a 1000 mₑc electron at y = 2.000 mm in a 1.000 m, 0.2000 rad bend with spin (0.3, 0.8, 0.5)/√0.98, exit spin differs from 3D soft-edge Thomas–BMT integration by 6.471×10⁻⁴ (`CSBEND`), 6.237×10⁻⁴ (`CCBEND`), and 9.417×10⁻⁴ (two-segment `LGBEND`). Midplane (y = 0) and entrance-only controls agree to 10⁻⁷.

    The script integrates the exact 3D Lorentz and Thomas–BMT equations through a curl-free soft-edge plane-faced dipole (scalar potential `Ψ = b₀ [y h − (y³/6) h″]`) as an independent oracle with no fitted signs. It tracks six identical electrons at y = 2 mm (and y = 0 controls) through `CSBEND` (both edges, entrance only, exit only, ±0.2 rad, and rectangular face angles `E1=E2=0.1`), `CCBEND` (`FRINGEMODEL=0` and `FRINGEMODEL=1`, ±0.2 rad), and a two-segment uniform `LGBEND` (±0.2 rad), plus a three-segment uniform `LGBEND` to isolate the unphysical interior-face roll.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict
    from scipy.integrate import solve_ivp

    A_E = 0.00115965218128  # src/track_data.c:27, electron anomalous magnetic moment (g-2)/2
    P0 = 1000.0  # reference momentum, units of m_e c (511.0 MeV)
    LENGTH = 1.0  # m
    THETA = 0.2  # rad (rho = 5.0 m)
    Y0 = 2.0e-3  # m
    S0 = np.array([0.3, 0.8, 0.5]) / math.sqrt(0.3**2 + 0.8**2 + 0.5**2)
    COPIES = 6

    CONTROL_TOL = 2.0e-6
    DEFECT_TOL = 1.0e-4


    def rot_axis(axis: list[float], angle: float) -> np.ndarray:
        u = np.asarray(axis, dtype=float)
        u = u / np.linalg.norm(u)
        ux, uy, uz = u
        k_mat = np.array([[0.0, -uz, uy], [uz, 0.0, -ux], [-uy, ux, 0.0]])
        return np.eye(3) + math.sin(angle) * k_mat + (1.0 - math.cos(angle)) * (k_mat @ k_mat)


    def soft_edge_oracle(
        theta: float,
        y0: float,
        *,
        e1: float = 0.0,
        e2: float = 0.0,
        edge1_on: bool = True,
        edge2_on: bool = True,
        width: float = 2.0e-3,
    ) -> tuple[np.ndarray, np.ndarray]:
        """3D Cartesian Lorentz + Thomas-BMT integration through a curl-free soft-edge dipole.

        Field b = (q/p_SI)*B = grad(Psi) with Psi = b0 * [y*h - (y^3/6)*h''], where
        h(r) = h1(n1 . r) - h2(n2 . (r - r_ex)) transitions smoothly 0 -> 1 across the entrance
        plane and 1 -> 0 across the exit plane. Setting edge1_on/edge2_on=False suppresses the
        longitudinal/transverse gradient field of that face as a single-edge diagnostic.
        """
        rho = LENGTH / theta
        gam = math.hypot(P0, 1.0)
        b0 = 1.0 / rho
        n1 = np.array([-math.sin(e1), 0.0, math.cos(e1)])
        r_ex = np.array([rho * (math.cos(theta) - 1.0), 0.0, rho * math.sin(theta)])
        n2 = np.array([-math.sin(theta - e2), 0.0, math.cos(theta - e2)])

        def step_f(u: float) -> tuple[float, float, float, float]:
            t = u / width
            th = math.tanh(t)
            sech2 = 1.0 - th * th
            return (
                0.5 * (1.0 + th),
                0.5 * sech2 / width,
                -th * sech2 / (width * width),
                sech2 * (3.0 * th * th - 1.0) / (width**3),
            )

        def field_b(r: np.ndarray) -> np.ndarray:
            y = float(r[1])
            f1_0, f1_1, f1_2, f1_3 = step_f(float(np.dot(n1, r)))
            f2_0, f2_1, f2_2, f2_3 = step_f(float(np.dot(n2, r - r_ex)))
            by = b0 * ((f1_0 - f2_0) - 0.5 * y * y * (f1_2 - f2_2))
            g1 = f1_1 * n1 if edge1_on else np.zeros(3)
            g2 = f2_1 * n2 if edge2_on else np.zeros(3)
            g1_3 = f1_3 * n1 if edge1_on else np.zeros(3)
            g2_3 = f2_3 * n2 if edge2_on else np.zeros(3)
            b_xz = b0 * (y * (g1 - g2) - (y**3 / 6.0) * (g1_3 - g2_3))
            return np.array([b_xz[0], by, b_xz[2]])

        l_pad = 15.0 * width
        r_design = rot_axis([0.0, 1.0, 0.0], -theta)
        t_ex = r_design[:, 2]

        def rhs(_l: float, state: np.ndarray) -> np.ndarray:
            r, v, s = state[0:3], state[3:6], state[6:9]
            b = field_b(r)
            vdotb = float(np.dot(v, b))
            omega = -((1.0 + A_E * gam) * b - A_E * (gam - 1.0) * vdotb * v)
            return np.concatenate([v, np.cross(v, b), np.cross(omega, s)])

        def stop_ev(_l: float, state: np.ndarray) -> float:
            return float(np.dot(state[0:3] - r_ex, t_ex)) - l_pad

        stop_ev.terminal = True  # ty: ignore[unresolved-attribute]
        stop_ev.direction = 1  # ty: ignore[unresolved-attribute]

        y_init = np.concatenate([[0.0, y0, -l_pad], [0.0, 0.0, 1.0], S0])
        sol = solve_ivp(
            rhs,
            (0.0, LENGTH + 4.0 * l_pad),
            y_init,
            method="DOP853",
            events=stop_ev,
            rtol=1e-13,
            atol=1e-15,
            max_step=width / 4.0,
        )
        if not sol.success or len(sol.y_events[0]) == 0:
            sys.exit("Soft-edge dipole ODE integration failed")
        yf = sol.y_events[0][0]
        r_des = r_design.T @ (yf[0:3] - r_ex)
        v_des = r_design.T @ yf[3:6]
        s_des = r_design.T @ yf[6:9]
        xp_f, yp_f = float(v_des[0] / v_des[2]), float(v_des[1] / v_des[2])
        orb = np.array([r_des[0] - r_des[2] * xp_f, xp_f, r_des[1] - r_des[2] * yp_f, yp_f])
        return orb, s_des / np.linalg.norm(s_des)


    def lgbend_config(theta: float, n_seg: int, i1: float = 1.0e-9) -> str:
        """Uniform rectangular dipole split into `n_seg` equal-chord LGBEND segments.

        Uses tiny nonzero FRINGE1I1/FRINGE2I1 on outer faces so linear vertical edge focusing is active.
        """
        rho = LENGTH / theta
        chord = 2.0 * rho * math.sin(theta / 2.0)
        half = theta / 2.0
        pages: list[dict[str, float]] = []
        # Chord coordinate z runs from -chord/2 to +chord/2; circular arc x(z) = sqrt(rho^2 - z^2) - rho cos(half).
        zs = np.linspace(-chord / 2.0, chord / 2.0, n_seg + 1)
        xs = [rho * (math.cos(math.asin(z / rho)) - math.cos(half)) for z in zs]
        angs = [-math.asin(z / rho) for z in zs]
        for i in range(n_seg):
            seg: dict[str, float] = {
                "LONGIT_L": chord / n_seg,
                "ANGLE": angs[i] - angs[i + 1],
                "EXIT_X": xs[i + 1],
                "EXIT_ANGLE": angs[i + 1],
                "K1": 0.0,
                "K2": 0.0,
            }
            if i == 0:
                seg.update(
                    {
                        "ENTRY_X": xs[0],
                        "ENTRY_ANGLE": angs[0],
                        "PREDRIFT": 0.0,
                        "ZEntry": 0.0,
                        "XEntry": 0.0,
                        "ZExit": chord,
                        "XExit": 0.0,
                        "ZVertex": chord / 2.0,
                        "XVertex": chord / 2.0 * math.tan(half),
                        "FRINGE1I1": i1,
                    }
                )
            if i == n_seg - 1:
                seg["POSTDRIFT"] = 0.0
                seg["FRINGE2I1"] = i1
            pages.append(seg)
        body = "".join(
            f"{len(page)}\n" + "".join(f"{k} {v:.17g}\n" for k, v in page.items()) for page in pages
        )
        return (
            "SDDS1\n&column name=ParameterName,type=string &end\n"
            "&column name=ParameterValue,type=double &end\n&data mode=ascii &end\n" + body
        )


    def track_bend(
        mode: str,
        elem_def: str,
        y0: float,
        extra_files: dict[str, str] | None = None,
    ) -> tuple[np.ndarray, np.ndarray]:
        lattice = f"B: {elem_def}\nBL: LINE=(B)\n"
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            "&change_particle name=electron &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},"
            "output=out.sdds,spin_tracking=1 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        beam = {
            "x": np.zeros(COPIES),
            "xp": np.zeros(COPIES),
            "y": np.full(COPIES, y0),
            "yp": np.zeros(COPIES),
            "t": np.zeros(COPIES),
            "p": np.full(COPIES, P0),
            "spx": np.full(COPIES, float(S0[0])),
            "spy": np.full(COPIES, float(S0[1])),
            "spz": np.full(COPIES, float(S0[2])),
            "particleID": np.arange(1, COPIES + 1, dtype=np.int32),
        }
        files = {"lattice.lte": lattice, "run.ele": commands, **(extra_files or {})}
        out = particles(run(files, mode, {"beam.sdds": beam})["out.sdds"])
        if len(out["p"]) != COPIES:
            sys.exit(f"{mode}: particles were lost")
        orb = np.array([float(out["x"][0]), float(out["xp"][0]), float(out["y"][0]), float(out["yp"][0])])
        sp = np.array([float(out["spx"][0]), float(out["spy"][0]), float(out["spz"][0])])
        return orb, sp


    def main() -> None:
        # Precompute independent 3D soft-edge oracle references.
        ref_sec_0 = soft_edge_oracle(THETA, 0.0)
        ref_sec_both = soft_edge_oracle(THETA, Y0)
        ref_sec_neg = soft_edge_oracle(-THETA, Y0)
        ref_sec_in = soft_edge_oracle(THETA, Y0, edge1_on=True, edge2_on=False)
        ref_sec_out = soft_edge_oracle(THETA, Y0, edge1_on=False, edge2_on=True)
        ref_rect_0 = soft_edge_oracle(THETA, 0.0, e1=THETA / 2.0, e2=THETA / 2.0)
        ref_rect_pos = soft_edge_oracle(THETA, Y0, e1=THETA / 2.0, e2=THETA / 2.0)
        ref_rect_neg = soft_edge_oracle(-THETA, Y0, e1=-THETA / 2.0, e2=-THETA / 2.0)

        defect = False
        for mode in modes():
            # Midplane controls (y = 0): longitudinal fringe field vanishes.
            for label, elem, extra, ref in (
                (
                    "CSBEND y=0",
                    (
                        f"CSBEND,L={LENGTH!r},ANGLE={THETA!r},N_SLICES=64,INTEGRATION_ORDER=4,"
                        "EDGE1_EFFECTS=1,EDGE2_EFFECTS=1,SYNCH_RAD=0,ISR=0"
                    ),
                    None,
                    ref_sec_0,
                ),
                (
                    "CCBEND y=0",
                    (
                        f"CCBEND,L={LENGTH!r},ANGLE={THETA!r},N_SLICES=64,INTEGRATION_ORDER=4,"
                        "FRINGEMODEL=0,EDGE_ORDER=1,OPTIMIZE_FSE=0,OPTIMIZE_DX=0,SYNCH_RAD=0,ISR=0"
                    ),
                    None,
                    ref_rect_0,
                ),
                (
                    "LGBEND 2-seg y=0",
                    (
                        'LGBEND,CONFIGURATION="bend.sdds",N_SLICES=64,INTEGRATION_ORDER=4,'
                        "OPTIMIZE_FSE=0,EDGE_ORDER=1,SYNCH_RAD=0,ISR=0"
                    ),
                    {"bend.sdds": lgbend_config(THETA, 2)},
                    ref_rect_0,
                ),
            ):
                _, sp = track_bend(mode, elem, 0.0, extra)
                err = float(np.max(np.abs(sp - ref[1])))
                if err > CONTROL_TOL:
                    sys.exit(f"{mode} control {label} failed: spin error={err!r}")
                print(f"{mode} control {label}: max|S_obs - S_oracle|={err:.3e}")

            # CSBEND entrance-only control (entrance roll sign is correct).
            _, sp_in = track_bend(
                mode,
                (
                    f"CSBEND,L={LENGTH!r},ANGLE={THETA!r},N_SLICES=64,INTEGRATION_ORDER=4,"
                    "EDGE1_EFFECTS=1,EDGE2_EFFECTS=0,SYNCH_RAD=0,ISR=0"
                ),
                Y0,
            )
            err_in = float(np.max(np.abs(sp_in - ref_sec_in[1])))
            if err_in > CONTROL_TOL:
                sys.exit(f"{mode} control CSBEND entrance-only failed: spin error={err_in!r}")
            print(f"{mode} control CSBEND entrance-only y=2mm: max|S_obs - S_oracle|={err_in:.3e}")

            # Defect checks: CSBEND exit-only, CSBEND both edges (+0.2, -0.2, rectangular),
            # CCBEND (FRINGEMODEL=0 and 1, +/-0.2), LGBEND 2-seg (+/-0.2).
            checks = (
                (
                    "CSBEND exit-only +0.2",
                    (
                        f"CSBEND,L={LENGTH!r},ANGLE={THETA!r},N_SLICES=64,INTEGRATION_ORDER=4,"
                        "EDGE1_EFFECTS=0,EDGE2_EFFECTS=1,SYNCH_RAD=0,ISR=0"
                    ),
                    None,
                    ref_sec_out,
                    THETA,
                ),
                (
                    "CSBEND both +0.2",
                    (
                        f"CSBEND,L={LENGTH!r},ANGLE={THETA!r},N_SLICES=64,INTEGRATION_ORDER=4,"
                        "EDGE1_EFFECTS=1,EDGE2_EFFECTS=1,SYNCH_RAD=0,ISR=0"
                    ),
                    None,
                    ref_sec_both,
                    THETA,
                ),
                (
                    "CSBEND both -0.2",
                    (
                        f"CSBEND,L={LENGTH!r},ANGLE={-THETA!r},N_SLICES=64,INTEGRATION_ORDER=4,"
                        "EDGE1_EFFECTS=1,EDGE2_EFFECTS=1,SYNCH_RAD=0,ISR=0"
                    ),
                    None,
                    ref_sec_neg,
                    -THETA,
                ),
                (
                    "CSBEND E1=E2=0.1",
                    (
                        f"CSBEND,L={LENGTH!r},ANGLE={THETA!r},E1={THETA / 2!r},E2={THETA / 2!r},"
                        "N_SLICES=64,INTEGRATION_ORDER=4,EDGE1_EFFECTS=1,EDGE2_EFFECTS=1,"
                        "SYNCH_RAD=0,ISR=0"
                    ),
                    None,
                    ref_rect_pos,
                    THETA,
                ),
                (
                    "CCBEND FM=0 +0.2",
                    (
                        f"CCBEND,L={LENGTH!r},ANGLE={THETA!r},N_SLICES=64,INTEGRATION_ORDER=4,"
                        "FRINGEMODEL=0,EDGE_ORDER=1,OPTIMIZE_FSE=0,OPTIMIZE_DX=0,SYNCH_RAD=0,ISR=0"
                    ),
                    None,
                    ref_rect_pos,
                    THETA,
                ),
                (
                    "CCBEND FM=0 -0.2",
                    (
                        f"CCBEND,L={LENGTH!r},ANGLE={-THETA!r},N_SLICES=64,INTEGRATION_ORDER=4,"
                        "FRINGEMODEL=0,EDGE_ORDER=1,OPTIMIZE_FSE=0,OPTIMIZE_DX=0,SYNCH_RAD=0,ISR=0"
                    ),
                    None,
                    ref_rect_neg,
                    -THETA,
                ),
                (
                    "CCBEND FM=1 +0.2",
                    (
                        f"CCBEND,L={LENGTH!r},ANGLE={THETA!r},N_SLICES=64,INTEGRATION_ORDER=4,"
                        "FRINGEMODEL=1,FRINGE1I1=1e-9,FRINGE2I1=1e-9,EDGE_ORDER=1,"
                        "OPTIMIZE_FSE=0,OPTIMIZE_DX=0,SYNCH_RAD=0,ISR=0"
                    ),
                    None,
                    ref_rect_pos,
                    THETA,
                ),
                (
                    "LGBEND 2-seg +0.2",
                    (
                        'LGBEND,CONFIGURATION="bend.sdds",N_SLICES=64,INTEGRATION_ORDER=4,'
                        "OPTIMIZE_FSE=0,EDGE_ORDER=1,SYNCH_RAD=0,ISR=0"
                    ),
                    {"bend.sdds": lgbend_config(THETA, 2)},
                    ref_rect_pos,
                    THETA,
                ),
                (
                    "LGBEND 2-seg -0.2",
                    (
                        'LGBEND,CONFIGURATION="bend.sdds",N_SLICES=64,INTEGRATION_ORDER=4,'
                        "OPTIMIZE_FSE=0,EDGE_ORDER=1,SYNCH_RAD=0,ISR=0"
                    ),
                    {"bend.sdds": lgbend_config(-THETA, 2)},
                    ref_rect_neg,
                    -THETA,
                ),
            )
            sp_lg2: np.ndarray | None = None
            for label, elem, extra, ref, th in checks:
                orb, sp = track_bend(mode, elem, Y0, extra)
                if label == "LGBEND 2-seg +0.2":
                    sp_lg2 = sp
                orb_err = float(np.max(np.abs(orb - ref[0])))
                sp_err = float(np.max(np.abs(sp - ref[1])))
                # Diagnostic: apply +2*(1+a)*y/rho about +z to reverse the exit roll sign in CSBEND.
                diag = ""
                if label.startswith("CSBEND"):
                    rho = LENGTH / th
                    sp_fixed = rot_axis([0.0, 0.0, 1.0], 2.0 * (1.0 + A_E) * Y0 / rho) @ sp
                    diag = f", after flipping exit roll={float(np.max(np.abs(sp_fixed - ref[1]))):.3e}"
                print(
                    f"{mode} {label}: max|S_obs - S_oracle|={sp_err:.6e} "
                    f"(orbit err={orb_err:.2e}{diag})"
                )
                if sp_err > DEFECT_TOL:
                    defect = True

            # Interior-face check on LGBEND: splitting the same uniform dipole into 3 segments instead
            # of 2 adds an unphysical interior-face roll of -(1+a)*y/rho (~4.00e-4 rad).
            _, sp_lg3 = track_bend(
                mode,
                'LGBEND,CONFIGURATION="bend.sdds",N_SLICES=64,INTEGRATION_ORDER=4,'
                "OPTIMIZE_FSE=0,EDGE_ORDER=1,SYNCH_RAD=0,ISR=0",
                Y0,
                {"bend.sdds": lgbend_config(THETA, 3)},
            )
            assert sp_lg2 is not None
            seg_diff = float(np.max(np.abs(sp_lg3 - sp_lg2)))
            print(
                f"{mode} LGBEND uniform 3-seg vs 2-seg: max|S_3seg - S_2seg|={seg_diff:.6e}, "
                "expected=0 (same physical field)"
            )
            if seg_diff > DEFECT_TOL:
                defect = True

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">CSBEND executed; CCBEND and LGBEND by source reading</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, double, serial |
| Confirmed<br><small class="bb-scope">CSBEND, CCBEND and LGBEND in serial and 3-rank Pelegant</small> | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, double, serial and 3-rank Pelegant |
| Confirmed<br><small class="bb-scope">CSBEND, CCBEND and LGBEND in serial and 3-rank Pelegant</small> | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, double, serial and 3-rank Pelegant |

