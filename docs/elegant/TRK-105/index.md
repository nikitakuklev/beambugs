---
title: "TRK-105: MALIGN_METHOD 1–4 transforms do not rotate the spin for ETILT, PITCH, YAW, EPITCH or EYAW"
hide:
  - toc
---

# TRK-105 — MALIGN_METHOD 1–4 transforms do not rotate the spin for ETILT, PITCH, YAW, EPITCH or EYAW

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">known-limitation</span> <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [method 0 dispatch, src/malign_mat.c:550–578](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/malign_mat.c#L550-L578)<br>[`offsetParticlesForEntranceCenteredMisalignmentLinearized`, src/malign_mat.c:240–518](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/malign_mat.c#L240-L518)<br>[lines 460 and 481](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/malign_mat.c#L460-L481)<br>[`offsetParticlesForBodyCenteredMisalignmentLinearized`, src/malign_mat.c:1000–1396](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/malign_mat.c#L1000-L1396)<br>[lines 1274 and 1295](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/malign_mat.c#L1274-L1295)<br>[`offsetParticlesForEntranceCenteredMisalignmentExact`, src/malign_mat.c:659–996](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/malign_mat.c#L659-L996)<br>[lines 900 and 993](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/malign_mat.c#L900-L993)<br>[`offsetParticlesForBodyCenteredMisalignmentExact`, src/malign_mat.c:1402–1819](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/malign_mat.c#L1402-L1819)<br>[lines 1730 and 1816](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/malign_mat.c#L1730-L1816)<br>[entrance, src/multipole.c:1171](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1171)<br>[exit, src/multipole.c:1286](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1286)<br>[entrance, src/csbend.c:1454–1456](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L1454-L1456)<br>[exit, src/csbend.c:1899–1901](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L1899-L1901)<br>[entrance, src/ccbend.c:620–622](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L620-L622)<br>[exit, src/ccbend.c:732–734](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L732-L734)<br>[entrance, src/lgbend.c:474–477](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L474-L477)<br>[exit, src/lgbend.c:620–623](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L620-L623)<br>[parity note, src/gpu/PARITY-VALIDATION.md:1118–1120](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/gpu/PARITY-VALIDATION.md#L1118-L1120)<br>[spin_tracking contract, doc/elegant.tex:7573–7575](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7573-L7575) |

The `MALIGN_METHOD` 1–4 transforms act on phase-space coordinates for error rotations (`ETILT`, `PITCH`, `YAW`, `EPITCH`, `EYAW`) while rotating spins only for design `TILT`. Omitting the spin roll removes nearly all first-order roll-to-spin coupling in `CSBEND` and `CCBEND` under methods 1–4 and always in `LGBEND` (method 4). For an electron at reference momentum p₀ = 8000 mₑc with vertical spin in a 1.000 m, 0.06000 rad dipole at `ETILT` = 2.000 mrad, Thomas–BMT integration gives exit longitudinal spin `spz` = +1.177×10⁻³ (`CCBEND` method 0: +1.176×10⁻³), whereas methods 1–4 give 0 to +9.358×10⁻⁶. In a 0.5000 m, gradient K₁ = 1.400 m⁻² `KQUAD` at p₀ = 4000 mₑc with 1.000 mrad `PITCH` or `YAW`, exit spin errs by 3.180×10⁻⁶ and 1.787×10⁻⁶.

Run `python TRK-105.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-105.py"

    [Download TRK-105.py](TRK-105.py)

    ```python
    """TRK-105: MALIGN_METHOD 1–4 transforms do not rotate the spin for ETILT, PITCH, YAW, EPITCH or EYAW

    The `MALIGN_METHOD` 1–4 transforms act on phase-space coordinates for error rotations (`ETILT`,
    `PITCH`, `YAW`, `EPITCH`, `EYAW`) while rotating spins only for design `TILT`. Omitting the spin
    roll removes nearly all first-order roll-to-spin coupling in `CSBEND` and `CCBEND` under methods
    1–4 and always in `LGBEND` (method 4). For an electron at reference momentum p₀ = 8000 mₑc with
    vertical spin in a 1.000 m, 0.06000 rad dipole at `ETILT` = 2.000 mrad, Thomas–BMT integration
    gives exit longitudinal spin `spz` = +1.177×10⁻³ (`CCBEND` method 0: +1.176×10⁻³), whereas methods 1–4 give 0 to
    +9.358×10⁻⁶. In a 0.5000 m, gradient K₁ = 1.400 m⁻² `KQUAD` at p₀ = 4000 mₑc with 1.000 mrad
    `PITCH` or `YAW`, exit spin errs by 3.180×10⁻⁶ and 1.787×10⁻⁶.

    The script runs two independent Lorentz and Thomas–BMT RK4 checks in serial Elegant (and 3-rank
    Pelegant with `--mpi`). First, it tracks an on-axis vertical spin through a 1.0 m, 0.06 rad dipole
    rolled by 2 mrad (`CSBEND` and `CCBEND` methods 1–4, plus `LGBEND`), with `ETILT=0` and `CCBEND`
    method 0 as controls. Second, it tracks an off-axis general spin through a 0.5 m `KQUAD` pitched or
    yawed by 1 mrad across methods 1–4, comparing against exact rotated-frame RK4 (with and without
    face spin rotations) and an aligned `KQUAD` control.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    A_E = 0.00115965218128  # electron anomalous magnetic moment used by Elegant
    # Dipole ETILT test parameters.
    P0_BEND = 8000.0
    L_BEND = 1.0
    ANG_BEND = 0.06
    RHO_BEND = L_BEND / ANG_BEND
    ETILT = 2e-3
    # Quadrupole PITCH / YAW test parameters.
    P0_QUAD = 4000.0
    L_QUAD = 0.5
    K1_QUAD = 1.4
    ANG_ERR = 1e-3
    QUAD_X0, QUAD_Y0 = 1e-3, 5e-4
    QUAD_SPIN0 = np.array([0.3, 0.8, math.sqrt(1.0 - 0.09 - 0.64)])


    def rx(a: float) -> np.ndarray:
        c, s = math.cos(a), math.sin(a)
        return np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]])


    def ry(a: float) -> np.ndarray:
        c, s = math.cos(a), math.sin(a)
        return np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])


    def rz(a: float) -> np.ndarray:
        c, s = math.cos(a), math.sin(a)
        return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])


    def tbmt_omega(b_norm: np.ndarray, u: np.ndarray, p: float) -> np.ndarray:
        """Thomas-BMT spin precession rate dS/dl = Omega x S for electron-equivalent B/(p m c / e).

        In path-length form with B_norm = B / (p m c / e) (units 1/m, where positive bend has
        B_norm = (0, -h, 0) and focusing quad has B_norm = (-K1 y, -K1 x, 0)):
          du/dl = B_norm x u
          Omega = (1 + a*gamma) B_norm - (a*gamma*beta^2 / (gamma + 1)) (u . B_norm) u
        """
        gamma = math.hypot(p, 1.0)
        beta2 = (p * p) / (gamma * gamma)
        k_par = A_E * gamma * gamma * beta2 / (gamma + 1.0)
        return (1.0 + A_E * gamma) * b_norm - k_par * float(np.dot(u, b_norm)) * u


    def rk4_rolled_dipole_exit_spin() -> np.ndarray:
        """Integrate Lorentz + Thomas-BMT in global lab coordinates for a hard-edge dipole rolled by ETILT.

        In the entrance lab frame, the magnet is rolled by ETILT about z so its vertical axis is
        n = Rz(ETILT) @ [0, 1, 0] = (-sin ETILT, cos ETILT, 0). The uniform field has normalized vector
        B_norm = -(1 / rho) * n. Integrate path length l until the particle crosses the bend exit plane
        (r - r_exit) . z_exit = 0, where r_exit = (rho(cos theta - 1), 0, rho sin theta) and
        z_exit = (-sin theta, 0, cos theta), then express S in the exit frame via R_B^T.
        """
        h = 1.0 / RHO_BEND
        b_norm = -h * (rz(ETILT) @ np.array([0.0, 1.0, 0.0]))
        r = np.array([0.0, 0.0, 0.0])
        u = np.array([0.0, 0.0, 1.0])
        s = np.array([0.0, 1.0, 0.0])

        r_exit = np.array([RHO_BEND * (math.cos(ANG_BEND) - 1.0), 0.0, RHO_BEND * math.sin(ANG_BEND)])
        z_exit = np.array([-math.sin(ANG_BEND), 0.0, math.cos(ANG_BEND)])

        def deriv(state: np.ndarray) -> np.ndarray:
            uv = state[3:6]
            sv = state[6:9]
            du = np.cross(b_norm, uv)
            ds = np.cross(tbmt_omega(b_norm, uv, P0_BEND), sv)
            return np.concatenate([uv, du, ds])

        def step(state: np.ndarray, dl: float) -> np.ndarray:
            k1 = deriv(state)
            k2 = deriv(state + 0.5 * dl * k1)
            k3 = deriv(state + 0.5 * dl * k2)
            k4 = deriv(state + dl * k3)
            nxt = state + (dl / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            nxt[3:6] /= np.linalg.norm(nxt[3:6])
            nxt[6:9] /= np.linalg.norm(nxt[6:9])
            return nxt

        state = np.concatenate([r, u, s])
        n_steps = 400
        dl = L_BEND / n_steps
        for _ in range(n_steps + 20):
            f0 = float(np.dot(state[:3] - r_exit, z_exit))
            nxt = step(state, dl)
            f1 = float(np.dot(nxt[:3] - r_exit, z_exit))
            if f1 >= 0.0:
                # Newton-bisect exact crossing of exit plane.
                lo, hi = 0.0, dl
                for _ in range(60):
                    mid = 0.5 * (lo + hi)
                    sm = step(state, mid)
                    if float(np.dot(sm[:3] - r_exit, z_exit)) < 0.0:
                        lo = mid
                    else:
                        hi = mid
                state = step(state, 0.5 * (lo + hi))
                break
            state = nxt

        rb = np.array(
            [
                [math.cos(ANG_BEND), 0.0, -math.sin(ANG_BEND)],
                [0.0, 1.0, 0.0],
                [math.sin(ANG_BEND), 0.0, math.cos(ANG_BEND)],
            ]
        )
        return rb.T @ state[6:9]


    def rk4_misaligned_quad(
        pitch: float, yaw: float, body_centered: bool, rotate_spin: bool
    ) -> tuple[np.ndarray, np.ndarray]:
        """Integrate Lorentz + Thomas-BMT through a rigidly pitched/yawed quadrupole.

        Uses the exact Venturini frame R = Rx(pitch) @ Ry(yaw) (same as MALIGN_METHOD 3/4).
        When `rotate_spin=False`, leaves S unrotated at both faces to model tracking without face spin rotations.
        """
        r_mat = rx(pitch) @ ry(yaw)
        z_piv = 0.5 * L_QUAD if body_centered else 0.0
        o_in = np.array([0.0, 0.0, z_piv]) - r_mat @ np.array([0.0, 0.0, z_piv])

        r_lab = np.array([QUAD_X0, QUAD_Y0, 0.0])
        u_lab = np.array([0.0, 0.0, 1.0])
        r_m = r_mat.T @ (r_lab - o_in)
        u_m = r_mat.T @ u_lab
        # Project onto magnet entrance plane Z = 0.
        r_m = r_m - (r_m[2] / u_m[2]) * u_m
        s_m = (r_mat.T @ QUAD_SPIN0) if rotate_spin else QUAD_SPIN0.copy()

        # Integrate in magnet Z from 0 to L_QUAD.
        def deriv_z(st: np.ndarray) -> np.ndarray:
            xm, ym = st[0], st[1]
            uv = st[2:5]
            sv = st[5:8]
            dl_dz = 1.0 / uv[2]
            b_norm = np.array([-K1_QUAD * ym, -K1_QUAD * xm, 0.0])
            dx = uv[0] * dl_dz
            dy = uv[1] * dl_dz
            du = np.cross(b_norm, uv) * dl_dz
            ds = np.cross(tbmt_omega(b_norm, uv, P0_QUAD), sv) * dl_dz
            return np.concatenate([[dx, dy], du, ds])

        st = np.concatenate([[r_m[0], r_m[1]], u_m, s_m])
        n_steps = 400
        dz = L_QUAD / n_steps
        for _ in range(n_steps):
            k1 = deriv_z(st)
            k2 = deriv_z(st + 0.5 * dz * k1)
            k3 = deriv_z(st + 0.5 * dz * k2)
            k4 = deriv_z(st + dz * k3)
            st = st + (dz / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            st[2:5] /= np.linalg.norm(st[2:5])
            st[5:8] /= np.linalg.norm(st[5:8])

        r_out_lab = o_in + r_mat @ np.array([st[0], st[1], L_QUAD])
        u_out_lab = r_mat @ st[2:5]
        t_out = (L_QUAD - r_out_lab[2]) / u_out_lab[2]
        r_out_lab = r_out_lab + t_out * u_out_lab
        orbit = np.array([r_out_lab[0], u_out_lab[0] / u_out_lab[2], r_out_lab[1], u_out_lab[1] / u_out_lab[2]])
        spin_out = (r_mat @ st[5:8]) if rotate_spin else st[5:8]
        return orbit, spin_out


    def lgbend_config() -> str:
        chord = 2.0 * RHO_BEND * math.sin(ANG_BEND / 2.0)
        half = ANG_BEND / 2.0
        seg = {
            "LONGIT_L": chord,
            "ANGLE": ANG_BEND,
            "ENTRY_X": 0.0,
            "ENTRY_ANGLE": half,
            "EXIT_X": 0.0,
            "EXIT_ANGLE": -half,
            "K1": 0.0,
            "K2": 0.0,
            "PREDRIFT": 0.0,
            "POSTDRIFT": 0.0,
            "ZEntry": 0.0,
            "XEntry": 0.0,
            "ZExit": chord,
            "XExit": 0.0,
            "ZVertex": chord / 2.0,
            "XVertex": chord / 2.0 * math.tan(half),
        }
        body = f"{len(seg)}\n" + "".join(f"{k} {v:.17g}\n" for k, v in seg.items())
        return (
            "SDDS1\n&column name=ParameterName,type=string &end\n"
            "&column name=ParameterValue,type=double &end\n&data mode=ascii &end\n" + body
        )


    def track_spin(
        mode: str,
        elem_def: str,
        p0: float,
        x0: float,
        y0: float,
        s0: np.ndarray,
        extra_files: dict[str, str] | None = None,
    ) -> tuple[np.ndarray, np.ndarray]:
        n = 4
        beam = {
            "x": np.full(n, x0),
            "xp": np.zeros(n),
            "y": np.full(n, y0),
            "yp": np.zeros(n),
            "t": np.zeros(n),
            "p": np.full(n, p0),
            "spx": np.full(n, s0[0]),
            "spy": np.full(n, s0[1]),
            "spz": np.full(n, s0[2]),
            "particleID": np.arange(1, n + 1),
        }
        lte = f"M: {elem_def}\nBL: LINE=(M)\n"
        ele = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={p0!r},"
            "output=out.sdds,spin_tracking=1 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        files = {"lattice.lte": lte, "run.ele": ele, **(extra_files or {})}
        out = particles(run(files, mode, {"beam.sdds": beam})["out.sdds"])
        if len(out["p"]) != n:
            sys.exit(f"{mode}: particles were lost")
        orb = np.array([out["x"][0], out["xp"][0], out["y"][0], out["yp"][0]], dtype=float)
        sp = np.array([out["spx"][0], out["spy"][0], out["spz"][0]], dtype=float)
        return orb, sp


    def main() -> None:
        defect = False
        ref_bend_spin = rk4_rolled_dipole_exit_spin()
        print(
            f"Part A dipole ETILT={ETILT * 1e3:g} mrad (L={L_BEND} m, ANGLE={ANG_BEND} rad, p0={P0_BEND:g}): "
            f"lab-frame RK4 exit spin=({ref_bend_spin[0]:+.6e}, {ref_bend_spin[1]:+.6f}, {ref_bend_spin[2]:+.6e})"
        )

        for mode in modes():
            # Part A controls: aligned ETILT=0 keeps vertical spin; CCBEND method=0 (DX=1e-15 bypasses the ETILT-only entrance skip) matches RK4.
            _, sp_zero = track_spin(
                mode,
                f"CSBEND,L={L_BEND!r},ANGLE={ANG_BEND!r},N_SLICES=32,INTEGRATION_ORDER=4,"
                "EDGE1_EFFECTS=0,EDGE2_EFFECTS=0,MALIGN_METHOD=3,ETILT=0",
                P0_BEND,
                0.0,
                0.0,
                np.array([0.0, 1.0, 0.0]),
            )
            if np.max(np.abs(sp_zero - np.array([0.0, 1.0, 0.0]))) > 1e-14:
                sys.exit(f"{mode}: aligned dipole control failed: {sp_zero}")
            _, sp_cc0 = track_spin(
                mode,
                f"CCBEND,L={L_BEND!r},ANGLE={ANG_BEND!r},N_SLICES=32,INTEGRATION_ORDER=4,"
                f"OPTIMIZE_FSE=0,OPTIMIZE_DX=0,EDGE_ORDER=0,MALIGN_METHOD=0,ETILT={ETILT!r},DX=1e-15",
                P0_BEND,
                0.0,
                0.0,
                np.array([0.0, 1.0, 0.0]),
            )
            print(
                f"{mode} control CCBEND method=0 ETILT={ETILT * 1e3:g} mrad: "
                f"spz={sp_cc0[2]:+.6e} expected={ref_bend_spin[2]:+.6e}"
            )
            if abs(sp_cc0[2] - ref_bend_spin[2]) > 2e-5:
                sys.exit(f"{mode}: CCBEND method=0 ETILT control disagrees with RK4")

            # Part A defect: CSBEND methods 1-4, CCBEND methods 1-4 (DX=1e-15), LGBEND (always method 4).
            for m in (1, 2, 3, 4):
                _, sp_cs = track_spin(
                    mode,
                    f"CSBEND,L={L_BEND!r},ANGLE={ANG_BEND!r},N_SLICES=32,INTEGRATION_ORDER=4,"
                    f"EDGE1_EFFECTS=0,EDGE2_EFFECTS=0,MALIGN_METHOD={m},ETILT={ETILT!r}",
                    P0_BEND,
                    0.0,
                    0.0,
                    np.array([0.0, 1.0, 0.0]),
                )
                _, sp_cc = track_spin(
                    mode,
                    f"CCBEND,L={L_BEND!r},ANGLE={ANG_BEND!r},N_SLICES=32,INTEGRATION_ORDER=4,"
                    f"OPTIMIZE_FSE=0,OPTIMIZE_DX=0,EDGE_ORDER=0,MALIGN_METHOD={m},ETILT={ETILT!r},DX=1e-15",
                    P0_BEND,
                    0.0,
                    0.0,
                    np.array([0.0, 1.0, 0.0]),
                )
                print(
                    f"{mode} ETILT method={m}: CSBEND spz={sp_cs[2]:+.6e}, CCBEND spz={sp_cc[2]:+.6e}, "
                    f"expected={ref_bend_spin[2]:+.6e}"
                )
                defect |= abs(sp_cs[2] - ref_bend_spin[2]) > 1e-4 or abs(sp_cc[2] - ref_bend_spin[2]) > 1e-4

            _, sp_lg = track_spin(
                mode,
                f'LGBEND,CONFIGURATION="bend.sdds",N_SLICES=32,INTEGRATION_ORDER=4,'
                f"OPTIMIZE_FSE=0,EDGE_ORDER=0,ETILT={ETILT!r}",
                P0_BEND,
                0.0,
                0.0,
                np.array([0.0, 1.0, 0.0]),
                extra_files={"bend.sdds": lgbend_config()},
            )
            print(
                f"{mode} ETILT LGBEND (method 4): spz={sp_lg[2]:+.6e}, expected={ref_bend_spin[2]:+.6e}"
            )
            defect |= abs(sp_lg[2] - ref_bend_spin[2]) > 1e-4

            # Part B control: aligned KQUAD matches RK4 in orbit and spin.
            orb0_ref, sp0_ref = rk4_misaligned_quad(0.0, 0.0, False, True)
            orb0_obs, sp0_obs = track_spin(
                mode,
                f"KQUAD,L={L_QUAD!r},K1={K1_QUAD!r},N_SLICES=256,INTEGRATION_ORDER=6,MALIGN_METHOD=3",
                P0_QUAD,
                QUAD_X0,
                QUAD_Y0,
                QUAD_SPIN0,
            )
            if np.max(np.abs(orb0_obs - orb0_ref)) > 1e-11 or np.max(np.abs(sp0_obs - sp0_ref)) > 1e-9:
                sys.exit(
                    f"{mode}: aligned KQUAD control failed: "
                    f"orb={np.max(np.abs(orb0_obs - orb0_ref)):.3e}, sp={np.max(np.abs(sp0_obs - sp0_ref)):.3e}"
                )
            print(
                f"{mode} control aligned KQUAD: max|d_orbit|={np.max(np.abs(orb0_obs - orb0_ref)):.2e}, "
                f"max|d_spin|={np.max(np.abs(sp0_obs - sp0_ref)):.2e}"
            )

            # Part B defect: KQUAD PITCH and YAW across MALIGN_METHOD 1-4.
            for label, pitch, yaw in (("PITCH", ANG_ERR, 0.0), ("YAW", 0.0, ANG_ERR)):
                for m in (1, 2, 3, 4):
                    body = m in (2, 4)
                    orb_ref, sp_ref = rk4_misaligned_quad(pitch, yaw, body, rotate_spin=True)
                    _, sp_norot = rk4_misaligned_quad(pitch, yaw, body, rotate_spin=False)
                    orb_obs, sp_obs = track_spin(
                        mode,
                        f"KQUAD,L={L_QUAD!r},K1={K1_QUAD!r},N_SLICES=256,INTEGRATION_ORDER=6,"
                        f"MALIGN_METHOD={m},PITCH={pitch!r},YAW={yaw!r}",
                        P0_QUAD,
                        QUAD_X0,
                        QUAD_Y0,
                        QUAD_SPIN0,
                    )
                    orb_err = float(np.max(np.abs(orb_obs - orb_ref)))
                    sp_err = float(np.linalg.norm(sp_obs - sp_ref))
                    norot_err = float(np.linalg.norm(sp_obs - sp_norot))
                    print(
                        f"{mode} KQUAD {label}={ANG_ERR * 1e3:g} mrad method={m}: "
                        f"|dS|={sp_err:.4e} (expected 0), |S - S_no_spin_rot|={norot_err:.2e}, "
                        f"max|d_orbit|={orb_err:.2e}"
                    )
                    defect |= sp_err > 5e-7

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">KQUAD PITCH spin rotation</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Found<br><small class="bb-scope">CSBEND and CCBEND ETILT spin rotation</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

