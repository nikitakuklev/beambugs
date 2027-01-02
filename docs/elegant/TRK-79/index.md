---
title: "TRK-79: RFCA/RFCW kick tracking aborts with a stopped-reference error on valid low-energy cavities"
hide:
  - toc
---

# TRK-79 — RFCA/RFCW kick tracking aborts with a stopped-reference error on valid low-energy cavities

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`rfcaKickPhaseSetup`, src/simple_rfca.c:628–669](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L628-L669)<br>[src/simple_rfca.c:644–645](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L644-L645)<br>[src/simple_rfca.c:646–665](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L646-L665)<br>[src/simple_rfca.c:654–657](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L654-L657)<br>[src/simple_rfca.c:1011–1015](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1011-L1015)<br>[`track_through_rfcw`, src/simple_rfca.c:1918–1925](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1918-L1925)<br>[doc/rfca.tex:250–266](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/rfca.tex#L250-L266) |

Kick tracking (N_KICKS>0) of an RFCA or RFCW under default PHASE_AT_CENTER=1 solves for the reference center arrival time by undamped fixed-point iteration from entrance-speed transit L/(2β₀c), with length L, entrance speed β₀c, and light speed c. At low energy, that start misphases upstream kicks by several radians, decelerating the trial particle to rest and aborting with a stopped-reference error. Wave integration and bracketed discrete solves establish valid accelerating trajectories with exit Lorentz factor γ = 25.36 (0.5 MeV, 0.7 m, 12 MV, 2856 MHz), 120.7 (1.2 MeV, 3 m, 60 MV), 40.70 (0.3 MeV, 1 m, 20 MV, 1.3 GHz), and 180.9 (2.0 MeV, 1.8 m, 90 MV, 11.424 GHz). Setting PHASE_AT_CENTER=0 tracks every case.

Run `python TRK-79.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-79.py"

    [Download TRK-79.py](TRK-79.py)

    ```python
    """TRK-79: RFCA/RFCW kick tracking aborts with a stopped-reference error on valid low-energy cavities

    Kick tracking (N_KICKS>0) of an RFCA or RFCW under default PHASE_AT_CENTER=1 solves for the reference center arrival time by undamped fixed-point iteration from entrance-speed transit L/(2β₀c), with length L, entrance speed β₀c, and light speed c. At low energy, that start misphases upstream kicks by several radians, decelerating the trial particle to rest and aborting with a stopped-reference error. Wave integration and bracketed discrete solves establish valid accelerating trajectories with exit Lorentz factor γ = 25.36 (0.5 MeV, 0.7 m, 12 MV, 2856 MHz), 120.7 (1.2 MeV, 3 m, 60 MV), 40.70 (0.3 MeV, 1 m, 20 MV, 1.3 GHz), and 180.9 (2.0 MeV, 1.8 m, 90 MV, 11.424 GHz). Setting PHASE_AT_CENTER=0 tracks every case.

    The script tracks four valid low-energy cavities spanning L-, S-, and X-band (RFCA and RFCW, N_KICKS = 30, PHASE = 90) under default PHASE_AT_CENTER = 1 and compares against independent continuous-wave RK4 integration and a bracketed solve of the discrete N-kick center-time fixed-point equation. Controls are PHASE_AT_CENTER = 0 on all four cavities and a 1.0 MeV S-band case at N_KICKS = 30 where the fixed-point iteration converges and matches the bracketed discrete solver.
    """

    from __future__ import annotations

    import math

    import numpy as np
    from _elegant import RunFailure, modes, particles, run, verdict

    # SDDS constants.h, as Elegant uses them.
    C, ME_MEV = 299792458.0, 0.51099906
    STOP_MSG = "reference particle is stopped by the cavity"


    def rk4_tw_ode(
        p0: float, dg_max: float, phi_in: float, length: float, freq: float, steps: int = 2000
    ) -> tuple[float, float, float] | None:
        """Integrate d(gamma)/dz = (dg_max/L)*sin(omega*t - k*z + phi_in), dt/dz = gamma/(c*p)."""
        omega = 2.0 * math.pi * freq
        k = omega / C
        dz = length / steps
        g = math.hypot(p0, 1.0)
        t = 0.0
        z = 0.0
        phi_mid = phi_in

        def rhs(zi: float, gi: float, ti: float) -> tuple[float, float] | None:
            if gi <= 1.0:
                return None
            p = math.sqrt(gi * gi - 1.0)
            return (dg_max / length) * math.sin(omega * ti - k * zi + phi_in), gi / (C * p)

        for i in range(steps):
            if i == steps // 2:
                phi_mid = omega * t - k * z + phi_in
            r1 = rhs(z, g, t)
            if r1 is None:
                return None
            r2 = rhs(z + 0.5 * dz, g + 0.5 * dz * r1[0], t + 0.5 * dz * r1[1])
            if r2 is None:
                return None
            r3 = rhs(z + 0.5 * dz, g + 0.5 * dz * r2[0], t + 0.5 * dz * r2[1])
            if r3 is None:
                return None
            r4 = rhs(z + dz, g + dz * r3[0], t + dz * r3[1])
            if r4 is None:
                return None
            g += (dz / 6.0) * (r1[0] + 2.0 * r2[0] + 2.0 * r3[0] + r4[0])
            t += (dz / 6.0) * (r1[1] + 2.0 * r2[1] + 2.0 * r3[1] + r4[1])
            z += dz
            if g <= 1.0:
                return None
        return g, t, phi_mid


    def ode_center_crest(p0: float, dg_max: float, length: float, freq: float) -> float:
        """Exit gamma of the physical accelerating ODE trajectory with phase pi/2 at z = L/2."""
        target = 0.5 * math.pi
        grid = np.linspace(target, target - 1.5, 301)
        prev: tuple[float, float] | None = None
        best_g = -1.0
        for phi_in in grid:
            res = rk4_tw_ode(p0, dg_max, float(phi_in), length, freq, steps=300)
            if res is None:
                prev = None
                continue
            err = res[2] - target
            if prev is not None and prev[1] * err <= 0.0:
                lo, hi, flo = prev[0], float(phi_in), prev[1]
                for _ in range(50):
                    mid = 0.5 * (lo + hi)
                    rm = rk4_tw_ode(p0, dg_max, mid, length, freq, steps=800)
                    if rm is None:
                        hi = mid
                        continue
                    em = rm[2] - target
                    if flo * em <= 0.0:
                        hi = mid
                    else:
                        lo, flo = mid, em
                final = rk4_tw_ode(p0, dg_max, 0.5 * (lo + hi), length, freq, steps=2000)
                if final is not None and final[0] > best_g:
                    best_g = final[0]
            prev = (float(phi_in), err)
        if best_g < 0.0:
            raise RuntimeError("Failed to find physical ODE crest trajectory")
        return best_g


    def discrete_upstream_time(
        p0: float, dg_max: float, length: float, n_kicks: int, freq: float, tc: float
    ) -> float | None:
        """Arrival time at z = L/2 through upstream kicks of Elegant's rfcaKickPhaseSetup law."""
        omega = 2.0 * math.pi * freq
        k = omega / C
        dz = length / n_kicks
        g = math.hypot(p0, 1.0)
        beta = p0 / g
        t = 0.0
        z = 0.0
        for ik in range(n_kicks):
            if 2 * ik + 1 >= n_kicks:
                break
            zk = (ik + 0.5) * dz
            t += (zk - z) / (beta * C)
            z = zk
            g += (dg_max / n_kicks) * math.sin(omega * (t - tc) - k * (zk - 0.5 * length) + 0.5 * math.pi)
            if g <= 1.0:
                return None
            beta = math.sqrt(1.0 - 1.0 / (g * g))
        t += (0.5 * length - z) / (beta * C)
        return t


    def solve_discrete_kick(
        p0: float, dg_max: float, length: float, n_kicks: int, freq: float
    ) -> tuple[float, float, float]:
        """Bracketed solve of t(tc) = tc on [L/(2c), L/(2 beta0 c)], returning (tc, tc_init, full_gamma_f)."""
        g0 = math.hypot(p0, 1.0)
        beta0 = p0 / g0
        tc_lo = 0.5 * length / C
        tc_init = 0.5 * length / (beta0 * C)
        grid = np.linspace(tc_lo, tc_init, 600)
        prev: tuple[float, float] | None = None
        tc_star: float | None = None
        for tc in grid:
            t_out = discrete_upstream_time(p0, dg_max, length, n_kicks, freq, float(tc))
            if t_out is None:
                prev = None
                continue
            err = t_out - float(tc)
            if prev is not None and prev[1] * err <= 0.0:
                lo, hi, flo = prev[0], float(tc), prev[1]
                for _ in range(60):
                    mid = 0.5 * (lo + hi)
                    tm = discrete_upstream_time(p0, dg_max, length, n_kicks, freq, mid)
                    if tm is None:
                        hi = mid
                        continue
                    fm = tm - mid
                    if flo * fm <= 0.0:
                        hi = mid
                    else:
                        lo, flo = mid, fm
                tc_star = 0.5 * (lo + hi)
                break
            prev = (float(tc), err)
        if tc_star is None:
            raise RuntimeError("Failed to bracket discrete kick center-time root")
        # Track full cavity using tc_star to get the exact discrete N-kick exit gamma.
        omega = 2.0 * math.pi * freq
        k = omega / C
        dz = length / n_kicks
        g = g0
        beta = beta0
        t = 0.0
        z = 0.0
        for ik in range(n_kicks):
            zk = (ik + 0.5) * dz
            t += (zk - z) / (beta * C)
            z = zk
            g += (dg_max / n_kicks) * math.sin(omega * (t - tc_star) - k * (zk - 0.5 * length) + 0.5 * math.pi)
            beta = math.sqrt(1.0 - 1.0 / (g * g))
        return tc_star, tc_init, g


    def track_cavity(
        mode: str, elem: str, p0: float, length: float, volt: float, freq: float, kicks: int, pac: int
    ) -> tuple[str, float | None, str]:
        extra = ",CELL_LENGTH=0.035,ZWAKE=0,TRWAKE=0" if elem == "RFCW" else ""
        lat = (
            f"R: {elem},L={length!r},VOLT={volt!r},FREQ={freq!r},PHASE=90,N_KICKS={kicks},"
            f"PHASE_AT_CENTER={pac},END1_FOCUS=0,END2_FOCUS=0,CHANGE_P0=0{extra}\n"
            "BL: LINE=(R)\n"
        )
        ele = (
            f"&run_setup lattice=lat.lte,use_beamline=BL,p_central={p0!r},output=out.sdds,default_order=1 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        beam = {"p": np.full(4, p0), "particleID": np.arange(1, 5)}
        try:
            res = run({"lat.lte": lat, "run.ele": ele}, mode, {"beam.sdds": beam})
            out = particles(res["out.sdds"])
            if len(out["p"]) != 4:
                return "lost", None, res["log"]
            return "ok", float(np.hypot(out["p"][0], 1.0)), res["log"]
        except RunFailure as exc:
            return "abort", None, exc.log


    CASES = (
        ("S-band 0.5 MeV", 0.5, 0.7, 12e6, 2856e6, ("RFCA",)),
        ("S-band 1.2 MeV", 1.2, 3.0, 60e6, 2856e6, ("RFCA", "RFCW")),
        ("L-band 0.3 MeV", 0.3, 1.0, 20e6, 1.3e9, ("RFCA", "RFCW")),
        ("X-band 2.0 MeV", 2.0, 1.8, 90e6, 11.424e9, ("RFCA",)),
    )


    def main() -> None:
        defect = False
        n_kicks = 30

        # Precompute independent ODE and bracketed discrete-kick solutions.
        ctrl_ke = 1.0
        ctrl_p0 = math.sqrt((1.0 + ctrl_ke / ME_MEV) ** 2 - 1.0)
        ctrl_dg = 60e6 / (1e6 * ME_MEV)
        ctrl_ode = ode_center_crest(ctrl_p0, ctrl_dg, 3.0, 2856e6)
        _, _, ctrl_disc = solve_discrete_kick(ctrl_p0, ctrl_dg, 3.0, n_kicks, 2856e6)

        case_refs: dict[str, tuple[float, float, float, float, float]] = {}
        for label, ke, length, volt, freq, _ in CASES:
            p0 = math.sqrt((1.0 + ke / ME_MEV) ** 2 - 1.0)
            dg = volt / (1e6 * ME_MEV)
            g_ode = ode_center_crest(p0, dg, length, freq)
            tc_star, tc_init, g_disc = solve_discrete_kick(p0, dg, length, n_kicks, freq)
            dphi_init = -2.0 * math.pi * freq * (tc_init - tc_star)
            case_refs[label] = (p0, g_ode, g_disc, dphi_init, tc_star)

        for mode in modes():
            # Control 1: 1.0 MeV S-band at N_KICKS=30 converges and agrees with bracketed discrete solve.
            st_c, g_c, _ = track_cavity(mode, "RFCA", ctrl_p0, 3.0, 60e6, 2856e6, n_kicks, 1)
            if st_c != "ok" or g_c is None or abs(g_c - ctrl_disc) > 1e-5:
                raise SystemExit(
                    f"{mode} control 1.0 MeV N=30 failed: status={st_c}, obs={g_c}, expected={ctrl_disc}"
                )
            print(
                f"{mode} control S-band 1.0 MeV (N={n_kicks}, PAC=1): observed gamma={g_c:.4f} "
                f"expected(discrete)={ctrl_disc:.4f} (ODE {ctrl_ode:.4f})"
            )

            # Four valid low-energy cavities: PHASE_AT_CENTER=0 control + default PHASE_AT_CENTER=1 test.
            for label, _, length, volt, freq, elems in CASES:
                p0, g_ode, g_disc, dphi_init, _ = case_refs[label]
                # Control 2: PHASE_AT_CENTER=0 tracks without aborting.
                st0, g0_obs, _ = track_cavity(mode, "RFCA", p0, length, volt, freq, n_kicks, 0)
                if st0 != "ok" or g0_obs is None or g0_obs <= 10.0:
                    raise SystemExit(f"{mode} control {label} PAC=0 failed: status={st0}, gamma={g0_obs}")
                print(f"{mode} control {label} (N={n_kicks}, PAC=0): observed gamma={g0_obs:.4f} (tracks cleanly)")

                for elem in elems:
                    st, g_obs, log = track_cavity(mode, elem, p0, length, volt, freq, n_kicks, 1)
                    if st == "abort":
                        stopped = STOP_MSG in log
                        print(
                            f"{mode} {elem} {label} (N={n_kicks}, PAC=1): observed=ABORT (stopped_msg={stopped}) "
                            f"expected(discrete)={g_disc:.4f} (ODE {g_ode:.4f}, initial phase err {dphi_init:+.2f} rad)"
                        )
                        if not stopped:
                            raise SystemExit(f"{mode} {elem} {label}: unexpected abort message")
                        defect = True
                    elif st != "ok" or g_obs is None:
                        print(
                            f"{mode} {elem} {label} (N={n_kicks}, PAC=1): observed=LOST "
                            f"expected(discrete)={g_disc:.4f}"
                        )
                        defect = True
                    else:
                        print(
                            f"{mode} {elem} {label} (N={n_kicks}, PAC=1): observed gamma={g_obs:.4f} "
                            f"expected(discrete)={g_disc:.4f} (ODE {g_ode:.4f})"
                        )
                        if abs(g_obs - g_disc) > 1e-3:
                            defect = True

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

