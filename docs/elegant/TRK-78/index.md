---
title: "TRK-78: Default RFCA/RFCW matrix-method tracking and matrix select a non-physical phase-slip root, lose particles silently, or abort at low injection energy"
hide:
  - toc
---

# TRK-78 — Default RFCA/RFCW matrix-method tracking and matrix select a non-physical phase-slip root, lose particles silently, or abort at low injection energy

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P1 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`rfcaLgSolveSlipRate`, src/rfcaLinearGain.h:90–130](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/rfcaLinearGain.h#L90-L130)<br>[src/rfcaLinearGain.h:98](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/rfcaLinearGain.h#L98)<br>[src/rfcaLinearGain.h:99–100](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/rfcaLinearGain.h#L99-L100)<br>[src/rfcaLinearGain.h:115–116](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/rfcaLinearGain.h#L115-L116)<br>[`rfcaLgSlipResidual`, src/rfcaLinearGain.h:68–83](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/rfcaLinearGain.h#L68-L83)<br>[`rfcaLgEntrancePhaseFromCenter`, src/simple_rfca.c:607–616](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L607-L616)<br>[src/simple_rfca.c:1114–1117](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1114-L1117)<br>[src/compute_matrices.c:3086–3099](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L3086-L3099)<br>[`rfcaSolveKappa`, src/compute_matrices.c:2576–2589](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L2576-L2589)<br>[src/simple_rfca.c:1570–1581](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1570-L1581)<br>[`track_through_rfcw`, src/simple_rfca.c:1918–1925](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1918-L1925)<br>[doc/rfca.tex:180–205](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/rfca.tex#L180-L205)<br>[doc/rfca.tex:260–266](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/rfca.tex#L260-L266) |

For an RFCA or RFCW using the default matrix method (N_KICKS=0), the Newton solver for phase-slip rate κ starts from entrance-speed slip without branch selection and returns the stopped-particle code on line-search failure. In a 3 m, 60 MV, 2856 MHz crest cavity (PHASE=90), independent wave integration gives exit Lorentz factor γ from 120.3 to 123.3 for 1.0 to 2.5 MeV electrons. Tracking and matrix_output abort at 1.0 and 1.2 MeV, pick false roots at 1.6 MeV (γ = 3.628; matrix element R₁₂ = 3.213 m against 0.3482 m) and 2.2 MeV (γ = 5.300), and silently drop every particle at 2.0 MeV. At 2.5 MeV, 146 of 1000 bunch particles exit on false low-energy roots.

Run `python TRK-78.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-78.py"

    [Download TRK-78.py](TRK-78.py)

    ```python
    """TRK-78: Default RFCA/RFCW matrix-method tracking and matrix select a non-physical phase-slip root, lose particles silently, or abort at low injection energy

    For an RFCA or RFCW using the default matrix method (N_KICKS=0), the Newton solver for phase-slip rate κ starts from entrance-speed slip without branch selection and returns the stopped-particle code on line-search failure. In a 3 m, 60 MV, 2856 MHz crest cavity (PHASE=90), independent wave integration gives exit Lorentz factor γ from 120.3 to 123.3 for 1.0 to 2.5 MeV electrons. Tracking and matrix_output abort at 1.0 and 1.2 MeV, pick false roots at 1.6 MeV (γ = 3.628; matrix element R₁₂ = 3.213 m against 0.3482 m) and 2.2 MeV (γ = 5.300), and silently drop every particle at 2.0 MeV. At 2.5 MeV, 146 of 1000 bunch particles exit on false low-energy roots.

    The script tracks electrons at 1.0 to 2.5 MeV through a 3 m, 60 MV, 2856 MHz crest cavity (RFCA and RFCW, N_KICKS = 0), checks matrix_output at 1.6 and 2.0 MeV, tracks a 1000-particle 2.5 MeV bunch, and checks L-band and X-band low-energy cavities. Expected energies and transfer-matrix entries come from an independent continuous-wave RK4 integration and a bracketed solve of the documented linear-gain slip equation on the physical accelerating branch. Controls are 2000-kick tracking on the same cavities and bunch, which agree with the continuous-wave integration and keep all particles on the accelerating branch.
    """

    from __future__ import annotations

    import math

    import numpy as np
    from _elegant import RunFailure, modes, particles, run, verdict

    # SDDS constants.h, as Elegant uses them.
    C, ME_MEV = 299792458.0, 0.51099906
    LENGTH, VOLT, FREQ = 3.0, 60e6, 2856e6  # m, V, Hz


    def sinc0(u: float) -> float:
        return 1.0 if abs(u) < 1e-8 else math.sin(u) / u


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


    def physical_linear_gain_root(
        p0: float, dg_max: float, length: float, freq: float
    ) -> tuple[float, float, float, float]:
        """Physical accelerating root of kappa = k*((G0+G1)/(P0+P1) - 1) with phi_c = pi/2.

        Returns (kappa/k, gamma_f, R12, R22).
        """
        g0 = math.hypot(p0, 1.0)
        k = 2.0 * math.pi * freq / C
        # Fixed-point iteration from the nominal-gain average speed converges rapidly to the small-kappa branch.
        g_nom = g0 + dg_max
        p_nom = math.sqrt(g_nom * g_nom - 1.0)
        kap = k * ((g0 + g_nom) / (p0 + p_nom) - 1.0)
        for _ in range(40):
            u = 0.5 * kap * length
            g1 = g0 + dg_max * sinc0(u)
            p1 = math.sqrt(g1 * g1 - 1.0)
            kap_new = k * ((g0 + g1) / (p0 + p1) - 1.0)
            if abs(kap_new - kap) <= 1e-15 * (abs(kap) + k):
                kap = kap_new
                break
            kap = kap_new
        u = 0.5 * kap * length
        dg = dg_max * sinc0(u)
        g1 = g0 + dg
        p1 = math.sqrt(g1 * g1 - 1.0)
        r12 = p0 * length / dg * math.log((g1 + p1) / (g0 + p0))
        r22 = p0 / p1
        return kap / k, g1, r12, r22


    def cavity_lattice(elem: str, length: float, volt: float, freq: float, kicks: int) -> str:
        extra = ",CELL_LENGTH=0.035,ZWAKE=0,TRWAKE=0" if elem == "RFCW" else ""
        return (
            f"R: {elem},L={length!r},VOLT={volt!r},FREQ={freq!r},PHASE=90,N_KICKS={kicks},"
            f"END1_FOCUS=0,END2_FOCUS=0,CHANGE_P0=0{extra}\n"
            "BL: LINE=(R)\n"
        )


    def track_beam(
        mode: str, elem: str, p0: float, beam: dict[str, np.ndarray], length: float, volt: float, freq: float, kicks: int
    ) -> tuple[str, dict[str, np.ndarray] | None, str]:
        lat = cavity_lattice(elem, length, volt, freq, kicks)
        ele = (
            f"&run_setup lattice=lat.lte,use_beamline=BL,p_central={p0!r},output=out.sdds,default_order=2 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        try:
            res = run({"lat.lte": lat, "run.ele": ele}, mode, {"beam.sdds": beam})
            return "ok", particles(res["out.sdds"]), res["log"]
        except RunFailure as exc:
            return "abort", None, exc.log


    def run_matrix(
        mode: str, elem: str, p0: float, length: float, volt: float, freq: float
    ) -> tuple[str, tuple[float, float, float] | None]:
        lat = cavity_lattice(elem, length, volt, freq, 0)
        ele = (
            f"&run_setup lattice=lat.lte,use_beamline=BL,p_central={p0!r},default_order=1 &end\n"
            "&run_control n_steps=1 &end\n"
            "&matrix_output SDDS_output=mat.sdds,SDDS_output_order=1,individual_matrices=0 &end\n"
        )
        try:
            res = run({"lat.lte": lat, "run.ele": ele}, mode, outputs=("mat.sdds",))
            m = res["mat.sdds"]
            return "ok", (float(m[0, "R12"][-1]), float(m[0, "R22"][-1]), float(m[0, "R66"][-1]))
        except RunFailure:
            return "abort", None


    def main() -> None:
        defect = False
        dg_s = VOLT / (1e6 * ME_MEV)

        # Precompute independent ODE and physical linear-gain root values for the S-band sweep.
        ke_list = (1.0, 1.2, 1.6, 2.0, 2.2, 2.5)
        refs: dict[float, tuple[float, float, float, float, float, float]] = {}
        for ke in ke_list:
            g0 = 1.0 + ke / ME_MEV
            p0 = math.sqrt(g0 * g0 - 1.0)
            g_ode = ode_center_crest(p0, dg_s, LENGTH, FREQ)
            kap_k, g_lg, r12_lg, r22_lg = physical_linear_gain_root(p0, dg_s, LENGTH, FREQ)
            refs[ke] = (p0, g_ode, kap_k, g_lg, r12_lg, r22_lg)

        # Deterministic 2.5 MeV bunch: 1000 electrons, 2% rms momentum spread, 1 ps rms length.
        p25 = refs[2.5][0]
        rng = np.random.default_rng(12345)
        n_bunch = 1000
        bunch = {
            "t": rng.normal(0.0, 1e-12, n_bunch),
            "p": p25 * (1.0 + rng.normal(0.0, 0.02, n_bunch)),
            "particleID": np.arange(1, n_bunch + 1),
        }

        for mode in modes():
            # Control: 2000-kick tracking matches the independent ODE on 1.6, 2.0, and 2.5 MeV.
            for ke in (1.6, 2.0, 2.5):
                p0, g_ode, _, _, _, _ = refs[ke]
                beam4 = {"p": np.full(4, p0), "particleID": np.arange(1, 5)}
                status, out, _ = track_beam(mode, "RFCA", p0, beam4, LENGTH, VOLT, FREQ, 2000)
                if status != "ok" or out is None or len(out["p"]) != 4:
                    raise SystemExit(f"{mode} control N_KICKS=2000 at {ke} MeV failed")
                g_kick = float(np.hypot(out["p"][0], 1.0))
                if abs(g_kick - g_ode) > 1e-2:
                    raise SystemExit(
                        f"{mode} control N_KICKS=2000 at {ke} MeV disagrees with ODE: {g_kick} vs {g_ode}"
                    )
                print(
                    f"{mode} control N_KICKS=2000, KE={ke:.1f} MeV: observed gamma={g_kick:.4f} "
                    f"expected(ODE)={g_ode:.4f}"
                )

            # S-band single-energy sweep, N_KICKS=0, RFCA (all energies) and RFCW (1.6, 2.0 MeV).
            for ke in ke_list:
                p0, g_ode, kap_k, g_lg, _, _ = refs[ke]
                beam4 = {"p": np.full(4, p0), "particleID": np.arange(1, 5)}
                elems = ("RFCA", "RFCW") if ke in (1.6, 2.0) else ("RFCA",)
                for elem in elems:
                    status, out, log = track_beam(mode, elem, p0, beam4, LENGTH, VOLT, FREQ, 0)
                    if status == "abort":
                        print(
                            f"{mode} {elem} N_KICKS=0, KE={ke:.1f} MeV: observed=ABORT "
                            f"expected(linear-gain)={g_lg:.4f} (ODE {g_ode:.4f}, kap/k={kap_k:.5f})"
                        )
                        defect = True
                    elif out is None or len(out["p"]) == 0:
                        warned = "warning" in log.lower()
                        print(
                            f"{mode} {elem} N_KICKS=0, KE={ke:.1f} MeV: observed=0/4 survivors (rc=0, warning={warned}) "
                            f"expected(linear-gain)={g_lg:.4f} (ODE {g_ode:.4f})"
                        )
                        defect = True
                    else:
                        g_obs = float(np.hypot(out["p"][0], 1.0))
                        print(
                            f"{mode} {elem} N_KICKS=0, KE={ke:.1f} MeV: observed gamma={g_obs:.4f} "
                            f"expected(linear-gain)={g_lg:.4f} (ODE {g_ode:.4f})"
                        )
                        if abs(g_obs - g_lg) > 0.5:
                            defect = True

            # Transfer-matrix check at 1.6 MeV (RFCA and RFCW) and 2.0 MeV (RFCA).
            p16, _, _, _, r12_exp, r22_exp = refs[1.6]
            for elem in ("RFCA", "RFCW"):
                mstat, mvals = run_matrix(mode, elem, p16, LENGTH, VOLT, FREQ)
                if mstat != "ok" or mvals is None:
                    print(
                        f"{mode} {elem} matrix KE=1.6 MeV: observed=ABORT "
                        f"expected R12={r12_exp:.4f} m, R22={r22_exp:.5f}"
                    )
                    defect = True
                else:
                    r12, r22, r66 = mvals
                    print(
                        f"{mode} {elem} matrix KE=1.6 MeV: observed R12={r12:.4f} m, R22={r22:.4f}, R66={r66:.4f} "
                        f"expected R12={r12_exp:.4f} m, R22={r22_exp:.5f}"
                    )
                    if abs(r12 - r12_exp) > 0.05 or abs(r22 - r22_exp) > 0.05:
                        defect = True
            p20, _, _, _, r12_20, r22_20 = refs[2.0]
            mstat20, mvals20 = run_matrix(mode, "RFCA", p20, LENGTH, VOLT, FREQ)
            if mstat20 != "ok" or mvals20 is None:
                print(
                    f"{mode} RFCA matrix KE=2.0 MeV: observed=ABORT "
                    f"expected R12={r12_20:.4f} m, R22={r22_20:.5f}"
                )
                defect = True
            else:
                print(
                    f"{mode} RFCA matrix KE=2.0 MeV: observed R12={mvals20[0]:.4f} m, R22={mvals20[1]:.5f} "
                    f"expected R12={r12_20:.4f} m, R22={r22_20:.5f}"
                )
                if abs(mvals20[0] - r12_20) > 0.05 or abs(mvals20[1] - r22_20) > 0.05:
                    defect = True

            # Bunch check at 2.5 MeV: compare N_KICKS=0 against N_KICKS=2000 control.
            stat_ctrl, out_ctrl, _ = track_beam(mode, "RFCA", p25, bunch, LENGTH, VOLT, FREQ, 2000)
            if stat_ctrl != "ok" or out_ctrl is None or len(out_ctrl["p"]) != n_bunch:
                raise SystemExit(f"{mode} 2.5 MeV bunch N_KICKS=2000 control failed")
            g_ctrl = np.hypot(out_ctrl["p"], 1.0)
            low_ctrl = int(np.sum(g_ctrl < 0.5 * float(np.max(g_ctrl))))
            if low_ctrl != 0:
                raise SystemExit(f"{mode} 2.5 MeV bunch control has unexpected low-energy tail")
            print(
                f"{mode} 2.5 MeV bunch control (N_KICKS=2000): survivors={len(g_ctrl)}/{n_bunch}, "
                f"below_half_max={low_ctrl}, min_gamma={float(np.min(g_ctrl)):.4f}, max_gamma={float(np.max(g_ctrl)):.4f}"
            )

            stat_b, out_b, log_b = track_beam(mode, "RFCA", p25, bunch, LENGTH, VOLT, FREQ, 0)
            if stat_b != "ok" or out_b is None:
                print(f"{mode} 2.5 MeV bunch (N_KICKS=0): observed=ABORT expected=1000 survivors, 0 below half max")
                defect = True
            else:
                g_b = np.hypot(out_b["p"], 1.0)
                lost_b = n_bunch - len(g_b)
                low_b = int(np.sum(g_b < 0.5 * float(np.max(g_b)))) if len(g_b) else n_bunch
                min_g = float(np.min(g_b)) if len(g_b) else 0.0
                warn_b = "warning" in log_b.lower()
                print(
                    f"{mode} 2.5 MeV bunch (N_KICKS=0): survivors={len(g_b)}/{n_bunch}, lost={lost_b}, "
                    f"below_half_max={low_b}, min_gamma={min_g:.4f}, warning={warn_b}; expected lost=0, below_half_max=0"
                )
                if lost_b > 0 or low_b > 0:
                    defect = True

            # Additional RF bands: L-band (1.3 GHz) and X-band (11.424 GHz).
            for label, ke_x, l_x, v_x, f_x in (
                ("L-band 0.5 MeV", 0.5, 1.0, 20e6, 1.3e9),
                ("X-band 2.0 MeV", 2.0, 1.0, 30e6, 11.424e9),
            ):
                g0_x = 1.0 + ke_x / ME_MEV
                p0_x = math.sqrt(g0_x * g0_x - 1.0)
                _, g_lg_x, _, _ = physical_linear_gain_root(p0_x, v_x / (1e6 * ME_MEV), l_x, f_x)
                beam4_x = {"p": np.full(4, p0_x), "particleID": np.arange(1, 5)}
                st_x, out_x, _ = track_beam(mode, "RFCA", p0_x, beam4_x, l_x, v_x, f_x, 0)
                if st_x == "abort":
                    print(f"{mode} {label} (N_KICKS=0): observed=ABORT expected(linear-gain)={g_lg_x:.4f}")
                    defect = True
                elif out_x is None or len(out_x["p"]) == 0:
                    print(
                        f"{mode} {label} (N_KICKS=0): observed=0/4 survivors (rc=0) expected(linear-gain)={g_lg_x:.4f}"
                    )
                    defect = True
                else:
                    g_ox = float(np.hypot(out_x["p"][0], 1.0))
                    print(f"{mode} {label} (N_KICKS=0): observed gamma={g_ox:.4f} expected(linear-gain)={g_lg_x:.4f}")
                    if abs(g_ox - g_lg_x) > 0.5:
                        defect = True

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

