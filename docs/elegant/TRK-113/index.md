---
title: "TRK-113: LSRMDLTR accepts an unrecognized FIELD_EXPANSION as leading terms"
hide:
  - toc
---

# TRK-113 — LSRMDLTR accepts an unrecognized FIELD_EXPANSION as leading terms

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`setupLaserModulator`, src/motion.cc:499–507](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/motion.cc#L499-L507)<br>[`lsrMdltrFieldExpansion`, src/motion.cc:168–173](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/motion.cc#L168-L173)<br>[`laserModulatorUndulatorField`, src/motion.cc:2515–2550](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/motion.cc#L2515-L2550)<br>[`select_integrator`, src/motion.cc:1783–1802](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/motion.cc#L1783-L1802)<br>[`FIELD_EXPANSION`, src/track_data.c:3314](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3314)<br>[planar field models, doc/lsrmdltr.tex:8–66](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/lsrmdltr.tex#L8-L66)<br>[helical field models, doc/lsrmdltr.tex:68–107](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/lsrmdltr.tex#L68-L107) |

When `FIELD_EXPANSION` on an `LSRMDLTR` element is set to an unrecognized string, Elegant exits with status 0, prints no error or warning, and tracks using the `"leading terms"` field model. The validation check in `setupLaserModulator` writes a comma expression ending in `0`, making its error-reporting block unreachable; `match_string` stores `−1` in `fieldCode`, which falls into the default leading-terms branch of `laserModulatorUndulatorField`. For a 6000 mₑc electron starting at vertical offset y = 4.000 mm in a 0.8000 m, eight-period, 1.500 T uniform-pole planar undulator, `FIELD_EXPANSION="exakt"` matches `"leading terms"` (y = 3.986 mm, slope y′ = −35.46 µrad) to machine precision, while `"exact"` gives y′ = −35.84 µrad and `"ideal"` gives y′ = 0. The same fallback occurs in helical mode.

Run `python TRK-113.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-113.py"

    [Download TRK-113.py](TRK-113.py)

    ```python
    """TRK-113: LSRMDLTR accepts an unrecognized FIELD_EXPANSION as leading terms

    When `FIELD_EXPANSION` on an `LSRMDLTR` element is set to an unrecognized string, Elegant exits with status 0, prints no error or warning, and tracks using the `"leading terms"` field model. The validation check in `setupLaserModulator` writes a comma expression ending in `0`, making its error-reporting block unreachable; `match_string` stores `−1` in `fieldCode`, which falls into the default leading-terms branch of `laserModulatorUndulatorField`. For a 6000 mₑc electron starting at vertical offset y = 4.000 mm in a 0.8000 m, eight-period, 1.500 T uniform-pole planar undulator, `FIELD_EXPANSION="exakt"` matches `"leading terms"` (y = 3.986 mm, slope y′ = −35.46 µrad) to machine precision, while `"exact"` gives y′ = −35.84 µrad and `"ideal"` gives y′ = 0. The same fallback occurs in helical mode.

    The script tracks six identical electrons off axis through an eight-period planar `LSRMDLTR` with the three documented `FIELD_EXPANSION` values (`"ideal"`, `"leading terms"`, `"exact"`), validating each against an independent DOP853 Lorentz integration of the manual's field formulas. It then passes unrecognized strings (`"exakt"` and `"unknown"`, plus `"exakt"` in helical mode), expecting a nonzero exit status, and compares any zero-exit trajectory with `"leading terms"`. An unrecognized `METHOD` string is run as a control to confirm that invalid string options are rejected elsewhere in `motion`.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import RunFailure, modes, particles, run, verdict
    from scipy.integrate import solve_ivp

    # SDDS constants.h
    C_MKS = 299792458.0
    E_MKS = 1.60217733e-19
    ME_MKS = 9.1093897e-31

    P0 = 6000.0  # reference momentum, units of m_e c
    LENGTH = 0.8  # m
    PERIODS = 8
    BU = 1.5  # T
    N_STEPS = 6400
    Y0 = 4.0e-3  # m, off-axis vertical start so ideal, leading-terms, and exact fields separate
    X0_HEL = 4.0e-3  # m, off-axis horizontal start for helical check
    COPIES = 6

    KU = 2.0 * math.pi * PERIODS / LENGTH
    B_SCALE = E_MKS * BU / (ME_MKS * C_MKS)  # e*B0/(m*c), 1/m
    GAMMA0 = math.hypot(P0, 1.0)
    ODE_Y_TOL = 2.0e-9  # m, RK4 fixed-step vs DOP853 continuum integration
    ODE_YP_TOL = 2.0e-9  # rad
    IDENTICAL_TOL = 1.0e-15


    def planar_field(model: str, y: float, z: float) -> tuple[float, float]:
        """(By, Bz) in units of e*B/(m*c) for the three documented planar LSRMDLTR field models."""
        kuy = KU * y
        kuz = KU * z
        if model == "ideal":
            return B_SCALE * math.cos(kuz), 0.0
        if model == "exact":
            return B_SCALE * math.cos(kuz) * math.cosh(kuy), -B_SCALE * math.sin(kuz) * math.sinh(kuy)
        if model == "leading terms":
            return B_SCALE * math.cos(kuz) * (1.0 + 0.5 * kuy * kuy), -B_SCALE * math.sin(kuz) * kuy
        raise ValueError(model)


    def ode_planar(model: str) -> tuple[float, float]:
        """Independent DOP853 Lorentz integration of (x, y, z, Px, Py, Pz) vs c*t to z = LENGTH.

        Matches motion.cc: d(x,y,z)/d(ct) = P/gamma, dP/d(ct) = -(P x (eB/mc))/gamma for an electron
        (charge -e, so Lorentz force is -e*(v x B)).
        """

        def rhs(_ct: float, state: np.ndarray) -> list[float]:
            _x, y, z, px, py, pz = state
            gam = math.sqrt(1.0 + px * px + py * py + pz * pz)
            by, bz = planar_field(model, y, z)
            return [
                px / gam,
                py / gam,
                pz / gam,
                -(py * bz - pz * by) / gam,
                -(pz * 0.0 - px * bz) / gam,
                -(px * by - py * 0.0) / gam,
            ]

        def stop_z(_ct: float, state: np.ndarray) -> float:
            return float(state[2] - LENGTH)

        stop_z.terminal = True  # ty: ignore[unresolved-attribute]
        stop_z.direction = 1  # ty: ignore[unresolved-attribute]
        sol = solve_ivp(
            rhs,
            (0.0, 1.5 * LENGTH * GAMMA0 / P0),
            [0.0, Y0, 0.0, 0.0, 0.0, P0],
            method="DOP853",
            events=stop_z,
            max_step=LENGTH / 400.0,
            rtol=1e-13,
            atol=1e-15,
        )
        if not sol.success or len(sol.y_events[0]) == 0:
            sys.exit(f"ODE integration failed for planar {model}")
        xf = sol.y_events[0][0]
        return float(xf[1]), float(xf[4] / xf[5])


    def run_lsrmdltr(
        mode: str,
        field_expansion: str,
        *,
        helical: int = 0,
        method: str = "non-adaptive runge-kutta",
    ) -> tuple[int, dict[str, np.ndarray] | None, str]:
        """Run one LSRMDLTR case; returns (exit_status, particles_or_None, log)."""
        lattice = (
            f"M: LSRMDLTR,L={LENGTH!r},PERIODS={PERIODS},BU={BU!r},N_STEPS={N_STEPS},"
            f'METHOD="{method}",ACCURACY=1e-9,FIELD_EXPANSION="{field_expansion}",HELICAL={helical},'
            "LASER_WAVELENGTH=2e-6,LASER_PEAK_POWER=0,"
            "POLE_FACTOR1=1,POLE_FACTOR2=1,POLE_FACTOR3=1,SYNCH_RAD=0,ISR=0\n"
            "BL: LINE=(M)\n"
        )
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            "&change_particle name=electron &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},output=out.sdds &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        beam = {
            "x": np.full(COPIES, X0_HEL if helical else 0.0),
            "xp": np.zeros(COPIES),
            "y": np.full(COPIES, Y0),
            "yp": np.zeros(COPIES),
            "t": np.zeros(COPIES),
            "p": np.full(COPIES, P0),
            "particleID": np.arange(1, COPIES + 1, dtype=np.int32),
        }
        try:
            res = run({"lattice.lte": lattice, "run.ele": commands}, mode, {"beam.sdds": beam})
        except RunFailure as err:
            return err.status, None, err.log
        out = particles(res["out.sdds"])
        if len(out["p"]) != COPIES:
            sys.exit(f"{mode} FIELD_EXPANSION={field_expansion!r}: particles were lost")
        return 0, out, res["log"]


    def main() -> None:
        ode_ref = {m: ode_planar(m) for m in ("ideal", "leading terms", "exact")}
        defect = False
        for mode in modes():
            valid_planar: dict[str, tuple[float, float]] = {}
            for fe in ("ideal", "leading terms", "exact"):
                rc, out, _ = run_lsrmdltr(mode, fe)
                if rc != 0 or out is None:
                    sys.exit(f"{mode}: valid FIELD_EXPANSION={fe!r} exited with status {rc}")
                y_obs, yp_obs = float(out["y"][0]), float(out["yp"][0])
                y_exp, yp_exp = ode_ref[fe]
                if abs(y_obs - y_exp) > ODE_Y_TOL or abs(yp_obs - yp_exp) > ODE_YP_TOL:
                    sys.exit(
                        f"{mode} control FIELD_EXPANSION={fe!r} disagrees with ODE: "
                        f"obs=({y_obs!r}, {yp_obs!r}) exp=({y_exp!r}, {yp_exp!r})"
                    )
                valid_planar[fe] = (y_obs, yp_obs)
                print(
                    f"{mode} control planar FIELD_EXPANSION={fe!r}: "
                    f"observed y={y_obs:.12e} m, yp={yp_obs:.12e}; "
                    f"ODE expected y={y_exp:.12e} m, yp={yp_exp:.12e}"
                )

            # Control: invalid METHOD is rejected by select_integrator (nonzero exit status).
            rc_m, _, _ = run_lsrmdltr(mode, "exact", method="unknown")
            if rc_m == 0:
                sys.exit(f"{mode}: control METHOD='unknown' unexpectedly exited with status 0")
            print(
                f"{mode} control invalid METHOD='unknown': observed exit={rc_m}, expected nonzero exit"
            )

            # Planar unrecognized FIELD_EXPANSION values.
            y_lead, yp_lead = valid_planar["leading terms"]
            y_exact, yp_exact = valid_planar["exact"]
            for bad in ("exakt", "unknown"):
                rc, out, log = run_lsrmdltr(mode, bad)
                if rc != 0 or out is None:
                    print(
                        f"{mode} planar FIELD_EXPANSION={bad!r}: observed exit={rc} "
                        "(rejected as expected)"
                    )
                    continue
                y_obs, yp_obs = float(out["y"][0]), float(out["yp"][0])
                diff_lead = max(abs(y_obs - y_lead), abs(yp_obs - yp_lead))
                diff_exact = max(abs(y_obs - y_exact), abs(yp_obs - yp_exact))
                has_msg = "field expansion for LSRMDLTR" in log
                print(
                    f"{mode} planar FIELD_EXPANSION={bad!r}: observed exit=0 (msg={has_msg}), "
                    f"y={y_obs:.12e} m, yp={yp_obs:.12e} (diff vs 'leading terms'={diff_lead:.3e}, "
                    f"vs 'exact'={diff_exact:.3e}); expected nonzero exit"
                )
                if diff_lead <= IDENTICAL_TOL and diff_exact > 1e-7:
                    defect = True
                else:
                    sys.exit(
                        f"{mode} planar FIELD_EXPANSION={bad!r}: exited 0 without matching 'leading terms'"
                    )

            # Helical unrecognized FIELD_EXPANSION check.
            rc_hl, out_hl, _ = run_lsrmdltr(mode, "leading terms", helical=1)
            rc_he, out_he, _ = run_lsrmdltr(mode, "exact", helical=1)
            if rc_hl != 0 or out_hl is None or rc_he != 0 or out_he is None:
                sys.exit(f"{mode}: helical valid controls failed")
            rc_hb, out_hb, _ = run_lsrmdltr(mode, "exakt", helical=1)
            if rc_hb != 0 or out_hb is None:
                print(
                    f"{mode} helical FIELD_EXPANSION='exakt': observed exit={rc_hb} "
                    "(rejected as expected)"
                )
            else:
                diff_hl = max(
                    abs(float(out_hb["x"][0]) - float(out_hl["x"][0])),
                    abs(float(out_hb["y"][0]) - float(out_hl["y"][0])),
                    abs(float(out_hb["xp"][0]) - float(out_hl["xp"][0])),
                    abs(float(out_hb["yp"][0]) - float(out_hl["yp"][0])),
                )
                diff_he = max(
                    abs(float(out_hb["yp"][0]) - float(out_he["yp"][0])),
                    abs(float(out_hb["xp"][0]) - float(out_he["xp"][0])),
                )
                print(
                    f"{mode} helical FIELD_EXPANSION='exakt': observed exit=0, "
                    f"diff vs 'leading terms'={diff_hl:.3e}, vs 'exact'={diff_he:.3e}; "
                    "expected nonzero exit"
                )
                if diff_hl <= IDENTICAL_TOL and diff_he > 1e-7:
                    defect = True
                else:
                    sys.exit(f"{mode} helical FIELD_EXPANSION='exakt': unexpected zero-exit result")

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, double, serial and 3-rank Pelegant |

