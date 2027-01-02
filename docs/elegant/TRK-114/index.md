---
title: "TRK-114: LSRMDLTR SYNCH_RAD has no effect outside the non-adaptive Runge-Kutta integrator"
hide:
  - toc
---

# TRK-114 — LSRMDLTR SYNCH_RAD has no effect outside the non-adaptive Runge-Kutta integrator

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`stochasticEffects` setup, src/motion.cc:227](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/motion.cc#L227)<br>[`set_up_stochastic_effects`, src/motion.cc:939–947](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/motion.cc#L939-L947)<br>[`stochastic_laserModulator`, src/motion.cc:2487–2492](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/motion.cc#L2487-L2492)<br>[integrator dispatch, src/motion.cc:285–300](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/motion.cc#L285-L300)<br>[`setupLaserModulator` ISR guard, src/motion.cc:510–511](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/motion.cc#L510-L511)<br>[`select_integrator`, src/motion.cc:1783–1802](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/motion.cc#L1783-L1802)<br>[`LSRMDLTR` parameters, src/track_data.c:3313–3331](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3313-L3331) |

In an `LSRMDLTR` element with `SYNCH_RAD=1` and `ISR=0`, Elegant silently drops classical synchrotron radiation for every integration `METHOD` other than `"non-adaptive runge-kutta"`. In `motion()`, the `stochasticEffects` callback that applies both `SYNCH_RAD` and `ISR` is passed only to `rk_odeint3_na` and omitted from the modified midpoint, Bulirsch–Stoer, and adaptive Runge–Kutta integrators, while `setupLaserModulator` rejects those integrators only when `ISR=1`. For a 6000 mₑc electron on axis in a 0.8000 m, eight-period, 1.500 T uniform-pole planar undulator, classical Liénard radiation removes 2.095×10⁻² mₑc (`"non-adaptive runge-kutta"` gives 2.094×10⁻² mₑc), whereas `"modified midpoint"`, `"bulirsch-stoer"`, and `"runge-kutta"` all exit with status 0 and momentum change below 10⁻⁸ mₑc.

Run `python TRK-114.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-114.py"

    [Download TRK-114.py](TRK-114.py)

    ```python
    """TRK-114: LSRMDLTR SYNCH_RAD has no effect outside the non-adaptive Runge-Kutta integrator

    In an `LSRMDLTR` element with `SYNCH_RAD=1` and `ISR=0`, Elegant silently drops classical synchrotron radiation for every integration `METHOD` other than `"non-adaptive runge-kutta"`. In `motion()`, the `stochasticEffects` callback that applies both `SYNCH_RAD` and `ISR` is passed only to `rk_odeint3_na` and omitted from the modified midpoint, Bulirsch–Stoer, and adaptive Runge–Kutta integrators, while `setupLaserModulator` rejects those integrators only when `ISR=1`. For a 6000 mₑc electron on axis in a 0.8000 m, eight-period, 1.500 T uniform-pole planar undulator, classical Liénard radiation removes 2.095×10⁻² mₑc (`"non-adaptive runge-kutta"` gives 2.094×10⁻² mₑc), whereas `"modified midpoint"`, `"bulirsch-stoer"`, and `"runge-kutta"` all exit with status 0 and momentum change below 10⁻⁸ mₑc.

    The script tracks six identical electrons on axis through a uniform-pole eight-period planar `LSRMDLTR` with `SYNCH_RAD=1` and `ISR=0` using all four supported integrators: `"non-adaptive runge-kutta"` (control), `"modified midpoint"`, `"bulirsch-stoer"`, and `"runge-kutta"`. It compares every observed momentum loss against the analytic classical Liénard radiation integral along the planar undulator orbit (and verifies zero loss with `SYNCH_RAD=0`). A control with `ISR=1` and `"modified midpoint"` confirms that `setupLaserModulator` aborts for quantum excitation outside non-adaptive Runge–Kutta.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import RunFailure, modes, particles, run, verdict
    from scipy.integrate import quad

    # SDDS constants.h
    C_MKS = 299792458.0
    E_MKS = 1.60217733e-19
    ME_MKS = 9.1093897e-31
    RE_MKS = 2.81794092e-15

    P0 = 6000.0  # reference and initial particle momentum, units of m_e c
    LENGTH = 0.8  # m
    PERIODS = 8
    BU = 1.5  # T
    N_STEPS = 3200
    COPIES = 6

    KU = 2.0 * math.pi * PERIODS / LENGTH
    B_SCALE = E_MKS * BU / (ME_MKS * C_MKS)  # e*B0/(m*c), 1/m
    GAMMA0 = math.hypot(P0, 1.0)
    AMPLITUDE = B_SCALE / KU  # peak transverse canonical momentum P_x in units of m_e c

    CONTROL_RTOL = 2.0e-3  # RK4 fixed-step (drops final partial step) vs continuum integral
    ZERO_LOSS_FRAC = 1.0e-5  # fraction of expected loss considered silent no-op


    def analytic_classical_loss() -> float:
        """First-order classical Liénard momentum loss along the radiation-free planar orbit.

        For purely magnetic force B_y(z) = B0 cos(ku z), P_x(z) = A sin(ku z) with A = e*B0/(m*c*ku),
        so dp/dz = -(2*r_e/3) * gamma^2 * (e*B_y/(m*c))^2 * (p / P_z) with P_z = sqrt(p^2 - P_x^2).
        """
        integral = quad(
            lambda z: math.cos(KU * z) ** 2 / math.sqrt(1.0 - (AMPLITUDE / P0 * math.sin(KU * z)) ** 2),
            0.0,
            LENGTH,
            epsabs=1e-14,
            epsrel=1e-14,
            limit=200,
        )[0]
        return (2.0 * RE_MKS / 3.0) * (1.0 + P0 * P0) * B_SCALE**2 * integral


    def run_lsrmdltr(
        mode: str,
        method: str,
        *,
        synch_rad: int,
        isr: int = 0,
        accuracy: float = 1e-9,
    ) -> tuple[int, float | None, str]:
        """Run one LSRMDLTR case; returns (exit_status, mean_momentum_loss_or_None, log)."""
        lattice = (
            f"M: LSRMDLTR,L={LENGTH!r},PERIODS={PERIODS},BU={BU!r},N_STEPS={N_STEPS},"
            f'METHOD="{method}",ACCURACY={accuracy!r},FIELD_EXPANSION="exact",'
            "LASER_WAVELENGTH=2e-6,LASER_PEAK_POWER=0,"
            "POLE_FACTOR1=1,POLE_FACTOR2=1,POLE_FACTOR3=1,"
            f"SYNCH_RAD={synch_rad},ISR={isr}\n"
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
            "x": np.zeros(COPIES),
            "xp": np.zeros(COPIES),
            "y": np.zeros(COPIES),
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
            sys.exit(f"{mode} METHOD={method!r}: particles were lost ({len(out['p'])}/{COPIES})")
        return 0, float(P0 - out["p"][0]), res["log"]


    def main() -> None:
        expected = analytic_classical_loss()
        print(f"analytic classical loss (Lienard integral): {expected:.12e} m_e c")

        defect = False
        for mode in modes():
            # Control 1: default non-adaptive Runge-Kutta with SYNCH_RAD=1 and SYNCH_RAD=0.
            rc_on, loss_on, _ = run_lsrmdltr(
                mode, "non-adaptive runge-kutta", synch_rad=1, accuracy=1e-9
            )
            rc_off, loss_off, _ = run_lsrmdltr(
                mode, "non-adaptive runge-kutta", synch_rad=0, accuracy=1e-9
            )
            if rc_on != 0 or loss_on is None or rc_off != 0 or loss_off is None:
                sys.exit(f"{mode}: non-adaptive runge-kutta control failed")
            if abs(loss_on - expected) > CONTROL_RTOL * expected or abs(loss_off) > 1e-8:
                sys.exit(
                    f"{mode}: non-adaptive runge-kutta control failed: "
                    f"rad_on={loss_on!r} (expected {expected!r}), rad_off={loss_off!r}"
                )
            print(
                f"{mode} control METHOD='non-adaptive runge-kutta' SYNCH_RAD=1: "
                f"observed loss={loss_on:.12e} m_e c, expected={expected:.12e} m_e c "
                f"(SYNCH_RAD=0 loss={loss_off:.3e})"
            )

            # Control 2: ISR=1 with a non-default integrator is rejected by setupLaserModulator.
            rc_isr, _, log_isr = run_lsrmdltr(
                mode, "modified midpoint", synch_rad=1, isr=1, accuracy=1e-9
            )
            if rc_isr == 0 or "non-adaptive runge-kutta" not in log_isr:
                sys.exit(f"{mode}: ISR=1 control did not reject 'modified midpoint' as expected")
            print(
                f"{mode} control METHOD='modified midpoint' ISR=1: "
                f"observed exit={rc_isr} (rejected as expected)"
            )

            # Defect checks: all three non-default integrators with SYNCH_RAD=1, ISR=0.
            for method, acc in (
                ("modified midpoint", 1e-9),
                ("bulirsch-stoer", 1e-6),
                ("runge-kutta", 1e-6),
            ):
                rc, loss, _ = run_lsrmdltr(mode, method, synch_rad=1, isr=0, accuracy=acc)
                if rc != 0 or loss is None:
                    print(
                        f"{mode} METHOD={method!r} SYNCH_RAD=1: observed exit={rc} "
                        "(rejected as expected)"
                    )
                    continue
                print(
                    f"{mode} METHOD={method!r} SYNCH_RAD=1: observed loss={loss:.12e} m_e c, "
                    f"expected={expected:.12e} m_e c (or nonzero exit)"
                )
                if abs(loss) < ZERO_LOSS_FRAC * expected:
                    defect = True
                elif abs(loss - expected) > 0.05 * expected:
                    sys.exit(
                        f"{mode} METHOD={method!r}: unexpected loss {loss!r} (expected {expected!r})"
                    )

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, double, serial |
| Confirmed<br><small class="bb-scope">modified midpoint and Bulirsch-Stoer integrators</small> | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, double, serial |
| Confirmed<br><small class="bb-scope">modified midpoint, Bulirsch-Stoer and adaptive Runge-Kutta integrators in serial and 3-rank Pelegant</small> | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, double, serial and 3-rank Pelegant |

