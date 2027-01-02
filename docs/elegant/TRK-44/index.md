---
title: "TRK-44: RFCA with Q ramps its voltage as the square root of a stored-energy fill, not as a resonant fill"
hide:
  - toc
---

# TRK-44 — RFCA with Q ramps its voltage as the square root of a stored-energy fill, not as a resonant fill

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Source | [`trackRfCavityWithWakes`, simple_rfca.c:991](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L991)<br>[simple_rfca.c:1274](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1274)<br>[1278](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1278)<br>[1416](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1416)<br>[simple_rfca.c:1564](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1564)<br>[simple_rfca.c:1602](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1602)<br>[1606](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1606)<br>[`modulated_rf_cavity`, mod_rfca.c:310](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mod_rfca.c#L310)<br>[track_data.c:2357](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2357)<br>[parameter table, track_data.c:603](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L603)<br>[track_data.c:2726](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2726) |

An RFCA with nonzero Q, described as a cavity that charges up to its voltage from zero, ramps the voltage as VOLT·√(1 − e^(−ωt/Q)), with ω the angular RF frequency and t the time since the reference time. The envelope equation of a resonant mode driven at its frequency from rest gives VOLT·(1 − e^(−ωt/2Q)); the square-root law rises with infinite initial slope and stays above it. For a 350 MHz, 200 kV cavity with Q = 3500, the kick after 100 RF periods (285.7 ns) is 81.07 kV instead of 17.17 kV, 4.722 times too large, and 153.9 kV instead of 72.32 kV after 1.429 µs. Both laws reach VOLT in steady state.

Run `python TRK-44.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-44.py"

    [Download TRK-44.py](TRK-44.py)

    ```python
    """TRK-44: RFCA with Q ramps its voltage as the square root of a stored-energy fill, not as a resonant fill

    An RFCA with nonzero Q, described as a cavity that charges up to its voltage from zero, ramps the
    voltage as VOLT·√(1 − e^(−ωt/Q)), with ω the angular RF frequency and t the time since the reference
    time. The envelope equation of a resonant mode driven at its frequency from rest gives VOLT·(1 −
    e^(−ωt/2Q)); the square-root law rises with infinite initial slope and stays above it. For a 350
    MHz, 200 kV cavity with Q = 3500, the kick after 100 RF periods (285.7 ns) is 81.07 kV instead of
    17.17 kV, 4.722 times too large, and 153.9 kV instead of 72.32 kV after 1.429 µs. Both laws reach
    VOLT in steady state.

    The script sends electrons of p = 300 mₑc through a 350 MHz, 200 kV RFCA with Q = 3500 and
    T_REFERENCE = 0, timed to reach the kick at whole RF periods (0 to 2000) after the fill starts, both
    as a zero-length cavity (kick method) and as a 0.2 m cavity with N_KICKS = 0 (matrix method). It
    compares the energy gain with the voltage envelope of a resonantly driven cavity filling from rest
    and prints Elegant's square-root law beside it. The same cavity with Q = 0 is the control.
    """

    import numpy as np
    from _elegant import modes, particles, run, verdict

    # SDDS constants.h, as Elegant uses them.
    C, ME_MEV = 299792458.0, 0.51099906
    FREQ, VOLT, Q = 350e6, 200000.0, 3500.0  # Hz, V
    P0 = 300.0  # m_e c
    PERIODS = np.array([0, 1, 25, 100, 500, 2000])  # elapsed RF periods at the kick
    OMEGA = 2 * np.pi * FREQ
    TOL = 1e-3  # eV; Elegant's own law is matched to 1e-7 eV


    def gains(mode, length, q):
        """Energy gains in eV of particles reaching the kick at whole RF periods after t = 0.

        With T_REFERENCE = 0 the fill starts at t = 0 and the carrier phase is omega t + PHASE. The
        zero-length cavity kicks at the entrance; the matrix method kicks at the cavity center, reached
        L/(2 beta c) after the entrance, so the entrance times are shifted back by that flight time.
        """
        beta = P0 / np.hypot(P0, 1)
        t_kick = PERIODS / FREQ
        lattice = (
            f"R: RFCA,L={length!r},VOLT={VOLT!r},FREQ={FREQ!r},Q={q!r},PHASE=90,N_KICKS=0,"
            "T_REFERENCE=0,CHANGE_P0=0,END1_FOCUS=0,END2_FOCUS=0\n"
            "BL: LINE=(R)\n"
        )
        commands = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0!r}, "
            "output=out.sdds, default_order=1 &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        beam = {
            "t": t_kick - length / (2 * beta * C),
            "p": np.full(len(PERIODS), P0),
            "particleID": np.arange(1, len(PERIODS) + 1),
        }
        out = particles(
            run({"lattice.lte": lattice, "run.ele": commands}, mode, {"beam.sdds": beam})["out.sdds"]
        )
        if len(out["p"]) != len(PERIODS):
            raise SystemExit(f"{mode}: particles were lost")
        return (np.hypot(out["p"], 1) - np.hypot(P0, 1)) * ME_MEV * 1e6, t_kick


    defect = False
    for mode in modes():
        for label, length in (
            ("zero-length (kick method)", 0.0),
            ("L=0.2 m, N_KICKS=0 (matrix method)", 0.2),
        ):
            observed, t = gains(mode, length, Q)
            # A resonant mode driven at its frequency by a constant coherent drive has the envelope
            # equation dA/dt + A omega/(2Q) = omega V/(2Q) with A(0) = 0, so A = V (1 - exp(-omega t/(2Q))):
            # the voltage fills with time constant 2Q/omega (the stored energy decays with Q/omega).
            expected = VOLT * (1 - np.exp(-OMEGA * t / (2 * Q)))
            # Elegant's law: tau = Q/omega and V sqrt(1 - exp(-t/tau)), the square root of an
            # energy that relaxes with tau. Its matrix method takes the fill time at the entrance
            # although T_REFERENCE refers to the center, so its clock is late by L/(2 beta c).
            lag = length / (2 * C * P0 / np.hypot(P0, 1))
            elegant_law = VOLT * np.sqrt(1 - np.exp(-OMEGA * np.maximum(t - lag, 0) / Q))
            if np.max(np.abs(observed - expected)) > TOL and np.max(np.abs(observed - elegant_law)) > TOL:
                raise SystemExit(
                    f"{mode} {label}: the gain does not follow V sqrt(1 - exp(-omega t/Q))"
                )
            for n, obs, exp_, law in zip(PERIODS, observed, expected, elegant_law, strict=True):
                ratio = f"ratio {obs / exp_:.6f}" if exp_ else "ratio -"
                print(
                    f"{mode} {label}, {n} periods ({n / FREQ * 1e9:.4f} ns): observed={obs:.6f} eV "
                    f"expected={exp_:.6f} eV ({ratio}); square-root law {law:.6f} eV"
                )
                defect |= abs(obs - exp_) > TOL
            control, _ = gains(mode, length, 0.0)
            print(
                f"{mode} {label}, Q=0 (control): gains {np.array2string(control, precision=6)} eV, expected {VOLT:.6f}"
            )
            if np.max(np.abs(control - VOLT)) > TOL:
                raise SystemExit(f"{mode} {label}: control fails: Q=0 does not give VOLT at every time")
    print(f"comparison: tolerance {TOL:g} eV")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |
| Confirmed<br><small class="bb-scope">zero-length cavity (kick method)</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |

