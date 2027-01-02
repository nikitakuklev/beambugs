---
title: "TRK-110: Exact correctors ignore STEERING_MULTIPOLE_FACTOR unless RANDOM_MULTIPOLES is given"
hide:
  - toc
---

# TRK-110 — Exact correctors ignore STEERING_MULTIPOLE_FACTOR unless RANDOM_MULTIPOLES is given

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`readErrorMultipoleData`, src/multipole.c:267–283](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L267-L283)<br>[`T_EHCOR`, src/exactCorrector.c:111–130](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/exactCorrector.c#L111-L130)<br>[`T_EVCOR`, src/exactCorrector.c:142–161](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/exactCorrector.c#L142-L161)<br>[`T_EHVCOR`, src/exactCorrector.c:174–193](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/exactCorrector.c#L174-L193)<br>[`computeTotalSteeringMultipoleErrors`, src/exactCorrector.c:309–329](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/exactCorrector.c#L309-L329)<br>[`applySteeringMultipoleKicks`, src/exactCorrector.c:32–80](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/exactCorrector.c#L32-L80)<br>[`EHCOR`, src/track_data.c:3565](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3565)<br>[`EVCOR`, src/track_data.c:3586](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3586)<br>[`EHVCOR`, src/track_data.c:3609](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3609) |

For `EHKICK`, `EVKICK` and `EKICKER` with a `STEERING_MULTIPOLES` file and no `RANDOM_MULTIPOLES` file, `STEERING_MULTIPOLE_FACTOR` has no effect and the systematic steering multipoles are always applied with factor 1. The element parameters define `STEERING_MULTIPOLE_FACTOR` as the multiplier for steering multipoles, and the factor is applied only inside the helper routine invoked when `RANDOM_MULTIPOLES` is also set. For zero-length correctors with deflection 1.000 mrad and an order-2 steering harmonic of strength 0.1500 at reference radius R = 10.00 mm, an electron at offset R exits with slope 1.150 mrad for `STEERING_MULTIPOLE_FACTOR` = 0, 1 and 2.5, compared with the analytic split-kick slopes 1.000, 1.150 and 1.375 mrad. Supplying an all-zero `RANDOM_MULTIPOLES` file restores all three values.

Run `python TRK-110.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-110.py"

    [Download TRK-110.py](TRK-110.py)

    ```python
    """TRK-110: Exact correctors ignore STEERING_MULTIPOLE_FACTOR unless RANDOM_MULTIPOLES is given

    For `EHKICK`, `EVKICK` and `EKICKER` with a `STEERING_MULTIPOLES` file and no `RANDOM_MULTIPOLES`
    file, `STEERING_MULTIPOLE_FACTOR` has no effect and the systematic steering multipoles are always
    applied with factor 1. The element parameters define `STEERING_MULTIPOLE_FACTOR` as the multiplier
    for steering multipoles, and the factor is applied only inside the helper routine invoked when
    `RANDOM_MULTIPOLES` is also set. For zero-length correctors with deflection 1.000 mrad and an
    order-2 steering harmonic of strength 0.1500 at reference radius R = 10.00 mm, an electron at
    offset R exits with slope 1.150 mrad for `STEERING_MULTIPOLE_FACTOR` = 0, 1 and 2.5, compared with
    the analytic split-kick slopes 1.000, 1.150 and 1.375 mrad. Supplying an all-zero
    `RANDOM_MULTIPOLES` file restores all three values.

    The script tracks electrons at transverse offset equal to the reference radius R = 10 mm through
    zero-length `EHKICK`, `EVKICK` and `EKICKER` elements (kick 1 mrad) with a sextupole (`order = 2`,
    `normal = 0.15`) `STEERING_MULTIPOLES` file and `STEERING_MULTIPOLE_FACTOR` set to 0, 1 and 2.5.
    It compares the exit slopes with and without an all-zero `RANDOM_MULTIPOLES` file against the
    analytic split-kick formula.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 2000.0  # reference momentum (m_e c)
    THETA0 = 1.0e-3  # rad
    R_REF = 0.01  # m
    A2 = 0.15  # order-2 (sextupole) normal steering multipole fraction at R_REF
    FACTORS = (0.0, 1.0, 2.5)
    COPIES = 6
    ATOL = 1e-12


    def steering_file() -> str:
        return (
            "SDDS1\n"
            "&parameter name=referenceRadius, units=m, type=double &end\n"
            "&column name=order, type=long &end\n"
            "&column name=normal, type=double &end\n"
            "&data mode=ascii &end\n"
            f"{R_REF!r}\n"
            "1\n"
            f"2 {A2!r}\n"
        )


    def zero_random_file() -> str:
        return (
            "SDDS1\n"
            "&parameter name=referenceRadius, units=m, type=double &end\n"
            "&column name=order, type=long &end\n"
            "&column name=normal, type=double &end\n"
            "&column name=skew, type=double &end\n"
            "&data mode=ascii &end\n"
            f"{R_REF!r}\n"
            "1\n"
            "2 0.0 0.0\n"
        )


    def expected_exit_slope(factor: float) -> float:
        """Analytic exit slope for L=0 split steering multipole (order=2, x_rot=R_REF, y_rot=0).

        readErrorMultipoleData sets KnL = -a2 * 2! / R^2. Each half-kick applies
        dqx = -(KnL * theta0/2) / 2! * R^2 = +(factor * a2 * theta0) / 2 before and after the
        zero-length dipole angle kick tan(theta0 + atan(xp)).
        """
        half_dq = 0.5 * factor * A2 * THETA0
        q1 = half_dq
        s1 = q1 / math.sqrt(1.0 - q1 * q1)
        s2 = math.tan(THETA0 + math.atan(s1))
        q2 = s2 / math.sqrt(1.0 + s2 * s2)
        q3 = q2 + half_dq
        return q3 / math.sqrt(1.0 - q3 * q3)


    def track_case(
        elem_type: str,
        kick_spec: str,
        slope_col: str,
        beam: dict[str, np.ndarray],
        factor: float,
        with_random: bool,
        mode: str,
    ) -> np.ndarray:
        rand_opt = ',RANDOM_MULTIPOLES="zero_ran.sdds"' if with_random else ""
        lattice = (
            f'E: {elem_type},L=0,{kick_spec},STEERING_MULTIPOLES="steer.sdds",'
            f"STEERING_MULTIPOLE_FACTOR={factor!r}{rand_opt}\n"
            "BL: LINE=(E)\n"
        )
        commands = (
            "&change_particle name=electron &end\n"
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0!r}, "
            "output=out.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        files = {
            "lattice.lte": lattice,
            "run.ele": commands,
            "steer.sdds": steering_file(),
            "zero_ran.sdds": zero_random_file(),
        }
        out = particles(run(files, mode, {"beam.sdds": beam})["out.sdds"])
        if len(out["p"]) != COPIES:
            sys.exit(f"{mode} {elem_type} factor={factor}: lost particles")
        return out[slope_col]


    BEAM_X = {"x": np.full(COPIES, R_REF), "p": np.full(COPIES, P0)}
    BEAM_Y = {"y": np.full(COPIES, R_REF), "p": np.full(COPIES, P0)}
    ELEMENTS = (
        ("EHKICK", f"KICK={THETA0!r}", "xp", BEAM_X),
        ("EVKICK", f"KICK={THETA0!r}", "yp", BEAM_Y),
        ("EKICKER", f"HKICK={THETA0!r},VKICK=0", "xp", BEAM_X),
    )

    EXP_BY_FACTOR = {f: expected_exit_slope(f) for f in FACTORS}
    print(
        "analytic exit slopes: "
        + ", ".join(f"factor={f:g} -> {EXP_BY_FACTOR[f]:.9e}" for f in FACTORS)
    )

    defect = False
    for mode in modes():
        for elem_type, kick_spec, slope_col, beam in ELEMENTS:
            # Control: with an all-zero RANDOM_MULTIPOLES file, all three factors match analytic.
            ctrl_vals = []
            for f in FACTORS:
                vals = track_case(elem_type, kick_spec, slope_col, beam, f, True, mode)
                ctrl_vals.append(float(vals[0]))
                if not np.allclose(vals, EXP_BY_FACTOR[f], rtol=0, atol=ATOL):
                    sys.exit(
                        f"{mode} {elem_type} control (with zero RANDOM_MULTIPOLES) "
                        f"factor={f}: got {vals[0]:.9e}, expected {EXP_BY_FACTOR[f]:.9e}"
                    )
            print(
                f"{mode} {elem_type} control (zero RANDOM_MULTIPOLES): "
                f"observed={[f'{v:.6e}' for v in ctrl_vals]} "
                f"expected={[f'{EXP_BY_FACTOR[f]:.6e}' for f in FACTORS]}"
            )

            # Defect: without RANDOM_MULTIPOLES, factor=0 and factor=2.5 stay at the factor=1 value.
            obs_vals = []
            for f in FACTORS:
                vals = track_case(elem_type, kick_spec, slope_col, beam, f, False, mode)
                obs_vals.append(float(vals[0]))
                if f == 1.0:
                    if not np.allclose(vals, EXP_BY_FACTOR[1.0], rtol=0, atol=ATOL):
                        sys.exit(f"{mode} {elem_type} factor=1 without random file failed.")
                elif not np.allclose(vals, EXP_BY_FACTOR[f], rtol=0, atol=ATOL):
                    if not np.allclose(vals, EXP_BY_FACTOR[1.0], rtol=0, atol=ATOL):
                        sys.exit(
                            f"{mode} {elem_type} factor={f} without random file gave {vals[0]:.9e}, "
                            "matching neither expected nor factor=1."
                        )
                    defect = True
            print(
                f"{mode} {elem_type} without RANDOM_MULTIPOLES: "
                f"observed={[f'{v:.6e}' for v in obs_vals]} "
                f"expected={[f'{EXP_BY_FACTOR[f]:.6e}' for f in FACTORS]}"
            )

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

