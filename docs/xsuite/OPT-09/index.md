---
title: "OPT-09: Sliced decelerating cavities are counted as synchrotron-radiation loss"
hide:
  - toc
---

# OPT-09 — Sliced decelerating cavities are counted as synchrotron-radiation loss

| | |
|---|---|
| Code | [Xsuite](../index.md) · Optics and matching |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-10-26 on xtrack release [v0.118.2](https://github.com/xsuite/xtrack/tree/v0.118.2) (`ad5e808`) |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with xtrack release [v0.122.0](https://github.com/xsuite/xtrack/tree/v0.122.0) (`0f32421`) (head build) |
| Issue | [[gh:https://github.com/xsuite/xsuite/issues/1019]] |
| Pull request | [[gh:https://github.com/xsuite/xtrack/pull/964]], fix |
| Source | [`_get_eneloss_and_damping_rates`, radiation.py:21–32](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/twiss/radiation.py#L21-L32)<br>[`radiation_analysis=True` output](https://github.com/xsuite/xtrack/blob/ad5e808cdc5b9a881eac2f41e32a0b7d11cc7028/xtrack/twiss/twiss.py#L354-L362) |

With `radiation_analysis=True`, Twiss counts the kicks of decelerating `ThinSliceCavity` elements as synchrotron-radiation energy loss, whereas it excludes the equivalent unsliced `Cavity`. Monitoring energy changes element by element isolates the bend's radiation and shows that slicing leaves it unchanged. In a 3 GeV/c electron ring with a 1 m, 0.01 rad bend and a 10 kV decelerating cavity, slicing each cavity into one Teapot slice changes the reported `energy_loss` from 114.0 eV to 10.11 keV, adding the full 10.00 keV RF deceleration. Accelerating kicks and zero-deceleration controls show no excess.

Run `python OPT-09.py` with [_common.py](../helpers/_common.py) in the same directory.

??? example "Reproducer: OPT-09.py"

    [Download OPT-09.py](OPT-09.py)

    ```python
    """OPT-09: Sliced decelerating cavities are counted as synchrotron-radiation loss

    With `radiation_analysis=True`, Twiss counts the kicks of decelerating `ThinSliceCavity` elements as
    synchrotron-radiation energy loss, whereas it excludes the equivalent unsliced `Cavity`. Monitoring
    energy changes element by element isolates the bend's radiation and shows that slicing leaves it
    unchanged. In a 3 GeV/c electron ring with a 1 m, 0.01 rad bend and a 10 kV decelerating cavity,
    slicing each cavity into one Teapot slice changes the reported `energy_loss` from 114.0 eV to 10.11
    keV, adding the full 10.00 keV RF deceleration. Accelerating kicks and zero-deceleration controls
    show no excess.

    The script builds that ring from a `LineSegmentMap` for focusing and damping, the bend, the
    decelerating cavity and an accelerating cavity that compensates the losses (both cavities 0.4 m
    long, zero frequency, phases at the energy extrema), with mean radiation. It compares the Twiss
    `energy_loss` with the bend's loss from element-by-element tracking, before and after slicing only
    the cavities, and checks that slicing leaves the one-turn matrix unchanged. The unsliced line is the
    control.
    """

    import numpy as np
    import xtrack as xt

    RTOL, ATOL = 2e-12, 2e-6


    def evaluate():
        p0c = 3e9
        line = xt.Line(
            elements={
                "arc": xt.LineSegmentMap(
                    length=5,
                    qx=0.2,
                    qy=0.3,
                    betx=10,
                    bety=10,
                    qs=0.01,
                    bets=-10,
                    damping_rate_x=0.001,
                    damping_rate_px=0.001,
                    damping_rate_y=0.001,
                    damping_rate_py=0.001,
                    damping_rate_zeta=0.001,
                    damping_rate_pzeta=0.001,
                ),
                "bend": xt.Bend(length=1, angle=0.01),
                "decel": xt.Cavity(length=0.4, voltage=1e4, frequency=0, phase=-np.pi / 2),
                "accel": xt.Cavity(
                    length=0.4, voltage=1e4 + 114.04218301938643, frequency=0, phase=np.pi / 2
                ),
            }
        )
        line.particle_ref = xt.Particles(mass0=xt.ELECTRON_MASS_EV, q0=-1, p0c=p0c)
        line.configure_radiation(model="mean")
        cases = {}
        baseline_matrix = None
        for sliced in (False, True):
            if sliced:
                line.discard_tracker()
                line.slice_thick_elements(
                    slicing_strategies=[
                        xt.Strategy(None),
                        xt.Strategy(xt.Teapot(1), element_type=xt.Cavity),
                    ]
                )
            tw = line.twiss(chrom=False, radiation_analysis=True, radiation_method="full")
            if baseline_matrix is None:
                baseline_matrix = tw.R_matrix.copy()
            else:
                np.testing.assert_allclose(tw.R_matrix, baseline_matrix, rtol=0, atol=1e-11)
            # Independently account for physical energy changes using scalar tracking.
            particle = tw.particle_on_co.copy()
            line.track(particle, turn_by_turn_monitor="ONE_TURN_EBE")
            assert particle.state[0] == 1
            ptau = line.record_last_track.ptau[0]
            bend_index = list(line.element_names).index("bend")
            expected_loss = -p0c * (ptau[bend_index + 1] - ptau[bend_index])
            assert expected_loss > 100
            # The segment is at its zero orbit, so its artificial damping removes no energy.
            np.testing.assert_allclose(ptau[1] - ptau[0], 0, rtol=0, atol=2e-15)
            if not sliced:
                np.testing.assert_allclose(tw.energy_loss, expected_loss, rtol=RTOL, atol=ATOL)
            cases[f"cavities sliced={sliced}, radiation energy_loss [eV]"] = (
                tw.energy_loss,
                expected_loss,
            )
        return cases


    if __name__ == "__main__":
        from _common import prepare, report

        prepare(radiation="mean")
        print(
            "Expected: radiation loss equals the independently tracked bend loss; the -10 keV RF kick is not radiation."
        )
        print("The sliced and unsliced one-turn matrices are checked to agree before comparing loss accounting.")
        report(evaluate(), rtol=RTOL, atol=ATOL)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-26</span> | xtrack 0.118.2 (`ad5e808cdc5b`), installed wheels, prebuilt kernels, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-30</span> | xtrack 0.118.2 (`ad5e808cdc5b`), installed packages, prebuilt kernels (compilation forbidden), CPU, double, serial |

