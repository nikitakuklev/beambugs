---
title: "OPT-01: Native Taylor maps omit RFMultipole and CrabCavity kicks"
hide:
  - toc
---

# OPT-01 — Native Taylor maps omit RFMultipole and CrabCavity kicks

| | |
|---|---|
| Code | [Xsuite](../index.md) · Optics and matching |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2027-01-01 on xtrack release [v0.122.0](https://github.com/xsuite/xtrack/tree/v0.122.0) (`0f32421`) |
| Tags | <span class="bb-tag">experimental</span> [?](../../methodology.md#tags) |
| Source | [`track_rf_kick_single_particle`, track_rf.h:68–169](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/elements_src/track_rf.h#L68-L169)<br>[`TPSA_SUPPORTED_ELEMENTS`](https://github.com/xsuite/xtrack/blob/ad5e808cdc5b9a881eac2f41e32a0b7d11cc7028/xtrack/prebuilt_kernel_definitions/element_types.py#L127-L148)<br>[public API](https://github.com/xsuite/xsuite/blob/e0913e0a18028b2fce06991aebed6150876124b3/docs/apireference.rst#L1090-L1126) |

Tracking an `RFMultipole` or `CrabCavity` with the experimental `ParticlesTpsa` API, which propagates native truncated-power-series (Taylor) maps, omits both the transverse kick and the accompanying energy change. The RF potential predicts both kicks, and ordinary scalar tracking reproduces them. For a 1 GeV/c proton at horizontal offset x = 3 mm crossing a 1 MV, 100 MHz crab cavity at phase π/4 rad, the map yields zero normalized horizontal momentum pₓ and relative momentum deviation δ instead of 7.071 × 10⁻⁴ and −6.097 × 10⁻⁶. An RF dipole with `knl[0]` = 0.001 omits the opposite transverse kick and the same energy change.

Run `python OPT-01.py` with [_common.py](../helpers/_common.py) in the same directory.

??? example "Reproducer: OPT-01.py"

    [Download OPT-01.py](OPT-01.py)

    ```python
    """OPT-01: Native Taylor maps omit RFMultipole and CrabCavity kicks

    Tracking an `RFMultipole` or `CrabCavity` with the experimental `ParticlesTpsa` API, which
    propagates native truncated-power-series (Taylor) maps, omits both the transverse kick and the
    accompanying energy change. The RF potential predicts both kicks, and ordinary scalar tracking
    reproduces them. For a 1 GeV/c proton at horizontal offset x = 3 mm crossing a 1 MV, 100 MHz crab
    cavity at phase π/4 rad, the map yields zero normalized horizontal momentum pₓ and relative
    momentum deviation δ instead of 7.071 × 10⁻⁴ and −6.097 × 10⁻⁶. An RF dipole with `knl[0]` = 0.001
    omits the opposite transverse kick and the same energy change.

    The script tracks a 1 GeV/c proton at x = 3 mm through an `RFMultipole` (`knl[0]` = 0.001) and a 1
    MV `CrabCavity`, both at 100 MHz and phase π/4, once as an ordinary particle and once as a
    first-order `ParticlesTpsa` map. The ordinary particle is first checked against the analytic kick of
    the order-zero RF potential, with δ from the exact relativistic conversion of the energy change; the
    constant part of the map is then compared with the same values.
    """

    import numpy as np
    import xtrack as xt
    from scipy.constants import c
    from xtrack.tpsa import ParticlesTpsa

    RTOL, ATOL = 2e-13, 2e-16


    def evaluate():
        p0c, x, frequency = 1e9, 0.003, 1e8
        phase = np.pi / 4
        # Both chosen order-zero potentials give the same longitudinal kick.
        ptau = -(2 * np.pi * frequency / c) * 0.001 * x * np.sin(phase)
        beta0 = float(xt.Particles(p0c=p0c).beta0[0])
        radicand_change = ptau * (ptau + 2 / beta0)
        delta = radicand_change / (np.sqrt(1 + radicand_change) + 1)
        cases = {}
        # Order-zero transverse kicks: px = -knl[0]*cos(phi) for the RF dipole and
        # (V/p0c)*sin(phi) for the horizontal crab cavity, both 0.001 in magnitude here.
        for element, px in (
            (xt.RFMultipole(knl=[0.001], phase_n=[phase], frequency=frequency), -0.001 * np.cos(phase)),
            (xt.CrabCavity(crab_voltage=1e6, phase=phase, frequency=frequency), 0.001 * np.sin(phase)),
        ):
            expected = np.array([px, delta])
            scalar = xt.Particles(p0c=p0c, x=x)
            series = ParticlesTpsa(truncation_order=1, p0c=p0c, x=x)
            element.track(scalar)
            np.testing.assert_allclose([scalar.px[0], scalar.delta[0]], expected, rtol=RTOL, atol=ATOL)
            element.track(series)
            assert series._xobject.state == 1
            extracted = series.to_particles()
            cases[f"{type(element).__name__} TPSA px,delta"] = (
                np.array([extracted.px[0], extracted.delta[0]]),
                expected,
            )
        return cases


    if __name__ == "__main__":
        from _common import prepare, report

        prepare()
        print("Expected: RF dipole potential, including its longitudinal energy derivative.")
        print("Scalar controls are checked against the analytic kick before comparing the TPSA constant part.")
        report(evaluate(), rtol=RTOL, atol=ATOL)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-26</span> | xtrack 0.118.2 (`ad5e808cdc5b`), installed wheels, prebuilt kernels, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-30</span> | xtrack 0.118.2 (`ad5e808cdc5b`), installed packages, prebuilt kernels (compilation forbidden), CPU, double, serial |

