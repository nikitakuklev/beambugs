---
title: "TRK-01: Solenoid body ignores per-particle charge-to-mass scaling"
hide:
  - toc
---

# TRK-01 — Solenoid body ignores per-particle charge-to-mass scaling

| | |
|---|---|
| Code | [Xsuite](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-10-26 on xtrack release [v0.118.2](https://github.com/xsuite/xtrack/tree/v0.118.2) (`ad5e808`) |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with xtrack release [v0.122.0](https://github.com/xsuite/xtrack/tree/v0.122.0) (`0f32421`) (head build) |
| Issue | [[gh:https://github.com/xsuite/xsuite/issues/1023]] |
| Pull request | [[gh:https://github.com/xsuite/xtrack/pull/969]], fix |
| Source | [`track_solenoid_single_particle`, track_magnet_drift.h:468–531](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/elements_src/track_magnet_drift.h#L468-L531)<br>[entrance potential at track_magnet_edge.h:72–75](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/elements_src/track_magnet_edge.h#L72-L75) |

Xtrack's `UniformSolenoid` and a constant-profile `VariableSolenoid` move every particle along the reference-species trajectory, omitting its charge-to-mass ratio relative to the reference species, χ. Because the solenoid strength `ks` is normalized to the reference rigidity, a particle with ratio χ has effective strength χ·`ks`, as established by the exact solenoid map and an independent integration of the Lorentz force. A 1 GeV/c particle with twice the reference charge and the same mass (χ = 2) entering a 0.7 m solenoid with `ks` = 0.8 m⁻¹ at x = 3 mm exits at y = −0.7968 mm instead of −1.350 mm. Reference-species particles are unaffected.

Run `python TRK-01.py` with [_common.py](../helpers/_common.py) in the same directory.

??? example "Reproducer: TRK-01.py"

    [Download TRK-01.py](TRK-01.py)

    ```python
    """TRK-01: Solenoid body ignores per-particle charge-to-mass scaling

    Xtrack's `UniformSolenoid` and a constant-profile `VariableSolenoid` move every particle along the
    reference-species trajectory, omitting its charge-to-mass ratio relative to the reference species,
    χ. Because the solenoid strength `ks` is normalized to the reference rigidity, a particle with ratio
    χ has effective strength χ·`ks`, as established by the exact solenoid map and an independent
    integration of the Lorentz force. A 1 GeV/c particle with twice the reference charge and the same
    mass (χ = 2) entering a 0.7 m solenoid with `ks` = 0.8 m⁻¹ at x = 3 mm exits at y = −0.7968 mm
    instead of −1.350 mm. Reference-species particles are unaffected.

    The script tracks three particles of equal mass with χ = 0.5, 1 and 2 from x = 3 mm through a 0.7 m
    `UniformSolenoid` and a constant-profile `VariableSolenoid` (`ks` = 0.8 m⁻¹, p0c = 1 GeV) and
    compares each exit position and momentum with the exact hard-edge solenoid map evaluated with
    χ·`ks`. The χ = 1 particle must agree and checks signs and conventions; the other two show the
    discrepancy.
    """

    import numpy as np
    import xtrack as xt

    RTOL, ATOL = 2e-13, 2e-16


    def evaluate():
        length, ks, x0 = 0.7, 0.8, 0.003
        chi = np.array([0.5, 1.0, 2.0])
        # Exact hard-edge solenoid map for a particle starting at x0 with zero momenta:
        # k = chi*ks/2, p_s = sqrt(1 - (k*x0)^2), theta = k*L/p_s, c, s = cos(theta), sin(theta);
        # (x, px, y, py) = (x0 c^2, -k x0 c s, -x0 c s, k x0 s^2) and zeta = L*(1 - 1/p_s).
        k = chi * ks / 2
        ps = np.sqrt(1 - (k * x0) ** 2)
        theta = k * length / ps
        c, s = np.cos(theta), np.sin(theta)
        expected = np.array(
            [x0 * c * c, -k * x0 * c * s, -x0 * c * s, k * x0 * s * s, length * (1 - 1 / ps)]
        ).T
        cases = {}
        for cls, kwargs in (
            (xt.UniformSolenoid, {"ks": ks}),
            (xt.VariableSolenoid, {"ks_profile": [ks, ks]}),
        ):
            element = cls(length=length, **kwargs)
            particles = xt.Particles(p0c=1e9, x=x0, delta=0, mass_ratio=1, charge_ratio=chi)
            element.track(particles)
            assert np.all(particles.state == 1)
            observed = np.array(
                [particles.x, particles.px, particles.y, particles.py, particles.zeta]
            ).T
            # The reference species checks signs, fringe convention and exact kinematics.
            np.testing.assert_allclose(observed[1], expected[1], rtol=RTOL, atol=ATOL)
            cases[f"{cls.__name__}, chi=0.5/1/2, columns=x,px,y,py,zeta"] = observed, expected
        return cases


    if __name__ == "__main__":
        from _common import prepare, report

        prepare()
        print("Expected: exact solenoid map with k=chi*ks/2, theta=k*L/p_s.")
        report(evaluate(), rtol=RTOL, atol=ATOL)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-26</span> | xtrack 0.118.2 (`ad5e808cdc5b`), installed packages, prebuilt kernels, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-30</span> | xtrack 0.118.2 (`ad5e808cdc5b`), installed packages, prebuilt kernels (compilation forbidden), CPU, double, serial |

