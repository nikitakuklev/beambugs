---
title: "COL-02: Displaced Gaussian space charge integrates the wrong longitudinal-kick ray"
hide:
  - toc
---

# COL-02 — Displaced Gaussian space charge integrates the wrong longitudinal-kick ray

| | |
|---|---|
| Code | [Xsuite](../index.md) · Collective effects |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2027-01-01 on xfields release [v0.28.2](https://github.com/xsuite/xfields/tree/v0.28.2) (`005368b`) |
| Issue | [[gh:https://github.com/xsuite/xsuite/issues/1055]] |
| Pull request | [[gh:https://github.com/xsuite/xfields/pull/240]], fix |
| Source | [`SpaceChargeBiGaussian_track_local_particle`, spacechargebigaussian.h:53–93](https://github.com/xsuite/xfields/blob/005368b944f52cd75e540a0684513cd2f7c81a45/xfields/beam_elements/spacecharge_src/spacechargebigaussian.h#L53-L93)<br>[manual prescribes the signed ray](https://github.com/xsuite/xsuite/blob/e0913e0a18028b2fce06991aebed6150876124b3/docs/physics_manual/xfields.tex#L302-L323) |

When its optional longitudinal kick is enabled (off by default, `z_kick_num_integ_per_sigma=0`), `SpaceChargeBiGaussian` integrates the transverse field from the origin to (|x|, |y|), so a particle at a negative coordinate gets the kick of its mirror point. For a displaced beam (`mean_x` or `mean_y` nonzero), the manual's signed ray, an analytic potential and adaptive quadrature give different kicks on opposite sides. For a 1 GeV/c proton beam (population 10¹⁰, `sigma_z` = 0.1 m, transverse RMS 1 mm) displaced by 2 mm, particles at x = ±1 mm in a 1 m lens get equal kicks in the relative momentum deviation δ: the difference is 0 instead of 2.668 × 10⁻⁷. Transverse kicks and centred beams agree.

Run `python COL-02.py` with [_common.py](../helpers/_common.py) in the same directory.

??? example "Reproducer: COL-02.py"

    [Download COL-02.py](COL-02.py)

    ```python
    """COL-02: Displaced Gaussian space charge integrates the wrong longitudinal-kick ray

    When its optional longitudinal kick is enabled (off by default, `z_kick_num_integ_per_sigma=0`),
    `SpaceChargeBiGaussian` integrates the transverse field from the origin to (|x|, |y|), so a particle
    at a negative coordinate gets the kick of its mirror point. For a displaced beam (`mean_x` or
    `mean_y` nonzero), the manual's signed ray, an analytic potential and adaptive quadrature give
    different kicks on opposite sides. For a 1 GeV/c proton beam (population 10¹⁰, `sigma_z` = 0.1 m,
    transverse RMS 1 mm) displaced by 2 mm, particles at x = ±1 mm in a 1 m lens get equal kicks in the
    relative momentum deviation δ: the difference is 0 instead of 2.668 × 10⁻⁷. Transverse kicks and
    centred beams agree.

    The script tracks particles at x = ±1 mm, y = 0, ζ = 0.05 m through a frozen round Gaussian
    displaced by `mean_x` = 2 mm and compares the difference of their δ kicks with A·λ′(ζ)·[Φ(+x) −
    Φ(−x)], where A is the kick multiplier, λ the line density and Φ the transverse potential, so the
    potential's arbitrary constant cancels. The analytic Φ difference is checked against adaptive
    quadrature, and the transverse kicks and the centred beam, where reflection is exact, serve as
    controls. Results at integration counts 257, 513 and 1025 are extrapolated to remove the quadrature
    error.
    """

    import numpy as np
    import xfields as xf
    import xtrack as xt
    from scipy.integrate import quad
    from scipy.special import exp1

    RTOL, ATOL = 2e-12, 2e-15
    # The installed and main C kernels use these constants.
    QELEM, EPSILON_0 = 1.60217662e-19, 8.854187817620e-12


    def evaluate():
        sigma, center, offset, sigma_z, zeta = 0.001, 0.002, 0.001, 0.1, 0.05
        profile = xf.LongitudinalProfileQGaussian(number_of_particles=1e10, sigma_z=sigma_z)
        seed = xt.Particles(p0c=1e9, x=[offset, -offset], zeta=zeta)
        beta0, gamma0 = float(seed.beta0[0]), float(seed.gamma0[0])
        factor = -QELEM / seed.mass0 * (1 - beta0**2) / (gamma0 * beta0**2)
        line_density = 1e10 / (np.sqrt(2 * np.pi) * sigma_z) * np.exp(-(zeta**2) / (2 * sigma_z**2))
        line_derivative = -zeta / sigma_z**2 * line_density

        def gradient(x):
            u = x - center
            return np.expm1(-(u**2) / (2 * sigma**2)) / (2 * np.pi * EPSILON_0 * u)

        # Phi(+offset)-Phi(-offset) is gauge independent. The analytic round-beam
        # potential difference agrees with an independent signed-ray quadrature.
        u_plus = (offset - center) ** 2 / (2 * sigma**2)
        u_minus = (-offset - center) ** 2 / (2 * sigma**2)
        phi_difference = -(np.log(u_plus / u_minus) + exp1(u_plus) - exp1(u_minus)) / (
            4 * np.pi * EPSILON_0
        )
        integral, error = quad(gradient, -offset, offset, epsabs=0.001, epsrel=2e-13)
        np.testing.assert_allclose(integral, phi_difference, rtol=2e-14, atol=0)
        assert error < abs(integral) * 1e-12
        expected_difference = factor * line_derivative * phi_difference
        cases = {}
        differences = []
        analytic_quadratures = []
        for steps in (257, 513, 1025):
            sc = xf.SpaceChargeBiGaussian(
                length=1,
                longitudinal_profile=profile,
                mean_x=center,
                sigma_x=sigma,
                sigma_y=sigma,
                z_kick_num_integ_per_sigma=steps,
            )
            p = seed.copy()
            sc.track(p)
            assert np.all(p.state == 1)
            np.testing.assert_allclose(
                p.px, factor * line_density * gradient(seed.x), rtol=RTOL, atol=ATOL
            )
            differences.append(float(p.delta[0] - p.delta[1]))
            ray = np.linspace(-offset, offset, 2 * steps - 1)
            analytic_quadratures.append(factor * line_derivative * np.trapezoid(gradient(ray), ray))
            # The round centered case has the reflection symmetry used by the code.
            sc.mean_x = 0
            centered = seed.copy()
            sc.track(centered)
            np.testing.assert_allclose(centered.delta[0], centered.delta[1], rtol=0, atol=ATOL)
        # Extrapolate in h=1/(n-1), removing the first-endpoint O(h) term
        # and trapezoidal O(h**2) error to isolate the physical integral.
        coefficients = np.array([1 / 3, -2, 8 / 3])
        np.testing.assert_allclose(
            coefficients @ analytic_quadratures, expected_difference, rtol=RTOL, atol=ATOL
        )
        cases["extrapolated delta(+x)-delta(-x)"] = coefficients @ differences, expected_difference
        return cases


    if __name__ == "__main__":
        from _common import prepare, report

        prepare()
        print(
            "Expected: delta(+x)-delta(-x) = A lambda'(zeta) [Phi(+x)-Phi(-x)], independent of potential gauge."
        )
        print(
            "Analytic round-beam potential, independent quadrature and transverse kicks are checked first."
        )
        report(evaluate(), rtol=RTOL, atol=ATOL)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-26</span> | xfields 0.27.5 (`223b4fa134a1`), installed wheel and main-branch source, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-30</span> | xfields 0.27.5 (`223b4fa134a1`), installed packages, kernels compiled from installed source, CPU, double, serial |

