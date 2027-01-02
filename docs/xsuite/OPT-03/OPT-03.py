"""OPT-03: Solenoid Taylor map has zero strength sensitivity at zero field

Expanding a `UniformSolenoid` about zero field with its normalized strength `ks` as a parameter in
the experimental `ParticlesTpsa` API, which propagates native truncated-power-series (Taylor) maps,
returns zero orbit sensitivity to `ks`. Differentiating the exact solenoid map predicts a nonzero
first-order response, confirmed by central differences of ordinary scalar tracking. For a 0.7 m
solenoid and a 1 GeV/c proton starting at horizontal position x = 3 mm with all other coordinates
zero, the derivative of vertical position y with respect to `ks` is 0 instead of −1.050 × 10⁻³ m².
Expansions about nonzero field agree with numerical differentiation.

The script gives a 0.7 m `UniformSolenoid` a first-order `ks` parameter with zero constant part and
reads ∂y/∂`ks` from the `ParticlesTpsa` map of a 1 GeV/c proton at x₀ = 3 mm. The exact map y = −x₀
cos θ sin θ with θ = `ks`·L / (2√(1 − (`ks`·x₀/2)²)) gives −L·x₀/2 at zero field; central
differences of ordinary tracking at `ks` = ±10⁻⁵ and ±5 × 10⁻⁶ m⁻¹ are checked against it before
the map coefficient is compared.
"""

import madng_tpsa
import numpy as np
import xtrack as xt
from xtrack.tpsa import ParticlesTpsa

RTOL, ATOL = 2e-12, 2e-15


def evaluate():
    length, x0 = 0.7, 0.003
    expected = -length * x0 / 2
    # From y=-x0*cos(theta)*sin(theta), theta=ks*L/(2*p_s), p_s(0)=1.
    for step in (1e-5, 5e-6):
        values = []
        for ks in (-step, step):
            particle = xt.Particles(p0c=1e9, x=x0)
            xt.UniformSolenoid(length=length, ks=ks).track(particle)
            values.append(float(particle.y[0]))
        derivative = (values[1] - values[0]) / (2 * step)
        # Central-difference truncation is O(step**2); both steps test the limit.
        np.testing.assert_allclose(derivative, expected, rtol=1e-10, atol=2e-15)
    element = xt.UniformSolenoid(length=length, ks=0)
    line = xt.Line(elements={"sol": element})  # Parameter storage requires line ownership.
    descriptor = madng_tpsa.Descriptor(
        var_names=xt.tpsa.COORDS, order=1, param_names=["ks"], param_order=1
    )
    ks_param = madng_tpsa.Tpsa(descriptor)
    ks_param[(0, 0, 0, 0, 0, 0, 1)] = 1.0
    line.vars["ks"] = ks_param
    line["sol"].ks = "ks"
    series = ParticlesTpsa(truncation_order=1, descriptor=descriptor, p0c=1e9, x=x0)
    line.track(series)
    assert series._xobject.state == 1
    return {"dy/dks at ks=0": (float(series.y[(0, 0, 0, 0, 0, 0, 1)]), expected)}


if __name__ == "__main__":
    from _common import prepare, report

    prepare()
    print("Expected: dy/dks=-L*x0/2=-0.00105; checked by central differences at h=1e-5 and 5e-6.")
    report(evaluate(), rtol=RTOL, atol=ATOL)
