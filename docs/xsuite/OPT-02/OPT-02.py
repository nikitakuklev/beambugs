"""OPT-02: Native Taylor maps ignore an absolute-time cavity's RF clock

Tracking a `Cavity` with `absolute_time=True` through the experimental `ParticlesTpsa` API, which
propagates native truncated-power-series (Taylor) maps, omits the absolute RF clock term from the
cavity phase. The absolute arrival-time definition and the relativistic energy–momentum relation
predict the energy kick, and ordinary scalar tracking reproduces it. For a 1 GeV/c proton at zero
longitudinal offset and zero cavity phase, a 1 MV, 100 MHz cavity with clock `time_s` = 2.5 ns
yields a relative momentum deviation δ of zero instead of 1.371 × 10⁻³ (1.000 MeV energy gain).
Relative-time cavities (`absolute_time=False`) agree with scalar tracking, and the public interface
accepts `absolute_time=True` without error or warning.

The script tracks a 1 GeV/c proton at a quarter RF period (`time_s` = 2.5 ns) through a 1 MV, 100
MHz `Cavity` at zero phase, as an ordinary particle and as a first-order `ParticlesTpsa` map. With
`absolute_time=True` the RF phase is π/2, so the proton gains 1 MeV; ordinary tracking is checked
against that before the map's constant part is compared. With `absolute_time=False` both give zero,
isolating the clock term.
"""

import numpy as np
import xtrack as xt
from xtrack.tpsa import ParticlesTpsa

RTOL, ATOL = 2e-13, 2e-16


def evaluate():
    frequency, voltage, p0c = 1e8, 1e6, 1e9
    cases = {}
    for absolute_time in (False, True):
        element = xt.Cavity(
            voltage=voltage, frequency=frequency, phase=0, absolute_time=absolute_time
        )
        kwargs = {"p0c": p0c, "time_s": 0.25 / frequency, "s": 0, "zeta": 0}
        scalar = xt.Particles(**kwargs)
        series = ParticlesTpsa(truncation_order=1, p0c=p0c, time_s=0.25 / frequency, s=0, zeta=0)
        # At t=T/4 the absolute RF phase is pi/2; at relative phase zero it is zero.
        ptau = voltage / p0c if absolute_time else 0.0
        beta0 = float(scalar.beta0[0])
        u = ptau * (ptau + 2 / beta0)
        expected = u / (np.sqrt(1 + u) + 1)
        element.track(scalar)
        np.testing.assert_allclose(scalar.delta[0], expected, rtol=RTOL, atol=ATOL)
        element.track(series)
        assert series._xobject.state == 1
        observed = float(series.to_particles().delta[0])
        if not absolute_time:
            np.testing.assert_allclose(observed, expected, rtol=RTOL, atol=ATOL)
        cases[f"Cavity absolute_time={absolute_time}, TPSA delta"] = observed, expected
    return cases


if __name__ == "__main__":
    from _common import prepare, report

    prepare()
    print(
        "Expected: at absolute time T_RF/4, Delta E=V=1e6 eV; relative-time control has zero kick."
    )
    report(evaluate(), rtol=RTOL, atol=ATOL)
