"""TRK-26: Backtracking skips spin transport and its rejection

Backtracking a spin-enabled solenoid or bend leaves the spin unchanged while returning a live particle, neither applying the inverse Thomas–BMT rotation nor raising an error or rejection state. For a 3 GeV/c proton in a 0.9000 m solenoid of strength 0.6500 m⁻¹, forward and backward tracking leaves spin (−0.03779, −0.5988, 0.8000) instead of its initial (0.6000, 0, 0.8000). Backward open Twiss with `spin=True` enters the same path, giving spin-component discrepancies of 0.4377 in a bend and 0.6378 in a solenoid. An analytic axial-field rotation and an opposite-field control establish the discrepancy; `SplineBoris` explicitly rejects reversal.

Track axial protons through unsliced and thick-sliced solenoids and compare with a signed analytic Thomas–BMT rotation. Check the inverse map or explicit rejection, an opposite-field inverse control, a bend, and a field-map solenoid.
"""

import math

from _prebuilt import CTX, identity, kernels, np, xt

L, KS, G = 0.9, 0.65, 1.79284734463
S0 = np.array([0.6, 0.0, 0.8])


def spin(p):
    return np.array([getattr(p, f)[0] for f in ("spin_x", "spin_y", "spin_z")])


def particle(delta):
    return xt.Particles(
        _context=CTX, p0c=3e9, delta=delta, anomalous_magnetic_moment=G, spin_x=0.6, spin_z=0.8
    )


def rotation(angle):
    # On axis, BMT integrates to phi=-(1+G)*ks*L/(1+delta).
    return np.array([0.6 * math.cos(angle), 0.6 * math.sin(angle), 0.8])


def make(kind, sign=1, sliced=False):
    if kind == "Solenoid":
        element = xt.Solenoid(_context=CTX, length=L, ks=sign * KS)
    elif kind == "SplineBoris":
        field = sign * KS * 3e9 / 299792458
        profile = xt.Spline4(val_start=field, der_start=0, val_end=field, der_end=0, mean=field)
        element = xt.SplineBoris(_context=CTX, length=L, bs=profile, n_steps=2)
    else:
        element = xt.UniformSolenoid(
            _context=CTX,
            length=L,
            ks=sign * KS,
            edge_entry_active=False,
            edge_exit_active=False,
            num_multipole_kicks=3,
            integrator="yoshida-4",
        )
    line = xt.Line(elements=[element])
    if sliced:
        line.slice_thick_elements([xt.Strategy(xt.Uniform(3, mode="thick"))])
    line.skip_end_turn_actions = True
    line.build_tracker(_context=CTX)
    line.configure_spin(spin_model="auto")
    return line


def main():
    identity()
    failures = 0
    for kind, sliced in (
        ("UniformSolenoid", False),
        ("UniformSolenoid", True),
        ("Solenoid", False),
        ("SplineBoris", False),
    ):
        line = make(kind, sliced=sliced)
        for delta in (0.0, 0.07):
            angle = -(1 + G) * KS * L / (1 + delta)
            p = particle(delta)
            line.track(p)
            forward = spin(p)
            np.testing.assert_allclose(forward, rotation(angle), atol=3e-15, rtol=0)
            line.track(p, backtrack=True)
            ok = p.state[0] == -33 or (
                p.state[0] > 0 and np.allclose(spin(p), S0, atol=3e-15, rtol=0)
            )
            failures += not ok
            print(
                f"ROUNDTRIP {kind} sliced={sliced} delta={delta}: observed={spin(p)} "
                f"expected={S0} or state=-33 state={p.state[0]} "
                f"forward_error={np.max(abs(forward - rotation(angle))):.17g} "
                f"max_error={np.max(abs(spin(p) - S0)):.17g} "
                f"s={p.s[0]:.17g} zeta={p.zeta[0]:.17g} derivation=signed axial BMT inverse pass={ok}"
            )
            fresh = particle(delta)
            line.track(fresh, backtrack=True)
            ok = fresh.state[0] == -33 or (
                fresh.state[0] > 0
                and np.allclose(spin(fresh), rotation(-angle), atol=3e-15, rtol=0)
            )
            failures += not ok
            print(
                f"BACKWARD {kind} delta={delta}: observed={spin(fresh)} "
                f"expected={rotation(-angle)} or state=-33 pass={ok}"
            )
    p = particle(0.07)
    make("UniformSolenoid").track(p)
    make("UniformSolenoid", sign=-1).track(p)
    np.testing.assert_allclose(spin(p), S0, atol=3e-15, rtol=0)
    print(f"OPPOSITE_FIELD: observed={spin(p)} expected={S0} derivation=opposite BMT generator")
    bend = xt.Bend(
        _context=CTX,
        length=0.8,
        angle=0.08,
        k0=0.1,
        edge_entry_active=False,
        edge_exit_active=False,
    )
    line = xt.Line(elements=[bend])
    line.skip_end_turn_actions = True
    line.build_tracker(_context=CTX)
    line.configure_spin(spin_model="auto")
    p = xt.Particles(_context=CTX, p0c=3e9, spin_x=1, anomalous_magnetic_moment=G)
    line.track(p)
    line.track(p, backtrack=True)
    ok = p.state[0] == -33 or (
        p.state[0] > 0 and np.allclose(spin(p), [1, 0, 0], atol=3e-15, rtol=0)
    )
    failures += not ok
    print(f"BEND: observed={spin(p)} expected=[1,0,0] or state=-33 state={p.state[0]} pass={ok}")
    kernels()
    print(f"FAILED_INVERSE_CASES {failures}")
    print("DEFECT REPRODUCED" if failures else "NOT REPRODUCED")


if __name__ == "__main__":
    main()
