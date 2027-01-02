"""PAR-15: `readMAD` drops MAD-8 `MULTIPOLE` rolls `T0` through `T9`

MAD-8 gives each component of a MULTIPOLE its own roll: `Tn` turns the term of integrated strength KnL by the angle Tn about the beam axis, and a bare `Tn` means π/(2n+2), which makes the term skew. `TEAPOT_Lattice.readMAD` keeps the strengths and drops every `T0` … `T9`, so the imported element is the unrolled normal multipole, without a message. `mp: multipole, k1l=0.2, t1`, a skew quadrupole, kicks a particle at x = 1 mm by Δpx = −200.0 µrad instead of Δpy = −200.0 µrad, and its coupling is lost; with `t1=0.3` the kick should be (Δpx, Δpy) = (−165.1, −112.9) µrad.

The script reads one-element MAD-8 lines with `readMAD`, tracks on-momentum protons from transverse positions with zero momenta through the thin multipole, and compares the kick with the rotated normal kick of the MAD-8 definition, derived beside the code. It covers a bare roll flag at every order from 0 to 9, explicit roll angles and a multipole with two rolled components. The same multipoles without a roll, which match the normal kick, and the `T1L` flag, which the factory turns into a TEAPOT skew quadrupole, are the controls.
"""

import math
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import tempfile

from orbit.core.bunch import Bunch
from orbit.teapot import TEAPOT_Lattice

URAD = 1e-6


def kick(attributes, z):
    """Kick (px + i py, in units of p0) of `mp: multipole, <attributes>` on a particle at x + i y = z."""
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "mp.lat")
        with open(path, "w") as f:
            f.write(f"mp: multipole, {attributes}\ncell: line=(mp)\n")
        lat = TEAPOT_Lattice()
        lat.readMAD(path, "cell")
    b = Bunch()
    b.getSyncParticle().kinEnergy(1.0)
    b.addParticle(z.real, 0.0, z.imag, 0.0, 0.0, 0.0)
    lat.trackBunch(b)
    return complex(b.px(0), b.py(0))


def rolled(terms, z):
    # MAD-8: the field of K_n L is B_y + i B_x = (K_n L / n!) w^n in the magnet frame w = z exp(-i T_n), rolled by
    # T_n about s (+x toward +y). The kick of an on-momentum particle is px + i py = -conj(field), turned back
    # to the beam frame by exp(+i T_n):  px + i py = -(K_n L / n!) exp(i (n + 1) T_n) conj(z)^n.
    return sum(
        -(k / math.factorial(n))
        * complex(math.cos((n + 1) * t), math.sin((n + 1) * t))
        * z.conjugate() ** n
        for n, k, t in terms
    )


def report(label, attributes, terms, z):
    got, want = kick(attributes, z), rolled(terms, z)
    ok = abs(got - want) <= 1e-12 * abs(want)
    print(
        f"[{label}] at (x, y) = ({z.real * 1e3:g}, {z.imag * 1e3:g}) mm: kick (px, py) observed ({got.real / URAD:+.4f}, {got.imag / URAD:+.4f}) urad, "
        f"expected ({want.real / URAD:+.4f}, {want.imag / URAD:+.4f}) urad (rolled normal kick)"
    )
    return ok, got


dropped, controls_ok = 0, True
z1 = 0.001 + 0.0j
cases = [
    ("k1l=0.2, t1", [(1, 0.2, math.pi / 4)], "k1l=0.2"),
    ("k1l=0.2, t1=0.3", [(1, 0.2, 0.3)], "k1l=0.2"),
    ("k2l=80, t2", [(2, 80.0, math.pi / 6)], "k2l=80"),
    ("k1l=0.2, t1=0.3, k2l=80, t2", [(1, 0.2, 0.3), (2, 80.0, math.pi / 6)], "k1l=0.2, k2l=80"),
]
for attributes, terms, unrolled in cases:
    ok, got = report(attributes, attributes, terms, z1)
    ok0, got0 = report(f"control, {unrolled}", unrolled, [(n, k, 0.0) for n, k, _ in terms], z1)
    controls_ok &= ok0
    dropped += (not ok) and got == got0
# The factory reads `t<n>l` as a skew flag: a TEAPOT skew quadrupole kicks py = +K1L x, the rolled kick with T1 = -pi/4.
ok, _ = report(
    "control, k1l=0.2, t1l (skew flag of the factory)", "k1l=0.2, t1l", [(1, 0.2, -math.pi / 4)], z1
)
controls_ok &= ok

# A bare Tn at every order n: the roll pi/(2n+2) turns the normal kick into the skew kick.
z2 = 0.02 + 0.0j
flags = []
for n in range(10):
    k = 0.001 if n == 0 else 12.0
    got, normal, want = (
        kick(f"k{n}l={k}, t{n}", z2),
        kick(f"k{n}l={k}", z2),
        rolled([(n, k, math.pi / (2 * n + 2))], z2),
    )
    flags.append(got == normal and abs(got - want) > 1e-3 * abs(want))
print(
    f"[bare T0 ... T9, x = 20 mm] orders whose kick equals the unrolled kick instead of the skew kick: "
    f"{[n for n, f in enumerate(flags) if f]}, expected none"
)
print(
    "DEFECT REPRODUCED"
    if dropped == len(cases) and all(flags) and controls_ok
    else "NOT REPRODUCED"
)
