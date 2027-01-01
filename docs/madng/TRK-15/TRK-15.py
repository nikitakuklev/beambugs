"""TRK-15: A `changenrj` sub-element inside an RF cavity leaves Lua kicks at the entrance momentum and both clocks at the exit velocity

A `changenrj` sub-element changes the reference energy without acting on the particle, but inside an
`rfcavity` `track` then gets the rest of the cavity wrong. Particles, and damaps with `cmap=false`,
are kicked as if their momenta were still scaled to the reference momentum at entry. All flows also
add the reference flight time of the whole cavity at the exit velocity. For a 1.5 GeV proton in a 1
m, 100 MHz, 10 MV cavity with `dnrj=0.2` at 0.75 m, the energy gain is 4.782 MeV instead of the
4.265 MeV of a direct integration, and the longitudinal coordinate `t` is −82.13 mm instead of
−20.29 mm. Compiled damap maps give the correct energy and the wrong `t`.

The script tracks the reference proton through a 10 MV cavity with a `changenrj` of 0.2 GeV at three
quarters of its length, as a particle and as a damap with the Lua and C++ maps. The expected energy
and time of flight come from a DOP853 integration in physical units, which has no reference beam.
The cavity with `dnrj=0`, a drift with the same `changenrj` and the energy of the C++ damap are the
control cases.
"""

import math
import sys

import _madng
from scipy.integrate import solve_ivp

CLIGHT = 299792458.0
# Cavity: length [m], position of the patch / L, frequency [MHz], lag [turns], voltage [GV].
L, SAT, FREQ, LAG, VOLT = 1.0, 0.75, 100.0, 0.1, 0.01
E0, DNRJ = 1.5, 0.2  # proton energy of the reference at the entry and its change [GeV]

SCRIPT = r"""
local beam, sequence, track in MAD
local rfcavity, drift, changenrj in MAD.element
local printf in MAD.utility
local val = \v -> MAD.typeid.is_number(v) and v or v:get0()
local b = beam { particle='proton', energy=1.5 }
printf("mass = %.17g\n", b.mass)
local patch = \d -> changenrj 'patch' { sat=0.75, dnrj=d }
local els = {
  same    = rfcavity 'c' { at=0, l=1, volt=10, freq=100, lag=0.1, nslice=16, method=6, patch(0) },
  drift   = drift    'c' { at=0, l=1, patch(0.2) },
  patched = rfcavity 'c' { at=0, l=1, volt=10, freq=100, lag=0.1, nslice=16, method=6, patch(0.2) },
}
local flows = { particle={false, true}, lua={1, false}, cpp={1, true} }
for name,e in pairs(els) do
  local seq = sequence { l=1, refer='entry', e }
  for flow,opt in pairs(flows) do
    local _, m = track { sequence=seq, beam=b, X0={}, mapdef=opt[1], cmap=opt[2], save=false }
    printf("%s_%s_E = %.17g\n", name, flow, m.beam.energy + val(m[1].pt)*m.beam.pc)
    printf("%s_%s_t = %.17g\n", name, flow, val(m[1].t))
  end
end
"""


def body(mass: float, volt: float) -> tuple[float, float]:
    """Exit energy and time of flight cT of a proton on the axis of the uniform field volt/L.

    dE/ds = (volt/L) sin(2π lag + ω(cT − L/(2β₀))), d(cT)/ds = E/(pc): physical quantities, which
    do not depend on the reference beam. The phase is 2π lag at the centre for β₀ of the entry beam.
    """
    w, beta0 = 2 * math.pi * FREQ * 1e6 / CLIGHT, math.sqrt(1 - (mass / E0) ** 2)

    def rhs(s, y):
        phase = 2 * math.pi * LAG + w * (y[1] - L / (2 * beta0))
        return [volt / L * math.sin(phase), y[0] / math.sqrt(y[0] ** 2 - mass**2)]

    y = solve_ivp(rhs, (0, L), [E0, 0.0], method="DOP853", rtol=1e-13, atol=1e-16).y[:, -1]
    return float(y[0]), float(y[1])


def main() -> None:
    print(_madng.mad_version())
    o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
    mass = o["mass"]
    inv0, inv1 = (e / math.sqrt(e * e - mass**2) for e in (E0, E0 + DNRJ))  # 1/β of the references
    energy, flight = body(mass, VOLT)
    # t = (reference time) − cT; the reference runs SAT·L at β₀, then the rest at β₁.
    one, two = L * inv0, L * (SAT * inv0 + (1 - SAT) * inv1)
    ode, clock = "DOP853", "0.75 L/β₀ + 0.25 L/β₁ − cT"
    flows = (
        ("particle", "particle"),
        ("lua", "damap, cmap=false"),
        ("cpp", "damap, cmap=true"),
    )
    work = (energy - E0) * 1e3  # energy gain [MeV]

    def gain(case):
        return (o[f"{case}_E"] - E0) * 1e3

    print("Control cases:")
    controls = _madng.report(
        [
            row
            for f, n in flows
            for row in (
                (f"cavity, dnrj=0, {n}, gain [MeV]", gain(f"same_{f}"), work, ode),
                (
                    f"cavity, dnrj=0, {n}, t [m]",
                    o[f"same_{f}_t"],
                    one - flight,
                    "L/β₀ − cT",
                ),
                (
                    f"drift, dnrj=0.2, {n}, gain [MeV]",
                    gain(f"drift_{f}"),
                    0,
                    "no field",
                ),
                (f"drift, dnrj=0.2, {n}, t [m]", o[f"drift_{f}_t"], two - one, clock),
            )
        ],
        rtol=0,
        atol=1e-9,
    )
    controls |= _madng.report(
        [
            (
                "cavity, dnrj=0.2, damap, cmap=true, gain [MeV]",
                gain("patched_cpp"),
                work,
                ode,
            )
        ],
        rtol=0,
        atol=1e-9,
    )
    if controls:
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
    print("Cavity with a changenrj of 0.2 GeV at 0.75 m:")
    defect = _madng.report(
        [(f"{n}, gain [MeV]", gain(f"patched_{f}"), work, ode) for f, n in flows[:2]]
        + [(f"{n}, t [m]", o[f"patched_{f}_t"], two - flight, clock) for f, n in flows],
        rtol=0,
        atol=1e-9,
    )
    print(f"0.75 L (1/β₁ − 1/β₀) = {SAT * L * (inv1 - inv0):.4g} m")
    _madng.verdict(defect)


if __name__ == "__main__":
    main()
