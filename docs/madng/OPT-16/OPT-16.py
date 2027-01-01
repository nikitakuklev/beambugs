"""OPT-16: `cofind{mapdef=false}` keeps the finite-difference step from the initial guess and fails from a rounding-size orbit

With `mapdef=false`, `cofind` computes its Jacobian by finite differences. The manual makes the step
proportional to the norm of the current orbit, but the step of the initial guess is kept in every
iteration. Starting from an orbit of rounding size, such as the closed orbit found on an ideal
lattice, the step is lost in rounding and the search fails. For 10 GeV protons in a 10 m FODO cell
with a 10 µrad kick, guesses of 10⁻¹⁵ m and 10⁻¹² m end `unstable` after 25 iterations, while the
fixed point of the transfer matrices is at 67.51 µm. Guesses of 0 and 1 µm and the default damap
search converge in 2 iterations.

The script searches the closed orbit of 10 GeV protons in a 10 m FODO cell with a 10 µrad kick, from
initial guesses `x` between 0 and 1 µm. The expected orbit is the fixed point (I − M)⁻¹d of the
transfer matrices. The controls are the default damap search from every guess, and the
finite-difference search from 0 and from 1 µm.
"""

from __future__ import annotations

import math
import sys

import _madng
import numpy as np

KICK = 1e-5  # [rad]
GUESSES = {"zero": 0.0, "noise": 1e-15, "tiny": 1e-12, "micron": 1e-6}  # initial x [m]

SCRIPT = r"""
local sequence, beam, cofind in MAD
local quadrupole, hkicker in MAD.element
local is_number in MAD.typeid
local printf in MAD.utility
local seq = sequence { l=10, refer='entry', beam=beam { particle='proton', energy=10 },
  quadrupole 'qf' { at=0, l=1, k1=.3 }, hkicker 'k' { at=3, kick=1e-5 },
  quadrupole 'qd' { at=5, l=1, k1=-.3 } }
for key,x in pairs{ zero=0, noise=1e-15, tiny=1e-12, micron=1e-6 } do
  for tag,mapdef in pairs{ map=true, fd=false } do
    local _, m = cofind { sequence=seq, X0={x=x}, mapdef=mapdef, info=0 }
    local p = m[1]
    printf("%s_%s_stable = %d\n", key, tag, p.status == 'stable' and 1 or 0)
    printf("%s_%s_iterations = %d\n", key, tag, p.coitr)
    printf("%s_%s_x = %.17g\n", key, tag, is_number(p.x) and p.x or p.x:get0())
  end
end
"""


def plane(k: float, length: float) -> np.ndarray:
    if k == 0:
        return np.array([[1, length], [0, 1]])
    w = math.sqrt(abs(k))
    c, s = (math.cos, math.sin) if k > 0 else (math.cosh, math.sinh)
    return np.array(
        [[c(w * length), s(w * length) / w], [-math.copysign(w, k) * s(w * length), c(w * length)]]
    )


def main() -> None:
    print(_madng.mad_version())
    o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
    after = plane(0, 4) @ plane(-0.3, 1) @ plane(0, 2)  # from the kicker to the end
    cell = after @ plane(0, 2) @ plane(0.3, 1)
    x = float(np.linalg.solve(np.eye(2) - cell, after @ np.array([0, KICK]))[0])

    def cases(guess: str, tag: str) -> list[tuple[str, float, float, str]]:
        key = f"{guess}_{tag}"
        label = f"{'damaps' if tag == 'map' else 'finite differences'}, guess {GUESSES[guess]:g} m"
        return [
            (f"{label}, iterations", o[f"{key}_iterations"], 2, "one step and its check"),
            (f"{label}, stable", o[f"{key}_stable"], 1, "status of the search"),
            (f"{label}, x [m]", o[f"{key}_x"], x, "(I − M)⁻¹d"),
        ]

    print("Control cases:")
    controls = [c for g in GUESSES for c in cases(g, "map")]
    controls += cases("zero", "fd") + cases("micron", "fd")
    # The exact maps differ from the matrices by terms of second order in the orbit.
    if _madng.report(controls, rtol=1e-6, atol=0):
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
    print("Finite differences from a guess much smaller than the orbit:")
    _madng.verdict(_madng.report(cases("noise", "fd") + cases("tiny", "fd"), rtol=1e-6, atol=0))


if __name__ == "__main__":
    main()
