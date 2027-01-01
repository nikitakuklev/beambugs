"""OPT-29: `twiss` overwrites 4D rms beam-size energy-spread weights with the exit β₀, making upstream beam sizes depend on a downstream `changenrj`

Without a longitudinal mode (4D optics), `twiss{beamsize=true}` adds the energy spread to the beam
sizes through the dispersion. The rms spread of `pt` is σ/β₀, with σ the relative energy spread
`sige` of the beam and β₀ the initial reference speed in units of c. `twiss` uses the exit β₀
instead on every row, so a `changenrj` patch, which changes the reference energy, alters the sizes
upstream of it. For protons of 1.2 GeV total energy with an entrance dispersion of 2 m, raising the
reference by 0.3 GeV at 4 m reduces `sigx` at the entrance from the analytic value 3.911 mm to 3.402
mm. The vertical size, without dispersion, is unchanged.

The script computes the beam sizes of protons of 1.2 GeV total energy at 0 and 2 m of a 5 m line,
with a `changenrj` patch at 4 m, for changes of 0, +0.3 and −0.15 GeV. The expected sizes are
√(ε₁β₁₁ + (dx σ_pt)²) with σ_pt the energy spread at the start, which nothing downstream can change.
The controls are the line without change, and the dispersion and the vertical size with it.
"""

from __future__ import annotations

import math
import sys

import _madng

ENERGY, SIGE = 1.2, 1e-3  # total energy [GeV], relative rms energy spread
EX, BETA, ALFA, DX, DPX = 1e-6, 5.0, -0.5, 2.0, 0.1  # emittance and optics at the entrance
CHANGES = {"none": 0.0, "up": 0.3, "down": -0.15}  # reference energy change at 4 m [GeV]

SCRIPT = r"""
local sequence, beam, beta0, twiss in MAD
local marker, changenrj in MAD.element
local printf in MAD.utility
local bm = beam { particle='proton', energy=1.2, ex=1e-6, ey=1e-6, sige=1e-3 }
printf("mass = %.17g\n", bm.mass)
for key,dnrj in pairs{ none=0, up=.3, down=-.15 } do
  local seq = sequence { l=5, refer='entry', beam=bm, marker 'a' { at=0 }, marker 'b' { at=2 },
    changenrj 'c' { at=4, dnrj=dnrj } }
  local tw = twiss { sequence=seq, beamsize=true, info=0,
    X0=beta0 { rank=4, beta11=5, alfa11=-.5, beta22=5, dx=2, dpx=.1 } }
  for _,m in ipairs{'a', 'b'} do
    for _,k in ipairs{'pc', 'dx', 'sigx', 'sigy', 'sigpt'} do
      printf("%s_%s_%s = %.17g\n", key, m, k, tw[m][k])
    end
  end
end
"""


def main() -> None:
    print(_madng.mad_version())
    o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
    pc = math.sqrt(ENERGY**2 - o["mass"] ** 2)
    sigma_pt = SIGE * ENERGY / pc  # σ_E/P₀c, the same at both markers
    places = {"a": ("entrance", 0.0), "b": ("2 m", 2.0)}

    def sizes(key: str) -> list[tuple[str, float, float, str]]:
        out = []
        for m, (place, s) in places.items():
            beta = (
                BETA - 2 * ALFA * s + (1 + ALFA**2) / BETA * s * s
            )  # field-free from the entrance
            sigx = math.hypot(math.sqrt(EX * beta), (DX + DPX * s) * sigma_pt)
            name = f"change {CHANGES[key]:+.2f} GeV at 4 m, {place}"
            out += [
                (f"{name}, sigpt", o[f"{key}_{m}_sigpt"], sigma_pt, "σ_E/P₀c"),
                (f"{name}, sigx [m]", o[f"{key}_{m}_sigx"], sigx, "√(ε₁β₁₁ + (dx σ_pt)²)"),
            ]
        return out

    controls = sizes("none")
    for key in ("up", "down"):
        for m, (place, s) in places.items():
            name = f"change {CHANGES[key]:+.2f} GeV at 4 m, {place}"
            controls += [
                (f"{name}, dx [m]", o[f"{key}_{m}_dx"], DX + DPX * s, "field-free motion"),
                (f"{name}, sigy [m]", o[f"{key}_{m}_sigy"], o[f"none_{m}_sigy"], "no change"),
            ]
    print("Control cases:")
    if _madng.report(controls, rtol=1e-10, atol=0):
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
    print("Rows upstream of a change of the reference energy:")
    defect = _madng.report(sizes("up") + sizes("down"), rtol=1e-10, atol=0)
    for key in ("up", "down"):  # σ_E/E divided by the speed after the change
        speed = math.sqrt(1 - (o["mass"] / (ENERGY + CHANGES[key])) ** 2)
        print(f"change {CHANGES[key]:+.2f} GeV: sige/β₀ at the exit = {SIGE / speed:.4g}")
    _madng.verdict(defect)


if __name__ == "__main__":
    main()
