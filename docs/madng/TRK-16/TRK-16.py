"""TRK-16: A `changeref` or `translate` sub-element inside a misaligned element displaces the reference frame downstream

When a misaligned element holds a `changeref` or `translate` sub-element, the misalignment is not
undone correctly at its exit: the closure uses the body of the element without the patch. `survey`
and `track` then displace everything downstream. A 2 m drift rolled by 20 mrad, with
`changeref{dtheta=0.05}` at its centre, moves the survey by 10.99 mm and the orbit by 11.01 mm
vertically at a point 10 m further on. Rolling a field-free drift can move neither the ray nor the
frame of the line, and the same drift with the equivalent `yrotation{angle=0.05}` gives zero.
Without misalignment these patches are correct.

The script puts a `yrotation`, `changeref` or `translate` that acts in the horizontal plane at the
centre of a 2 m drift, with and without a roll of 20 mrad, and follows 10 m of drift. The vertical
coordinates of the survey, of a particle and of a damap must stay zero, since the drift has no
field. The aligned drift and the `yrotation` are the control cases.
"""

import math
import sys

import _madng

ANG, DX = 0.05, 0.01  # rotation [rad] and offset [m] of the patches

SCRIPT = r"""
local beam, sequence, survey, track in MAD
local drift, yrotation, changeref, translate in MAD.element
local printf in MAD.utility
local b = beam { particle='electron', energy=3 }
local patches = {
  yrotation = yrotation 'p' { sat=0.5, angle=0.05 },
  changeref = changeref 'p' { sat=0.5, dtheta=0.05 },
  translate = translate 'p' { sat=0.5, dx=0.01 },
}
for name,p in pairs(patches) do
  for state,roll in pairs{ aligned=0, rolled=0.02 } do
    -- 2 m drift with the patch at its centre, then 10 m of drift
    local seq = sequence { l=12, refer='entry', drift 'd' { at=0, l=2, misalign={dpsi=roll}, p } }
    local k = name..'_'..state..'_'
    local sv = survey { sequence=seq }
    printf("%sX = %.17g\n%sY = %.17g\n", k, sv.x[#sv], k, sv.y[#sv])
    for flow,mo in pairs{ particle=false, cpp=1 } do
      local _, m = track { sequence=seq, beam=b, X0={}, mapdef=mo, save=false }
      printf("%s%s_y = %.17g\n", k, flow, mo and m[1].y:get0() or m[1].y)
    end
  end
end
"""


def main() -> None:
    print(_madng.mad_version())
    o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
    # The drift has no field, so its roll changes neither the ray on the axis nor the frame of the
    # line: the patches act in the horizontal plane and the exit stays at Y = 0, y = 0.
    ref = {
        "yrotation": 11 * math.sin(ANG),
        "changeref": 11 * math.sin(ANG),
        "translate": DX,
    }
    plane = "patch in the horizontal plane"

    def cases(name, state):
        return [
            (f"{name}, {state}, survey Y [m]", o[f"{name}_{state}_Y"], 0, plane),
            (
                f"{name}, {state}, particle y [m]",
                o[f"{name}_{state}_particle_y"],
                0,
                plane,
            ),
            (f"{name}, {state}, C++ damap y [m]", o[f"{name}_{state}_cpp_y"], 0, plane),
        ]

    print("Control cases:")
    controls = _madng.report(
        [
            (
                f"{n}, aligned, survey X [m]",
                o[f"{n}_aligned_X"],
                x,
                "11 m sin(0.05) or dx",
            )
            for n, x in ref.items()
        ]
        + cases("changeref", "aligned")
        + cases("translate", "aligned")
        + cases("yrotation", "rolled"),
        rtol=1e-13,
        atol=1e-14,
    )
    if controls:
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
    print("Drift rolled by 20 mrad, 10 m downstream of its exit:")
    defect = _madng.report(
        cases("changeref", "rolled") + cases("translate", "rolled"),
        rtol=1e-13,
        atol=1e-14,
    )
    _madng.verdict(defect)


if __name__ == "__main__":
    main()
