"""OPT-14: `twiss` ignores `nstep` during the optics pass

`twiss` ignores the attribute `nstep`, documented as the number of elements to track while it
computes the optical functions. It always tracks the whole range and never returns the index of the
last element, which the manual gives when `nstep` stops the command early. On a 10 m FODO cell of 6
elements (including end markers and implicit drifts), `nstep=1` and `nstep=3` both save 6 rows and
return no index, where `survey` and `track` save 1 and 3 rows and return it. The optics saved on
each row are correct.

The script runs `survey`, `track` and `twiss` with `nstep` = 1 and 3 on a 10 m FODO cell for 10 GeV
protons, and counts the saved rows and the returned element index. The expected number of rows is
`nstep`, one per element with `observe=0`. The controls are `survey` and `track`, and `twiss`
without `nstep`, which must save one row per element of the cell.
"""

from __future__ import annotations

import sys

import _madng

STEPS = (1, 3)

SCRIPT = r"""
local sequence, beam, survey, track, twiss in MAD
local quadrupole in MAD.element
local printf in MAD.utility
local seq = sequence { l=10, refer='entry', beam=beam { particle='proton', energy=10 },
  quadrupole 'qf' { at=0, l=1, k1=.3 }, quadrupole 'qd' { at=5, l=1, k1=-.3 } }
local n = 0 ; for _ in seq:siter() do n = n+1 end
printf("elements = %d\ntwiss_all = %d\n", n, #twiss { sequence=seq, observe=0, info=0 })
for name,cmd in pairs{ survey=\a -> survey(a), track=\a -> track(a), twiss=\a -> twiss(a) } do
  for _,k in ipairs{1, 3} do
    local tbl, _, index = cmd { sequence=seq, nstep=k, observe=0, info=0 }
    printf("%s_rows%d = %d\n%s_index%d = %d\n", name, k, #tbl, name, k, index and 1 or 0)
  end
end
"""


def main() -> None:
    print(_madng.mad_version())
    o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])

    def cases(name: str) -> list[tuple[str, float, float, str]]:
        out = []
        for k in STEPS:
            out += [
                (f"{name}, nstep={k}, rows", o[f"{name}_rows{k}"], k, "nstep"),
                (f"{name}, nstep={k}, index returned", o[f"{name}_index{k}"], 1, "stopped early"),
            ]
        return out

    print("Control cases:")
    controls = cases("survey") + cases("track")
    controls.append(("twiss without nstep, rows", o["twiss_all"], o["elements"], "elements"))
    if _madng.report(controls, rtol=0, atol=0):
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
    print("twiss with nstep:")
    _madng.verdict(_madng.report(cases("twiss"), rtol=0, atol=0))


if __name__ == "__main__":
    main()
