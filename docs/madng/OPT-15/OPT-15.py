"""OPT-15: `twiss` collapses per-object summary lists to the first object's value when losses leave holes

When `twiss` tracks several objects and particle losses leave holes in the surviving object-ID list,
per-object header summaries, such as the tune `q1`, can collapse to the first object's scalar value.
The manual specifies a list with one entry per tracked object when more than one is given, but
`twiss` replaces the list with its first entry whenever Lua's `#` length operator stops at a hole
and returns 1. On a 3 m drift for 10 GeV protons with four objects of which 1 and 3 survive, `q1`
collapses to object 1's 0.1988, losing object 3's 0.1250 from the analytic phase advance. The column
`mu1` and runs without losses are correct.

The script runs `twiss` for three or four `beta0` objects of 10 GeV protons on a 3 m line whose
collimator stops objects started 50 mm off axis, checking whether `tw.q1` remains a list and matches
the analytic drift phase advance atan(L/β)/2π when objects 1 and 3 of four survive. The controls are
the run without losses, the run with survivors 2 and 3 of three, the lost-object count, and the
column `mu1` of every survivor.
"""

from __future__ import annotations

import math
import sys

import _madng

LENGTH = 3.0  # [m]
# Survivors of each run by object number; object i starts with beta11 = i m.
RUNS = {"all": (1, 2, 3), "end": (2, 3), "gap": (1, 3)}

SCRIPT = r"""
local sequence, beam, beta0, twiss in MAD
local collimator, marker in MAD.element
local printf in MAD.utility
local seq = sequence { l=3, refer='entry', beam=beam { particle='proton', energy=10 },
  collimator 'col' { at=0, l=1, apertype='circle', aperture={.01} }, marker 'm' { at=3 } }
local function run (key, alive)
  local X0 = {}
  for i=1,#alive do X0[i] = beta0 { x=alive[i] and 0 or .05, beta11=i } end
  local tw = twiss { sequence=seq, X0=X0, info=0 }
  printf("%s_lost = %d\n%s_q1_is_list = %d\n", key, tw.lost, key, type(tw.q1) == 'table' and 1 or 0)
  for i=1,#alive do if alive[i] then
    local row ; for j=1,#tw do if tw.id[j] == i then row = j end end
    local val = \v -> MAD.typeid.is_number(v) and v or v[i] -- scalar fallback if list collapsed
    printf("%s_mu1_%d = %.17g\n%s_q1_%d = %.17g\n", key, i, tw.mu1[row], key, i, val(tw.q1))
  end end
end
run('all', { true , true , true        })
run('end', { false, true , true        })
run('gap', { true , false, true, false })
"""


def main() -> None:
    print(_madng.mad_version())
    o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])

    def q1(i: int) -> float:  # drift from a waist of beta11 = i m
        return math.atan(LENGTH / i) / (2 * math.pi)

    why = "atan(L/β)/2π"
    controls: list[tuple[str, float, float, str]] = [
        ("survivors 1 and 3 of 4, lost objects", o["gap_lost"], 2, "collimator"),
        ("survivors (1, 2, 3), q1 is list", o["all_q1_is_list"], 1, "multiple objects"),
        ("survivors (2, 3), q1 is list", o["end_q1_is_list"], 1, "multiple objects"),
    ]
    controls += [
        (f"survivors {ids}, column mu1 of object {i}", o[f"{key}_mu1_{i}"], q1(i), why)
        for key, ids in RUNS.items()
        for i in ids
    ]
    controls += [
        (f"survivors {RUNS[key]}, q1 of object {i}", o[f"{key}_q1_{i}"], q1(i), why)
        for key in ("all", "end")
        for i in RUNS[key]
    ]
    print("Control cases:")
    if _madng.report(controls, rtol=1e-12, atol=0):
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
    print(f"Holes in the list of survivors (q1 of object 1 is {q1(1):.4g}):")
    cases = [
        ("survivors 1 and 3 of 4, q1 is list", o["gap_q1_is_list"], 1, "multiple objects"),
        ("survivors 1 and 3 of 4, q1 of object 3", o["gap_q1_3"], q1(3), why),
    ]
    _madng.verdict(_madng.report(cases, rtol=1e-12, atol=0))


if __name__ == "__main__":
    main()
