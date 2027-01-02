"""COL-29: insert_sceffects clear leaves a negative specification count, crashing or silently dropping every SCMULT

Setting clear = 1 on insert_sceffects decrements the count of insertion specifications to −1 instead
of 0, so the next specification is written one entry before its array. Clearing and replacing an
earlier command with the same selector then completes with no SCMULT and no warning, so the run has
no space charge; clearing in a fresh run and clearing alone crash. Under the manual's specification
that clear deletes prior insertions, each run completes cleanly, and every run with a selector
inserts one SCMULT. In a one-segment ring with a 0.8000 nC bunch, the replacement's expected linear
slope kick of 2.379×10⁻⁴ becomes exactly zero.

The script runs a one-segment ring (a 0.8 nC bunch of 243 particles and a 1 m EMATRIX quarter
turn) with insert_sceffects commands that use clear: clear and replace a prior command, clear on a
fresh run, and clear alone. The expected outcome follows the manual's clear description, and the
expected kick is the manual's linear formula for one SCMULT after the segment. A prior command
followed by a disabled one is the control.
"""

import numpy as np
from _elegant import modes, verdict
from _scinsert import N, failure_line, linear_kick, spec, track

EXPECTED = linear_kick()
PROBE = int(np.argmax(EXPECTED[:, 0]))  # the reported particle: largest horizontal kick
ATOL = 1e-18
PRIOR = spec(name="R")
# (label, commands, SCMULT insertions the manual requires, control?)
CASES = (
    ("prior command, then disable=1 (control)", PRIOR + spec(name="R", disable=1), 1, True),
    (
        "prior command, then clear=1 with the same selector",
        PRIOR + spec(name="R", clear=1),
        1,
        False,
    ),
    ("clear=1 with a selector, fresh run", spec(name="R", clear=1), 1, False),
    ("clear=1 alone, fresh run", "&insert_sceffects clear=1 &end\n", 0, False),
)

defect = False
for mode in modes():
    for label, commands, count, control in CASES:
        result = track(commands, mode)
        expected = f"exit 0, {count} SCMULT" + (
            f", kick={EXPECTED[PROBE, 0]:.16g}" if count else ", no kick"
        )
        if result["status"]:
            observed = f"exit {result['status']} ({failure_line(result['log'])})"
            ok = False
        else:
            kick = result["kick"]
            observed = f"exit 0, {len(result['insertions'])} SCMULT, kick={kick[PROBE, 0]:.16g}"
            want = EXPECTED if count else np.zeros((N, 2))
            ok = len(result["insertions"]) == count and bool(
                np.allclose(kick, want, rtol=0, atol=ATOL)
            )
        print(f"{mode} {label}: observed={observed} expected={expected} (particle {PROBE + 1})")
        if control and not ok:
            raise SystemExit(f"{mode} {label}: the control fails")
        defect |= not ok
print(f"comparison: kicks atol={ATOL:g} against the manual's linear kick for one SCMULT")
verdict(defect)
