"""DIA-15: `BunchTwissAnalysis.getBunchMoment(0, 0)` crashes with SIGSEGV before moments are computed

`BunchTwissAnalysis.getBunchMoment(i, j)` returns an entry of the moment table that `computeBunchMoments` allocates and fills, but nothing allocates the table before the first such call. On a new analyzer, or after `analyzeBunch` alone, `getBunchMoment(0, 0)` passes the index check against the initial order 0, reads the unallocated table, and the interpreter dies with a segmentation fault instead of raising an error. Other indices return 0.0 on a new analyzer. After `computeBunchMoments(bunch, 3, 0, 0)` the same call returns the zeroth moment, 1.0.

The script runs each call in a child interpreter and reports its exit status: `getBunchMoment(0, 0)` on a new analyzer and after `analyzeBunch` of a 64-particle bunch, and, as controls, `getBunchMoment(1, 0)` on a new analyzer and `getBunchMoment(0, 0)` after `computeBunchMoments`. The expected result of a call before any moment computation is a Python exception or a defined value, not the end of the process; the zeroth moment of a computed table is 1 by normalization.
"""

import itertools
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import signal
import subprocess
import sys

from orbit.core.bunch import Bunch, BunchTwissAnalysis


def bunch():
    b = Bunch()
    b.getSyncParticle().kinEnergy(0.8)
    for signs in itertools.product((1, -1), repeat=6):  # 64 particles, every sign combination
        b.addParticle(*(s * a for s, a in zip(signs, (1e-3, 2.5e-4, 1e-3, 2.5e-4, 1e-3, 1e-4))))
    return b


if len(sys.argv) == 3 and sys.argv[1] == "child":
    t = BunchTwissAnalysis()
    if sys.argv[2] == "analyzed":
        t.analyzeBunch(bunch())
    elif sys.argv[2] == "computed":
        t.computeBunchMoments(bunch(), 3, 0, 0)
    i = 1 if sys.argv[2] == "fresh-1-0" else 0
    print(t.getBunchMoment(i, 0), flush=True)
    sys.exit(0)


def child(state):
    r = subprocess.run(
        [sys.executable, "-I", __file__, "child", state],
        capture_output=True,
        text=True,
        check=False,
    )
    status = (
        f"killed by {signal.Signals(-r.returncode).name}"
        if r.returncode < 0
        else f"exit status {r.returncode}"
    )
    return r.returncode, status, r.stdout.strip()


crashes, controls_ok = 0, True
for state, call, role in (
    ("fresh", "new analyzer, getBunchMoment(0, 0)", ""),
    ("analyzed", "after analyzeBunch, getBunchMoment(0, 0)", ""),
    ("fresh-1-0", "new analyzer, getBunchMoment(1, 0)", "control, "),
    ("computed", "after computeBunchMoments(bunch, 3, 0, 0), getBunchMoment(0, 0)", "control, "),
):
    code, status, out = child(state)
    expected = (
        "1.0 (zeroth moment)"
        if state == "computed"
        else "exit status 0 with a value, or a Python exception"
    )
    print(f"[{role}{call}] child {status}, stdout {out!r}; expected {expected}")
    if role:
        controls_ok &= code == 0 and out == ("1.0" if state == "computed" else "0.0")
    else:
        crashes += code == -signal.SIGSEGV
print("DEFECT REPRODUCED" if crashes == 2 and controls_ok else "NOT REPRODUCED")
