---
title: "DIA-15: BunchTwissAnalysis.getBunchMoment(0, 0) crashes with SIGSEGV before moments are computed"
hide:
  - toc
---

# DIA-15 — `BunchTwissAnalysis.getBunchMoment(0, 0)` crashes with SIGSEGV before moments are computed

| | |
|---|---|
| Code | [PyORBIT](../index.md) · Diagnostics |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-12-03 on PyORBIT commit [`1f7fce3`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/1f7fce37f08f), committed 2026-11-19 |
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with PyORBIT commit [`db37736`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/db377365e58e) (head build) |
| Pull request | [[gh:https://github.com/PyORBIT-Collaboration/PyORBIT3/pull/174]], fix |
| Source | [`BunchTwissAnalysis.cc#L11-L37`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/src/orbit/BunchDiagnostics/BunchTwissAnalysis.cc#L11-L37)<br>[`BunchTwissAnalysis.hh#L108-L112`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/src/orbit/BunchDiagnostics/BunchTwissAnalysis.hh#L108-L112)<br>[`BunchTwissAnalysis.cc#L346-L350`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/src/orbit/BunchDiagnostics/BunchTwissAnalysis.cc#L346-L350)<br>[`BunchTwissAnalysis.cc#L207-L223`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/src/orbit/BunchDiagnostics/BunchTwissAnalysis.cc#L207-L223)<br>[`wrap_bunch_twiss_analysis.cc#L86-L94`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/src/orbit/BunchDiagnostics/wrap_bunch_twiss_analysis.cc#L86-L94) |

`BunchTwissAnalysis.getBunchMoment(i, j)` returns an entry of the moment table that `computeBunchMoments` allocates and fills, but nothing allocates the table before the first such call. On a new analyzer, or after `analyzeBunch` alone, `getBunchMoment(0, 0)` passes the index check against the initial order 0, reads the unallocated table, and the interpreter dies with a segmentation fault instead of raising an error. Other indices return 0.0 on a new analyzer. After `computeBunchMoments(bunch, 3, 0, 0)` the same call returns the zeroth moment, 1.0.

Run `python DIA-15.py`.

??? example "Reproducer: DIA-15.py"

    [Download DIA-15.py](DIA-15.py)

    ```python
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

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-07</span> | main (`28df66018aeb`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-sol`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | main (`1f7fce37f08f`), source, serial, CPU, double |

