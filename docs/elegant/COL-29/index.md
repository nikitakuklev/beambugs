---
title: "COL-29: insert_sceffects clear leaves a negative specification count, crashing or silently dropping every SCMULT"
hide:
  - toc
---

# COL-29 — insert_sceffects clear leaves a negative specification count, crashing or silently dropping every SCMULT

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-04 on Elegant commit [`0355dd6`](https://github.com/rtsoliday/elegant/commit/0355dd6aca12), committed 2026-11-03 |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f) (head build) |
| Commit | [[gh:https://github.com/rtsoliday/elegant/commit/45a95c8c145c2053b9179a29d076992402cc0b46]], fix, opened by others from this evidence |
| Source | [clearSCSpecs, get_beamline.c:2364–2377](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/get_beamline.c#L2364-L2377)<br>[clear and disable, insertSCeffects.cc:135–141](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/insertSCeffects.cc#L135-L141)<br>[warning, insertSCeffects.cc:166–170](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/insertSCeffects.cc#L166-L170)<br>[addSCSpec, get_beamline.c:2387–2405](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L2387-L2405)<br>[disable and clear, elegant.tex:4723–4724](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L4723-L4724) |

Setting clear = 1 on insert_sceffects decrements the count of insertion specifications to −1 instead of 0, so the next specification is written one entry before its array. Clearing and replacing an earlier command with the same selector then completes with no SCMULT and no warning, so the run has no space charge; clearing in a fresh run and clearing alone crash. Under the manual's specification that clear deletes prior insertions, each run completes cleanly, and every run with a selector inserts one SCMULT. In a one-segment ring with a 0.8000 nC bunch, the replacement's expected linear slope kick of 2.379×10⁻⁴ becomes exactly zero.

Run `python COL-29.py` with [_elegant.py](../helpers/_elegant.py) and [_scinsert.py](../helpers/_scinsert.py) in the same directory.

??? example "Reproducer: COL-29.py"

    [Download COL-29.py](COL-29.py)

    ```python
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

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, serial |

