---
title: "COL-30: insert_sceffects with skip = 0 inserts no SCMULT when name or type matches nothing"
hide:
  - toc
---

# COL-30 — insert_sceffects with skip = 0 inserts no SCMULT when name or type matches nothing

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-04 on Elegant commit [`0355dd6`](https://github.com/rtsoliday/elegant/commit/0355dd6aca12), committed 2026-11-03 |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f) (head build) |
| Commit | [[gh:https://github.com/rtsoliday/elegant/commit/45a95c8c145c2053b9179a29d076992402cc0b46]], fix, opened by others from this evidence |
| Source | [insertSCMULT, get_beamline.c:2428–2452](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L2428-L2452)<br>[end insertion, get_beamline.c:466–475](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/get_beamline.c#L466-L475)<br>[skip, elegant.tex:4497–4498](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/doc/elegant.tex#L4497-L4498)<br>[important notes, elegant.tex:4777–4778](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L4777-L4778)<br>[elegant.tex:12074–12075](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L12074-L12075) |

With the default skip = 0, insert_sceffects adds its single end-of-beamline SCMULT only if the name and type selectors match at least one element: a name absent from the lattice, or a type no element has, leaves the ring without space charge, and the run completes without a warning. The manual states that skip = 0 inserts one SCMULT at the end of the beamline regardless of whether name or type is given, and the manual's linear kick for that element is the expected value. In a one-segment ring with a 0.8000 nC bunch at momentum 10.00 mₑc, the expected slope kick of 2.379×10⁻⁴ becomes exactly zero, while name = "*" gives it.

Run `python COL-30.py` with [_elegant.py](../helpers/_elegant.py) and [_scinsert.py](../helpers/_scinsert.py) in the same directory.

??? example "Reproducer: COL-30.py"

    [Download COL-30.py](COL-30.py)

    ```python
    """COL-30: insert_sceffects with skip = 0 inserts no SCMULT when name or type matches nothing

    With the default skip = 0, insert_sceffects adds its single end-of-beamline SCMULT only if the name
    and type selectors match at least one element: a name absent from the lattice, or a type no element
    has, leaves the ring without space charge, and the run completes without a warning. The manual
    states that skip = 0 inserts one SCMULT at the end of the beamline regardless of whether name or
    type is given, and the manual's linear kick for that element is the expected value. In a
    one-segment ring with a 0.8000 nC bunch at momentum 10.00 mₑc, the expected slope kick of
    2.379×10⁻⁴ becomes exactly zero, while name = "*" gives it.

    The script runs a one-segment ring (a 0.8 nC bunch of 243 particles and a 1 m EMATRIX quarter
    turn) with insert_sceffects at the default skip = 0 and selectors that match no element: a name
    absent from the ring, and an existing element type absent from the ring. The manual requires one
    SCMULT at the end of the beamline in every case, so the expected kick is the manual's linear formula
    for one SCMULT after the segment. A matching selector, name = "*", is the control.
    """

    import numpy as np
    from _elegant import modes, verdict
    from _scinsert import failure_line, linear_kick, spec, track

    EXPECTED = linear_kick()
    PROBE = int(np.argmax(EXPECTED[:, 0]))  # the reported particle: largest horizontal kick
    ATOL = 1e-18
    CASES = (
        ('name="*" (control)', spec(name="*"), True),
        ('name="ABSENT"', spec(name="ABSENT"), False),
        ('name="*",type="QUAD" (no QUAD in the ring)', spec(name="*", type="QUAD"), False),
    )

    defect = False
    for mode in modes():
        for label, commands, control in CASES:
            result = track(commands, mode)
            if result["status"]:
                raise SystemExit(
                    f"{mode} {label}: exit {result['status']} ({failure_line(result['log'])})"
                )
            kick = result["kick"]
            print(
                f"{mode} skip=0, {label}: observed={len(result['insertions'])} SCMULT, "
                f"kick={kick[PROBE, 0]:.16g} expected=1 SCMULT, kick={EXPECTED[PROBE, 0]:.16g} "
                f"(particle {PROBE + 1}, exit status 0)"
            )
            ok = len(result["insertions"]) == 1 and bool(np.allclose(kick, EXPECTED, rtol=0, atol=ATOL))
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

