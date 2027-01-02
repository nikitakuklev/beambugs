---
title: "COL-40: CSRCSBEND with IGF=1 and BIN_SIZE writes past its Green-function arrays when the bunch lengthens"
hide:
  - toc
---

# COL-40 — CSRCSBEND with IGF=1 and BIN_SIZE writes past its Green-function arrays when the bunch lengthens

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [rebinning, csbend.c:3527–3535](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L3527-L3535)<br>[histogram and growth, csbend.c:3531–3546](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/csbend.c#L3531-L3546)<br>[IGF allocation, csbend.c:3711–3721](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L3711-L3721)<br>[IGF fill, csbend.c:3724–3739](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L3724-L3739)<br>[BIN_SIZE, track_data.c:2060](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2060)<br>[IGF, track_data.c:2072](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2072) |

With IGF=1 and BIN_SIZE, CSRCSBEND sizes its integrated-Green-function arrays for the bin count of its first slice and fills them up to the current bin count in every later slice. When a chirped bunch lengthens in the bend, the bin count grows and these writes run past the allocation. For 5001 electrons whose histogram grows from 89 to 2912 bins over the 24 slices of a 0.8 m, 0.4 rad bend, the run ends with a segmentation fault, and Valgrind reports an invalid write just past the 89-element array. The same bend with IGF=0, or with IGF=1 and a fixed bin count, completes.

Run `python COL-40.py` with [_csr.py](../helpers/_csr.py) and [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: COL-40.py"

    [Download COL-40.py](COL-40.py)

    ```python
    """COL-40: CSRCSBEND with IGF=1 and BIN_SIZE writes past its Green-function arrays when the bunch lengthens

    With IGF=1 and BIN_SIZE, CSRCSBEND sizes its integrated-Green-function arrays for the bin count of its first slice and fills them up to the current bin count in every later slice. When a chirped bunch lengthens in the bend, the bin count grows and these writes run past the allocation. For 5001 electrons whose histogram grows from 89 to 2912 bins over the 24 slices of a 0.8 m, 0.4 rad bend, the run ends with a segmentation fault, and Valgrind reports an invalid write just past the 89-element array. The same bend with IGF=0, or with IGF=1 and a fixed bin count, completes.

    Setup: `valgrind` on `PATH`; the script runs some cases of serial Elegant under Memcheck.

    The script tracks 5001 electrons (Gaussian quantiles, σ_ct = 12 μm, linear chirp of 1500 m⁻¹ in
    relative momentum about p = 1500 mₑc) through a 0.8 m, 0.4 rad, 24-slice CSRCSBEND with
    STEADY_STATE=1 and BIN_SIZE = 4 fs, which lengthens the bunch from slice to slice. The control with
    IGF=0 runs, and its wake output gives the bin count of every slice; with fixed BINS=128 and IGF=1
    the run also completes. With IGF=1 and BIN_SIZE, the script reports the exit of a plain run and the
    first invalid access Valgrind finds, with the allocation it hits.
    """

    import re

    from _csr import final, gaussian_beam, page, status, track, valgrind
    from _elegant import RunFailure, verdict

    P0 = 1500.0
    BEAM = gaussian_beam(5001, 12e-6, P0, chirp=1500.0)
    BEND = "L=0.8,ANGLE=0.4,N_SLICES=24,BINS=128,STEADY_STATE=1,SG_HALFWIDTH=1"
    CHARGE = "Q: CHARGE,TOTAL=1e-18\n"  # a weak bunch: the CSR kicks do not change the binning

    # Control: IGF=0 with BIN_SIZE completes; its wake file has one page per slice, whose row count is
    # that slice's bin count.
    control = track(
        CHARGE + f'B: CSRCSBEND,{BEND},IGF=0,BIN_SIZE=4e-15,OUTPUT_FILE="wake.sdds"',
        "Q,B",
        BEAM,
        P0,
        outputs=("out.sdds", "wake.sdds"),
    )
    if len(final(control)["p"]) != len(BEAM["p"]):
        raise SystemExit("The IGF=0 control lost particles.")
    wake = control["wake.sdds"]
    bins = [len(page(wake, i)[0]["DeltaGamma"]) for i in range(wake.n_pages)]
    print(
        f"serial IGF=0, BIN_SIZE=4e-15 (control): completed; bins per slice {bins[:4]} ... {bins[-1]}"
    )
    if not bins[-1] > bins[0]:
        raise SystemExit("The bunch does not lengthen in the control.")
    fixed = status(CHARGE + f"B: CSRCSBEND,{BEND},IGF=1", "Q,B", BEAM, P0)
    print(f"serial IGF=1, BINS=128 (control): exit status observed={fixed} expected=0")
    if fixed:
        raise SystemExit("The fixed-bin IGF control fails.")

    # The case: IGF=1 with BIN_SIZE. Expected: valid memory access as the bin count grows; any
    # invalid access or abnormal exit is the defect.
    LATTICE = CHARGE + f"B: CSRCSBEND,{BEND},IGF=1,BIN_SIZE=4e-15"
    exit_status, log = 0, ""
    try:
        track(LATTICE, "Q,B", BEAM, P0, outputs=())
    except RunFailure as failure:  # keep the status and Elegant's termination message
        exit_status, log = failure.status, failure.log
    terminated = re.findall(r"Terminated by \S+", log)
    print(
        f"serial IGF=1, BIN_SIZE=4e-15: exit status observed={exit_status} "
        f"({terminated[0] if terminated else 'no signal'}) expected=0"
    )
    _, vlog = valgrind(LATTICE, "Q,B", BEAM, P0)
    first = re.search(
        r"(Invalid (?:write|read) of size \d+)\n==\d+==\s+at [^(]*\(([^)]*)\).*?\n"
        r"(?:==\d+==\s+by .*\n)*==\d+==\s+Address \S+ is (\d+ bytes after a block of size \d+) alloc'd\n"
        r"==\d+==\s+at .*\n==\d+==\s+by [^(]*\(([^)]*)\)",
        vlog,
    )
    if first:
        access, where, offset, allocated = first.groups()
        print(
            f"serial IGF=1, BIN_SIZE=4e-15 under Valgrind: first invalid access {access} at {where}, "
            f"{offset} allocated at {allocated} (= {int(offset.split()[-1]) // 8} doubles); "
            f"expected no invalid access"
        )
    else:
        print("serial IGF=1, BIN_SIZE=4e-15 under Valgrind: no invalid access found")
    verdict(bool(first) or exit_status != 0)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gemini-4-argon-medium`</span> |  | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source reading, not executed for this claim |
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |

