---
title: "SCT-33: ibsEmittance -integrate overruns its output arrays when turns is not a multiple of stepSize"
hide:
  - toc
---

# SCT-33 — ibsEmittance -integrate overruns its output arrays when turns is not a multiple of stepSize

| | |
|---|---|
| Code | [Elegant](../index.md) · Scattering and pressure |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [array allocation, ibsEmittance.c:601–611](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibsEmittance.c#L601-L611)<br>[integration loop and post-loop writes, ibsEmittance.c:1129–1182](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibsEmittance.c#L1129-L1182)<br>[final parameter read, ibsEmittance.c:901–907](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibsEmittance.c#L901-L907)<br>[manual `-integrate`, elegant.tex:9823–9830](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L9823-L9830) |

In ibsEmittance -integrate, the nine per-step output arrays are allocated for floor(turns/stepSize) + 1 entries using integer division. When turns is not an exact multiple of stepSize, the integration loop executes ceil(turns/stepSize) iterations and then writes the final state one slot past the end of every allocated array. For turns = 101 with stepSize = 10 (and turns = 7 with stepSize = 3), Memcheck reports 9 invalid heap writes in IBSIntegrate, and native runs can terminate with SIGSEGV or heap-corruption aborts. Runs where turns is a multiple of stepSize stay within bounds.

Run `python SCT-33.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: SCT-33.py"

    [Download SCT-33.py](SCT-33.py)

    ```python
    """SCT-33: ibsEmittance -integrate overruns its output arrays when turns is not a multiple of stepSize

    In ibsEmittance -integrate, the nine per-step output arrays are allocated for
    floor(turns/stepSize) + 1 entries using integer division. When turns is not an exact multiple of
    stepSize, the integration loop executes ceil(turns/stepSize) iterations and then writes the final
    state one slot past the end of every allocated array. For turns = 101 with stepSize = 10 (and
    turns = 7 with stepSize = 3), Memcheck reports 9 invalid heap writes in IBSIntegrate, and native
    runs can terminate with SIGSEGV or heap-corruption aborts. Runs where turns is a multiple of
    stepSize stay within bounds.

    Setup: the `ibsEmittance` program of the Elegant build and `valgrind` on `PATH`; the script runs
    `ibsEmittance` under Memcheck.

    The script writes the Twiss parameters and radiation integrals of a 12-cell FODO ring with elegant
    and runs `ibsEmittance -integrate` under Valgrind Memcheck for three `(turns, stepSize)` pairs:
    `(100, 10)` as an exact-multiple control verified to complete with zero Memcheck errors, and the
    non-multiples `(101, 10)` and `(7, 3)` where the integration loop exits one slot past the allocated
    arrays and performs nine out-of-bounds writes in `IBSIntegrate`.
    """

    from __future__ import annotations

    import math
    import os
    import re
    import shutil
    import subprocess
    import sys
    import tempfile
    from pathlib import Path

    from _elegant import TIMEOUT, RunFailure, verdict

    CELLS = 12
    LATTICE = (
        "D: DRIF,L=0.5\n"
        "QF: QUAD,L=0.3,K1=1.2\n"
        "QD: QUAD,L=0.3,K1=-1.2\n"
        f"B: SBEN,L=1,ANGLE={2.0 * math.pi / (2 * CELLS)!r},K1=-0.02\n"
        "CELL: LINE=(QF,D,B,D,QD,D,B,D)\n"
        f"RING: LINE=({CELLS}*CELL)\n"
    )
    TWISS = (
        '&run_setup lattice="ring.lte",use_beamline=RING,p_central_mev=2000 &end\n'
        '&twiss_output filename="ring.twi",matched=1,radiation_integrals=1 &end\n'
    )
    CASES = (
        ("turns=100, stepSize=10 (control)", 100, 10, True),
        ("turns=101, stepSize=10", 101, 10, False),
        ("turns=7, stepSize=3", 7, 3, False),
    )
    INVALID_WRITE = re.compile(r"Invalid write of size (\d+)\n((?:==\d+==\s+(?:at|by) .*\n)+)")


    def main() -> None:
        if "RPN_DEFNS" not in os.environ:
            sys.exit("Set RPN_DEFNS to the defns.rpn file of SDDS (see the elegant installation).")
        for prog in ("elegant", "ibsEmittance", "valgrind"):
            if shutil.which(prog) is None:
                sys.exit(f"{prog} must be on PATH.")
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")

        defect = False
        print("Memcheck invalid writes in IBSIntegrate for ibsEmittance -integrate")
        with tempfile.TemporaryDirectory(prefix="elegant-repro-") as tmp:
            work = Path(tmp)
            (work / "ring.lte").write_text(LATTICE)
            (work / "twiss.ele").write_text(TWISS)
            done = subprocess.run(
                ["elegant", "twiss.ele"], cwd=work, env=env, capture_output=True, text=True, timeout=TIMEOUT, check=False
            )
            if done.returncode:
                raise RunFailure("elegant", done.returncode, done.stdout + done.stderr)

            for label, turns, step, control in CASES:
                argv = [
                    "valgrind",
                    "-q",
                    "--error-limit=no",
                    "ibsEmittance",
                    "ring.twi",
                    f"out_{turns}_{step}.ibs",
                    "-charge=1",
                    "-coupling=0.1",
                    "-length=5",
                    f"-integrate=turns={turns},stepSize={step}",
                ]
                done = subprocess.run(
                    argv, cwd=work, env=env, capture_output=True, text=True, timeout=TIMEOUT, check=False
                )
                log = done.stdout + done.stderr
                writes = [
                    (int(size), stack.splitlines()[0].split(": ", 1)[1])
                    for size, stack in INVALID_WRITE.findall(log)
                    if "IBSIntegrate" in stack or "ibsEmittance.c" in stack
                ]
                if control:
                    if done.returncode or writes:
                        sys.exit(
                            f"{label}: control failed (exit {done.returncode}, invalid writes={len(writes)}):\n"
                            f"{log[-2000:]}"
                        )
                    print(f"{label}: observed=exit 0, 0 invalid writes expected=same")
                    continue
                first = f"size {writes[0][0]} at {writes[0][1]}" if writes else "none"
                print(
                    f"{label}: observed=exit {done.returncode}, {len(writes)} invalid writes "
                    f"(first: {first}) expected=exit 0, 0 invalid writes"
                )
                defect |= bool(writes) or done.returncode != 0
        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and AddressSanitizer |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial under Valgrind 3.27.1 |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial under Valgrind 3.27.1 |

