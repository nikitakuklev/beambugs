---
title: "SCT-29: IBSCATTER elements with different NSLICE read and write past a shared Twiss buffer"
hide:
  - toc
---

# SCT-29 — IBSCATTER elements with different NSLICE read and write past a shared Twiss buffer

| | |
|---|---|
| Code | [Elegant](../index.md) · Scattering and pressure |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`twiss0` declaration, ibs_tracking.c:20](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibs_tracking.c#L20)<br>[`twiss0` one-time allocation, ibs_tracking.c:901–916](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibs_tracking.c#L901-L916)<br>[track_data.c:2517](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2517)<br>[`forth_propagate_twiss` indexing and writes, ibs_tracking.c:1151–1189](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibs_tracking.c#L1151-L1189)<br>[`NSLICE`, track_data.c:2519](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2519) |

IBSCATTER stores per-slice starting Twiss parameters in a single file-static buffer allocated once with the first IBSCATTER element's NSLICE value. When a downstream IBSCATTER element specifies a larger NSLICE with the default FORCE_MATCHED_TWISS=0, slice indices beyond the first element's count read and write past the allocated heap block during Twiss propagation. With two IBSCATTER elements using NSLICE=1 then NSLICE=7, Memcheck reports 5 invalid reads and 10 invalid writes of size 8, and slices 2 through 7 of the second element produce NaN longitudinal growth rates. Equal or decreasing NSLICE counts remain inside the buffer.

Run `python SCT-29.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: SCT-29.py"

    [Download SCT-29.py](SCT-29.py)

    ```python
    """SCT-29: IBSCATTER elements with different NSLICE read and write past a shared Twiss buffer

    IBSCATTER stores per-slice starting Twiss parameters in a single file-static buffer allocated once
    with the first IBSCATTER element's NSLICE value. When a downstream IBSCATTER element specifies a
    larger NSLICE with the default FORCE_MATCHED_TWISS=0, slice indices beyond the first element's
    count read and write past the allocated heap block during Twiss propagation. With two IBSCATTER
    elements using NSLICE=1 then NSLICE=7, Memcheck reports 5 invalid reads and 10 invalid writes of
    size 8, and slices 2 through 7 of the second element produce NaN longitudinal growth rates. Equal
    or decreasing NSLICE counts remain inside the buffer.

    Setup: `valgrind` on `PATH`; the script runs serial Elegant under Memcheck.

    The script tracks a 300-particle electron bunch through two IBSCATTER elements separated by drifts
    under Valgrind Memcheck with default `FORCE_MATCHED_TWISS=0`. Equal (`NSLICE` 7 then 7) and
    decreasing (`NSLICE` 7 then 1) slice counts serve as controls verified to complete with zero Memcheck
    errors and finite growth rates. Increasing `NSLICE` from 1 to 7 overruns the single static `twiss0`
    array allocated from the first element's slice count, producing invalid reads and writes in
    `forth_propagate_twiss` and NaN growth rates in slices 2–7 of the second element.
    """

    from __future__ import annotations

    import os
    import re
    import shutil
    import subprocess
    import sys
    import tempfile
    from pathlib import Path

    import numpy as np
    import pysdds
    from _elegant import TIMEOUT, verdict

    CASES = (
        ("NSLICE 7 then 7 (control)", 7, 7, True),
        ("NSLICE 7 then 1 (control)", 7, 1, True),
        ("NSLICE 1 then 7", 1, 7, False),
    )
    # Match a Valgrind Invalid read/write block with its call stack.
    INVALID_MEM = re.compile(
        r"Invalid (read|write) of size (\d+)\n((?:==\d+==\s+(?:at|by) .*\n)+)"
    )


    def inputs(n1: int, n2: int) -> dict[str, str]:
        lte = (
            "Q: CHARGE,TOTAL=1e-9\n"
            "D: DRIF,L=1\n"
            f'I1: IBSCATTER,ISRING=0,BUNCHED_BEAM_MODE=0,SMOOTH=1,NSLICE={n1},FILENAME="ibs1.sdds"\n'
            f'I2: IBSCATTER,ISRING=0,BUNCHED_BEAM_MODE=0,SMOOTH=1,NSLICE={n2},FILENAME="ibs2.sdds"\n'
            "BL: LINE=(Q,D,D,D,I1,D,D,D,I2)\n"
        )
        ele = (
            "&run_setup lattice=lattice.lte,use_beamline=BL,p_central=200,random_number_seed=2901 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&twiss_output matched=0,beta_x=2,beta_y=2 &end\n"
            "&bunched_beam n_particles_per_bunch=300,emit_x=1e-8,emit_y=1e-8,beta_x=2,beta_y=2,"
            "sigma_s=1e-3,sigma_dp=1e-4 &end\n"
            "&track &end\n"
        )
        return {"lattice.lte": lte, "run.ele": ele}


    def checked_run(n1: int, n2: int):
        if shutil.which("valgrind") is None or shutil.which("elegant") is None:
            sys.exit("valgrind and elegant must be on PATH.")
        if "RPN_DEFNS" not in os.environ:
            sys.exit("Set RPN_DEFNS to the defns.rpn file of SDDS (see the elegant installation).")
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        with tempfile.TemporaryDirectory(prefix="elegant-repro-") as tmp:
            work = Path(tmp)
            for name, text in inputs(n1, n2).items():
                (work / name).write_text(text)
            try:
                done = subprocess.run(
                    ["valgrind", "-q", "--error-limit=no", "elegant", "run.ele"],
                    cwd=work,
                    env=env,
                    capture_output=True,
                    text=True,
                    timeout=TIMEOUT,
                    check=False,
                )
            except subprocess.TimeoutExpired:
                sys.exit(f"valgrind elegant exceeded {TIMEOUT} s")
            log = done.stdout + done.stderr
            rates: np.ndarray | None = None
            if (work / "ibs2.sdds").exists():
                sdds = pysdds.read(work / "ibs2.sdds")
                rates = np.asarray(sdds["zGrowthRate"].data, dtype=float)
        hits = [
            (kind, int(size), stack.splitlines()[0].split(": ", 1)[1])
            for kind, size, stack in INVALID_MEM.findall(log)
            if "forth_propagate_twiss" in stack or "ibs_tracking.c" in stack
        ]
        return done.returncode, log, hits, rates


    def main() -> None:
        defect = False
        print("Memcheck invalid reads/writes in ibs_tracking.c for two IBSCATTER elements, serial elegant")
        for label, n1, n2, control in CASES:
            status, log, hits, rates = checked_run(n1, n2)
            reads = [h for h in hits if h[0] == "read"]
            writes = [h for h in hits if h[0] == "write"]
            nan_count = int(np.sum(~np.isfinite(rates))) if rates is not None else -1
            if control:
                if status or hits or rates is None or nan_count != 0:
                    sys.exit(
                        f"serial {label}: failed control (status={status}, hits={len(hits)}, nans={nan_count}):\n"
                        f"{log[-2000:]}"
                    )
                print(
                    f"serial {label}: observed=exit 0, 0 invalid reads/writes, 0/{len(rates)} NaN rates "
                    "expected=same"
                )
                continue
            first_write = next((h[2] for h in writes), "none")
            first_read = next((h[2] for h in reads), "none")
            print(
                f"serial {label}: observed=exit {status}, {len(reads)} invalid reads (first: {first_read}), "
                f"{len(writes)} invalid writes (first: {first_write}), "
                f"{nan_count}/{len(rates) if rates is not None else n2} NaN zGrowthRate slices "
                "expected=exit 0, 0 invalid reads/writes, 0 NaN slices"
            )
            defect |= bool(hits) or status != 0 or nan_count > 0
        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial under Valgrind 3.27.1 |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial under Valgrind 3.27.1 and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial under Valgrind 3.27.1 |

