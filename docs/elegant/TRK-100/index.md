---
title: "TRK-100: CSBEND with REFERENCE_CORRECTION and FSE_CORRECTION frees its reference-trajectory array twice when L or ANGLE changes"
hide:
  - toc
---

# TRK-100 — CSBEND with REFERENCE_CORRECTION and FSE_CORRECTION frees its reference-trajectory array twice when L or ANGLE changes

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [matrix call site, src/compute_matrices.c:1817](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L1817)<br>[shallow copy and simplex call, src/csbend.c:7203–7210](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L7203-L7210)<br>[penalty tracker, src/csbend.c:7178–7188](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L7178-L7188)<br>[reallocation and free, src/csbend.c:1116–1136](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L1116-L1136)<br>[variation matrix refresh, src/vary.c:526–527](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/vary.c#L526-L527)<br>[REFERENCE_CORRECTION, doc/csbend.tex:13–20](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/csbend.tex#L13-L20)<br>[FSE_CORRECTION model 2, doc/csbend.tex:78–80](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/csbend.tex#L78-L80)<br>[FSE_CORRECTION model 4, doc/csbend.tex:92–94](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/csbend.tex#L92-L94) |

When a `CSBEND` sets both `REFERENCE_CORRECTION=1` and `FSE_CORRECTION=1` with edge model 2 or 4, the FSE optimizer makes a shallow struct copy that shares the `refTrajectoryChange` heap pointer. When `L` or `ANGLE` changes between steps and a matrix update invokes the optimizer, the copy frees that array, leaving the original element with a dangling pointer that tracking frees a second time. In four-step `vary_element` scans of `L` (0.8000 to 0.9500 m) or `ANGLE` (0.2000 to 0.2600 rad) with 40 slices, serial Elegant aborts on heap corruption and Memcheck records two invalid frees and one invalid read. Enabling only one correction, or varying `K1` at fixed `L` and `ANGLE`, completes cleanly.

Run `python TRK-100.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-100.py"

    [Download TRK-100.py](TRK-100.py)

    ```python
    """TRK-100: CSBEND with REFERENCE_CORRECTION and FSE_CORRECTION frees its reference-trajectory array twice when L or ANGLE changes

    When a `CSBEND` sets both `REFERENCE_CORRECTION=1` and `FSE_CORRECTION=1` with edge model 2 or 4,
    the FSE optimizer makes a shallow struct copy that shares the `refTrajectoryChange` heap pointer.
    When `L` or `ANGLE` changes between steps and a matrix update invokes the optimizer, the copy frees
    that array, leaving the original element with a dangling pointer that tracking frees a second time.
    In four-step `vary_element` scans of `L` (0.8000 to 0.9500 m) or `ANGLE` (0.2000 to 0.2600 rad)
    with 40 slices, serial Elegant aborts on heap corruption and Memcheck records two invalid frees and
    one invalid read. Enabling only one correction, or varying `K1` at fixed `L` and `ANGLE`, completes
    cleanly.

    Setup: `valgrind` on `PATH`; the script runs serial Elegant both directly and under Memcheck.

    The script runs four-step `vary_element` scans over `L` and `ANGLE` on a 40-slice `CSBEND` between
    drifts with edge model 2 (with and without `twiss_output`) and edge model 4, directly and under
    Valgrind Memcheck. Scans with only `REFERENCE_CORRECTION=1`, only `FSE_CORRECTION=1`, or varying
    `K1` with both corrections enabled serve as controls verifying clean exit with zero Memcheck
    errors.
    """

    from __future__ import annotations

    import os
    import re
    import shutil
    import subprocess
    import sys
    import tempfile
    from pathlib import Path

    from _elegant import TIMEOUT, verdict

    INVALID_FREE = re.compile(
        r"(Invalid free\(\) / delete / delete\[\] / realloc\(\)|Invalid read of size \d+)\n"
        r"((?:==\d+==\s+(?:at|by) .*\n)+)"
    )


    def make_inputs(
        edge_model: int,
        ref_corr: int,
        fse_corr: int,
        vary_item: str,
        initial: float,
        final: float,
        *,
        with_twiss: bool = True,
    ) -> dict[str, str]:
        lte = (
            f"B: CSBEND,L=0.8,ANGLE=0.2,E1=0.1,E2=0.1,N_SLICES=40,INTEGRATION_ORDER=4,"
            f"EDGE1_EFFECTS={edge_model},EDGE2_EFFECTS={edge_model},"
            f"HGAP=0.02,FINT=0.5,REFERENCE_CORRECTION={ref_corr},FSE_CORRECTION={fse_corr}\n"
            "D: DRIFT,L=0.3\n"
            "BL: LINE=(D,B,D)\n"
        )
        twiss_cmd = "&twiss_output matched=0,beta_x=5,beta_y=5 &end\n" if with_twiss else ""
        ele = (
            "&global_settings echo_namelists=0 &end\n"
            "&run_setup lattice=lattice.lte,use_beamline=BL,p_central=2000 &end\n"
            f"{twiss_cmd}"
            "&run_control n_indices=1 &end\n"
            f"&vary_element name=B,item={vary_item},initial={initial!r},final={final!r},"
            "index_number=0,index_limit=4 &end\n"
            "&bunched_beam n_particles_per_bunch=4 &end\n"
            "&track &end\n"
        )
        return {"lattice.lte": lte, "run.ele": ele}


    def run_case(files: dict[str, str], use_valgrind: bool) -> tuple[int, str, list[tuple[str, str]]]:
        argv = ["elegant", "run.ele"]
        if use_valgrind:
            argv = ["valgrind", "-q", "--error-limit=no", *argv]
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        with tempfile.TemporaryDirectory(prefix="elegant-repro-") as tmp:
            work = Path(tmp)
            for name, text in files.items():
                (work / name).write_text(text)
            try:
                done = subprocess.run(
                    argv,
                    cwd=work,
                    env=env,
                    capture_output=True,
                    text=True,
                    timeout=TIMEOUT,
                    check=False,
                )
            except subprocess.TimeoutExpired:
                sys.exit(f"{' '.join(argv)} exceeded {TIMEOUT} s")
        log = done.stdout + done.stderr
        hits = []
        for kind, stack in INVALID_FREE.findall(log):
            if "csbend.c" in stack or "track_through_csbend" in stack:
                cs_line = next(
                    (ln.split(": ", 1)[1].strip() for ln in stack.splitlines() if "csbend.c" in ln),
                    stack.splitlines()[0].split(": ", 1)[1].strip(),
                )
                hits.append((kind, cs_line))
        return done.returncode, log, hits


    def main() -> None:
        if shutil.which("elegant") is None or shutil.which("valgrind") is None:
            sys.exit("elegant and valgrind must be on PATH.")
        if "RPN_DEFNS" not in os.environ:
            sys.exit("Set RPN_DEFNS to the defns.rpn file of SDDS (see the elegant installation).")

        defect = False
        controls = [
            ("control vary L, REFERENCE_CORRECTION=1 only", 2, 1, 0, "L", 0.8, 0.95),
            ("control vary L, FSE_CORRECTION=1 only", 2, 0, 1, "L", 0.8, 0.95),
            ("control vary K1, both corrections", 2, 1, 1, "K1", 0.0, 0.6),
        ]
        for label, edge, ref_c, fse_c, item, v0, v1 in controls:
            files = make_inputs(edge, ref_c, fse_c, item, v0, v1)
            rc_dir, log_dir, _ = run_case(files, use_valgrind=False)
            rc_vg, log_vg, hits = run_case(files, use_valgrind=True)
            if rc_dir != 0 or rc_vg != 0 or hits:
                sys.exit(
                    f"serial {label}: control failed (direct rc={rc_dir}, valgrind rc={rc_vg}, "
                    f"hits={len(hits)}):\n{log_dir[-1000:]}\n{log_vg[-1000:]}"
                )
            print(
                f"serial {label}: direct exit={rc_dir}, valgrind exit={rc_vg}, "
                "0 invalid frees/reads expected=same"
            )

        cases = [
            ("vary L, edge model 2, both corrections", 2, 1, 1, "L", 0.8, 0.95, True),
            ("vary L, edge model 2, both corrections, no twiss_output", 2, 1, 1, "L", 0.8, 0.95, False),
            ("vary ANGLE, edge model 2, both corrections", 2, 1, 1, "ANGLE", 0.2, 0.26, True),
            ("vary L, edge model 4, both corrections", 4, 1, 1, "L", 0.8, 0.95, True),
        ]
        for label, edge, ref_c, fse_c, item, v0, v1, with_twiss in cases:
            files = make_inputs(edge, ref_c, fse_c, item, v0, v1, with_twiss=with_twiss)
            rc_dir, log_dir, _ = run_case(files, use_valgrind=False)
            rc_vg, _, hits = run_case(files, use_valgrind=True)
            invalid_frees = [h for h in hits if h[0].startswith("Invalid free")]
            invalid_reads = [h for h in hits if h[0].startswith("Invalid read")]
            has_heap_msg = any(
                tok in log_dir.lower()
                for tok in ("double free", "free()", "corrupt", "sigabrt", "sigsegv")
            )
            first_free = invalid_frees[0][1] if invalid_frees else "none"
            n_frees, n_reads = len(invalid_frees), len(invalid_reads)
            print(
                f"serial {label}: direct exit={rc_dir} (heap-abort msg={has_heap_msg}), "
                f"valgrind exit={rc_vg}, {n_frees} invalid free(s) (first: {first_free}), "
                f"{n_reads} invalid read(s) expected=exit 0, 0 invalid frees/reads"
            )
            defect |= rc_dir != 0 or bool(invalid_frees)

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and Valgrind |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial, Valgrind, and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial, Valgrind Memcheck, and 3-rank Pelegant |

