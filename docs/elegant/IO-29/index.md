---
title: "IO-29: CCBEND and LGBEND free a literal CENTROID_OUTPUT_FILE name and then re-read it, which can drop all pages or hang Pelegant"
hide:
  - toc
---

# IO-29 — CCBEND and LGBEND free a literal CENTROID_OUTPUT_FILE name and then re-read it, which can drop all pages or hang Pelegant

| | |
|---|---|
| Code | [Elegant](../index.md) · Lattices, particles and I/O |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`compose_filename`, src/compose_fn.c:20–25](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compose_fn.c#L20-L25)<br>[`compose_filename_occurence`, src/compose_fn.c:75–76](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compose_fn.c#L75-L76)<br>[`ccbendSetupCentroidOutput`, src/ccbend.c:76–110](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L76-L110)<br>[setup and optimize call, src/ccbend.c:474–476](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L474-L476)<br>[reference-ray call, src/ccbend.c:352](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L352)<br>[`copy_p_elem`, src/mad_parse.c:1272](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mad_parse.c#L1272)<br>[`determineMatrixHigherOrder`, src/analyze.c:1614](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L1614)<br>[`ccbendCentroidSumsEnabled`, src/ccbend.c:112–118](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L112-L118)<br>[`lgbendSetupCentroidOutput`, src/lgbend.c:49–84](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L49-L84)<br>[`lgbendCentroidSumsEnabled`, src/lgbend.c:86–92](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L86-L92)<br>[setup and optimize call, src/lgbend.c:306–308](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L306-L308)<br>[`ccbendWriteCentroidOutput`, src/ccbend.c:138–141](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L138-L141)<br>[`lgbendWriteCentroidOutput`, src/lgbend.c:116–119](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L116-L119)<br>[`setUpCBSPhotonOutputFile`, src/CBScat.c:505–531](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/CBScat.c#L505-L531)<br>[`set_up_watch_point`, src/compute_matrices.c:2171–2174](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L2171-L2174)<br>[`set_up_histogram`, src/compute_matrices.c:2255–2257](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L2255-L2257)<br>[`WATCH` warning, src/do_tracking.c:1991–1997](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/do_tracking.c#L1991-L1997)<br>[`HISTOGRAM` warning, src/do_tracking.c:2134–2140](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/do_tracking.c#L2134-L2140)<br>[`PARTICLE_OUTPUT_FILE`, src/csbend.c:3160–3185](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L3160-L3185)<br>[`OUTPUT_FILE`, src/csbend.c:3190–3218](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L3190-L3218)<br>[`frfmode.c`, src/frfmode.c:713–714](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/frfmode.c#L713-L714)<br>[`ftrfmode.c`, src/ftrfmode.c:861–862](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ftrfmode.c#L861-L862)<br>[`twiss.cc`, src/twiss.cc:3538–3539](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L3538-L3539)<br>[incomplete filenames, doc/elegant.tex:774–778](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L774-L778)<br>[literal `WATCH` example, doc/watch.tex:35–43](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/watch.tex#L35-L43)<br>[`ccbend_param`, src/track_data.c:3861](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3861)<br>[`lgbend_param`, src/track_data.c:4062](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4062)<br>[Centroid output, doc/lgbend.tex:58–62](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/lgbend.tex#L58-L62) |

When `CCBEND` or `LGBEND` sets `CENTROID_OUTPUT_FILE` to a literal filename without `%s`, `compose_filename` returns the element's own string pointer and centroid setup unconditionally frees it. Later calls starting in pass 0 re-read that freed string; under Valgrind Memcheck with `--free-fill=0x00`, four-pass runs record 211 invalid reads on `CCBEND` and 158 on `LGBEND` (201 and 152 in one pass) and silently write zero data pages instead of four. In three-rank Pelegant, only rank 1 frees the string, so a zeroed first byte makes rank 1 skip `MPI_Allreduce` while rank 2 blocks in it. Sibling callers (`CBSCAT`, `WATCH`, `HISTOGRAM`, `CSRCSBEND`) share this use-after-free; filenames with `%s` complete cleanly with all expected pages.

Run `python IO-29.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: IO-29.py"

    [Download IO-29.py](IO-29.py)

    ```python
    """IO-29: CCBEND and LGBEND free a literal CENTROID_OUTPUT_FILE name and then re-read it, which can drop all pages or hang Pelegant

    When `CCBEND` or `LGBEND` sets `CENTROID_OUTPUT_FILE` to a literal filename without `%s`, `compose_filename` returns the element's own string pointer and centroid setup unconditionally frees it. Later calls starting in pass 0 re-read that freed string; under Valgrind Memcheck with `--free-fill=0x00`, four-pass runs record 211 invalid reads on `CCBEND` and 158 on `LGBEND` (201 and 152 in one pass) and silently write zero data pages instead of four. In three-rank Pelegant, only rank 1 frees the string, so a zeroed first byte makes rank 1 skip `MPI_Allreduce` while rank 2 blocks in it. Sibling callers (`CBSCAT`, `WATCH`, `HISTOGRAM`, `CSRCSBEND`) share this use-after-free; filenames with `%s` complete cleanly with all expected pages.

    Setup: `valgrind` on `PATH`; the script runs serial Elegant under Memcheck with `--error-exitcode=99 --free-fill=0x00`.

    The script runs deterministic serial cases under Valgrind Memcheck comparing literal filenames against `%s` controls on `CCBEND` (one-pass plain tracking and four-pass tracking after `twiss_output`) and a four-segment `LGBEND` (one-pass and four-pass tracking). It verifies both the `Invalid read of size 1` stacks on the freed string blocks and the zero-page header-only SDDS output under zero-filled frees. It also exercises four sibling re-read sites (`CBSCAT`, `WATCH`, `HISTOGRAM`, and `CSRCSBEND`), where `CBSCAT` loses passes 1–2 and `WATCH`/`HISTOGRAM` lose the filename in their `INTERVAL` warnings.
    """

    from __future__ import annotations

    import os
    import re
    import shutil
    import subprocess
    import sys
    import tempfile
    from pathlib import Path

    import pysdds
    from _elegant import TIMEOUT, verdict

    LGBEND_CONFIG = """\
    SDDS1
    &description contents="Four-segment LGBEND configuration", &end
    &column name=ParameterName, type=string, &end
    &column name=ParameterValue, type=double, &end
    &data mode=ascii, &end
    ! page number 1
    8
    LONGIT_L 0.25
    K1 0.05
    K2 0.20
    ANGLE 0.001
    ENTRY_X 0
    ENTRY_ANGLE 0.002
    EXIT_X 0
    EXIT_ANGLE 0.001
    ! page number 2
    6
    LONGIT_L 0.25
    K1 -0.05
    K2 -0.20
    ANGLE 0.001
    EXIT_X 0
    EXIT_ANGLE 0
    ! page number 3
    6
    LONGIT_L 0.25
    K1 0.04
    K2 0.15
    ANGLE 0.001
    EXIT_X 0
    EXIT_ANGLE -0.001
    ! page number 4
    6
    LONGIT_L 0.25
    K1 -0.04
    K2 -0.15
    ANGLE 0.001
    EXIT_X 0
    EXIT_ANGLE -0.002
    """

    ERROR_SUMMARY_RE = re.compile(r"ERROR SUMMARY:\s+(\d+)\s+errors?\s+from\s+(\d+)\s+contexts?")
    INVALID_READ_RE = re.compile(
        r"Invalid read of size (\d+)\n"
        r"((?:==\d+==\s+(?:at|by) .*\n)+)"
        r"==\d+==\s+Address \S+ is \d+ bytes inside a block of size \d+ free'd\n"
        r"((?:==\d+==\s+(?:at|by) .*\n)+)"
    )
    FRAME_SRC_RE = re.compile(r"==\d+==\s+(?:at|by) 0x[0-9A-Fa-f]+:\s+([^(]+)\(([^)]+:\d+)\)")


    def first_src_frame(stack: str, filename_hints: str | tuple[str, ...]) -> str:
        hints = (filename_hints,) if isinstance(filename_hints, str) else filename_hints
        frames = FRAME_SRC_RE.findall(stack)
        for hint in hints:
            for fn, loc in frames:
                if hint in loc:
                    return f"{fn.strip()} ({loc})"
        for fn, loc in frames:
            if "vg_replace_" not in loc:
                return f"{fn.strip()} ({loc})"
        return f"{frames[0][0].strip()} ({frames[0][1]})" if frames else "unknown"


    def run_memcheck(
        files: dict[str, str],
        *,
        output_sdds: str | None = None,
    ) -> tuple[int, int, int, list[tuple[str, str]], int | None, str]:
        argv = [
            "valgrind",
            "--vgdb=no",
            "--error-exitcode=99",
            "--error-limit=no",
            "--free-fill=0x00",
            "elegant",
            "run.ele",
        ]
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
            pages: int | None = None
            if output_sdds is not None:
                out_path = work / output_sdds
                if not out_path.exists():
                    sys.exit(f"Expected output file {output_sdds} was not created.")
                pages = int(pysdds.read(out_path).n_pages)
        log = done.stdout + done.stderr
        m_sum = ERROR_SUMMARY_RE.findall(log)
        if not m_sum:
            sys.exit(f"Missing Valgrind ERROR SUMMARY (exit={done.returncode}):\n{log[-1500:]}")
        n_errors, n_contexts = int(m_sum[-1][0]), int(m_sum[-1][1])
        reads = [(read_stack, free_stack) for _, read_stack, free_stack in INVALID_READ_RE.findall(log)]
        return done.returncode, n_errors, n_contexts, reads, pages, log


    def ctx_label(n: int) -> str:
        return f"{n} context" if n == 1 else f"{n} contexts"


    def make_ele(n_passes: int, n_particles: int = 10, extra: str = "") -> str:
        return (
            "&global_settings echo_namelists=0 &end\n"
            "&run_setup lattice=line.lte, use_beamline=BL, p_central=1000, rootname=run, "
            "random_number_seed=12345 &end\n"
            f"{extra}"
            f"&run_control n_steps=1, n_passes={n_passes} &end\n"
            f"&bunched_beam n_particles_per_bunch={n_particles} &end\n"
            "&track soft_failure=0 &end\n"
        )


    def main() -> None:
        if shutil.which("elegant") is None or shutil.which("valgrind") is None:
            sys.exit("elegant and valgrind must be on PATH.")
        if "RPN_DEFNS" not in os.environ:
            sys.exit("Set RPN_DEFNS to the defns.rpn file of SDDS (see the elegant installation).")

        twiss_cmd = '&twiss_output filename="twiss.sdds", matched=0, beta_x=1, beta_y=1 &end\n'
        defect = True

        # 1. CCBEND: 1-pass plain tracking (pass-0 UAF) and 4-pass with twiss_output (clean 4-page control).
        ccbend_cases = [
            ("CCBEND 1-pass (plain)", 1, "", 2),
            ("CCBEND 4-pass (twiss_output)", 4, twiss_cmd, 4),
        ]
        for label, n_passes, extra, ctrl_expected_pages in ccbend_cases:
            ctrl_files = {
                "line.lte": (
                    "D: DRIF, L=0.1\n"
                    'B: CCBEND, L=0.5, ANGLE=0.1, N_SLICES=4, CENTROID_OUTPUT_FILE="%s.bcen"\n'
                    "BL: LINE=(D, B)\n"
                ),
                "run.ele": make_ele(n_passes, extra=extra),
            }
            rc_c, err_c, _, _, pages_c, log_c = run_memcheck(ctrl_files, output_sdds="run.bcen")
            if rc_c != 0 or err_c != 0 or pages_c != ctrl_expected_pages:
                sys.exit(
                    f"serial {label} control failed: rc={rc_c}, errors={err_c}, "
                    f"pages={pages_c} (expected {ctrl_expected_pages})\n{log_c[-1000:]}"
                )
            print(
                f'serial {label} control "%s.bcen": valgrind exit={rc_c}, errors={err_c}, '
                f"pages={pages_c} (expected {ctrl_expected_pages})"
            )

            lit_files = {
                "line.lte": (
                    "D: DRIF, L=0.1\n"
                    'B: CCBEND, L=0.5, ANGLE=0.1, N_SLICES=4, CENTROID_OUTPUT_FILE="bcen.sdds"\n'
                    "BL: LINE=(D, B)\n"
                ),
                "run.ele": make_ele(n_passes, extra=extra),
            }
            rc, err, ctx, reads, pages, _ = run_memcheck(lit_files, output_sdds="bcen.sdds")
            read_sites = sorted({first_src_frame(rs, ("ccbend.c", "mad_parse.c")) for rs, _ in reads})
            free_sites = sorted({first_src_frame(fs, "ccbend.c") for _, fs in reads})
            print(
                f'serial {label} literal "bcen.sdds": valgrind exit={rc}, errors={err} ({ctx_label(ctx)}), '
                f"read_at={read_sites}, freed_at={free_sites}, pages={pages} "
                f"(expected exit=0, errors=0, pages={ctrl_expected_pages})"
            )
            defect &= (
                rc == 99
                and err > 0
                and pages == 0
                and any("ccbend.c:" in s for s in read_sites)
                and any("ccbend.c:" in s for s in free_sites)
            )

        # 2. LGBEND: 1-pass and 4-pass tracking.
        for n_passes in (1, 4):
            label = f"LGBEND {n_passes}-pass"
            ctrl_files = {
                "line.lte": (
                    "D: DRIF, L=0.1\n"
                    'B: LGBEND, CONFIGURATION="lgbend.config", N_SLICES=4, CENTROID_OUTPUT_FILE="%s.bcen"\n'
                    "BL: LINE=(D, B)\n"
                ),
                "run.ele": make_ele(n_passes),
                "lgbend.config": LGBEND_CONFIG,
            }
            rc_c, err_c, _, _, pages_c, log_c = run_memcheck(ctrl_files, output_sdds="run.bcen")
            if rc_c != 0 or err_c != 0 or pages_c != n_passes:
                sys.exit(
                    f"serial {label} control failed: rc={rc_c}, errors={err_c}, "
                    f"pages={pages_c} (expected {n_passes})\n{log_c[-1000:]}"
                )
            print(
                f'serial {label} control "%s.bcen": valgrind exit={rc_c}, errors={err_c}, '
                f"pages={pages_c} (expected {n_passes})"
            )

            lit_files = {
                "line.lte": (
                    "D: DRIF, L=0.1\n"
                    'B: LGBEND, CONFIGURATION="lgbend.config", N_SLICES=4, CENTROID_OUTPUT_FILE="bcen.sdds"\n'
                    "BL: LINE=(D, B)\n"
                ),
                "run.ele": make_ele(n_passes),
                "lgbend.config": LGBEND_CONFIG,
            }
            rc, err, ctx, reads, pages, _ = run_memcheck(lit_files, output_sdds="bcen.sdds")
            read_sites = sorted({first_src_frame(rs, "lgbend.c") for rs, _ in reads})
            free_sites = sorted({first_src_frame(fs, "lgbend.c") for _, fs in reads})
            print(
                f'serial {label} literal "bcen.sdds": valgrind exit={rc}, errors={err} ({ctx_label(ctx)}), '
                f"read_at={read_sites}, freed_at={free_sites}, pages={pages} "
                f"(expected exit=0, errors=0, pages={n_passes})"
            )
            defect &= (
                rc == 99
                and err > 0
                and pages == 0
                and any("lgbendSetupCentroidOutput" in s for s in read_sites)
                and any("lgbendCentroidSumsEnabled" in s for s in read_sites)
                and any("lgbend.c:" in s for s in free_sites)
            )

        # 3. Sibling re-read site (compose_filename_occurence): CBSCAT 3-pass photon output drops pages 1-2.
        cbs_ctrl = {
            "line.lte": 'C: CBSCAT, PULSE_ENERGY=1e-3, PHOTON_OUTPUT_FILE="%s.phot"\nBL: LINE=(C)\n',
            "run.ele": make_ele(3, n_particles=20),
        }
        rc_c, err_c, _, _, pages_c, log_c = run_memcheck(cbs_ctrl, output_sdds="run.phot")
        if rc_c != 0 or err_c != 0 or pages_c != 3:
            sys.exit(f"serial CBSCAT control failed: rc={rc_c}, errors={err_c}, pages={pages_c}\n{log_c[-1000:]}")
        print(f'serial CBSCAT 3-pass control "%s.phot": valgrind exit={rc_c}, errors={err_c}, pages={pages_c} (expected 3)')

        cbs_lit = {
            "line.lte": 'C: CBSCAT, PULSE_ENERGY=1e-3, PHOTON_OUTPUT_FILE="phot.sdds"\nBL: LINE=(C)\n',
            "run.ele": make_ele(3, n_particles=20),
        }
        rc, err, ctx, reads, pages, _ = run_memcheck(cbs_lit, output_sdds="phot.sdds")
        read_sites = sorted({first_src_frame(rs, "CBScat.c") for rs, _ in reads})
        free_sites = sorted({first_src_frame(fs, "CBScat.c") for _, fs in reads})
        print(
            f'serial CBSCAT 3-pass literal "phot.sdds": valgrind exit={rc}, errors={err} ({ctx_label(ctx)}), '
            f"read_at={read_sites}, freed_at={free_sites}, pages={pages} (expected exit=0, errors=0, pages=3)"
        )
        defect &= rc == 99 and err > 0 and pages == 1 and any("CBScat.c:" in s for s in read_sites)

        # 4. Sibling re-read sites (compose_filename_occurence): WATCH and HISTOGRAM INTERVAL warnings.
        for elem, params, ctrl_fn, lit_fn, warn_frag in (
            ("WATCH", "INTERVAL=5", "%s.w", "w.sdds", "prevent WATCH output to file "),
            ("HISTOGRAM", "INTERVAL=5, X_DATA=1", "%s.h", "h.sdds", "prevent SLICE output to file "),
        ):
            ctrl_files = {
                "line.lte": f'D: DRIF, L=0.1\nE: {elem}, FILENAME="{ctrl_fn}", {params}\nBL: LINE=(D, E)\n',
                "run.ele": make_ele(1),
            }
            rc_c, err_c, _, _, _, log_c = run_memcheck(ctrl_files)
            if rc_c != 0 or err_c != 0 or f"{warn_frag}{ctrl_fn}" not in log_c:
                sys.exit(f"serial {elem} control failed: rc={rc_c}, errors={err_c}\n{log_c[-1000:]}")
            print(f'serial {elem} control "{ctrl_fn}": valgrind exit={rc_c}, errors={err_c}, warning includes "{ctrl_fn}"')

            lit_files = {
                "line.lte": f'D: DRIF, L=0.1\nE: {elem}, FILENAME="{lit_fn}", {params}\nBL: LINE=(D, E)\n',
                "run.ele": make_ele(1),
            }
            rc, err, ctx, reads, _, log_l = run_memcheck(lit_files)
            read_sites = sorted({first_src_frame(rs, "do_tracking.c") for rs, _ in reads})
            free_sites = sorted({first_src_frame(fs, "compute_matrices.c") for _, fs in reads})
            missing_name = f"{warn_frag}{lit_fn}" not in log_l and warn_frag in log_l
            print(
                f'serial {elem} literal "{lit_fn}": valgrind exit={rc}, errors={err} ({ctx_label(ctx)}), '
                f"read_at={read_sites}, freed_at={free_sites}, warning_dropped_name={missing_name} "
                f'(expected exit=0, errors=0, warning includes "{lit_fn}")'
            )
            defect &= rc == 99 and err > 0 and missing_name and any("do_tracking.c:" in s for s in read_sites)

        # 5. Sibling re-read site (compose_filename): CSRCSBEND 2-pass OUTPUT_FILE and PARTICLE_OUTPUT_FILE.
        csr_ctrl = {
            "line.lte": (
                "Q: CHARGE, TOTAL=1e-12\n"
                'B: CSRCSBEND, L=0.5, ANGLE=0.1, N_SLICES=4, BINS=32, SG_HALFWIDTH=1, '
                'OUTPUT_FILE="%s.wake", PARTICLE_OUTPUT_FILE="%s.part"\n'
                "BL: LINE=(Q, B)\n"
            ),
            "run.ele": (
                "&global_settings echo_namelists=0 &end\n"
                "&run_setup lattice=line.lte, use_beamline=BL, p_central=1000, rootname=run, "
                "random_number_seed=12345 &end\n"
                "&run_control n_steps=1, n_passes=2 &end\n"
                "&bunched_beam n_particles_per_bunch=64, sigma_s=1e-4 &end\n"
                "&track soft_failure=0 &end\n"
            ),
        }
        rc_c, err_c, _, _, _, log_c = run_memcheck(csr_ctrl, output_sdds="run.wake")
        if rc_c != 0 or err_c != 0:
            sys.exit(f"serial CSRCSBEND control failed: rc={rc_c}, errors={err_c}\n{log_c[-1000:]}")
        print(f'serial CSRCSBEND 2-pass control "%s.wake"/"%s.part": valgrind exit={rc_c}, errors={err_c}')

        csr_lit = {
            "line.lte": (
                "Q: CHARGE, TOTAL=1e-12\n"
                'B: CSRCSBEND, L=0.5, ANGLE=0.1, N_SLICES=4, BINS=32, SG_HALFWIDTH=1, '
                'OUTPUT_FILE="wake.sdds", PARTICLE_OUTPUT_FILE="part.sdds"\n'
                "BL: LINE=(Q, B)\n"
            ),
            "run.ele": csr_ctrl["run.ele"],
        }
        rc, err, ctx, reads, _, _ = run_memcheck(csr_lit, output_sdds="wake.sdds")
        read_sites = sorted({first_src_frame(rs, "csbend.c") for rs, _ in reads})
        free_sites = sorted({first_src_frame(fs, "csbend.c") for _, fs in reads})
        print(
            f'serial CSRCSBEND 2-pass literal "wake.sdds"/"part.sdds": valgrind exit={rc}, '
            f"errors={err} ({ctx_label(ctx)}), read_at={read_sites}, freed_at={free_sites} "
            "(expected exit=0, errors=0)"
        )
        defect &= rc == 99 and err >= 2 and len(read_sites) == 2

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial, Valgrind Memcheck, and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial, Valgrind Memcheck, and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-02</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial under Valgrind 3.27.1 and 3-rank Pelegant |

