---
title: "OPT-40: quantumLifetime segfaults without -scanAperture and uses uninitialized memory without -emittanceRatio"
hide:
  - toc
---

# OPT-40 — quantumLifetime segfaults without -scanAperture and uses uninitialized memory without -emittanceRatio

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [elegantTools/quantumLifetime.c:74](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/elegantTools/quantumLifetime.c#L74)<br>[:78](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/elegantTools/quantumLifetime.c#L78)<br>[-emittanceRatio, :94–99](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/elegantTools/quantumLifetime.c#L94-L99)<br>[-scanAperture, :132–146](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/elegantTools/quantumLifetime.c#L132-L146)<br>[:178–181](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/elegantTools/quantumLifetime.c#L178-L181)<br>[:216–223](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/elegantTools/quantumLifetime.c#L216-L223)<br>[:29–31](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/elegantTools/quantumLifetime.c#L29-L31)<br>[doc/elegant.tex:10032–10036](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L10032-L10036) |

`quantumLifetime` documents -scanAperture and -emittanceRatio as required but checks neither. Without -scanAperture it compares the element names of the Twiss file with a null scan location and dies with a segmentation fault instead of a usage error. Without -emittanceRatio it partitions the natural emittance between the planes with an uninitialized variable, exits normally without a message and writes whatever that memory held as the emittance ratio, 1.387×10⁻²⁸⁴ in a 3.000 GeV/c ring; Memcheck reports the uninitialized value where the beam size is computed. The same runs with both options complete normally, also under Memcheck.

Run `python OPT-40.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-40.py"

    [Download OPT-40.py](OPT-40.py)

    ```python
    """OPT-40: quantumLifetime segfaults without -scanAperture and uses uninitialized memory without -emittanceRatio

    `quantumLifetime` documents -scanAperture and -emittanceRatio as required but checks neither. Without -scanAperture it compares the element names of the Twiss file with a null scan location and dies with a segmentation fault instead of a usage error. Without -emittanceRatio it partitions the natural emittance between the planes with an uninitialized variable, exits normally without a message and writes whatever that memory held as the emittance ratio, 1.387×10⁻²⁸⁴ in a 3.000 GeV/c ring; Memcheck reports the uninitialized value where the beam size is computed. The same runs with both options complete normally, also under Memcheck.

    Setup: the `quantumLifetime` program of the Elegant build and `valgrind` on `PATH`; the script
    runs quantumLifetime directly, twice under Memcheck with `--error-exitcode=97`.

    The script writes the matched Twiss parameters and radiation integrals of a 3 GeV/c ring of 16
    FODO cells with elegant and runs quantumLifetime on them with both required options, without
    -scanAperture and without -emittanceRatio. The run with both options is the control, natively and
    under Memcheck; the expected outcome of an omitted required option is a usage error.
    """

    import os
    import shutil
    import signal
    import subprocess
    import sys
    import tempfile
    from pathlib import Path

    import pysdds
    from _elegant import TIMEOUT, RunFailure, verdict

    RATIO = "-emittanceRatio=0.01"
    SCAN = "-scanAperture=location=OBS,begin=18e-3,end=21e-3,points=3"  # 5.6 to 6.5 sigma_T
    MEMCHECK = ["valgrind", "--error-exitcode=97", "--track-origins=yes"]
    LATTICE = (
        # 16 FODO cells of 8.8 m with two 1.5 m sector bends each (2 pi in total).
        "OBS: MARK\n"
        "D: DRIF,L=1.2\n"
        "B: SBEN,L=1.5,ANGLE=0.19634954084936207\n"
        "QF: QUAD,L=0.25,K1=0.7\n"
        "QD: QUAD,L=0.5,K1=-0.7\n"
        "CELL: LINE=(OBS,QF,D,B,D,QD,D,B,D,QF)\n"
        "RING: LINE=(16*CELL)\n"
    )
    TWISS = (
        '&run_setup lattice="ring.lte",use_beamline=RING,p_central_mev=3000 &end\n'
        '&twiss_output filename="ring.twi",matched=1,radiation_integrals=1 &end\n'
    )


    def main():
        if "RPN_DEFNS" not in os.environ:
            sys.exit("Set RPN_DEFNS to the defns.rpn file of SDDS (see the elegant installation).")
        for program in ("elegant", "quantumLifetime", "valgrind"):
            if shutil.which(program) is None:
                sys.exit(f"{program} must be on PATH.")
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        with tempfile.TemporaryDirectory(prefix="elegant-repro-") as tmp:
            work = Path(tmp)
            (work / "ring.lte").write_text(LATTICE)
            (work / "twiss.ele").write_text(TWISS)

            def native(argv):
                done = subprocess.run(
                    argv,
                    cwd=work,
                    env=env,
                    capture_output=True,
                    text=True,
                    timeout=TIMEOUT,
                    check=False,
                )
                return done.returncode, done.stdout + done.stderr

            status, log = native(["elegant", "twiss.ele"])
            if status:
                raise RunFailure("elegant", status, log)
            base = ["quantumLifetime", "ring.twi"]

            # Control: both required options, natively and under Memcheck.
            status, log = native([*base, "full.ql", RATIO, SCAN])
            if status:
                raise RunFailure("quantumLifetime", status, log)
            full = pysdds.read(work / "full.ql")
            rows = len(full.col("quantumLifetime").data[0])
            ratio = float(full.par("emittanceRatio").data[0])
            print(
                f"both options (control): exit {status}, rows={rows}, emittanceRatio written={ratio:g}"
            )
            if rows != 3:
                sys.exit("control: the scan did not write its three points; invalid comparison")
            status, log = native([*MEMCHECK, *base, "full-vg.ql", RATIO, SCAN])
            errors = log.count("Conditional jump") + log.count("uninitialised")
            print(
                f"both options under Memcheck (control): exit {status}, uninitialised-value reports={errors}"
            )
            if status or errors:
                sys.exit("control: quantumLifetime is not clean under Memcheck; invalid comparison")

            # Without -scanAperture: the scan location stays NULL and reaches strcmp.
            status, log = native([*base, "noscan.ql", RATIO])
            name = signal.Signals(-status).name if status < 0 else "none"
            print(
                f"without -scanAperture: exit {status} (signal {name}); "
                "expected a usage error naming the required option"
            )
            crashed = status == -signal.SIGSEGV

            # Without -emittanceRatio: the ratio is read uninitialized to partition the emittance.
            status, log = native([*base, "noratio.ql", SCAN])
            written = float(pysdds.read(work / "noratio.ql").par("emittanceRatio").data[0])
            # The written value is whatever the stack held; it varies between builds and runs.
            print(
                f"without -emittanceRatio: exit {status}, message={log.strip()!r}, "
                f"emittanceRatio written={written:g}"
            )
            native_silent = status == 0 and not log.strip()
            status, log = native([*MEMCHECK, *base, "noratio-vg.ql", SCAN])
            origin = next(
                (line.split("== ", 1)[-1] for line in log.splitlines() if "quantumLifetime.c:" in line),
                "",
            )
            errors = log.count("uninitialised")
            print(
                f"without -emittanceRatio under Memcheck: exit {status}, uninitialised-value reports="
                f"{errors}, first source frame: {origin.strip()}; expected a usage error"
            )
            uninitialized = status == 97 and errors > 0
        verdict(crashed and native_silent and uninitialized)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source inspection |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial and under Valgrind 3.27.1 |

