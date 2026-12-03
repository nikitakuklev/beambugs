---
title: "COL-55: fast_orbit_feedback writes no svd_value_output or svd_mode_output file unless output is also set"
hide:
  - toc
---

# COL-55 — fast_orbit_feedback writes no svd_value_output or svd_mode_output file unless output is also set

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-28 on Elegant commit [`5643c5b`](https://github.com/rtsoliday/elegant/commit/5643c5b1344e), committed 2026-11-16 |
| Source | [src/fast_orbit_feedback.c:1696–1698](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/fast_orbit_feedback.c#L1696-L1698)<br>[src/fast_orbit_feedback.c:1864–1873](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/fast_orbit_feedback.c#L1864-L1873)<br>[src/fast_orbit_feedback.c:2660–2666](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/fast_orbit_feedback.c#L2660-L2666)<br>[src/fast_orbit_feedback.c:382–388](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/fast_orbit_feedback.c#L382-L388)<br>[doc/elegant.tex:3561–3592](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/doc/elegant.tex#L3561-L3592) |

`fast_orbit_feedback` writes its `svd_value_output` and `svd_mode_output` files only when the main `output` file is also requested; without it, both are silently skipped. The manual describes each as an optional file of its own, one per plane. In a ring with one corrector and two monitors per plane, the run with `output` writes all four requested files, each with finite data, while the identical run without it writes none of the four and prints no warning, although both perform the same feedback iteration.

Run `python COL-55.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: COL-55.py"

    [Download COL-55.py](COL-55.py)

    ```python
    """COL-55: fast_orbit_feedback writes no svd_value_output or svd_mode_output file unless output is also set

    `fast_orbit_feedback` writes its `svd_value_output` and `svd_mode_output` files only when the main `output` file is also requested; without it, both are silently skipped. The manual describes each as an optional file of its own, one per plane. In a ring with one corrector and two monitors per plane, the run with `output` writes all four requested files, each with finite data, while the identical run without it writes none of the four and prints no warning, although both perform the same feedback iteration.

    The script runs one feedback iteration of a small FODO ring with one corrector and two
    monitors per plane twice, requesting both singular-value files and both modal time-series
    files each time, once with the main `output` file and once without it. It counts the files
    written and checks each for a finite data row, compares the feedback readout printed in both
    logs, and looks for warnings. The script runs the native program directly in a fresh
    directory to see which files exist.
    """

    import math
    import os
    import shutil
    import subprocess
    import tempfile
    from pathlib import Path

    import numpy as np
    import pysdds
    from _elegant import TIMEOUT, RunFailure, verdict, write_beam

    REQUESTED = ("x-values.sdds", "y-values.sdds", "x-modes.sdds", "y-modes.sdds")
    LATTICE = f"""QF: QUAD,L=0.3,K1=0.8
    QD: QUAD,L=0.3,K1=-0.8
    D: DRIF,L=1
    B: SBEN,L=2,ANGLE={math.pi / 4!r}
    HC: HKICK
    VC: VKICK
    M1: MONI,XSETPOINT=-2e-5,YSETPOINT=-3e-5
    M2: MONI,XSETPOINT=-6e-5,YSETPOINT=1e-5
    CELL: LINE=(QF,D,B,D,QD,D,B,D)
    RING: LINE=(HC,VC,QF,M1,D,B,D,QD,M2,D,B,D,CELL,CELL,CELL)
    """


    def feedback(with_output):
        """Requested files written, finite data rows among them, readout lines and log of one run."""
        if "RPN_DEFNS" not in os.environ or shutil.which("elegant") is None:
            raise RuntimeError("Put elegant on PATH and set RPN_DEFNS to the SDDS defns.rpn file")
        main = ',output="fofb.sdds"' if with_output else ""
        commands = (
            "&run_setup lattice=ring.lte,use_beamline=RING,p_central_mev=3000,default_order=1 &end\n"
            "&run_control n_steps=1 &end\n"
            "&twiss_output matched=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&fast_orbit_feedback fixed_length_matrix=1,passes_between_updates=1,"
            "steering_Kp=0,steering_Ki=0,steering_Kd=0,verbosity=1,"
            'svd_value_output[0]="x-values.sdds",svd_value_output[1]="y-values.sdds",'
            f'svd_mode_output[0]="x-modes.sdds",svd_mode_output[1]="y-modes.sdds"{main} &end\n'
        )
        with tempfile.TemporaryDirectory(prefix="elegant-fofb-") as tmp:
            folder = Path(tmp)
            (folder / "ring.lte").write_text(LATTICE)
            (folder / "run.ele").write_text(commands)
            write_beam(
                folder / "beam.sdds", {"p": np.array([3000 / 0.51099906]), "particleID": np.array([1])}
            )
            env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
            done = subprocess.run(
                ["elegant", "run.ele"],
                cwd=folder,
                env=env,
                capture_output=True,
                text=True,
                timeout=TIMEOUT,
                check=False,
            )
            log = done.stdout + done.stderr
            if done.returncode:
                raise RunFailure("elegant", done.returncode, log)
            written = [name for name in REQUESTED if (folder / name).is_file()]
            finite = 0
            for name in written:
                data = pysdds.read(folder / name)
                column = "SingularValue" if "values" in name else "Mode000"
                values = np.asarray(data[0, column])
                finite += bool(len(values) and np.all(np.isfinite(values)))
        readout = [line for line in log.splitlines() if line.startswith("fast_orbit_feedback step")]
        return written, finite, readout, log


    with_main, finite_main, readout_main, log_main = feedback(True)
    without_main, finite_without, readout_without, log_without = feedback(False)
    if len(with_main) != 4 or finite_main != 4:
        raise RuntimeError("control: the run with output did not write four SVD files with data")
    if len(readout_main) != 1 or readout_main != readout_without:
        raise RuntimeError("the two runs did not perform the same feedback iteration")
    warnings = sum("warning" in line.lower() for line in log_without.splitlines())
    print(
        f"serial output set: SVD files written={len(with_main)} of 4 requested, with finite data={finite_main}; "
        f"expected 4 (manual: optional files of their own)"
    )
    print(
        f"serial output omitted: SVD files written={len(without_main)} of 4 requested; expected 4; "
        f"warnings in the log={warnings}; feedback readout identical to the run with output="
        f"{readout_main == readout_without}"
    )
    verdict(len(without_main) < 4)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source inspection |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-sol`</span> | max | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial |

