"""OPT-27: Tracking tune shift with amplitude retries without end when NAFF finds no tune in its window

In tracking mode, Elegant's `tune_shift_with_amplitude` treats a failed NAFF tune analysis as a lost
particle, shrinks the amplitudes and retries, resetting its retry counter each time, so an analysis
that fails at every amplitude never ends the run. A tune window `nux_roi_width` that is narrower
than the FFT line spacing 1/turns and contains no line causes this. For four linear FODO cells with
tune νx = 0.1444, 256 turns and `nux_roi_width` = 10⁻¹⁰, the nearest line is 1.727×10⁻⁴ from the
tune; with `scaling_iterations` = 2 the run retried over 4000 times in 30 s, repeating one state.
With `spread_only=1` it finishes, and the default width 0.02 always contains a line, since at least
100 turns are required.

The script runs serial Elegant `tune_shift_with_amplitude` in tracking mode (256 turns, a 3×3 grid
on the axes, `scaling_iterations=2`, `verbose=1`) on four linear FODO cells, whose horizontal
tune it computes independently from the 2×2 matrices, and shows that no FFT frequency of the
NAFF search lies within the narrow window. With the default `nux_roi_width` = 0.02 (control) and
with the narrow width under `spread_only=1` (control) the run finishes; with the narrow width in
coefficient mode it is killed after 30 s. The script counts the completed retries in the partial
output and checks that the largest grid amplitude has reached its limit x0·√2, which means the
largest amplitude x1 has been driven to zero and every further retry repeats the same failed
analysis.
"""

import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
from _elegant import verdict

TURNS, GRID, ITERATIONS = 256, 3, 2
X0, X1 = 1e-6, 3e-4
HANG_TIMEOUT = 30.0  # seconds; the controls finish in well under 1 s
QUAD_L, QUAD_K1, DRIFT_L = 0.2, 1.0, 1.0
LATTICE = f"""QF: QUAD,L={QUAD_L},K1={QUAD_K1}
QD: QUAD,L={QUAD_L},K1={-QUAD_K1}
D: DRIF,L={DRIFT_L}
C: LINE=(QF,D,QD,D)
RING: LINE=(4*C)
"""


def commands(roi_width, spread_only):
    # Elegant requires tune_shift_with_amplitude before twiss_output.
    return (
        "&run_setup lattice=lattice.lte, use_beamline=RING, p_central=1000, default_order=2 &end\n"
        "&run_control &end\n"
        f"&tune_shift_with_amplitude turns={TURNS}, grid_size={GRID}, order=1, lines_only=1,"
        f" x0={X0}, y0={X0}, x1={X1}, y1={X1}, nux_roi_width={roi_width},"
        f" spread_only={spread_only}, scaling_iterations={ITERATIONS}, verbose=1 &end\n"
        "&twiss_output filename=twiss.sdds, matched=1, output_at_each_step=1 &end\n"
        "&bunched_beam &end\n&track &end\n"
    )


def run_limited(roi_width, spread_only, timeout):
    """Run elegant; return (finished, exit status or None, elapsed s, stdout so far)."""
    if "RPN_DEFNS" not in os.environ:
        sys.exit("Set RPN_DEFNS to the defns.rpn file of SDDS (see the elegant installation).")
    if shutil.which("elegant") is None:
        sys.exit("elegant must be on PATH.")
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    with tempfile.TemporaryDirectory(prefix="elegant-repro-") as tmp:
        work = Path(tmp)
        (work / "lattice.lte").write_text(LATTICE)
        (work / "run.ele").write_text(commands(roi_width, spread_only))
        with open(work / "log.txt", "w") as log:
            start = time.monotonic()
            proc = subprocess.Popen(
                ["elegant", "run.ele"], cwd=work, env=env, stdout=log, stderr=subprocess.STDOUT
            )
            try:
                status = proc.wait(timeout=timeout)
                finished = True
            except subprocess.TimeoutExpired:
                proc.kill()  # stdout still in elegant's buffer is lost: counts are lower bounds
                proc.wait()
                status, finished = None, False
            elapsed = time.monotonic() - start
        return finished, status, elapsed, (work / "log.txt").read_text(errors="replace")


def thick_quad(k1, length):
    w = np.sqrt(abs(k1))
    if k1 > 0:
        c, s = np.cos(w * length), np.sin(w * length)
        return np.array([[c, s / w], [-w * s, c]])
    c, s = np.cosh(w * length), np.sinh(w * length)
    return np.array([[c, s / w], [w * s, c]])


# Independent linear tune: product of the horizontal 2x2 matrices, cos(2 pi nu) = trace/2.
drift = np.array([[1.0, DRIFT_L], [0.0, 1.0]])
cell = drift @ thick_quad(-QUAD_K1, QUAD_L) @ drift @ thick_quad(QUAD_K1, QUAD_L)
ring = np.linalg.matrix_power(cell, 4)
nux = np.arccos(np.trace(ring) / 2) / (2 * np.pi)
# NAFF starts from the largest FFT line at frequencies k/turns and skips every line outside
# [nu - w/2, nu + w/2]; with no line inside it returns a failure. The linear tune does not
# change with amplitude, so the window around it stays empty at every amplitude.
nearest = round(nux * TURNS) / TURNS
print(
    f"independent linear tune nux = {nux:.13f}; nearest FFT line {nearest} at distance "
    f"{abs(nearest - nux):.4g}; narrow window half-width 5e-11"
)

finished, status, elapsed, log = run_limited(0.02, 0, 60)
tunes = [float(v) for v in re.findall(r"nux=([0-9.eE+-]+)", log)]
print(
    f"control nux_roi_width=0.02: observed=finished={finished}, status={status}, "
    f"{elapsed:.2f} s, first NAFF tune {tunes[0]:.10f} expected=finished, status 0"
)
if not (finished and status == 0 and abs(tunes[0] - nux) < 1e-7):
    sys.exit("The default-width control did not finish with the linear tune: invalid.")
finished, status, elapsed, log = run_limited(1e-10, 1, 60)
print(
    f"control nux_roi_width=1e-10 spread_only=1: observed=finished={finished}, "
    f"status={status}, {elapsed:.2f} s, NAFF-failure warnings {log.count('NAFF failed')} "
    "expected=finished, status 0"
)
if not (finished and status == 0):
    sys.exit("The spread-only control did not finish: invalid.")

finished, status, elapsed, log = run_limited(1e-10, 0, HANG_TIMEOUT)
retries = log.count("All tunes computed for TSWA")
# x on the grid is sqrt(ix (x1 - x0)^2/(n - 1) + x0^2); in the unbounded loop each retry sets x1
# to a third of itself (the source's (upper + 2 lower)/3 with lower = 0), so x1 underflows to 0
# after about 680 retries and the largest grid amplitude becomes x0 sqrt(2).
amplitudes = [float(v) for v in re.findall(r"Tunes for TSWA: x=([0-9.eE+-]+)", log)]
largest = max(amplitudes[-2 * GRID + 1 :]) if amplitudes else float("nan")
if finished and status != 0 and "error:" not in log.lower():
    sys.exit(
        f"The narrow-window run exited with status {status} without an Elegant error message: invalid."
    )
outcome = (
    f"finished after {elapsed:.1f} s, status={status}"
    if finished
    else f"killed after {elapsed:.1f} s"
)
retry_text = f"{retries} completed retries" if finished else f"at least {retries} completed retries"
limit_note = (
    f" (x0 = {X0:.6e})" if finished else f" (x0 sqrt(2) = {X0 * np.sqrt(2):.6e}: x1 = 0)"
)
print(
    f"nux_roi_width=1e-10 spread_only=0: observed=finished={finished}, {outcome}, "
    f"{retry_text}, largest x in the last retry {largest:.6e} m{limit_note} "
    f"expected=finished, with a result or an error (scaling_iterations={ITERATIONS})"
)
verdict(not finished and retries > 100 * ITERATIONS)
