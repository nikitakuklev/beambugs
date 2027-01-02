"""COL-67: WAKE, TRWAKE, CWAKE and ZTRANSVERSE leak the per-bunch arrival-time buffer each pass when a later bunch is larger

In bunched-beam mode with multiple bunches, WAKE, TRWAKE, CWAKE, and ZTRANSVERSE allocate a new arrival-time array whenever a later bunch has more particles than earlier bunches, overwriting the pointer without freeing the prior array. Only the final buffer is freed on element exit, so each pass leaks 8 bytes per particle of every superseded bunch and multi-turn memory grows without bound. Tracking 50 000 then 100 000 particles from 20 to 120 passes increases serial resident memory by 390.4 KiB per pass in WAKE and 389.4 KiB per pass in TRWAKE, matching the 390.6 KiB per pass prediction. Reversed bunch order (100 000 then 50 000), DRIF, and ZLONGIT (which reallocates in place) show no sustained growth.

The script tracks a two-bunch beam (50 000 then 100 000 particles, IDSlotsPerBunch = 100 000) in
bunched-beam mode for 20 and 120 passes through WAKE and TRWAKE, reading the process resident
memory (MEM, in KiB from /proc/self/statm) printed by Elegant at the end of each run. The expected
leak rate when the first time buffer is overwritten without freeing is 50 000 * 8 B = 390.625 KiB
per pass, against 0 KiB per pass without a leak. Reversed bunch ordering (100 000 then 50 000) in
WAKE and TRWAKE, plus growing order in DRIF and ZLONGIT (which reallocates its buffer in place),
serve as zero-growth controls.
"""

from __future__ import annotations

import re
import sys

import numpy as np
from _elegant import run, verdict

N_SMALL = 50_000
N_LARGE = 100_000
SLOTS = 100_000
PASSES_LOW = 20
PASSES_HIGH = 120
DELTA_PASSES = PASSES_HIGH - PASSES_LOW
PREDICTED_KIB_PER_PASS = N_SMALL * 8 / 1024.0  # 390.625 KiB/pass leaked by overwriting time
CONTROL_MAX_RATE = 20.0  # KiB/pass, upper bound on flat-memory controls
LEAK_MIN_RATE = 100.0  # KiB/pass, threshold separating sustained leak from allocator noise

WAKE_TABLE = (
    "SDDS1\n"
    "&column name=t, units=s, type=double &end\n"
    "&column name=W, units=V/C, type=double &end\n"
    "&column name=Wx, units=V/C/m, type=double &end\n"
    "&column name=Wy, units=V/C/m, type=double &end\n"
    "&data mode=ascii, no_row_counts=1 &end\n"
    + "".join(f"{i * 1e-12:.12e} 1e10 1e11 1e11\n" for i in range(21))
)


def make_beam(n1: int, n2: int) -> dict[str, np.ndarray | int]:
    """Two-bunch beam with n1 particles in bunch 1 and n2 particles in bunch 2."""
    t1 = np.linspace(-1e-12, 1e-12, n1)
    t2 = np.linspace(-1e-12, 1e-12, n2) + 1e-9
    ids = np.concatenate(
        [
            np.arange(1, n1 + 1, dtype=np.int32),
            np.arange(SLOTS + 1, SLOTS + n2 + 1, dtype=np.int32),
        ]
    )
    total = n1 + n2
    return {
        "x": np.full(total, 1e-4),
        "xp": np.zeros(total),
        "y": np.zeros(total),
        "yp": np.zeros(total),
        "t": np.concatenate([t1, t2]),
        "p": np.full(total, 1000.0),
        "particleID": ids,
        "IDSlotsPerBunch": SLOTS,
    }


def measure_rss_kib(elem_def: str, beam: dict, n_passes: int, needs_table: bool) -> int:
    """Run serial Elegant for n_passes and return the final resident memory (MEM, KiB)."""
    lattice = f"Q: CHARGE,TOTAL=1e-12\n{elem_def}\nBL: LINE=(Q,E)\n"
    commands = (
        "&global_settings echo_namelists=0 &end\n"
        "&run_setup lattice=lattice.lte,use_beamline=BL,p_central=1000,default_order=1 &end\n"
        f"&run_control n_steps=1,n_passes={n_passes} &end\n"
        "&sdds_beam input=beam.sdds,use_bunched_mode=1,track_pages_separately=0 &end\n"
        "&track &end\n"
    )
    files = {"lattice.lte": lattice, "run.ele": commands}
    if needs_table:
        files["w.sdds"] = WAKE_TABLE
    res = run(files, "serial", {"beam.sdds": beam}, outputs=())
    mems = [int(m) for m in re.findall(r"MEM:\s*(\d+)", res["log"])]
    if not mems or mems[-1] <= 0:
        sys.exit("Elegant did not report positive resident memory (MEM:) in statistics output")
    return mems[-1]


BEAM_GROW = make_beam(N_SMALL, N_LARGE)
BEAM_SHRINK = make_beam(N_LARGE, N_SMALL)

CASES = (
    ("DRIF (50k, 100k) control", "E: DRIF,L=0.1", BEAM_GROW, False, True),
    (
        "ZLONGIT (50k, 100k) control",
        "E: ZLONGIT,BROAD_BAND=1,FREQ=1e10,Q=1,RS=1e3,N_BINS=32,BIN_SIZE=2e-13,BUNCHED_BEAM_MODE=1",
        BEAM_GROW,
        False,
        True,
    ),
    (
        "WAKE (100k, 50k) reversed control",
        'E: WAKE,INPUTFILE="w.sdds",TCOLUMN="t",WCOLUMN="W",BUNCHED_BEAM_MODE=1',
        BEAM_SHRINK,
        True,
        True,
    ),
    (
        "TRWAKE (100k, 50k) reversed control",
        'E: TRWAKE,INPUTFILE="w.sdds",TCOLUMN="t",WXCOLUMN="Wx",WYCOLUMN="Wy",BUNCHED_BEAM_MODE=1',
        BEAM_SHRINK,
        True,
        True,
    ),
    (
        "WAKE (50k, 100k) growing",
        'E: WAKE,INPUTFILE="w.sdds",TCOLUMN="t",WCOLUMN="W",BUNCHED_BEAM_MODE=1',
        BEAM_GROW,
        True,
        False,
    ),
    (
        "TRWAKE (50k, 100k) growing",
        'E: TRWAKE,INPUTFILE="w.sdds",TCOLUMN="t",WXCOLUMN="Wx",WYCOLUMN="Wy",BUNCHED_BEAM_MODE=1',
        BEAM_GROW,
        True,
        False,
    ),
)

defect = False
for label, elem_def, beam, needs_table, control in CASES:
    mem_low = measure_rss_kib(elem_def, beam, PASSES_LOW, needs_table)
    mem_high = measure_rss_kib(elem_def, beam, PASSES_HIGH, needs_table)
    delta = mem_high - mem_low
    rate = delta / DELTA_PASSES
    print(
        f"{label}: observed RSS {PASSES_LOW}->{PASSES_HIGH} passes={mem_low}->{mem_high} KiB "
        f"(delta={delta:+d} KiB, rate={rate:+.2f} KiB/pass) "
        f"expected=0 KiB/pass (leaked time buffer prediction={PREDICTED_KIB_PER_PASS:.3f} KiB/pass)"
    )
    if control:
        if abs(rate) > CONTROL_MAX_RATE:
            sys.exit(f"control '{label}' showed unexpected RSS growth: {rate:+.2f} KiB/pass")
    elif rate > LEAK_MIN_RATE:
        if not (0.85 * PREDICTED_KIB_PER_PASS <= rate <= 1.15 * PREDICTED_KIB_PER_PASS):
            sys.exit(
                f"'{label}' grew at {rate:+.2f} KiB/pass, outside +/-15% of "
                f"{PREDICTED_KIB_PER_PASS:.3f} KiB/pass"
            )
        defect = True
    elif abs(rate) > CONTROL_MAX_RATE:
        sys.exit(f"'{label}' showed ambiguous RSS rate {rate:+.2f} KiB/pass")

verdict(defect)
