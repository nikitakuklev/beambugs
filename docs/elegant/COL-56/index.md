---
title: "COL-56: Pelegant makes the RFCW and CSRDRIFT LSC kick-spacing limit depend on the worker partition"
hide:
  - toc
---

# COL-56 — Pelegant makes the RFCW and CSRDRIFT LSC kick-spacing limit depend on the worker partition

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-12-03 on Elegant commit [`5643c5b`](https://github.com/rtsoliday/elegant/commit/5643c5b1344e), committed 2026-11-16 |
| Source | [local peak and histogram sum, src/lsc.c:507–525](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/lsc.c#L507-L525)<br>[guard and refusal, src/lsc.c:540–579](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/lsc.c#L540-L579)<br>[src/lsc.c:580–582](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/lsc.c#L580-L582)<br>[src/simple_rfca.c:431–441](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/simple_rfca.c#L431-L441)<br>[src/csbend.c:5554](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/csbend.c#L5554)<br>[5578](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/csbend.c#L5578)<br>[src/lsc.c:214–241](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/lsc.c#L214-L241)<br>[SDDS_MPI_binary.c:2228–2252](https://github.com/rtsoliday/SDDS/blob/b756d7609e191b4fa2a649e5f9d6bc1e9c5b0100/SDDSlib/SDDS_MPI_binary.c#L2228-L2252) |

Elegant refuses an RFCW or CSRDRIFT with longitudinal space charge (LSC) whose kick spacing exceeds a limit set by the bunch's peak current. Pelegant takes that peak from each worker's own share of the current histogram, so the same bunch is accepted or refused depending on how its particles are divided among the workers. For a 100.0 pC, 208-particle bunch at βγ = 40.00 whose limit is 45.27 mm, serial Elegant refuses a 54.32 mm spacing in both elements. Three-rank Pelegant accepts it and applies the LSC kicks when each worker holds half of every time slice, which raises each worker's limit to 64.02 mm, and refuses it in RFCW when the peak slice sits mostly on one worker.

Run `python COL-56.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: COL-56.py"

    [Download COL-56.py](COL-56.py)

    ```python
    """COL-56: Pelegant makes the RFCW and CSRDRIFT LSC kick-spacing limit depend on the worker partition

    Elegant refuses an RFCW or CSRDRIFT with longitudinal space charge (LSC) whose kick spacing exceeds a limit set by the bunch's peak current. Pelegant takes that peak from each worker's own share of the current histogram, so the same bunch is accepted or refused depending on how its particles are divided among the workers. For a 100.0 pC, 208-particle bunch at βγ = 40.00 whose limit is 45.27 mm, serial Elegant refuses a 54.32 mm spacing in both elements. Three-rank Pelegant accepts it and applies the LSC kicks when each worker holds half of every time slice, which raises each worker's limit to 64.02 mm, and refuses it in RFCW when the peak slice sits mostly on one worker.

    Setup: always runs 3-rank Pelegant (Open MPI `mpirun` on `PATH`) beside serial Elegant, because the
    defect occurs only under MPI. With one binary input page and three ranks, each of the two
    tracking ranks reads one contiguous half of the rows, so the row order of the input file decides
    which particles each worker holds.

    The script tracks one 208-particle bunch of eight time slices through an RFCW with LSC and no RF
    voltage, and through a CSRDRIFT with LSC behind a short CSR bend, with the kick spacing at 0.95
    and 1.2 times the limit computed from the whole bunch. The bunch is listed either with half of
    every slice in each half of the rows or with the peak slice concentrated in the first half.
    Serial runs give the expected refusal; runs below the limit, whose momenta agree by particle ID
    in both modes, and runs with LSC off are the controls.
    """

    import math
    import sys

    import numpy as np
    from _elegant import RunFailure, particles, run, verdict

    P0 = 40.0  # beta gamma
    CHARGE = 100e-12  # C
    BINS = 16  # LSC bins
    RADIUS_FACTOR = 1.7
    SIGMA = 200e-6  # m, every particle sits at x, y = +-SIGMA
    TIME_BIN = 0.2e-12  # s
    SLICES = (8, 16, 24, 64, 48, 24, 16, 8)  # particles per time slice
    SLICE_TIMES = np.array([0, 2, 4, 5, 7, 9, 11, 13]) * TIME_BIN  # s
    UNEVEN_FIRST = (4, 8, 12, 56, 12, 4, 4, 4)  # particles of each slice in the first half of the rows
    ALFVEN = 17045.0  # A, the Alfven current lsc.c uses
    GUARD = "distance between LSC kicks for TEST"
    BEND = (
        "SEED: CSRCSBEND,L=0.03,ANGLE=0.0001,N_SLICES=4,BINS=32,CSR=1,EDGE1_EFFECTS=0,EDGE2_EFFECTS=0\n"
    )
    FILTERS = "LSC_LOW_FREQUENCY_CUTOFF0=-1,LSC_HIGH_FREQUENCY_CUTOFF0=-1"


    def bunch():
        """Particle IDs, times and transverse positions of the 208 particles, slice by slice."""
        ids, t, x, y, slice_of = [], [], [], [], []
        for k, count in enumerate(SLICES):
            for i in range(count):
                ids.append(len(ids) + 1)
                t.append(SLICE_TIMES[k])
                x.append(SIGMA if i % 2 else -SIGMA)
                y.append(SIGMA if i % 4 < 2 else -SIGMA)
                slice_of.append(k)
        return np.array(ids), np.array(t), np.array(x), np.array(y), np.array(slice_of)


    IDS, T, X, Y, SLICE = bunch()
    N = len(IDS)


    def row_order(first_counts):
        """Rows: the first `first_counts[k]` particles of each slice k, then all the others."""
        first = [i for k, n in enumerate(first_counts) for i in np.flatnonzero(SLICE == k)[:n]]
        rest = [i for i in range(N) if i not in set(first)]
        return np.array(first + rest)


    BALANCED = row_order([n // 2 for n in SLICES])
    UNEVEN = row_order(UNEVEN_FIRST)


    def limit(rows):
        """Largest kick spacing the LSC guard accepts for the particles `rows` on the bunch's grid.

        The bins span the bunch: dt = (tmax - tmin)/(BINS - 3). The peak current is
        I = n_peak (Q/N)/dt, the radius r_b = RADIUS_FACTOR (sigma_x + sigma_y)/2 and the guard
        k_SC = (2/r_b) sqrt(I/(I_A p^3)) with zero RF gain, refusing spacings above 1/(10 k_SC)
        (lsc.c). Only n_peak depends on which particles are counted.
        """
        dt = (T.max() - T.min()) / (BINS - 3)
        n_peak = max(np.bincount(np.rint((T[rows] - T.min()) / dt).astype(int)).tolist())
        current = n_peak * (CHARGE / N) / dt
        radius = RADIUS_FACTOR * (X.std() + Y.std()) / 2
        return float(radius / 20 * math.sqrt(ALFVEN * P0**3 / current)), int(n_peak)


    def track(mode, element, spacing, rows, lsc=True):
        """Momenta by particle ID, or the RunFailure of a refused run."""
        if element == "RFCW":
            lattice = (
                f"TEST: RFCW,L={spacing!r},CELL_LENGTH=0.01,N_KICKS=1,VOLT=0,FIDUCIAL=light,ZWAKE=0,"
                f"TRWAKE=0,LSC={int(lsc)},LSC_BINS={BINS},LSC_INTERPOLATE=0,"
                f"LSC_RADIUS_FACTOR={RADIUS_FACTOR},{FILTERS}\n"
            )
            line = "Q,TEST"
        else:
            # One CSR kick at the middle: each of the two LSC kicks covers L/2 = spacing.
            lattice = BEND + (
                f"TEST: CSRDRIFT,L={2 * spacing!r},N_KICKS=1,USE_STUPAKOV=1,CSR=0,LINEARIZE=1,"
                f"LSC_BINS={BINS if lsc else 0},LSC_INTERPOLATE=0,LSC_RADIUS_FACTOR={RADIUS_FACTOR},"
                f"{FILTERS}\n"
            )
            line = "Q,SEED,TEST"
        lattice = f"Q: CHARGE,TOTAL={CHARGE!r}\n" + lattice + f"BL: LINE=({line})\n"
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},output=out.sdds,"
            "load_balancing_on=0 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n&sdds_beam input=beam.sdds &end\n&track &end\n"
        )
        beam = {
            "x": X[rows], "y": Y[rows], "t": T[rows], "p": np.full(N, P0), "particleID": IDS[rows],
        }  # fmt: skip
        try:
            result = run({"lattice.lte": lattice, "run.ele": commands}, mode, {"beam.sdds": beam})
        except RunFailure as failure:
            return failure
        out = particles(result["out.sdds"])
        if not np.array_equal(out["particleID"], IDS):
            sys.exit(f"{element} {mode}: particles lost")
        return out["p"]


    def describe(result):
        if isinstance(result, RunFailure):
            factor = [line for line in result.log.splitlines() if "Suggest reducing" in line]
            guard = GUARD in result.log
            abort = "MPI_ABORT" in result.log
            return f"exit {result.status}, guard message={guard}, MPI_Abort={abort}" + (
                f", '{factor[0].strip()}'" if factor else ""
            )
        return f"exit 0, {N} particles tracked"


    full, peak = limit(np.arange(N))
    halves = [limit(BALANCED[: N // 2]), limit(BALANCED[N // 2 :])]
    uneven = [limit(UNEVEN[: N // 2]), limit(UNEVEN[N // 2 :])]
    print(
        f"guard limit from the whole bunch: {full * 1e3:.6f} mm (peak {peak} particles); balanced rows, "
        f"per worker: {halves[0][0] * 1e3:.6f} and {halves[1][0] * 1e3:.6f} mm (peaks {halves[0][1]}, "
        f"{halves[1][1]}); uneven rows, per worker: {uneven[0][0] * 1e3:.6f} and "
        f"{uneven[1][0] * 1e3:.6f} mm (peaks {uneven[0][1]}, {uneven[1][1]})"
    )
    short, middle = 0.95 * full, 1.2 * full
    defect = True
    for element in ("RFCW", "CSRDRIFT"):
        below = {mode: track(mode, element, short, BALANCED) for mode in ("serial", "mpi")}
        if any(isinstance(r, RunFailure) for r in below.values()):
            sys.exit(f"{element}: a run below the limit was refused; invalid comparison")
        difference = np.abs(below["serial"] - below["mpi"]).max()
        print(
            f"{element} at {short * 1e3:.6f} mm (0.95 of the limit, control): serial and Pelegant exit 0; "
            f"max |p_serial - p_mpi| by particle ID={difference:.3g}"
        )
        if difference > 1e-10:
            sys.exit(f"{element}: serial and Pelegant disagree below the limit; invalid comparison")
        serial = track("serial", element, middle, BALANCED)
        print(
            f"{element} serial at {middle * 1e3:.6f} mm (1.2 of the limit): {describe(serial)}; "
            "expected: refused (exit 1)"
        )
        if not (isinstance(serial, RunFailure) and serial.status == 1 and GUARD in serial.log):
            sys.exit(f"{element}: serial Elegant did not refuse the spacing; invalid comparison")
        mpi = track("mpi", element, middle, BALANCED)
        print(
            f"{element} Pelegant, balanced rows, at {middle * 1e3:.6f} mm: {describe(mpi)}; "
            "expected: refused (exit 1), as serial"
        )
        accepted = not isinstance(mpi, RunFailure)
        if accepted:
            off = track("mpi", element, middle, BALANCED, lsc=False)
            if isinstance(off, RunFailure):
                sys.exit(f"{element}: Pelegant run without LSC failed")
            effect = np.abs(mpi - off).max()
            print(f"{element} Pelegant, balanced rows: max |p(LSC on) - p(LSC off)|={effect:.6g}")
            accepted = effect > 1e-6
        defect &= accepted
    rfcw_uneven = track("mpi", "RFCW", middle, UNEVEN)
    print(
        f"RFCW Pelegant, the same bunch with uneven rows, at {middle * 1e3:.6f} mm: "
        f"{describe(rfcw_uneven)}; the balanced rows were accepted"
    )
    defect &= isinstance(rfcw_uneven, RunFailure) and rfcw_uneven.status == 1
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source inspection |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-sol`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial and 3-rank Pelegant |

