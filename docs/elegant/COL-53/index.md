---
title: "COL-53: Pelegant WAKE with a fixed bin count centers each worker's histogram on its own mean arrival time"
hide:
  - toc
---

# COL-53 — Pelegant WAKE with a fixed bin count centers each worker's histogram on its own mean arrival time

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-28 on Elegant commit [`5643c5b`](https://github.com/rtsoliday/elegant/commit/5643c5b1344e), committed 2026-11-16 |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f) (head build) |
| Commit | [[gh:https://github.com/rtsoliday/elegant/commit/34c2360e03f839e1428949d58785e498fbf92ee6]], fix, opened by others from this evidence |
| Source | [src/wake.c:109–114](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/wake.c#L109-L114)<br>[mdbmth/median.c:152–162](https://github.com/rtsoliday/SDDS/blob/49c8c828c60ed4ca5ff80848a8c944c052b7619f/mdbmth/median.c#L152-L162)<br>[src/wake.c:130–136](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/wake.c#L130-L136)<br>[src/wake.c:139–147](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/wake.c#L139-L147)<br>[src/wake.c:250–253](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L250-L253)<br>[src/wake.c:254–258](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L254-L258)<br>[src/wake.c:274](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L274)<br>[src/wake.c:301–308](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L301-L308)<br>[src/wake.c:328–339](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L328-L339)<br>[src/zlongit.c:247–256](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/zlongit.c#L247-L256)<br>[src/zlongit.c:884–902](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/zlongit.c#L884-L902)<br>[src/wake.c:669–716](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L669-L716)<br>[src/wake.c:742](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L742)<br>[src/wake.c:812–856](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L812-L856)<br>[src/wake.c:886](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L886)<br>[src/simple_rfca.c:1877](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1877)<br>[doc/wake.tex:1–12](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/wake.tex#L1-L12)<br>[doc/wake.tex:22–24](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/wake.tex#L22-L24)<br>[doc/wake.tex:30–41](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/wake.tex#L30-L41)<br>[src/wake.c:459–460](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L459-L460)<br>[src/sdds_beam.c:909–919](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_beam.c#L909-L919)<br>[SDDSlib/SDDS_MPI_binary.c:2233–2242](https://github.com/rtsoliday/SDDS/blob/49c8c828c60ed4ca5ff80848a8c944c052b7619f/SDDSlib/SDDS_MPI_binary.c#L2233-L2242)<br>[doc/elegant.tex:7441](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7441) |

Under Pelegant, a WAKE with fixed N_BINS centers each worker's histogram on its local mean arrival time and sums histograms bin by bin, mixing different arrival times whenever worker means differ. In a 6.65 m dechirper, the late half of a 225 pC, 150.0 µm flat-top bunch should lose 2.973 MeV more than the early half; on separate workers it loses no more (1.721 MeV rms error). Serial tracking, equal worker means and automatic bins match the causal pair sum. CORGPIPE and CORGPLATES fail likewise by default; across three random row orders of 32 768 particles, CORGPIPE departs from serial by 15.31–59.37 keV rms on a 3.810 MeV mean loss.

Run `python COL-53.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: COL-53.py"

    [Download COL-53.py](COL-53.py)

    ```python
    """COL-53: Pelegant WAKE with a fixed bin count centers each worker's histogram on its own mean arrival time

    Under Pelegant, a WAKE with fixed N_BINS centers each worker's histogram on its local mean arrival time and sums histograms bin by bin, mixing different arrival times whenever worker means differ. In a 6.65 m dechirper, the late half of a 225 pC, 150.0 µm flat-top bunch should lose 2.973 MeV more than the early half; on separate workers it loses no more (1.721 MeV rms error). Serial tracking, equal worker means and automatic bins match the causal pair sum. CORGPIPE and CORGPLATES fail likewise by default; across three random row orders of 32 768 particles, CORGPIPE departs from serial by 15.31–59.37 keV rms on a 3.810 MeV mean loss.

    Setup: always runs 3-rank Pelegant (Open MPI `mpirun` on `PATH`) beside serial Elegant, because
    the defect occurs only under MPI. With one binary input page, three ranks and
    `load_balancing_on=0`, each of the two tracking ranks reads one contiguous half of the rows, so
    the row order of the input file decides which particles each worker holds.

    The script tracks 128 equal macroparticles, one per arrival time, uniformly spread over 150 µm
    at 350 MeV, through one WAKE whose table is the single-mode dechirper wake 2κL cos(kcτ), with
    half its value at zero delay for the particle's own field, and compares each energy loss with
    the causal pair sum over the particles ahead of it, written without any binning. Rows sorted
    by time put the early half on one worker and the late half on the other; serial tracking, a
    row order that gives both workers the same mean time and automatic bins are the controls, and
    replacing each time with its offset from its own worker's mean predicts the faulty run
    exactly. A CORGPIPE and a CORGPLATES with default settings track Gaussian arrival times in the
    same two row orders, and a second CORGPIPE 32 768 particles of a uniform bunch in three random
    row orders; each is compared with serial tracking of its time-sorted rows.
    """

    import sys
    from statistics import NormalDist

    import numpy as np
    from _elegant import modes, particles, run, verdict

    C = 299792458.0
    REST_EV = 510999.06  # SDDS constants.h: electron rest energy, eV
    GAMMA = 350e6 / REST_EV  # 350 MeV total energy
    P = float(np.sqrt(GAMMA**2 - 1))  # momentum, units of m_e c
    N = 128  # macroparticles, one per arrival time
    CHARGE = 225e-12  # C, the flat core of a 300 pC bunch
    LENGTH = 150e-6  # m, full length of the flat core
    DT = LENGTH / (2 * N * C)  # s, wake-table and bin spacing: half the particle spacing
    TIMES = (2 * np.arange(N) + 1 - N) * DT  # odd multiples of DT, mean zero
    # Single-mode corrugated-pipe wake W(tau) = 2 kappa L cos(k c tau) (Bane and Stupakov,
    # SLAC-PUB-14925): kappa = 2 MV/(nC m), L = 6.65 m, k = 1.4 /mm.
    AMPLITUDE = 2 * 2e15 * 6.65  # V/C
    K = 1400.0  # 1/m
    BINS = 512
    TOL = 1e-9  # in gamma, 0.5 meV
    WAKE_LINE = (
        'W: WAKE,INPUTFILE="wake.sdds",TCOLUMN="t",WCOLUMN="W",N_BINS={bins},'
        "INTERPOLATE=0,SMOOTHING=0,CHANGE_P0=0"
    )
    # Corrugated pipe of radius 2 mm, period 0.25 mm, gap 0.125 mm and depth 0.25 mm over 6.65 m,
    # inside the element's recommended proportions; N_BINS, DT and TMAX keep their defaults.
    CORGPIPE_LINE = "W: CORGPIPE,L=6.65,RADIUS=2e-3,PERIOD=0.25e-3,GAP=0.125e-3,DEPTH=0.25e-3"
    # Corrugated plates 3 m long with half-gap 2 mm, period and depth 0.25 mm; DT and TMAX keep
    # their defaults (CORGPLATES has no N_BINS).
    CORGPLATES_LINE = "W: CORGPLATES,L=3,HALFGAP=2e-3,PERIOD=0.25e-3,DEPTH=0.25e-3"
    # Second CORGPIPE case: a 300 pC uniform bunch 183 um long (491 A), 32768 macroparticles at
    # equal spacing, through a 6.2 m pipe of radius 3 mm, period and depth 0.3 mm and gap 0.24 mm,
    # with default bin settings; its rows are permuted with NumPy's default generator.
    N_FLAT = 32768
    CHARGE_FLAT = 300e-12
    FLAT = (np.arange(N_FLAT) + 0.5 - N_FLAT / 2) * 183e-6 / (N_FLAT * C)
    CORGPIPE_FLAT = "W: CORGPIPE,L=6.2,RADIUS=3e-3,PERIOD=0.3e-3,GAP=0.24e-3,DEPTH=0.3e-3"
    SEEDS = (20261128, 20261129, 20261130)
    # Mirror-symmetric quantiles of a Gaussian of sigma 40 fs (their rms is 39.80 fs), for the
    # first CORGPIPE case and the CORGPLATES case.
    _HALF = np.array([NormalDist().inv_cdf((i + 0.5) / N) for i in range(N // 2, N)]) * 40e-15
    GAUSSIAN = np.r_[-_HALF[::-1], _HALF]


    def wake(delay):
        """Table value at a delay that is a multiple of DT: causal, half amplitude at zero delay."""
        full = np.where(delay > 0.5 * DT, AMPLITUDE * np.cos(K * C * delay), 0.0)
        return np.where(np.abs(delay) <= 0.5 * DT, AMPLITUDE / 2, full)


    def wake_table():
        rows = "".join(f"{i * DT!r} {float(wake(np.array(i * DT)))!r}\n" for i in range(2 * N + 1))
        return (
            "SDDS1\n&column name=t, units=s, type=double &end\n"
            "&column name=W, units=V/C, type=double &end\n"
            "&data mode=ascii, no_row_counts=1 &end\n" + rows
        )


    def pair_sum(times):
        """Energy loss of each particle in units of m_e c^2 from a direct causal pair sum.

        Particle i loses (Q/N) sum_j W(t_i - t_j) electron volts per electron, summed over every
        particle j not later than i, itself included at W(0) = A/2; all delays are multiples of DT.
        """
        delays = times[:, None] - times[None, :]
        return (CHARGE / N) * wake(delays).sum(axis=1) / REST_EV


    def losses(mode, element, rows, times=TIMES, charge=CHARGE):
        """Energy loss in units of m_e c^2 of each particle (ordered by ID) through `element`.

        Particle ID i+1 arrives at times[i]; `rows` is the order of the particles in the input file.
        """
        ids = np.arange(1, len(times) + 1)
        beam = {"t": times[rows], "p": np.full(len(times), P), "particleID": ids[rows]}
        lattice = f"Q: CHARGE,TOTAL={charge!r}\n{element}\nBL: LINE=(Q,W)\n"
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P!r},output=out.sdds,"
            "load_balancing_on=0 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        result = run(
            {"lattice.lte": lattice, "run.ele": commands, "wake.sdds": wake_table()},
            mode,
            {"beam.sdds": beam},
        )
        out = particles(result["out.sdds"])
        if not np.array_equal(out["particleID"], ids):
            sys.exit(f"{mode}: particles lost")
        return np.sqrt(1 + P**2) - np.sqrt(1 + out["p"] ** 2)


    def summary(label, observed, expected, reference):
        mev = REST_EV / 1e6
        half = N // 2
        split = (observed[half:].mean() - observed[:half].mean()) * mev
        target = (expected[half:].mean() - expected[:half].mean()) * mev
        rms = np.sqrt(np.mean((observed - expected) ** 2)) * mev
        print(
            f"{label}: late-minus-early mean loss={split:.6f} MeV expected={target:.6f} MeV; "
            f"first late particle (ID {half + 1}) loss={observed[half] * mev:.6f} MeV "
            f"expected={expected[half] * mev:.6f} MeV; rms error={rms:.6f} MeV ({reference})"
        )


    SORTED = np.arange(N)
    # Worker 1 reads particles 1-32 and 97-128, worker 2 particles 33-96: for both mirror-symmetric
    # time sets both worker means are zero.
    BALANCED = np.r_[0:32, 96:128, 32:96]
    expected = pair_sum(TIMES)
    defect = False
    for mode in ("serial", *modes(mpi_only=True)):
        for layout, rows, bins in (
            ("time-sorted rows", SORTED, BINS),
            ("equal-mean rows", BALANCED, BINS),
            ("time-sorted rows", SORTED, 0),
        ):
            if mode == "serial" and rows is BALANCED:
                continue
            label = f"{mode} {layout}, N_BINS={bins}"
            observed = losses(mode, WAKE_LINE.format(bins=bins), rows)
            summary(label, observed, expected, "causal pair sum")
            agrees = bool(np.all(np.abs(observed - expected) <= TOL))
            if not (mode == "mpi" and rows is SORTED and bins):
                if not agrees:
                    sys.exit(f"{label}: control disagrees with the pair sum; the comparison is invalid")
                continue
            # Cause: worker 1 centres its grid on its mean -64 DT, worker 2 on +64 DT, and the
            # summed histogram treats every particle as if it arrived at its offset from that mean.
            local = TIMES - np.where(np.arange(N) < N // 2, -64 * DT, 64 * DT)
            predicted = bool(np.all(np.abs(observed - pair_sum(local)) <= TOL))
            print(f"{label}: equals the pair sum at worker-local times: {predicted}")
            if not predicted and not agrees:
                sys.exit(f"{label}: losses follow neither the pair sum nor the worker-local origins")
            defect |= not agrees

    # CORGPIPE and CORGPLATES build their wakes internally and always pass a fixed bin count to the
    # WAKE routine. CORGPIPE passes its N_BINS when positive, otherwise, as with the default
    # N_BINS=0, a count chosen from the extent of the whole beam, at least 10; CORGPLATES always
    # chooses such a count. Serial tracking of the time-sorted rows, which centres the grid on the
    # mean of the whole beam, is the reference; equal worker means reproduce it.
    for name, line in (("CORGPIPE", CORGPIPE_LINE), ("CORGPLATES", CORGPLATES_LINE)):
        serial = losses("serial", line, SORTED, GAUSSIAN)
        for layout, rows, control in (
            ("equal-mean rows", BALANCED, True),
            ("time-sorted rows", SORTED, False),
        ):
            label = f"mpi {layout}, {name} with default settings"
            observed = losses("mpi", line, rows, GAUSSIAN)
            summary(label, observed, serial, "serial run of the time-sorted rows")
            agrees = bool(np.all(np.abs(observed - serial) <= TOL))
            if control and not agrees:
                sys.exit(
                    f"{label}: equal-mean control disagrees with serial; the comparison is invalid"
                )
            if not control:
                defect |= not agrees

    # Random row orders: the two workers' mean times differ by sampling noise, 0.19 to 2.5 fs,
    # against bins of T/30 = 20.35 fs for the bunch duration T, which moves only some particles
    # into another bin. The automatic count truncates 1.5 T/(T/30) = 45 to an integer, so rounding
    # in the arrival times can make it 44; these times give 45.
    mev = REST_EV / 1e6
    serial = losses("serial", CORGPIPE_FLAT, np.arange(N_FLAT), FLAT, CHARGE_FLAT)
    for seed in SEEDS:
        rows = np.random.default_rng(seed).permutation(N_FLAT)
        observed = losses("mpi", CORGPIPE_FLAT, rows, FLAT, CHARGE_FLAT)
        split = FLAT[rows[N_FLAT // 2 :]].mean() - FLAT[rows[: N_FLAT // 2]].mean()
        error = observed - serial
        print(
            f"mpi random row order (seed {seed}), CORGPIPE with default settings, {N_FLAT} particles: "
            f"worker mean times differ by {split * 1e15:.6f} fs; mean loss={observed.mean() * mev:.6f} "
            f"MeV expected={serial.mean() * mev:.6f} MeV; rms error={np.sqrt(np.mean(error**2)) * mev:.6f} "
            f"MeV, peak error={np.abs(error).max() * mev:.6f} MeV (serial run of the time-sorted rows)"
        )
        defect |= bool(np.any(np.abs(error) > TOL))
    print(f"comparison: |loss error| <= {TOL:g} m_e c^2 for every particle")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial and 3-rank Pelegant |
| Found<br><small class="bb-scope">CORGPIPE default path</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-astra`</span> | max | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial and 3-rank Pelegant |
| Confirmed<br><small class="bb-scope">CORGPIPE default path, CORGPLATES, bunched mode and RFCW wake</small> | <span class="bb-nowrap">`gpt-6.2-sol`</span> | max | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial and 3-rank Pelegant |

