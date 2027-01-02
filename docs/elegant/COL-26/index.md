---
title: "COL-26: MPI WAKE, TRWAKE and CWAKE combine different bunches when ranks skip locally empty bunches"
hide:
  - toc
---

# COL-26 — MPI WAKE, TRWAKE and CWAKE combine different bunches when ranks skip locally empty bunches

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-03 on Elegant commit [`0355dd6`](https://github.com/rtsoliday/elegant/commit/0355dd6aca12), committed 2026-11-03 |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f) (head build) |
| Commit | [[gh:https://github.com/rtsoliday/elegant/commit/34c2360e03f839e1428949d58785e498fbf92ee6]], fix, opened by others from this evidence<br>[[gh:https://github.com/rtsoliday/elegant/commit/26104950dc1c5357c5f9f1ebe5bc4158434fb806]], fix, opened by others from this evidence<br>[[gh:https://github.com/rtsoliday/elegant/commit/87e0a25ce3d4d17074b094df6f6ee48c50ac4418]], fix, opened by others from this evidence |
| Source | [WAKE skip, wake.c:116–117](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/wake.c#L116-L117)<br>[TRWAKE skip, trwake.c:86–88](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/trwake.c#L86-L88)<br>[CWAKE skip, cwake.c:272–273](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/cwake.c#L272-L273)<br>[WAKE, wake.c:183–185](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L183-L185)<br>[TRWAKE, trwake.c:118–121](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/trwake.c#L118-L121)<br>[CWAKE, cwake.c:295–297](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/cwake.c#L295-L297)<br>[WAKE, wake.c:202–208](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L202-L208)<br>[TRWAKE, trwake.c:163–169](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/trwake.c#L163-L169)<br>[CWAKE, cwake.c:345–351](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/cwake.c#L345-L351)<br>[WAKE, wake.c:288–291](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L288-L291)<br>[TRWAKE, trwake.c:213–218](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/trwake.c#L213-L218)<br>[WAKE, wake.c:301–308](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L301-L308)<br>[TRWAKE, trwake.c:248–255](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/trwake.c#L248-L255)<br>[CWAKE, cwake.c:408–419](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/cwake.c#L408-L419)<br>[global bunch range, lrwake.c:77–87](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lrwake.c#L77-L87)<br>[local bunch counts, lrwake.c:152–169](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lrwake.c#L152-L169)<br>[bunch-mode input, elegant.tex:659–684](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L659-L684)<br>[WAKE, wake.tex:53–56](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/wake.tex#L53-L56)<br>[TRWAKE, trwake.tex:59–62](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/trwake.tex#L59-L62)<br>[CWAKE, cwake.tex:72–73](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/cwake.tex#L72-L73)<br>[CWAKE, track_data.c:2505](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2505)<br>[WAKE, track_data.c:2543](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2543)<br>[TRWAKE, track_data.c:2613](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2613)<br>[CWAKE, do_tracking.c:2793–2797](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/do_tracking.c#L2793-L2797)<br>[WAKE and TRWAKE, do_tracking.c:2876–2883](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/do_tracking.c#L2876-L2883)<br>[CHARGE, do_tracking.c:1590–1606](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/do_tracking.c#L1590-L1606)<br>[row partition, SDDS_MPI_binary.c:2225–2242](https://github.com/rtsoliday/SDDS/blob/49c8c828c60ed4ca5ff80848a8c944c052b7619f/SDDSlib/SDDS_MPI_binary.c#L2225-L2242) |

With automatic bins and bunch mode, WAKE, TRWAKE and CWAKE tracking under MPI (Pelegant) combine different bunches when each of two tracking ranks holds one whole bunch. Skipping locally empty bunches pairs reductions for different bunches; the correct same-bunch causal sum is recovered by serial tracking and by distributing both bunches across both ranks. For two 16.00 pC bunches 80.00 ps apart, the second bunch's last particle loses 1472 eV instead of 96.00 eV in a WAKE and receives a horizontal slope kick of 1.364×10⁻⁶ instead of 1.670×10⁻⁷ in a TRWAKE; a CWAKE with both wakes gives both errors. At 800.0 ps separation, the grouped MPI runs abort even though each bunch individually fits within the 512.0 ps wake table.

Run `python COL-26.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: COL-26.py"

    [Download COL-26.py](COL-26.py)

    ```python
    """COL-26: MPI WAKE, TRWAKE and CWAKE combine different bunches when ranks skip locally empty bunches

    With automatic bins and bunch mode, WAKE, TRWAKE and CWAKE tracking under MPI (Pelegant) combine different bunches when each of two tracking ranks holds one whole bunch. Skipping locally empty bunches pairs reductions for different bunches; the correct same-bunch causal sum is recovered by serial tracking and by distributing both bunches across both ranks. For two 16.00 pC bunches 80.00 ps apart, the second bunch's last particle loses 1472 eV instead of 96.00 eV in a WAKE and receives a horizontal slope kick of 1.364×10⁻⁶ instead of 1.670×10⁻⁷ in a TRWAKE; a CWAKE with both wakes gives both errors. At 800.0 ps separation, the grouped MPI runs abort even though each bunch individually fits within the 512.0 ps wake table.

    Setup: always runs 3-rank Pelegant (Open MPI `mpirun` on `PATH`) beside serial Elegant, because the
    defect occurs only under MPI.

    The script tracks two 16-particle bunches through one WAKE, TRWAKE or CWAKE with linear causal
    wakes and automatic bins, with the bunches 80 ps, 160 ps and 800 ps apart. The correct kick is a
    direct causal pair sum over the particles of the same bunch. In one input row order both tracking
    ranks hold part of each bunch; in the other each of the two ranks holds one whole bunch. A second
    prediction sums over both bunches; serial runs and the first row order are the controls, and the
    800 ps separation exceeds the wake table although each bunch separately fits within it.
    """

    import math
    import sys

    import numpy as np
    from _elegant import RunFailure, modes, particles, run, verdict

    REST_EV = 510999.06  # SDDS constants.h: electron rest energy, eV
    P = 36.0  # electron momentum, units of m_e c
    SLOPE = 2e25  # V/C/m per s; Wx(tau) = SLOPE tau for tau >= 0, Wy = Wx/2, W(0) = 0
    SLOPE_Z = 1e24  # V/C per s; Wz(tau) = SLOPE_Z tau for tau >= 0, Wz(0) = 0
    CHARGE = 16e-12  # C per bunch
    SPACING, POINTS = 2e-12, 257  # wake table: 512 ps long
    OFFSETS = np.repeat([0, 4, 8, 12], 4) * 1e-12  # s, arrival times within a bunch
    N = len(OFFSETS)  # particles per bunch
    X = np.repeat([0.8e-3, 1.6e-3], N)  # m; the second bunch is displaced twice as far
    Y = -X / 2
    RTOL = 3e-12
    # Absolute tolerances: the energy change is read from p, whose rounding at E = 18.4 MeV is
    # 18.4e6 * 2.2e-16 = 4e-9 eV; slopes start at zero and are kicked directly.
    ATOL = {"dE": 1e-7, "xp": 1e-19, "yp": 1e-19}
    ELEMENTS = {
        # element: (lattice definition after the name, kick components it changes)
        "WAKE": ('WCOLUMN="wz"', ("dE",)),
        "TRWAKE": ('WXCOLUMN="wx",WYCOLUMN="wy"', ("xp", "yp")),
        "CWAKE": ('WZCOLUMN="wz",WXCOLUMN="wx",WYCOLUMN="wy"', ("dE", "xp", "yp")),
    }
    ALL = ("dE", "xp", "yp")


    def wake_table():
        """ASCII SDDS table of Wx, Wy and Wz on POINTS points of spacing SPACING."""
        rows = "".join(
            f"{tau!r} {SLOPE * tau!r} {0.5 * SLOPE * tau!r} {SLOPE_Z * tau!r}\n"
            for tau in (float(n) * SPACING for n in range(POINTS))
        )
        return (
            "SDDS1\n"
            "&column name=time, units=s, type=double &end\n"
            "&column name=wx, units=V/C/m, type=double &end\n"
            "&column name=wy, units=V/C/m, type=double &end\n"
            "&column name=wz, units=V/C, type=double &end\n"
            "&data mode=ascii, no_row_counts=1 &end\n" + rows
        )


    def times(gap):
        return np.concatenate([OFFSETS + 1e-9, OFFSETS + 1e-9 + gap])


    def energy_change(p):
        """E(p) - E(P) in eV for momenta p in m_e c, without cancellation."""
        return REST_EV * (p - P) * (p + P) / (np.hypot(p, 1) + math.hypot(P, 1))


    def kicks(element, mode, layout, gap):
        """Kicks (energy change in eV, xp, yp) of the 2N particles, ordered by particle ID."""
        ids = np.arange(1, 2 * N + 1)
        if layout == "grouped":
            order = np.arange(2 * N)  # first rank: bunch 1, second rank: bunch 2
        else:
            # Both ranks get two of the four particles at each time of each bunch.
            half = np.arange(N).reshape(4, 4)[:, :2].ravel()
            other = np.arange(N).reshape(4, 4)[:, 2:].ravel()
            order = np.r_[half, half + N, other, other + N]
        beam = {
            "x": X[order],
            "y": Y[order],
            "t": times(gap)[order],
            "p": np.full(2 * N, P),
            "particleID": ids[order],
            "IDSlotsPerBunch": N,
        }
        lattice = (
            f"Q: CHARGE,TOTAL={2 * CHARGE!r}\n"
            f'W: {element},INPUTFILE="wake.sdds",TCOLUMN="time",{ELEMENTS[element][0]},'
            "N_BINS=0,SMOOTHING=0,INTERPOLATE=0,BUNCHED_BEAM_MODE=1\n"
            "BL: LINE=(Q,W)\n"
        )
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P!r},output=out.sdds &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds,use_bunched_mode=1,track_pages_separately=0 &end\n"
            "&track &end\n"
        )
        result = run(
            {"lattice.lte": lattice, "run.ele": commands, "wake.sdds": wake_table()},
            mode,
            {"beam.sdds": beam},
        )
        out = particles(result["out.sdds"])
        if not np.array_equal(out["particleID"], ids):
            sys.exit(f"{element} {mode}: particles lost")
        # Positions pass unchanged through these zero-length elements; the wakes change only the
        # momentum and the slopes, which start at zero. (The output t follows from the path length
        # and the new momentum, so it is not compared.)
        for name, initial in (("x", X), ("y", Y)):
            if not np.array_equal(out[name], initial):
                sys.exit(f"{element} {mode}: column {name} changed; invalid comparison")
        return np.column_stack([energy_change(out["p"]), out["xp"], out["yp"]])


    def pair_sum(element, gap, bunched):
        """Kicks (energy change in eV, xp, yp) of the 2N particles from a direct causal pair sum.

        Particle i receives dE_i = -(Q/N) sum_j Wz(t_i - t_j) and dq'_i = (Q/N) sum_j q_j
        W_q(t_i - t_j)/(E0 p_i) for q = x, y, summed over the particles j that arrive no later than i
        (W(0) = 0), with Q/N the macroparticle charge, q_j the source's offset and E0 the electron
        rest energy in eV. TRWAKE kicks at the incoming momentum P; CWAKE applies its longitudinal
        kick first and its dipole kicks at the momentum that kick leaves (cwake.c). Bunch mode
        restricts j to the particles of i's own bunch. The times lie on the wake table's grid, so no
        interpolation enters.
        """
        t = times(gap)
        delay = np.maximum(t[:, None] - t[None, :], 0.0)
        if bunched:
            bunch = np.arange(2 * N) // N
            delay = delay * (bunch[:, None] == bunch[None, :])
        macro = CHARGE / N
        components = ELEMENTS[element][1]
        energy = -macro * SLOPE_Z * delay.sum(axis=1) if "dE" in components else np.zeros(2 * N)
        p = np.sqrt(np.hypot(P, 1) + energy / REST_EV - 1) * np.sqrt(
            np.hypot(P, 1) + energy / REST_EV + 1
        )
        slopes = macro * SLOPE / REST_EV * np.column_stack([delay @ X, 0.5 * (delay @ Y)]) / p[:, None]
        if "xp" not in components:
            slopes[:] = 0.0
        return np.column_stack([energy, slopes])


    def fmt(values):
        return "[" + ", ".join(f"{v:.16g}" for v in np.ravel(values) + 0.0) + "]"


    def agree(element, observed, expected):
        """True when every particle's kicks agree in every component."""
        return all(
            np.allclose(observed[:, k], expected[:, k], rtol=RTOL, atol=ATOL[name])
            for k, name in enumerate(ALL)
        )


    def show(label, element, observed, expected):
        """Print the changed components for the second bunch's head and tail."""
        pick = [ALL.index(name) for name in ELEMENTS[element][1]]
        for index in (N, 2 * N - 1):
            print(
                f"{label}, particle {index + 1}: "
                f"observed={fmt(observed[index, pick])} expected={fmt(expected[index, pick])}"
            )


    TABLE = (POINTS - 1) * SPACING  # s, length of the wake table
    # Printed by each element when the global time extrema span more than the table; in MPI runs the
    # message is intermittently lost, so the exit status is the primary evidence.
    LONG_BEAM = "is longer than the"

    defect = {name: False for name in ELEMENTS}
    mpi_modes = modes(mpi_only=True)
    for element, (_, components) in ELEMENTS.items():
        print(f"{element} ({', '.join(components)} shown; dE in eV, slopes in rad):")
        mixing_validated = False  # a grouped MPI run followed the merged-bunch prediction
        for mode in ("serial", *mpi_modes):
            for gap in (80e-12, 160e-12, 800e-12):
                expected = pair_sum(element, gap, True)
                merged = pair_sum(element, gap, False)
                for layout in ("interleaved", "grouped"):
                    label = f"{element} {mode} {layout} rows, bunches {gap * 1e12:g} ps apart"
                    faulty = mode == "mpi" and layout == "grouped"
                    try:
                        observed = kicks(element, mode, layout, gap)
                    except RunFailure as error:
                        # The two bunches span 812 ps in all, more than the 512 ps wake table,
                        # although each is 12 ps long and a bunch never needs the delay between
                        # bunches. Only exit status 1 with a validated mixing result or the
                        # table-length diagnostic counts.
                        if not (
                            faulty
                            and gap > TABLE
                            and error.status == 1
                            and (mixing_validated or LONG_BEAM in error.log.lower())
                        ):
                            raise
                        print(f"{label}: run exited with status 1; expected status 0")
                        defect[element] = True
                        continue
                    show(label, element, observed, expected)
                    agrees = agree(element, observed, expected)
                    if not faulty:
                        if not agrees:
                            sys.exit(
                                f"{label}: control disagrees with the pair sum; invalid comparison"
                            )
                        continue
                    if gap > TABLE:
                        # The merged-bunch prediction needs wake delays beyond the table.
                        if not agrees:
                            sys.exit(
                                f"{label}: the run completed with kicks that differ from the pair sum"
                            )
                        continue
                    # Cause: the ranks' histograms of different bunches are added, which is the pair
                    # sum over both bunches.
                    pick = [ALL.index(name) for name in components]
                    print(
                        f"{label}, particle {2 * N}: merged-bunch prediction="
                        f"{fmt(merged[2 * N - 1, pick])}"
                    )
                    if not agrees and not agree(element, observed, merged):
                        sys.exit(f"{label}: kicks follow neither the pair sum nor the merged bunches")
                    mixing_validated |= not agrees
                    if gap == 80e-12:
                        k = pick[0]
                        print(
                            f"{label}: tail {ALL[k]} is "
                            f"{observed[2 * N - 1, k] / expected[2 * N - 1, k]:.4g} times the correct value"
                        )
                    defect[element] |= not agrees
    print(f"comparison: rtol={RTOL:g}, atol={ATOL}")
    print("defect per element: " + ", ".join(f"{k}={v}" for k, v in defect.items()))
    verdict(any(defect.values()))

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-03</span> | master (`0355dd6aca12`), source reading, not executed for this claim |
| Found<br><small class="bb-scope">WAKE extension</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source inspection |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-03</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, serial control and 3-rank Pelegant |
| Confirmed<br><small class="bb-scope">WAKE and CWAKE bunched-mode cross-bunch pairing</small> | <span class="bb-nowrap">`gpt-6.2-sol`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial and 3-rank Pelegant |

