---
title: "COL-02: Pelegant falsely warns that fast-orbit-feedback BPM readings are not reduced across ranks"
hide:
  - toc
---

# COL-02 — Pelegant falsely warns that fast-orbit-feedback BPM readings are not reduced across ranks

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P4 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [warning, fast_orbit_feedback.c:1793–1796](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/fast_orbit_feedback.c#L1793-L1796)<br>[monitor hook, do_tracking.c:1498–1511](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/do_tracking.c#L1498-L1511)<br>[storeBPMReading, do_tracking.c:4879–4962](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/do_tracking.c#L4879-L4962)<br>[distributed sums, compute_centroids.c:901–933](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_centroids.c#L901-L933)<br>[FAST_ORBIT_FEEDBACK, elegant.c:1884–1917](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/elegant.c#L1884-L1917)<br>[fast_orbit_feedback manual, elegant.tex:3500–3501](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L3500-L3501) |

When a user runs the fast orbit feedback command under MPI (Pelegant), Elegant warns that beam-position-monitor (BPM) readings are not reduced across ranks, which would leave each rank's monitor reading only its own particles. With 24 particles split between two tracking ranks whose local means differ, the monitor instead reads the whole beam's mean, as products of lens and drift matrices predict, for one and three turns per readout and feedback gain 0 or 0.2500: 3.474×10⁻⁴ m horizontally and 3.150×10⁻³ m vertically after one turn. The warning therefore contradicts both the observed readings and the manual, which states that Pelegant matches serial Elegant for a deterministic beam.

Run `python COL-02.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: COL-02.py"

    [Download COL-02.py](COL-02.py)

    ```python
    """COL-02: Pelegant falsely warns that fast-orbit-feedback BPM readings are not reduced across ranks

    When a user runs the fast orbit feedback command under MPI (Pelegant), Elegant warns that
    beam-position-monitor (BPM) readings are not reduced across ranks, which would leave each rank's
    monitor reading only its own particles. With 24 particles split between two tracking ranks whose
    local means differ, the monitor instead reads the whole beam's mean, as products of lens and drift
    matrices predict, for one and three turns per readout and feedback gain 0 or 0.2500: 3.474×10⁻⁴ m
    horizontally and 3.150×10⁻³ m vertically after one turn. The warning therefore contradicts both the observed readings and the manual, which states that
    Pelegant matches serial Elegant for a deterministic beam.

    Setup: always runs 3-rank Pelegant (Open MPI `mpirun` on `PATH`) beside serial Elegant, because the
    defect occurs only under MPI.

    The script tracks 24 particles through a stable alternating-gradient cell with two correctors and
    one monitor, and runs `fast_orbit_feedback` for one and for three turns per readout, with
    integral gain 0 and 0.25. The first half of the rows sits at one position and the second half at
    another, so each of the two tracking ranks of the three-rank run holds a different local mean. The
    expected monitor reading is the absolute offset of the whole beam's mean, propagated by
    independently multiplied lens and drift matrices. Serial runs are the control.
    """

    import sys

    import numpy as np
    from _elegant import modes, run, verdict

    P = 100.0  # electron momentum, units of m_e c
    N = 24  # particles
    # Rows 0-11 and 12-23 sit at different positions, so the two ranks' local means differ.
    BEAM = {
        "x": np.repeat([0.001, -0.003], N // 2),
        "xp": np.repeat([0.0006, -0.0002], N // 2),
        "y": np.repeat([-0.002, 0.006], N // 2),
        "yp": np.full(N, -0.0003),
        "p": np.full(N, P),
    }
    LENS = 0.1  # m, length of each quadrupole
    RTOL, ATOL = 3e-13, 1e-17
    WARNING = "BPM readings are not reduced across ranks"


    def quadrupole(k):
        """Transfer matrix of a quadrupole of length LENS with strength k: q'' = -k q."""
        root = np.sqrt(abs(k))
        angle = LENS * root
        c = np.cos(angle) if k > 0 else np.cosh(angle)
        s = np.sin(angle) / root if k > 0 else np.sinh(angle) / root
        return np.array([[c, s], [-k * s, c]])


    def expected_readings(turns):
        """|position| of the mean of the beam at the monitor after `turns` turns, per plane.

        One turn is drift (1 m), F (K1 = 10), drift, G (K1 = -10), read at the monitor. Elegant's K1 > 0
        focuses in x and defocuses in y, so the y matrix has the lens signs exchanged.
        """
        drift = np.array([[1.0, 1.0], [0.0, 1.0]])
        mx = quadrupole(-10) @ drift @ quadrupole(10) @ drift
        my = quadrupole(10) @ drift @ quadrupole(-10) @ drift
        x = np.linalg.matrix_power(mx, turns) @ [BEAM["x"].mean(), BEAM["xp"].mean()]
        y = np.linalg.matrix_power(my, turns) @ [BEAM["y"].mean(), BEAM["yp"].mean()]
        return np.abs([x[0], y[0]])


    def readings(mode, gain, turns):
        """The monitor readings (xBpmRms, yBpmRms) of the first readout and whether the warning shows."""
        lattice = (
            "H: HKICK\nV: VKICK\nD: DRIF,L=1\n"
            f"F: QUAD,L={LENS},K1=10\nG: QUAD,L={LENS},K1=-10\nM: MONI\n"
            "BL: LINE=(H,V,D,F,D,G,M)\n"
        )
        commands = (
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P!r},default_order=1 &end\n"
            "&run_control n_steps=1 &end\n"
            "&twiss_output matched=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            f"&fast_orbit_feedback passes_between_updates={turns},steering_Ki={gain!r},"
            "fixed_length_matrix=1,output=fofb.sdds,verbosity=0 &end\n"
        )
        result = run(
            {"lattice.lte": lattice, "run.ele": commands},
            mode,
            {"beam.sdds": BEAM},
            outputs=("fofb.sdds",),
        )
        table = result["fofb.sdds"]
        observed = np.array([table[0, "xBpmRms"][0], table[0, "yBpmRms"][0]])
        return observed, WARNING in result["log"]


    def fmt(values):
        return "[" + ", ".join(f"{v:.16g}" for v in np.ravel(values)) + "]"


    defect = True  # until a reading disagrees with the whole-beam mean, or the warning is absent
    warned = False
    for mode in ("serial", *modes(mpi_only=True)):
        for gain, turns in ((0.0, 1), (0.25, 1), (0.25, 3)):
            observed, warning = readings(mode, gain, turns)
            expected = expected_readings(turns)
            agrees = bool(np.allclose(observed, expected, rtol=RTOL, atol=ATOL))
            print(
                f"{mode} gain={gain}, {turns} turn(s) per readout: monitor readings "
                f"observed={fmt(observed)} expected={fmt(expected)}; warning printed: {warning}"
            )
            if mode == "serial" and (not agrees or warning):
                sys.exit(f"{mode}: the serial control disagrees with the matrices or warns")
            if mode == "mpi":
                warned |= warning
                # A missing reduction would leave each rank with its own local mean.
                defect &= agrees
    defect &= warned
    print(f'warning text checked: "{WARNING}"')
    print(f"comparison: rtol={RTOL:g}, atol={ATOL:g} m")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | high | <span class="bb-nowrap">2026-10-25</span> | master (`75a2e1a1a58b`), source reading, not executed for this claim |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-03</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, serial control and 3-rank Pelegant |

