---
title: "OPT-18: Tracking-derived maps drop cubic path coefficients and carry path-origin terms multiplied by accumulated path length"
hide:
  - toc
---

# OPT-18 — Tracking-derived maps drop cubic path coefficients and carry path-origin terms multiplied by accumulated path length

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`findBestFit`, src/computeMatricesFromTracking.c:798–802](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/computeMatricesFromTracking.c#L798-L802)<br>[`determineMatrixHigherOrder`, src/analyze.c:1493–1498](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L1493-L1498)<br>[`accuracy_factor = 1e-12`, src/analyze.nl:20](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.nl#L20)<br>[divides the unsubtracted cubic residue by ~8×10⁻¹² and assigns it to spurious s-dependent terms, src/computeMatricesFromTracking.c:625–630](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/computeMatricesFromTracking.c#L625-L630)<br>[`concat_matrices`, src/concat_mat.c:56–81](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/concat_mat.c#L56-L81)<br>[`accumulate_matrices`, src/compute_matrices.c:263–265](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L263-L265)<br>[`remove_s_dependent_matrix_elements`, src/matrix.c:1271–1290](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/matrix.c#L1271-L1290)<br>[`determineMatrixHigherOrder` sees `trackingMatrixCleanUp`, src/analyze.c:1528–1531](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L1528-L1531)<br>[default is 0, src/global_settings.nl:29](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/global_settings.nl#L29)<br>[s is the total equivalent distance, s = βct, doc/elegant.tex:542–559](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L542-L559)<br>[compaction coefficients are those of the path-length expansion, doc/elegant.tex:8548–8551](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8548-L8551) |

At `default_order=3`, Elegant's tracking-derived map fitter zeroes genuine cubic path-length coefficients below its error threshold and pushes their residue into spurious terms in the incoming path coordinate s, which third-order concatenation multiplies by accumulated upstream path length. For a 1.1 m CCBEND at the default probe step, cubic path terms such as U₅₂₂₂ drop to 0 (tracked −0.1174). In a 73.60 m, 3 GeV ring of 32 CCBENDs, `twiss_output` gives second-order momentum compaction αc2 = 0.03003 or 0.02606 depending on the starting element versus tracked 0.09519; two CCBENDs give T₅₆₆ = −0.04721, −0.7208 and −6.783 m after 0, 40 and 400 m drifts versus −0.01521 m. Analytic maps and `default_order=2` are unaffected, and `tracking_matrix_step_factor=10` restores αc2.

Run `python OPT-18.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-18.py"

    [Download OPT-18.py](OPT-18.py)

    ```python
    """OPT-18: Tracking-derived maps drop cubic path coefficients and carry path-origin terms multiplied by accumulated path length

    At `default_order=3`, Elegant's tracking-derived map fitter zeroes genuine cubic path-length
    coefficients below its error threshold and pushes their residue into spurious terms in the incoming
    path coordinate s, which third-order concatenation multiplies by accumulated upstream path length.
    For a 1.1 m CCBEND at the default probe step, cubic path terms such as U₅₂₂₂ drop to 0 (tracked
    −0.1174). In a 73.60 m, 3 GeV ring of 32 CCBENDs, `twiss_output` gives second-order momentum
    compaction αc2 = 0.03003 or 0.02606 depending on the starting element versus tracked 0.09519; two
    CCBENDs give T₅₆₆ = −0.04721, −0.7208 and −6.783 m after 0, 40 and 400 m drifts versus −0.01521 m.
    Analytic maps and `default_order=2` are unaffected, and `tracking_matrix_step_factor=10` restores
    αc2.

    The script runs serial Elegant on a ring of 32 CCBENDs, whose maps Elegant derives by tracking.
    `twiss_output` gives αc2 at `default_order=3` (`concat_order=3`) from two starting points and at
    `default_order=2` (`concat_order=2`) as a control; the expected value is fitted to the one-turn path
    length of the off-momentum closed orbits, found by Newton iteration on single-turn tracking at nine
    momentum offsets. A second case puts a drift of 0, 40 or 400 m before two CCBENDs and compares the
    third-order T566 that `matrix_output` writes with T566 fitted to the tracked path length of 21
    on-axis particles, after subtracting the drift length.
    """

    import sys

    import numpy as np
    from _elegant import particles, run, verdict

    P_MEV = 3000.0
    ME_MEV = 0.51099906  # electron rest energy in Elegant's constants.h
    P0 = P_MEV / ME_MEV  # reference momentum, units of m_e c
    C_LIGHT = 299792458.0

    N_BENDS = 32
    RING = f"""F: QUAD,L=0.3,K1=2.4
    G: QUAD,L=0.3,K1=-2.4
    D: DRIF,L=0.5
    E: DRIF,L=0.5
    B: CCBEND,L=1.0,ANGLE={2 * np.pi / N_BENDS!r},N_SLICES=32
    C: LINE=(F,D,B,E,G,D,B,E)
    R: LINE=({N_BENDS // 2}*C)
    Z: LINE=(G,D,B,E,{N_BENDS // 2 - 1}*C,F,D,B,E)
    """
    DELTAS = np.linspace(-0.004, 0.004, 9)
    STEP = 1e-6  # Newton Jacobian probe in x and xp


    def path_length(out):
        """Path length s = beta c t of each particle, ordered by particleID."""
        o = particles(out)
        beta = o["p"] / np.sqrt(1 + o["p"] ** 2)
        return o, beta * C_LIGHT * o["t"]


    def ring_twiss(line, order):
        commands = (
            f"&run_setup lattice=ring.lte, use_beamline={line}, p_central_mev={P_MEV!r},"
            f" default_order={order} &end\n"
            f"&twiss_output filename=twiss.sdds, matched=1, concat_order={order} &end\n"
        )
        table = run({"ring.lte": RING, "run.ele": commands}, outputs=("twiss.sdds",))["twiss.sdds"]
        return float(table["alphac"][0]), float(table["alphac2"][0])


    def tracked_compaction():
        """alphac and alphac2 from the one-turn path of the off-momentum closed orbits.

        For each delta, Newton iteration on (x, xp) with five particles (the orbit guess and +-STEP
        probes in x and xp) tracked one turn; y = yp = 0 by symmetry.
        """
        orbit = np.zeros((len(DELTAS), 2))
        commands = (
            f"&run_setup lattice=ring.lte, use_beamline=R, p_central_mev={P_MEV!r},"
            " output=out.sdds &end\n&run_control &end\n&sdds_beam input=beam.sdds &end\n&track &end\n"
        )
        probes = np.array([[0, 0], [STEP, 0], [-STEP, 0], [0, STEP], [0, -STEP]])
        for _ in range(10):
            start = (orbit[:, None, :] + probes[None, :, :]).reshape(-1, 2)
            delta = np.repeat(DELTAS, len(probes))
            beam = {
                "x": start[:, 0],
                "xp": start[:, 1],
                "p": P0 * (1 + delta),
                "particleID": np.arange(1, len(delta) + 1),
            }
            result = run({"ring.lte": RING, "run.ele": commands}, beams={"beam.sdds": beam})
            o, s = path_length(result["out.sdds"])
            end = np.c_[o["x"], o["xp"]].reshape(len(DELTAS), len(probes), 2)
            residual = end[:, 0] - orbit
            if np.abs(residual).max() < 1e-14:
                break
            for i in range(len(DELTAS)):
                jacobian = np.c_[
                    (end[i, 1] - end[i, 2]) / (2 * STEP), (end[i, 3] - end[i, 4]) / (2 * STEP)
                ] - np.eye(2)
                orbit[i] -= np.linalg.solve(jacobian, residual[i])
        else:
            sys.exit("Newton iteration for the off-momentum closed orbits did not converge.")
        s = s.reshape(len(DELTAS), len(probes))[:, 0]
        s0 = s[len(DELTAS) // 2]
        # Elegant's definition: s = s0 (1 + alphac delta + alphac2 delta^2 + alphac3 delta^3).
        fit = np.polynomial.polynomial.polyfit(DELTAS, (s - s0) / s0, 6)
        return fit[1], fit[2], np.abs(residual).max()


    defect = False
    alphac, alphac2, residual = tracked_compaction()
    print(
        f"ring tracked closed orbits: alphac={alphac:.10g} alphac2={alphac2:.10g} (residual {residual:.1e} m)"
    )
    a1, a2 = ring_twiss("R", 2)
    print(
        f"ring control concat_order=2: alphac={a1:.10g} alphac2: observed={a2:.10g} expected={alphac2:.10g}"
    )
    if abs(a2 - alphac2) > 1e-6 or abs(a1 - alphac) > 1e-9:
        sys.exit(
            "The second-order control disagrees with the tracked closed orbits: invalid comparison."
        )
    for line in ("R", "Z"):
        a1, a2 = ring_twiss(line, 3)
        print(
            f"ring start {line} concat_order=3: alphac={a1:.10g} alphac2: observed={a2:.10g}"
            f" expected={alphac2:.10g}"
        )
        defect |= abs(a2 - alphac2) > 1e-6

    # Beamline: drift L0, CCBEND, 0.8 m drift, CCBEND. An upstream drift adds L0 to every on-axis
    # particle's path and cannot change the momentum dependence of the path after it.
    LINE = "E: DRIF,L=0.8\nB: CCBEND,L=1.1,ANGLE=0.16,K1=0.1,K2=2,N_SLICES=32\nBL: LINE=(D,B,E,B)\n"
    offsets = np.linspace(-0.01, 0.01, 21)
    beam = {"p": P0 * (1 + offsets), "particleID": np.arange(1, len(offsets) + 1)}
    tracked = []
    for drift in (0.0, 40.0, 400.0):
        commands = (
            f"&run_setup lattice=line.lte, use_beamline=BL, p_central_mev={P_MEV!r},"
            " default_order=3, output=out.sdds &end\n"
            "&matrix_output SDDS_output=matrix.sdds, SDDS_output_order=3, full_matrix_only=1 &end\n"
            "&run_control &end\n&sdds_beam input=beam.sdds &end\n&track &end\n"
        )
        files = {"line.lte": f"D: DRIF,L={drift!r}\n{LINE}", "run.ele": commands}
        result = run(files, beams={"beam.sdds": beam}, outputs=("out.sdds", "matrix.sdds"))
        _, s = path_length(result["out.sdds"])
        # T566 is the delta^2 coefficient of the path length; a degree-6 fit over +-1% resolves it.
        t566 = np.polynomial.polynomial.polyfit(offsets, s - drift, 6)[2]
        tracked.append(t566)
        written = float(result["matrix.sdds"][0, "T566"][-1])
        print(f"line upstream drift={drift:g} m T566 (m): observed={written:.10g} expected={t566:.10g}")
        defect |= abs(written - t566) > 1e-6
    if np.ptp(tracked) > 1e-7:
        sys.exit("The tracked T566 depends on the upstream drift: invalid comparison.")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |
| Confirmed<br><small class="bb-scope">findBestFit cubic path zeroing and LGBEND</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed<br><small class="bb-scope">findBestFit cubic path zeroing</small> | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

