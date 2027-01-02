---
title: "TRK-03: KQUAD fringes use the stored gradient instead of the effective body gradient"
hide:
  - toc
---

# TRK-03 — KQUAD fringes use the stored gradient instead of the effective body gradient

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-25 on Elegant commit [`75a2e1a`](https://github.com/rtsoliday/elegant/commit/75a2e1a1a58b), committed 2026-10-24 |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f) (head build) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Commit | [[gh:https://github.com/rtsoliday/elegant/commit/a105a57139738e8a0e49eb8588b5fa196a400250]], fix, opened by others from this evidence<br>[[gh:https://github.com/rtsoliday/elegant/commit/e40b6a3e1a150ce1c390e796a7c2b75704027016]], fix, opened by others from this evidence<br>[[gh:https://github.com/rtsoliday/elegant/commit/5d648129cb915734b5da1aac6b6712368646506e]], fix, opened by others from this evidence<br>[[gh:https://github.com/rtsoliday/elegant/commit/9c212b90f7d4c942cc79a357ef5e16c7b0603902]], fix, opened by others from this evidence |
| Source | [stored-K1 overwrite, compute_matrices.c:1649–1650](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/compute_matrices.c#L1649-L1650)<br>[body strength, multipole.c:929–933](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/multipole.c#L929-L933)<br>[entrance fringe, multipole.c:1176–1177](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/multipole.c#L1176-L1177)<br>[exit fringe, multipole.c:1269–1270](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/multipole.c#L1269-L1270)<br>[nonlinear fringe coefficient, fringe.c:110](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/fringe.c#L110)<br>[K1, BORE and B definitions, track_data.c:1253–1258](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/track_data.c#L1253-L1258)<br>[nonlinear fringe coefficient, fringe.c:110](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/fringe.c#L110)<br>[linear fringe matrices, fringe.c:53–54](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/fringe.c#L53-L54)<br>[K1 scaling, quad_matrix.c:40](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/quad_matrix.c#L40)<br>[entrance, quad_matrix.c:366](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/quad_matrix.c#L366)<br>[exit, quad_matrix.c:376](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/quad_matrix.c#L376)<br>[FSE definition, track_data.c:1263](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1263)<br>[fringe definition, kquad.tex:84–95](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/kquad.tex#L84-L95) |

When KQUAD is specified by pole-tip field B and bore radius BORE, or has fractional strength error FSE, its body resolves the effective gradient while both fringes use the stored K₁. With B/BORE and default K₁ = 0, a matrix or Twiss request changes tracking by populating that stored value; FSE is still omitted. For a 0.4 m magnet at electron momentum 2000 mₑc, the field-input error reaches 1.749 µrad, and K₁ = 5 m⁻² with FSE = 0.2 differs from the equivalent K₁ = 6 m⁻² magnet by 419.4 nrad. Equivalent explicit-K₁ and zero-field drift controls establish the expected trajectories and isolate the discrepancy to the fringes.

Run `python TRK-03.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-03.py"

    [Download TRK-03.py](TRK-03.py)

    ```python
    """TRK-03: KQUAD fringes use the stored gradient instead of the effective body gradient

    When KQUAD is specified by pole-tip field B and bore radius BORE, or has fractional strength error
    FSE, its body resolves the effective gradient while both fringes use the stored K₁. With B/BORE
    and default K₁ = 0, a matrix or Twiss request changes tracking by populating that stored value; FSE
    is still omitted. For a 0.4 m magnet at electron momentum 2000 mₑc, the field-input error reaches
    1.749 µrad, and K₁ = 5 m⁻² with FSE = 0.2 differs from the equivalent K₁ = 6 m⁻² magnet by 419.4
    nrad. Equivalent explicit-K₁ and zero-field drift controls establish the expected trajectories and
    isolate the discrepancy to the fringes.

    The script tracks twelve particles through the magnet described by B and BORE, with and without a
    matrix or Twiss request, and compares each result with the same magnet described by the equivalent
    explicit K1, which no request changes. Controls verify that a matrix request leaves an explicit-K1
    magnet and a fringe-free pole-tip magnet unchanged.
    """

    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    # SDDS constants.h, as Elegant uses them.
    C, QE, ME = 299792458.0, 1.60217733e-19, 9.1093897e-31
    P0 = 2000.0  # electron momentum, units of m_e c
    LENGTH, BORE, K1 = 0.4, 0.02, 5.0
    # A pole-tip field B at radius BORE is the gradient B/BORE, and K1 = gradient * e/(m c p0).
    # Inverting: the B equivalent to K1 = 5 m^-2.
    B = K1 * BORE * ME * C * P0 / QE
    # Twelve particles inside the bore: (x, xp, y, yp) scaled by 0.5 ... 1.
    SCALE = np.linspace(0.5, 1.0, 12)
    BEAM = {
        "x": 0.006 * SCALE,
        "xp": 0.001 * SCALE,
        "y": -0.004 * SCALE,
        "yp": -0.0005 * SCALE,
        "p": np.full(12, P0),
        "particleID": np.arange(1, 13),
    }
    ATOL = 1e-14  # the controls agree to 2e-15
    REQUESTS = {
        "matrix": "&matrix_output SDDS_output=matrix.sdds &end\n",
        "twiss": "&twiss_output filename=twiss.sdds, matched=0, beta_x=3, beta_y=2 &end\n",
    }


    def track(mode, strength, edges, request=""):
        """Exit (x, xp, y, yp) of the twelve particles; strength is the KQUAD strength attributes."""
        flags = f"EDGE1_EFFECTS={edges},EDGE2_EFFECTS={edges},EDGE1_LINEAR=0,EDGE2_LINEAR=0"
        lattice = f"E: KQUAD,L={LENGTH!r},N_SLICES=64,{strength},FSE=0,{flags}\nBL: LINE=(E)\n"
        commands = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0!r}, "
            "output=out.sdds, default_order=2 &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            f"{REQUESTS.get(request, '')}"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        result = run({"lattice.lte": lattice, "run.ele": commands}, mode, {"beam.sdds": BEAM})
        out = particles(result["out.sdds"])
        if len(out["x"]) != 12:
            sys.exit(f"{mode}: {12 - len(out['x'])} particles lost")
        return np.column_stack([out["x"], out["xp"], out["y"], out["yp"]])


    def compare(label, observed, expected):
        """Print one case (last particle, largest difference per column); True when they disagree."""
        bad = not np.allclose(observed, expected, rtol=0, atol=ATOL)
        last = lambda a: "[" + ", ".join(f"{v:.16g}" for v in a[-1]) + "]"
        print(
            f"{label}: observed={last(observed)} expected={last(expected)} "
            f"max|observed-expected|=[{', '.join(f'{v:.4g}' for v in np.abs(observed - expected).max(axis=0))}]"
        )
        return bad


    defect = False
    print("columns: x (m), xp, y (m), yp of the last particle; expected from the explicit-K1 magnet")
    for mode in modes():
        explicit = f"K1={K1!r}"
        pole_tip = f"K1=0,BORE={BORE!r},B={B!r}"
        # The field is identical in both descriptions, so every pole-tip result must equal this one.
        expected = track(mode, explicit, 2)
        # Controls: a request changes neither the explicit-K1 magnet nor a magnet without fringes.
        if compare(
            f"{mode} control, explicit K1 with matrix request",
            track(mode, explicit, 2, "matrix"),
            expected,
        ):
            sys.exit("The request changes an explicit-K1 magnet: the comparison is not valid.")
        off = track(mode, pole_tip, 0)
        if compare(
            f"{mode} control, no fringes, pole-tip with matrix request",
            track(mode, pole_tip, 0, "matrix"),
            off,
        ):
            sys.exit("The request changes a magnet without fringes: the comparison is not valid.")
        if compare(
            f"{mode} control, no fringes, pole-tip vs explicit K1", off, track(mode, explicit, 0)
        ):
            sys.exit(
                "The pole-tip body differs from the explicit-K1 body: the comparison is not valid."
            )
        # Defect: the pole-tip magnet differs from the explicit one until a request has been made.
        defect |= compare(f"{mode} pole-tip, no request", track(mode, pole_tip, 2), expected)
        # Both requests must restore the explicit-K1 track; otherwise "until a request" is not the cause.
        for request in REQUESTS:
            if compare(
                f"{mode} pole-tip, {request} request", track(mode, pole_tip, 2, request), expected
            ):
                sys.exit("The pole-tip request control differs from explicit K1: comparison not valid.")
    print(f"B = {B!r} T at BORE = {BORE!r} m; comparison: atol={ATOL:g}")
    verdict(defect)

    ```

??? example "Reproducer: TRK-03-fse.py"

    [Download TRK-03-fse.py](TRK-03-fse.py)

    ```python
    """TRK-03: Fractional-strength and zero-field controls for KQUAD fringes

    The script tracks twelve particles through a KQUAD with cubic fringes at both ends, specified by an
    explicit K1 so that the pole-tip conversion does not enter. It compares K1 = 5 with FSE = 0.2
    against K1 = 6, and K1 = 5 with FSE = -1 against the drift x + L xp, y + L yp. Controls compare
    the finite-strength pair with both fringes off, and K1 = 0 with the analytic drift.
    """

    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 2000.0  # electron momentum, units of m_e c
    LENGTH = 0.4
    # Twelve particles inside the bore: (x, xp, y, yp) scaled by 0.5 ... 1.
    SCALE = np.linspace(0.5, 1.0, 12)
    BEAM = {
        "x": 0.006 * SCALE,
        "xp": 0.001 * SCALE,
        "y": -0.004 * SCALE,
        "yp": -0.0005 * SCALE,
        "p": np.full(12, P0),
        "particleID": np.arange(1, 13),
    }
    ATOL = 1e-14  # the controls agree to 2e-15


    def track(mode, k1, fse, edges):
        """Exit (x, xp, y, yp) of the twelve particles through a KQUAD with the given K1 and FSE."""
        flags = f"EDGE1_EFFECTS={edges},EDGE2_EFFECTS={edges},EDGE1_LINEAR=0,EDGE2_LINEAR=0"
        lattice = f"E: KQUAD,L={LENGTH!r},N_SLICES=64,K1={k1!r},FSE={fse!r},{flags}\nBL: LINE=(E)\n"
        commands = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0!r}, "
            "output=out.sdds, default_order=2 &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        result = run({"lattice.lte": lattice, "run.ele": commands}, mode, {"beam.sdds": BEAM})
        out = particles(result["out.sdds"])
        if len(out["x"]) != 12:
            sys.exit(f"{mode}: {12 - len(out['x'])} particles lost")
        return np.column_stack([out["x"], out["xp"], out["y"], out["yp"]])


    def drift():
        # Without a field a particle moves on a straight line and keeps its slopes.
        return np.column_stack(
            [
                BEAM["x"] + LENGTH * BEAM["xp"],
                BEAM["xp"],
                BEAM["y"] + LENGTH * BEAM["yp"],
                BEAM["yp"],
            ]
        )


    def compare(label, observed, expected):
        """Print one case (last particle, largest difference per column); True when they disagree."""
        bad = not np.allclose(observed, expected, rtol=0, atol=ATOL)
        last = lambda a: "[" + ", ".join(f"{v:.16g}" for v in a[-1]) + "]"
        print(
            f"{label}: observed={last(observed)} expected={last(expected)} "
            f"max|observed-expected|=[{', '.join(f'{v:.4g}' for v in np.abs(observed - expected).max(axis=0))}]"
        )
        return bad


    defect = False
    print("columns: x (m), xp, y (m), yp of the last particle")
    for mode in modes():
        # Controls: without fringes the two descriptions agree, and K1 = 0 is a drift.
        if compare(
            f"{mode} control, no fringes, K1=5 FSE=0.2 vs K1=6",
            track(mode, 5.0, 0.2, 0),
            track(mode, 6.0, 0.0, 0),
        ):
            sys.exit("The bodies of equivalent descriptions differ: the comparison is not valid.")
        if compare(f"{mode} control, K1=0 vs drift", track(mode, 0.0, 0.0, 2), drift()):
            sys.exit("A zero-gradient magnet is not a drift: the comparison is not valid.")
        # The field of (K1, FSE) = (5, 0.2) is that of (6, 0), with the same normalised fringe profile.
        defect |= compare(
            f"{mode} K1=5 FSE=0.2 vs K1=6 FSE=0", track(mode, 5.0, 0.2, 2), track(mode, 6.0, 0.0, 2)
        )
        # FSE = -1 removes the whole field, fringes included.
        defect |= compare(f"{mode} K1=5 FSE=-1 vs drift", track(mode, 5.0, -1.0, 2), drift())
    print(f"comparison: atol={ATOL:g}")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">stored K1 in pole-tip fringes</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-15</span> | 2026.4.0 (`d177ff5347c7`), source reading, not executed for this claim |
| Found<br><small class="bb-scope">K1 mutation and fringe tracking after a matrix request</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-15</span> | 2026.4.0 (`d177ff5347c7`), source with SDDS 3fa650ee9a1c, CPU, serial |
| Found<br><small class="bb-scope">fractional strength error in the fringe gradient</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-15</span> | 2026.4.0 (`d177ff5347c7`), source reading, not executed for this claim |
| Confirmed<br><small class="bb-scope">pole-tip gradient and optics-request dependence</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-15</span> | 2026.4.0 (`d177ff5347c7`), source with SDDS 3fa650ee9a1c, CPU, serial |
| Confirmed<br><small class="bb-scope">pole-tip gradient and optics-request dependence</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-15</span> | 2026.4.0 (`d177ff5347c7`), source with SDDS 3fa650ee9a1c, CPU, serial |
| Confirmed<br><small class="bb-scope">pole-tip gradient and optics-request dependence</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | high | <span class="bb-nowrap">2026-10-25</span> | master (`75a2e1a1a58b`), source with SDDS a60b9bbed7cc, CPU, serial and 3-rank Pelegant |
| Confirmed<br><small class="bb-scope">pole-tip gradient and optics-request dependence</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | high | <span class="bb-nowrap">2026-10-25</span> | master (`75a2e1a1a58b`), source with SDDS a60b9bbed7cc, CPU, serial and 3-rank Pelegant |
| Confirmed<br><small class="bb-scope">fractional strength error in the fringe gradient</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-15</span> | 2026.4.0 (`d177ff5347c7`), source with SDDS 3fa650ee9a1c, CPU, serial |
| Confirmed<br><small class="bb-scope">fractional strength error in the fringe gradient</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-15</span> | 2026.4.0 (`d177ff5347c7`), source with SDDS 3fa650ee9a1c, CPU, serial |
| Confirmed<br><small class="bb-scope">fractional strength error in the fringe gradient</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | high | <span class="bb-nowrap">2026-10-25</span> | master (`75a2e1a1a58b`), source with SDDS a60b9bbed7cc, CPU, serial and 3-rank Pelegant |
| Confirmed<br><small class="bb-scope">fractional strength error in the fringe gradient</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | high | <span class="bb-nowrap">2026-10-25</span> | master (`75a2e1a1a58b`), source with SDDS a60b9bbed7cc, CPU, serial and 3-rank Pelegant |

