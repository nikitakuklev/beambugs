---
title: "OPT-38: LGBEND I3pos and I3neg omit repeated periods"
hide:
  - toc
---

# OPT-38 — LGBEND I3pos and I3neg omit repeated periods

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-11-28 on Elegant commit [`5643c5b`](https://github.com/rtsoliday/elegant/commit/5643c5b1344e), committed 2026-11-16 |
| Source | [`incrementRadIntegrals`, LGBEND branch, src/twiss.cc:3097–3118](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/twiss.cc#L3097-L3118)<br>[sign bins, src/twiss.cc:3111–3117](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/twiss.cc#L3111-L3117)<br>[CCBEND branch above it, src/twiss.cc:3085–3096](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/twiss.cc#L3085-L3096)<br>[the generic bend branch, src/twiss.cc:3325–3337](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/twiss.cc#L3325-L3337)<br>[`addLgbendRadiationIntegrals`, src/lgbend.c:847–945](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/lgbend.c#L847-L945)<br>[`completeRadiationIntegralComputation`, Sokolov–Ternov block, src/twiss.cc:3387–3401](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/twiss.cc#L3387-L3401)<br>[`I3pos`, `I3neg` and `Peq`, doc/elegant.tex:8122–8140](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/doc/elegant.tex#L8122-L8140)<br>[src/twiss.nl:77](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/twiss.nl#L77)<br>[`MRADINTEGRALS` rescaling, src/twiss.cc:636–644](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/twiss.cc#L636-L644) |

With `twiss_output`, `radiation_integrals=1` and `n_periods` = N > 1, Elegant adds each LGBEND's (multi-segment straight-pole bend) third radiation integral I₃ once, not N times, to `I3pos` and `I3neg`, its parts from positive and negative bend angles, while the I₃ total and other elements' parts are multiplied by N. The equilibrium polarization Peq = (8/(5√3))(I3pos − I3neg)/(I3pos + I3neg) then depends on N whenever another element bends opposite to an LGBEND. For a cell of two 1 m, 0.1 rad LGBENDs and a 0.25 m, −0.01 rad reverse bend at 6000 mₑc, Peq must be 0.9091 for every N; Elegant writes 0.8947 for N = 2 and 0.6689 for N = 20. SBEN main bends, or the cell written out N times, give the correct value.

Run `python OPT-38.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-38.py"

    [Download OPT-38.py](OPT-38.py)

    ```python
    """OPT-38: LGBEND I3pos and I3neg omit repeated periods

    With `twiss_output`, `radiation_integrals=1` and `n_periods` = N > 1, Elegant adds each LGBEND's
    (multi-segment straight-pole bend) third radiation integral I₃ once, not N times, to `I3pos` and
    `I3neg`, its parts from positive and negative bend angles, while the I₃ total and other elements'
    parts are multiplied by N. The equilibrium polarization Peq = (8/(5√3))(I3pos − I3neg)/(I3pos +
    I3neg) then depends on N whenever another element bends opposite to an LGBEND. For a cell of two
    1 m, 0.1 rad LGBENDs and a 0.25 m, −0.01 rad reverse bend at 6000 mₑc, Peq must be 0.9091 for
    every N; Elegant writes 0.8947 for N = 2 and 0.6689 for N = 20. SBEN main bends, or the cell
    written out N times, give the correct value.

    The script runs the cell (two quadrupoles, two main bends and a reverse SBEN, 6000 mₑc) in serial
    Elegant (and with `--mpi` in 3-rank Pelegant), with the main bends as a two-segment uniform-field
    LGBEND whose configuration it writes inline and, as control, as SBEN. One period is checked against
    the closed-form I₃ parts and Peq; with N = 2 and 20 periods I₃ and its parts must be N times larger
    and Peq unchanged. The cell written out N times with one period is the second control.
    """

    import sys

    import numpy as np
    from _elegant import modes, run, verdict

    P_CENTRAL = 6000.0  # m_e c
    BEND_L, BEND_ANGLE = 1.0, 0.1  # two main bends per cell; curvature 0.1 1/m
    REVERSE_L, REVERSE_ANGLE = 0.25, -0.01  # one reverse bend per cell; curvature -0.04 1/m
    P_ST = 8 / (5 * np.sqrt(3))  # Sokolov-Ternov limit, Elegant's PstLimit
    PERIODS = (2, 20)
    RTOL, ATOL = 1e-9, 1e-15  # geometric integrals of uniform-field bends
    NAMES = ("I3", "I3pos", "I3neg", "Peq")


    def lgbend_configuration():
        """LGBEND configuration of a uniform-field 1 m arc of 0.1 rad in two equal segments.

        Built from circular geometry with zero gradients and no fringe terms: each segment spans half
        the chord (longitudinal length) and half the angle; the reference enters at x = 0 with slope
        angle/2 relative to the chord, reaches the sagitta rho (1 - cos(angle/2)) at the shared face,
        which is perpendicular to the reference, and leaves at x = 0. The vertex is where the entry and
        exit tangents meet. OPTIMIZE_FSE=0 keeps the segment strengths as given.
        """
        rho = BEND_L / BEND_ANGLE
        chord = 2 * rho * np.sin(BEND_ANGLE / 2)
        half = BEND_ANGLE / 2
        first = {
            "LONGIT_L": chord / 2, "ANGLE": half, "ENTRY_X": 0, "ENTRY_ANGLE": half,
            "EXIT_X": rho * (1 - np.cos(half)), "EXIT_ANGLE": 0, "K1": 0, "K2": 0, "PREDRIFT": 0,
            "ZEntry": 0, "XEntry": 0, "ZExit": chord, "XExit": 0, "ZVertex": chord / 2,
            "XVertex": chord / 2 * np.tan(half),
        }  # fmt: skip
        second = {
            "LONGIT_L": chord / 2, "ANGLE": half, "EXIT_X": 0, "EXIT_ANGLE": -half, "K1": 0, "K2": 0,
            "POSTDRIFT": 0,
        }  # fmt: skip
        pages = "".join(
            f"{len(page)}\n" + "".join(f"{k} {v:.17g}\n" for k, v in page.items())
            for page in (first, second)
        )
        return (
            "SDDS1\n&column name=ParameterName,type=string &end\n"
            "&column name=ParameterValue,type=double &end\n&data mode=ascii &end\n" + pages
        )


    def lattice(bend, copies):
        element = {
            "LGBEND": 'B: LGBEND,CONFIGURATION="bend.sdds",N_SLICES=32,OPTIMIZE_FSE=0',
            "SBEN": f"B: SBEN,L={BEND_L!r},ANGLE={BEND_ANGLE!r}",
        }[bend]
        return (
            "QF: QUAD,L=0.5,K1=0.6\nQD: QUAD,L=0.5,K1=-0.54\n"
            f"{element}\nRB: SBEN,L={REVERSE_L!r},ANGLE={REVERSE_ANGLE!r}\n"
            f"CELL: LINE=(QF,B,QD,B,RB)\nBL: LINE=({copies}*CELL)\n"
        )


    def values(mode, bend, periods, copies=1):
        commands = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P_CENTRAL!r}, "
            "default_order=2 &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            f"&twiss_output filename=twiss.sdds, radiation_integrals=1, n_periods={periods} &end\n"
            "&bunched_beam n_particles_per_bunch=12 &end\n"
            "&track &end\n"
        )
        files = {"lattice.lte": lattice(bend, copies), "run.ele": commands}
        if bend == "LGBEND":
            files["bend.sdds"] = lgbend_configuration()
        twiss = run(files, mode, outputs=("twiss.sdds",))["twiss.sdds"]
        return np.array([twiss[name][0] for name in NAMES])


    def expected(periods):
        """I3, I3pos, I3neg and Peq of `periods` cells.

        A uniform bend of length L and curvature h contributes L |h|^3 to I3, to I3pos for h > 0 and to
        I3neg for h < 0; N identical cells contribute N times each. Peq = P_ST (I3pos - I3neg)/I3 is a
        ratio of two such sums and does not depend on N.
        """
        i3pos = periods * 2 * BEND_L * abs(BEND_ANGLE / BEND_L) ** 3
        i3neg = periods * REVERSE_L * abs(REVERSE_ANGLE / REVERSE_L) ** 3
        return np.array([i3pos + i3neg, i3pos, i3neg, P_ST * (i3pos - i3neg) / (i3pos + i3neg)])


    def fmt(array):
        return "[" + ", ".join(f"{v:.10g}" for v in array) + "]"


    def compare(label, observed, wanted):
        """Print one case; return True when observed and expected disagree."""
        if not np.all(np.isfinite(observed)):
            sys.exit(f"{label}: nonfinite value, the comparison is not valid.")
        bad = not np.allclose(observed, wanted, rtol=RTOL, atol=ATOL)
        print(f"{label}: observed={fmt(observed)} expected={fmt(wanted)}")
        return bad


    defect = False
    print(f"columns: {', '.join(NAMES)}; I3 parts in 1/m^2")
    for mode in modes():
        for bend in ("SBEN", "LGBEND"):
            # One period (the control for the oracle): the closed-form bend integrals and Peq.
            if compare(f"{mode} {bend} 1 period", values(mode, bend, 1), expected(1)):
                sys.exit(f"The one-period {bend} values disagree with the closed form: not valid.")
            for periods in PERIODS:
                # Control: the cell written out N times with one period adds every part.
                explicit = values(mode, bend, 1, copies=periods)
                if compare(f"{mode} {bend} cell written {periods} times", explicit, expected(periods)):
                    sys.exit(f"The explicit {bend} line does not add: comparison not valid.")
                bad = compare(
                    f"{mode} {bend} {periods} periods", values(mode, bend, periods), expected(periods)
                )
                if bend == "SBEN" and bad:
                    sys.exit("The SBEN control does not scale with n_periods: comparison not valid.")
                defect |= bad
    print(f"comparison: rtol={RTOL:g}, atol={ATOL:g}; Peq limit 8/(5 sqrt 3) = {P_ST:.10g}")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`0355dd6aca12`), source reading, not executed for this claim |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-05</span> | master (`0355dd6aca12`), source reading, not executed for this claim |
| Confirmed<br><small class="bb-scope">I3pos omission executed in an all-positive LGBEND cell</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial and 3-rank Pelegant |
| Confirmed<br><small class="bb-scope">Peq consequence with a reverse bend</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial and 3-rank Pelegant |

