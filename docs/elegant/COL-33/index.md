---
title: "COL-33: SCMULT discards the strength accumulated after a ring's last kick on every turn"
hide:
  - toc
---

# COL-33 — SCMULT discards the strength accumulated after a ring's last kick on every turn

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-04 on Elegant commit [`7514db3`](https://github.com/rtsoliday/elegant/commit/7514db36f764), committed 2026-11-04 |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f) (head build) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Commit | [[gh:https://github.com/rtsoliday/elegant/commit/45a95c8c145c2053b9179a29d076992402cc0b46]], fix, opened by others from this evidence |
| Source | [pass start, do_tracking.c:837–845](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/do_tracking.c#L837-L845)<br>[reset, insertSCeffects.cc:912–919](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/insertSCeffects.cc#L912-L919)<br>[call site, do_tracking.c:3308–3319](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/do_tracking.c#L3308-L3319)<br>[accumulation, insertSCeffects.cc:1065–1084](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/insertSCeffects.cc#L1065-L1084)<br>[kick reset, insertSCeffects.cc:658](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/insertSCeffects.cc#L658)<br>[insertSCMULT, get_beamline.c:2428–2452](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L2428-L2452)<br>[end insertion, get_beamline.c:466–475](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/get_beamline.c#L466-L475)<br>[important notes, elegant.tex:4777–4780](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L4777-L4780)<br>[linear force, elegant.tex:4799–4808](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L4799-L4808) |

When insert_sceffects places its last ring SCMULT before the end of the beamline, for example by name after an interior element, the strength accumulated along the later elements is erased at the start of every pass, so they never contribute. The same ring with the SCMULT last puts the whole circumference into each kick, as the manual's linear kick over the integrating length requires. In a 2.300 m ring whose only SCMULT follows the first 0.9000 m, each kick after the first turn integrates 0.9000 m instead of 2.300 m, 60.87% too weak. The default skip = 0, and a wildcard name with skip ≥ 1 and no exclusion, end the ring with an SCMULT and are unaffected.

Run `python COL-33.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: COL-33.py"

    [Download COL-33.py](COL-33.py)

    ```python
    """COL-33: SCMULT discards the strength accumulated after a ring's last kick on every turn

    When insert_sceffects places its last ring SCMULT before the end of the beamline, for example by
    name after an interior element, the strength accumulated along the later elements is erased at the
    start of every pass, so they never contribute. The same ring with the SCMULT last puts the whole
    circumference into each kick, as the manual's linear kick over the integrating length requires. In
    a 2.300 m ring whose only SCMULT follows the first 0.9000 m, each kick after the first turn
    integrates 0.9000 m instead of 2.300 m, 60.87% too weak. The default skip = 0, and a wildcard name
    with skip ≥ 1 and no exclusion, end the ring with an SCMULT and are unaffected.

    The script tracks four turns of a weak 243-particle bunch with exact second moments (p = 10 mₑc,
    rms sizes 1.5 mm and 0.8 mm) around a 2.3 m ring of two symplectic EMATRIX rotations matched at
    β = 1 m, A (0.9 m) and B (1.4 m), with a linear SCMULT inserted by name after a marker following A
    and optionally a second SCMULT at the end of the beamline. WATCH elements around the interior marker
    and at the ends of the beamline give both kicks on each pass, whose fitted integrating lengths
    against the manual's linear kick are expected to sum to 2.3 m on every turn after the first. The control is the
    same ring started at B, so that the marker's SCMULT is last and every pass integrates the whole ring.
    """

    import itertools
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    # SDDS constants.h, as Elegant uses them.
    C, QE, RE = 299792458.0, 1.60217733e-19, 2.81794092e-15
    P = 10.0  # electron momentum, units of m_e c
    GAMMA = np.hypot(1, P)
    BETA_C = C * P / GAMMA
    # A weak bunch: each kick changes the slopes by ~4e-8 of their spread, so the rms sizes stay
    # constant around the ring to that level and the kick measures the integrating length alone.
    CHARGE = 1e-16  # C
    SX, SY, SZ = 1.5e-3, 0.8e-3, 0.025  # m
    LA, LB = 0.9, 1.4  # m; the ring is 2.3 m
    PASSES = 4
    RTOL = 1e-6  # integrating length; the control deviates by less than 1e-7 (rounding, size drift)

    # Every combination of -sqrt(1.5), 0, +sqrt(1.5) in (x, xp, y, yp, z): exact unit variances, zero
    # means and no correlations, so the bunch has rms sizes SX, SY, SZ and is matched at beta = 1 m.
    _UNIT = np.array(list(itertools.product([-np.sqrt(1.5), 0.0, np.sqrt(1.5)], repeat=5)))
    N = len(_UNIT)
    BEAM = {
        "x": SX * _UNIT[:, 0],
        "xp": SX * _UNIT[:, 1],
        "y": SY * _UNIT[:, 2],
        "yp": SY * _UNIT[:, 3],
        "t": SZ * _UNIT[:, 4] / BETA_C,
        "p": np.full(N, P),
        "particleID": np.arange(1, N + 1),
    }


    def cell(name: str, length: float) -> str:
        """EMATRIX of the given length rotating (x, x') and (y, y') by length/beta, beta = 1 m.

        A phase-space rotation at beta = 1 m, alpha = 0 keeps the matched bunch's second moments, so
        the rms sizes and the beta function are the same at every element end.
        """
        c, s = float(np.cos(length)), float(np.sin(length))
        return (
            f"{name}: EMATRIX,L={length!r},ORDER=1,R11={c!r},R12={s!r},R21={-s!r},R22={c!r},"
            f"R33={c!r},R34={s!r},R43={-s!r},R44={c!r},R55=1,R66=1\n"
        )


    def kicks(mode: str, line: str) -> tuple[list[str], list[str], np.ndarray, list[dict]]:
        """Track the ring BL = (line) with a linear SCMULT inserted after the marker K.

        Returns the element names and types from the Twiss output, the beta functions there (shape
        (n, 2)) and, for each of the first PASSES - 1 full turns, the particles and slope kicks both
        at the marker K and at the end of the beamline.
        """
        lattice = (
            f"Q: CHARGE,TOTAL={CHARGE!r}\n"
            + cell("A", LA)
            + cell("B", LB)
            + 'W0: WATCH,FILENAME="start.sdds",MODE="coordinates"\n'
            + 'W1: WATCH,FILENAME="before.sdds",MODE="coordinates"\n'
            + "K: MARK\n"
            + 'W2: WATCH,FILENAME="after.sdds",MODE="coordinates"\n'
            + 'W3: WATCH,FILENAME="end.sdds",MODE="coordinates"\n'
            + f"BL: LINE=({line})\n"
        )
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            '&insert_sceffects name="K",skip=1,horizontal=1,vertical=1 &end\n'
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P!r},default_order=1,"
            "output=out.sdds &end\n"
            '&twiss_output matched=1,filename="twiss.sdds" &end\n'
            f"&run_control n_steps=1,n_passes={PASSES} &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        result = run(
            {"lattice.lte": lattice, "run.ele": commands},
            mode,
            {"beam.sdds": BEAM},
            outputs=("start.sdds", "before.sdds", "after.sdds", "end.sdds", "twiss.sdds"),
        )
        twiss = result["twiss.sdds"]
        names = [str(n) for n in twiss[0, "ElementName"]]
        types = [str(t) for t in twiss[0, "ElementType"]]
        beta = np.column_stack([np.asarray(twiss[0, "betax"]), np.asarray(twiss[0, "betay"])])
        passes = []
        # An SCMULT at the very end of the line acts between W3 and the next pass's W0.
        for page in range(PASSES - 1):
            before = particles(result["before.sdds"], page)
            after = particles(result["after.sdds"], page)
            if len(before["x"]) != N or len(after["x"]) != N:
                sys.exit(f"{mode} {line}: particles lost")
            kick = np.column_stack([after["xp"] - before["xp"], after["yp"] - before["yp"]])
            end = particles(result["end.sdds"], page)
            start = particles(result["start.sdds"], page + 1)
            end_kick = np.column_stack([start["xp"] - end["xp"], start["yp"] - end["yp"]])
            passes.append({"before": before, "kick": kick, "end": end, "end_kick": end_kick})
        return names, types, beta, passes


    def integrating_length(before: dict, kick: np.ndarray) -> np.ndarray:
        """Least-squares integrating length L of the manual's linear kick, per plane.

        The manual's kick is dx' = K L lambda(z) x/[sigma_x (sigma_x + sigma_y)], and dy' likewise, with
        K = 2 N r_e/(beta^2 gamma^3) and lambda = exp(-z^2/(2 sigma_z^2))/(sqrt(2 pi) sigma_z); the
        sizes are those at the SCMULT, z = beta c t, and coordinates are taken from the centroid.
        SCMULT weights the strength by beta_element/beta_kick, which is 1 here (checked from the Twiss
        output), so L is the plain integrated length.
        """
        k = 2 * CHARGE / QE * RE / (P * P * GAMMA)
        xy = np.column_stack([before["x"], before["y"]])
        xy = xy - xy.mean(axis=0)
        sigma = xy.std(axis=0)
        s = BETA_C * before["t"]
        s = s - s.mean()
        density = np.exp(-0.5 * (s / s.std()) ** 2) / (np.sqrt(2 * np.pi) * s.std())
        unit = k * density[:, None] * xy / (sigma * sigma.sum())  # kick per metre of integration
        return (unit * kick).sum(axis=0) / (unit * unit).sum(axis=0)


    def fmt(values) -> str:
        return "[" + ", ".join(f"{v:.10g}" for v in np.ravel(values)) + "]"


    CASES = (
        # SCMULT after A, followed by B: the last SCMULT is not at the end of the ring. On the first
        # pass the strength starts at the beginning of the beamline, so the kick integrates A only;
        # on every later pass the strength accumulated along B on the preceding turn, which no kick
        # has used, is expected to contribute so the kick integrates B and A, the whole 2.3 m circumference.
        ("SCMULT after A, then B", "Q,W0,A,W1,K,W2,B,W3", False),
        # The same ring started at B: nothing with length follows the SCMULT, so every kick, the first
        # included, integrates B and A.
        ("ring started at B, SCMULT last (control)", "Q,W0,B,A,W1,K,W2,W3", True),
    )

    defect = False
    for mode in modes():
        for label, line, control in CASES:
            names, types, beta, passes = kicks(mode, line)
            scmult = [i for i, t in enumerate(types) if t == "SCMULT"]
            # One SCMULT after K; insert_sceffects may add one at the end of the line for the tail.
            if not scmult or names[scmult[0] - 1] != "K" or scmult[1:] not in ([], [len(names) - 1]):
                sys.exit(f"{mode} {label}: unexpected SCMULT placement, Twiss lists {names}")
            if not np.allclose(beta, 1.0, rtol=0, atol=1e-12):
                sys.exit(f"{mode} {label}: beta functions differ from 1 m")
            for page, data in enumerate(passes):
                inner = integrating_length(data["before"], data["kick"])
                tail = integrating_length(data["end"], data["end_kick"])
                observed = inner + tail  # total integrating length over the turn
                expected = LA + LB
                print(
                    f"{mode} {label}, pass {page}: integrating length (x, y) m at K={fmt(inner)} "
                    f"at the end of the line={fmt(tail)} sum={fmt(observed)} expected={expected:.10g}"
                )
                # Carrying the tail over to the next pass gives LA on pass 0 and LA + LB
                # thereafter; an end-of-line SCMULT gives LA + LB on every pass.
                if page == 0 and not control:
                    if not (
                        np.allclose(observed, LA, rtol=RTOL, atol=0)
                        or np.allclose(observed, expected, rtol=RTOL, atol=0)
                    ):
                        sys.exit(
                            f"{mode} {label}: pass 0 integrating length {observed} is neither "
                            f"{LA} nor {expected}"
                        )
                    ok = True
                else:
                    ok = bool(np.allclose(observed, expected, rtol=RTOL, atol=0))
                if control and not ok:
                    sys.exit(f"{mode} {label}: the control fails")
                defect |= not ok
            if not control:
                last = integrating_length(passes[-1]["before"], passes[-1]["kick"])
                last = last + integrating_length(passes[-1]["end"], passes[-1]["end_kick"])
                print(
                    f"{mode} {label}: steady-turn kicks short by {fmt(1 - last / (LA + LB))} "
                    f"(the 1.4 m after the SCMULT, {LB / (LA + LB):.4%} of the ring)"
                )
    print(f"comparison: integrating length rtol={RTOL:g} against the manual's linear kick")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-04</span> | master (`0355dd6aca12`), source reading, not executed for this claim |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |

