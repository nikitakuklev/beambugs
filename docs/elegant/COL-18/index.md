---
title: "COL-18: SCMULT size-filter history is shared between bunches"
hide:
  - toc
---

# COL-18 — SCMULT size-filter history is shared between bunches

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-29 on Elegant commit [`75a2e1a`](https://github.com/rtsoliday/elegant/commit/75a2e1a1a58b), committed 2026-10-24 |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f) (head build) |
| Commit | [[gh:https://github.com/rtsoliday/elegant/commit/5a44799b9223836c2bc052bbcbe1f11aeeab26ab]], fix, opened by others from this evidence<br>[[gh:https://github.com/rtsoliday/elegant/commit/9c212b90f7d4c942cc79a357ef5e16c7b0603902]], fix, opened by others from this evidence |
| Source | [bunch loop, insertSCeffects.cc:317–324](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/insertSCeffects.cc#L317-L324)<br>[lastSigma, track.h:3493](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track.h#L3493)<br>[averaging_factor, elegant.tex:4506–4517](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/doc/elegant.tex#L4506-L4517) |

Nonlinear SCMULT bunch-train tracking with size-averaging factor 0 < f < 1 uses one shared size history per element: after the first turn, each bunch filters against history last updated by another bunch instead of its own previous turn. In this independent-bunch model, a bunch's kick does not depend on other bunches; an isolated bunch checked against an independent Gaussian-field integral supplies the control. At momentum 17 mₑc, charge 0.2000 pC per bunch and f = 0.4000, making a second bunch 2.500 times wider changes the first bunch's second-turn horizontal slope kick on its first particle from 2.510×10⁻⁹ to 4.532×10⁻⁹; making it 2.500 times longer changes it to 2.733×10⁻⁹.

Run `python COL-18.py` with [_elegant.py](../helpers/_elegant.py), [_scmult_ring.py](../helpers/_scmult_ring.py) and [_scring.py](../helpers/_scring.py) in the same directory.

??? example "Reproducer: COL-18.py"

    [Download COL-18.py](COL-18.py)

    ```python
    """COL-18: SCMULT size-filter history is shared between bunches

    Nonlinear SCMULT bunch-train tracking with size-averaging factor 0 < f < 1 uses one shared size
    history per element: after the first turn, each bunch filters against history last updated by
    another bunch instead of its own previous turn. In this independent-bunch model, a bunch's kick
    does not depend on other bunches; an isolated bunch checked against an independent Gaussian-field
    integral supplies the control. At momentum 17 mₑc, charge 0.2000 pC per bunch and f = 0.4000, making
    a second bunch 2.500 times wider changes the first bunch's second-turn horizontal slope kick on its
    first particle from 2.510×10⁻⁹ to 4.532×10⁻⁹; making it 2.500 times longer changes it to
    2.733×10⁻⁹.

    The script tracks two turns of a four-sector ring with SCMULT, first one matched bunch alone and
    then the same bunch followed by a second bunch that is wider or longer, and reads the first bunch's
    slope kick on the second turn. It compares that kick with the isolated bunch's kick, checks the
    isolated kick against a Poisson-integral Gaussian-field oracle that accepts either strength
    normalization (measured or filtered sizes at the kick), and checks any deviation against the same
    oracle filtering against the other bunch's size. Controls are f = 1.000, which bypasses filtering,
    and an identical second bunch. A reversed bunch order is also run.
    """

    import sys

    import numpy as np
    from _elegant import modes, verdict
    from _scmult_ring import BETA, QE, RE, STRAIGHT, C, P, fmt, optics, rms, track, train
    from _scring import poisson_field

    TIMES = np.array([-3, -2, -1, 1, 2, 3]) * 17e-12  # s, arrival times within a bunch
    CHARGE = 2e-13  # C per bunch
    N = 96  # particles per bunch: 16 transverse phase combinations at 6 arrival times
    ATOL = 5e-18  # slope; the controls agree exactly
    RTOL_ORACLE, ATOL_ORACLE = 5e-7, 2e-16  # native Gaussian-force kernel accuracy


    def oracle(entrance, exit_, sigma_hat, rescale):
        """Slope kick (xp, yp) of every particle of one bunch, with filtered sizes `sigma_hat`.

        SCMULT's nonlinear kick is dx' = K lambda(z) (D/beta_kick) sigma_x (sigma_x + sigma_y) F_x(x, y),
        with F the Gaussian transverse field of rms sizes sigma_hat (normalized to x/[sx (sx + sy)]
        near the axis; here the Poisson integral, independent of Elegant's error-function kernel),
        K lambda = sqrt(2/pi) r_e N_e/(p^2 gamma sz) exp(-z^2/(2 sz^2)), N_e = Q/e, and D the
        trapezoid of beta/[sigma_x (sigma_x + sigma_y)] over the drift from the true (unfiltered)
        entrance and exit moments. When `rescale` is True, D is rescaled from the measured to the
        filtered sizes at the kick. The matched beta is the same at both ends of the full straight.
        """
        before, after = rms(entrance)[:2], rms(exit_)[:2]
        beta0, _, beta1 = optics(STRAIGHT)
        weight = STRAIGHT / 2 * (beta0 / (before * before.sum()) + beta1 / (after * after.sum()))
        if rescale:
            # Strength rescaled from the measured to the filtered sizes at the kick.
            weight = weight * (after * after.sum()) / (sigma_hat[:2] * sigma_hat[:2].sum())
        sx, sy, sz = sigma_hat
        xy = np.column_stack([exit_["x"], exit_["y"]])
        centered = xy - xy.mean(axis=0)
        field = poisson_field(centered[:, 0], centered[:, 1], sx, sy)
        z = BETA * C * (exit_["t"] - exit_["t"].mean())
        strength = np.sqrt(2 / np.pi) * RE * (CHARGE / QE) / (P**2 * np.hypot(P, 1))
        line = strength / sz * np.exp(-(z**2) / (2 * sz**2))
        return line[:, None] * weight / beta1 * np.array([sx, sy]) * (sx + sy) * field


    def detect_rescale(expected, entrance, exit_, sigma_hat, label):
        """Identify which strength normalization (rescaled or unrescaled) matches the isolated kick."""
        rescale = next(
            (
                flag
                for flag in (True, False)
                if np.allclose(
                    expected,
                    oracle(entrance, exit_, sigma_hat, flag),
                    rtol=RTOL_ORACLE,
                    atol=ATOL_ORACLE,
                )
            ),
            None,
        )
        if rescale is None:
            sys.exit(f"{label}: the isolated kick disagrees with the field oracle")
        return rescale


    def second_turn_kick(entrance, exit_, rows):
        """Slope change (xp, yp) of the particles `rows` during the second turn's SCMULT kick."""
        return np.column_stack([exit_[1][key][rows] - entrance[1][key][rows] for key in ("xp", "yp")])


    def pages(page, rows):
        return {key: value[rows] for key, value in page.items()}


    defect = False
    first, other = slice(0, N), slice(N, 2 * N)
    for mode in modes():
        for factor in (0.4, 0.7, 1.0):
            single = train(((1, 1),), TIMES, matched=True)
            s_in, s_out = track(mode, single, 1, charge=CHARGE, passes=2, nonlinear=1, factor=factor)
            expected = second_turn_kick(s_in, s_out, slice(None))
            # Filtered size for the isolated bunch: its own size on this turn and on the last turn.
            own = factor * rms(s_out[1]) + (1 - factor) * rms(s_out[0])
            rescale = detect_rescale(expected, s_in[1], s_out[1], own, f"{mode} f={factor}")
            print(f"{mode} f={factor}: isolated kick matches the oracle, strength rescaled={rescale}")
            for label, specs in (
                ("identical second bunch", ((1, 1), (1, 1))),
                ("second bunch 2.5 times wider", ((1, 1), (2.5, 1))),
                ("second bunch 2.5 times longer", ((1, 1), (1, 2.5))),
            ):
                columns = train(specs, TIMES, matched=True)
                e_in, e_out = track(
                    mode, columns, 2, charge=CHARGE, passes=2, nonlinear=1, factor=factor
                )
                # Neither bunch can affect the other's coordinates before the second-turn kick.
                for key in ("x", "xp", "y", "yp"):
                    if not np.allclose(e_in[1][key][first], s_in[1][key], rtol=0, atol=2e-17):
                        sys.exit(f"{mode} f={factor} {label}: the first bunch's entrance changed")
                observed = second_turn_kick(e_in, e_out, first)
                # The shared history holds the second bunch's size from the last turn.
                shared = factor * rms(e_out[1], first) + (1 - factor) * rms(e_out[0], other)
                shared_oracle = oracle(pages(e_in[1], first), pages(e_out[1], first), shared, rescale)
                bad = not np.allclose(observed, expected, rtol=0, atol=ATOL)
                # The shared-history oracle diagnoses a deviation from the isolated kick; a bunch
                # that matches the isolated kick is accepted (a corrected own-history filter).
                if bad and not np.allclose(observed, shared_oracle, rtol=RTOL_ORACLE, atol=ATOL_ORACLE):
                    sys.exit(f"{mode} f={factor} {label}: shared-history prediction fails")
                print(
                    f"{mode} f={factor} {label}: observed={fmt(observed[0])} expected={fmt(expected[0])} "
                    f"shared-history prediction={fmt(shared_oracle[0])} "
                    f"max difference={np.max(np.abs(observed - expected)):.6g}"
                )
                if factor == 1.0 or specs[1] == (1, 1):
                    if bad:
                        sys.exit(f"{mode} f={factor} {label}: control differs from the isolated bunch")
                else:
                    defect |= bad
        # Reversed bunch order: the wide bunch has the first IDs and the unit bunch the last.
        factor = 0.4
        single = train(((1, 1),), TIMES, matched=True)
        s_in, s_out = track(mode, single, 1, charge=CHARGE, passes=2, nonlinear=1, factor=factor)
        expected = second_turn_kick(s_in, s_out, slice(None))
        own = factor * rms(s_out[1]) + (1 - factor) * rms(s_out[0])
        rescale = detect_rescale(expected, s_in[1], s_out[1], own, f"{mode} reversed order")
        columns = train(((2.5, 1), (1, 1)), TIMES, matched=True, reverse=True)
        e_in, e_out = track(mode, columns, 2, charge=CHARGE, passes=2, nonlinear=1, factor=factor)
        # Verify the unit bunch's incoming coordinates equal the isolated run's before the kick.
        for key in ("x", "xp", "y", "yp"):
            if not np.allclose(e_in[1][key][other], s_in[1][key], rtol=0, atol=2e-17):
                sys.exit(f"{mode} reversed order: the unit bunch's entrance changed")
        observed = second_turn_kick(e_in, e_out, other)
        # The first-ID bunch reads the last turn's last bunch; the last-ID bunch then reads that
        # bunch's filtered size.
        wide = factor * rms(e_out[1], first) + (1 - factor) * rms(e_out[0], other)
        shared = factor * rms(e_out[1], other) + (1 - factor) * wide
        shared_oracle = oracle(pages(e_in[1], other), pages(e_out[1], other), shared, rescale)
        bad = not np.allclose(observed, expected, rtol=0, atol=ATOL)
        if bad and not np.allclose(observed, shared_oracle, rtol=RTOL_ORACLE, atol=ATOL_ORACLE):
            sys.exit(f"{mode} reversed order: shared-history prediction fails")
        print(
            f"{mode} f={factor} reversed bunch order, 2.5 times wider first bunch: "
            f"observed={fmt(observed[0])} expected={fmt(expected[0])} "
            f"shared-history prediction={fmt(shared_oracle[0])} "
            f"max difference={np.max(np.abs(observed - expected)):.6g}"
        )
        defect |= bad
    print(f"comparison: atol={ATOL:g} against the isolated bunch; field oracle rtol={RTOL_ORACLE:g}")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-29</span> | master (`75a2e1a1a58b`), source with SDDS a60b9bbed7cc, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-29</span> | master (`75a2e1a1a58b`), source with SDDS a60b9bbed7cc, CPU, serial and 3-rank Pelegant |

