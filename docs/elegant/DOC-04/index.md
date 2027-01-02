---
title: "DOC-04: SCMULT manual prints the averaging filter with the current turn in its history term"
hide:
  - toc
---

# DOC-04 — SCMULT manual prints the averaging filter with the current turn in its history term

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P4 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-03 on Elegant commit [`0355dd6`](https://github.com/rtsoliday/elegant/commit/0355dd6aca12), committed 2026-11-03 |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f) (head build) |
| Commit | [[gh:https://github.com/rtsoliday/elegant/commit/0f1fa7800fd08de3a82406569015fcc79ee2a978]], fix, opened by others from this evidence |
| Source | [averaging_factor, elegant.tex:4506–4517](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/doc/elegant.tex#L4506-L4517)<br>[setup, insertSCeffects.cc:191–194](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/insertSCeffects.cc#L191-L194)<br>[filter, insertSCeffects.cc:317–324](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/insertSCeffects.cc#L317-L324)<br>[SCMULT storage, track.h:3454–3459](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/track.h#L3454-L3459) |

The manual's nonlinear SCMULT averaging equation reads σ̂ᵢ = fσᵢ + (1−f)σ̂ᵢ, with f = `averaging_factor`, σᵢ the actual and σ̂ᵢ the filtered rms beam size on turn i. For every allowed f > 0 this reduces to σ̂ᵢ = σᵢ, no filtering, whereas the text and the sizes shaping Elegant's field follow the preceding-turn recurrence σ̂ᵢ = fσᵢ + (1−f)σ̂ᵢ₋₁. For a 5.000 pC bunch with kick-point horizontal rms size 0.9000 mm on turn 1 and 0.9375 mm on turn 2, f = 0.2000 gives σ̂ = 0.9075 mm, 3.201% below the printed equation. In that run, the first particle's second-turn slope kicks differ from the printed equation's by −3.085% horizontally and −2.504% vertically.

Run `python DOC-04.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: DOC-04.py"

    [Download DOC-04.py](DOC-04.py)

    ```python
    """DOC-04: SCMULT manual prints the averaging filter with the current turn in its history term

    The manual's nonlinear SCMULT averaging equation reads σ̂ᵢ = fσᵢ + (1−f)σ̂ᵢ, with f =
    `averaging_factor`, σᵢ the actual and σ̂ᵢ the filtered rms beam size on turn i. For every allowed f
    > 0 this reduces to σ̂ᵢ = σᵢ, no filtering, whereas the text and the sizes shaping Elegant's field
    follow the preceding-turn recurrence σ̂ᵢ = fσᵢ + (1−f)σ̂ᵢ₋₁. For a 5.000 pC bunch with kick-point
    horizontal rms size 0.9000 mm on turn 1 and 0.9375 mm on turn 2, f = 0.2000 gives σ̂ = 0.9075 mm,
    3.201% below the printed equation. In that run, the first particle's second-turn slope kicks differ
    from the printed equation's by −3.085% horizontally and −2.504% vertically.

    Setup: `ELEGANT_SOURCE` set to a clone of rtsoliday/elegant; the script reads the manual's LaTeX
    source from it.

    The script reads the averaging_factor recurrence from the checkout's `doc/elegant.tex` and tracks a
    48-particle bunch for two turns around a closed four-sector ring with a nonlinear SCMULT, for
    averaging factors f = 1, 0.6 and 0.2. Because the first turn is not filtered, the f = 1 run gives
    the unfiltered kick on the same second-turn incoming particles. Using an independent real
    Poisson-integral field model that accepts either strength normalization (present or filtered sizes
    at the kick), the script requires the native kicks to identify one recurrence and flags a defect
    when they disagree with the equation printed in the manual.
    """

    import itertools
    import os
    import re
    import sys
    from pathlib import Path

    import numpy as np
    from _elegant import modes, particles, run, verdict
    from scipy.integrate import quad

    C = 299792458.0  # SDDS constants.h
    P = 23.0  # electron momentum, units of m_e c
    SX, SY = 0.9e-3, 1.6e-3  # m
    # A cold bunch: every combination of x = +-SX, y = +-SY and 12 arrival times, zero slopes.
    X, Y, T = np.array(list(itertools.product([-SX, SX], [-SY, SY], np.arange(-11, 12, 2) * 5e-12))).T
    N = len(X)
    STRAIGHT, BEND_LENGTH = 1.0, 1.2  # m
    H = np.pi / (2 * BEND_LENGTH)  # curvature of a 90-degree sector bend
    CHARGES = (5e-12, 10e-12)  # C
    FACTORS = (0.6, 0.2)
    EQUATION_ATOL = 2e-18  # the second-turn incoming particles must agree between factors
    RTOL, ATOL = 2e-9, 2e-18  # prediction by the Poisson integral (native erf agrees to 1.4e-9)


    def turns(mode, factor, charge):
        """Coordinates (x, xp, y, yp, t, p) before and after SCMULT on each of two turns.

        Returns two arrays of shape (2, N, 6), ordered by particle ID.
        """
        lattice = (
            f"Q: CHARGE,TOTAL={charge!r}\n"
            f"DS: DRIF,L={STRAIGHT!r}\n"
            'W1: WATCH,FILENAME="before.sdds",MODE="coordinates"\n'
            "K: MARK\n"
            'W2: WATCH,FILENAME="after.sdds",MODE="coordinates"\n'
            f"DA: DRIF,L={STRAIGHT!r}\n"
            f"B: SBEND,L={BEND_LENGTH!r},ANGLE={np.pi / 2!r},K1={-(H**2) / 2!r}\n"
            "BL: LINE=(Q,DS,W1,K,W2,B,DA,B,DA,B,DA,B)\n"
        )
        # insert_sceffects places an SCMULT after the mark K.
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            '&insert_sceffects name="K",skip=1,horizontal=1,vertical=1,nonlinear=1,'
            f"averaging_factor={factor!r} &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P!r},default_order=1,"
            "output=out.sdds &end\n"
            "&run_control n_steps=1,n_passes=2 &end\n"
            "&twiss_output matched=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        beam = {"x": X, "y": Y, "t": T, "p": np.full(N, P), "particleID": np.arange(1, N + 1)}
        result = run(
            {"lattice.lte": lattice, "run.ele": commands},
            mode,
            {"beam.sdds": beam},
            outputs=("before.sdds", "after.sdds"),
        )
        names = ("x", "xp", "y", "yp", "t", "p")
        stacks = []
        for name in ("before.sdds", "after.sdds"):
            if result[name].n_pages != 2:
                sys.exit(f"{mode}: particles lost before the second turn")
            pages = [particles(result[name], page) for page in (0, 1)]
            if any(not np.array_equal(p["particleID"], np.arange(1, N + 1)) for p in pages):
                sys.exit(f"{mode}: particles lost")
            stacks.append(np.stack([np.column_stack([p[n] for n in names]) for p in pages]))
        return stacks[0], stacks[1]


    def sizes(rows):
        """Rms sizes (x, y, s) of a bunch, with s = beta c t the longitudinal coordinate."""
        s = C * rows[:, 4] * rows[:, 5] / np.hypot(1, rows[:, 5])
        return np.array([rows[:, 0].std(), rows[:, 2].std(), s.std()])


    def field_shape(rows, sigma):
        """Transverse field of the bunch at each particle, times the optical weight and density.

        The elliptical Gaussian field is evaluated by the real integral
          Gx = x/2 int_0^inf exp(-x^2/(2(sx^2+u)) - y^2/(2(sy^2+u)))/((sx^2+u)^(3/2) (sy^2+u)^(1/2)) du,
        and Gy likewise, whose central gradient is 1/[sx (sx + sy)]. Multiplying by sx (sx + sy) gives
        the correction to the accumulated linear optical strength, and the Gaussian longitudinal
        density exp(-s^2/(2 ss^2))/ss completes the shape. Rescaling u by max(sigma)^2 keeps the
        quadrature well conditioned. SCMULT accumulates the strength from the unfiltered sizes, which
        are the same for every f here, so it cancels in the ratio of two shapes and only the sizes enter.
        """
        s = C * rows[:, 4] * rows[:, 5] / np.hypot(1, rows[:, 5])
        coordinates = np.column_stack([rows[:, 0], rows[:, 2], s])
        centered = coordinates - coordinates.mean(axis=0)
        sx, sy, ss = sigma
        scale = max(sx, sy) ** 2
        a, b = sx * sx / scale, sy * sy / scale
        shape = np.empty((len(rows), 2))
        for i, (x, y, z) in enumerate(centered):

            def integrand(v, plane, x=x, y=y):
                ax, by = a + v, b + v
                return np.exp(-0.5 * (x * x / (scale * ax) + y * y / (scale * by))) / (
                    np.sqrt(ax * by) * (ax if plane == 0 else by)
                )

            gx = x / (2 * scale) * quad(integrand, 0, np.inf, args=(0,), epsabs=2e-13, epsrel=2e-13)[0]
            gy = y / (2 * scale) * quad(integrand, 0, np.inf, args=(1,), epsabs=2e-13, epsrel=2e-13)[0]
            density = np.exp(-0.5 * (z / ss) ** 2) / ss
            shape[i] = [gx * sx * (sx + sy) * density, gy * sy * (sx + sy) * density]
        return shape


    def fmt(values):
        return "[" + ", ".join(f"{v:.16g}" for v in np.ravel(values)) + "]"


    def printed_history_index():
        """Subscript of the history term in the manual's averaging_factor equation: "i" or "i-1"."""
        source = os.environ.get("ELEGANT_SOURCE")
        if not source:
            sys.exit("ELEGANT_SOURCE must name the Elegant source checkout.")
        text = (Path(source) / "doc" / "elegant.tex").read_text(errors="replace")
        found = re.findall(
            r"\\hat\{\\sigma\}_i\s*=\s*f\s*\\sigma_i\s*\+\s*\(1-f\)\s*\\hat\{\\sigma\}_(\{i-1\}|i)",
            text,
        )
        if len(found) != 1:
            sys.exit(f"expected one averaging_factor recurrence in the manual, found {len(found)}")
        return found[0].strip("{}")


    def normalization(sigma):
        """sigma_i (sigma_x + sigma_y) per plane: the sizes in the strength factor of the kick."""
        return sigma[:2] * sigma[:2].sum()


    INDEX = printed_history_index()
    print(f"manual: sigma_hat_i = f sigma_i + (1-f) sigma_hat_({INDEX})")
    defect = False
    for mode in modes():
        for charge in CHARGES:
            before1, after1 = turns(mode, 1.0, charge)
            # f = 1 uses the present sizes, so this is the unfiltered kick on the same particles.
            unfiltered = after1[1, :, [1, 3]].T - before1[1, :, [1, 3]].T
            size0, size1 = sizes(before1[0]), sizes(before1[1])
            raw_shape = field_shape(before1[1], size1)

            def predictions(sigma, rows=before1[1], kick=unfiltered, raw=raw_shape, now=size1):
                """Kicks with field sizes sigma: strength from the present sizes, or rescaled to sigma.

                Which sizes the strength uses is a separate question (releases differ); only the
                sizes that enter the kick decide which recurrence Elegant follows.
                """
                shape = kick * field_shape(rows, sigma) / raw
                return shape, shape * normalization(now) / normalization(sigma)

            for factor in FACTORS:
                before, after = turns(mode, factor, charge)
                label = f"{mode} {charge * 1e12:g} pC f={factor}"
                if (
                    np.max(np.abs(before - before1)) > EQUATION_ATOL
                    or np.max(np.abs(after[0] - after1[0])) > EQUATION_ATOL
                ):
                    sys.exit(f"{label}: f changes the first turn; the f = 1 kick is not the control")
                observed = after[1, :, [1, 3]].T - before[1, :, [1, 3]].T
                history = factor * size1 + (1 - factor) * size0
                # sigma_hat_i on both sides solves to sigma_hat_i = sigma_i for every f > 0.
                equation = size1 if INDEX == "i" else history
                fits = {
                    name: [bool(np.allclose(observed, p, rtol=RTOL, atol=ATOL)) for p in predictions(v)]
                    for name, v in (("present-turn", size1), ("preceding-turn", history))
                }
                if any(fits["present-turn"]) == any(fits["preceding-turn"]):
                    sys.exit(f"{label}: the kicks do not identify one recurrence: {fits}")
                native = next(name for name, ok in fits.items() if any(ok))
                strength_sizes = "present" if fits[native][0] else "filtered"
                expected = predictions(equation)[fits[native].index(True)]
                matches = any(
                    np.allclose(observed, p, rtol=RTOL, atol=ATOL) for p in predictions(equation)
                )
                print(
                    f"{label}, second turn, particle 1: observed={fmt(observed[0])} "
                    f"printed-equation expected={fmt(expected[0])}; Elegant follows the {native} "
                    f"recurrence, strength from the {strength_sizes} sizes"
                )
                print(
                    f"{label}: sizes (x, y) at SCMULT, mm: printed equation={fmt(equation[:2] * 1e3)} "
                    f"preceding-turn={fmt(history[:2] * 1e3)}"
                )
                defect |= not matches
    print(f"comparison: rtol={RTOL:g}, atol={ATOL:g} against the printed equation's kick")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-29</span> | master (`75a2e1a1a58b`), source reading, not executed for this claim |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-03</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, serial and 3-rank Pelegant |

