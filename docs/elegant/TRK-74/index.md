---
title: "TRK-74: CWIGGLER and GFWIGGLER leave particles displaced by DX, DY and DZ at their exit"
hide:
  - toc
---

# TRK-74 — CWIGGLER and GFWIGGLER leave particles displaced by DX, DY and DZ at their exit

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-28 on Elegant commit [`5643c5b`](https://github.com/rtsoliday/elegant/commit/5643c5b1344e), committed 2026-11-16 |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f) (head build) |
| Commit | [[gh:https://github.com/rtsoliday/elegant/commit/73165ed3cb6fedda43a074c528f14bf47b559d7f]], fix, opened by others from this evidence |
| Source | [src/GWigSymplecticPass.c:473–482](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/GWigSymplecticPass.c#L473-L482)<br>[src/GWigSymplecticPass.c:587–593](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/GWigSymplecticPass.c#L587-L593)<br>[src/track_data.c:182](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L182)<br>[src/do_tracking.c:3036–3049](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/do_tracking.c#L3036-L3049)<br>[src/apple.c:35–44](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/apple.c#L35-L44)<br>[src/apple.c:133–139](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/apple.c#L133-L139)<br>[src/do_tracking.c:4098–4108](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/do_tracking.c#L4098-L4108)<br>[src/do_tracking.c:4109–4117](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/do_tracking.c#L4109-L4117)<br>[doc/elegant.tex:7712–7713](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7712-L7713)<br>[src/track_data.c:59](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L59)<br>[src/track_data.c:2860–2862](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2860-L2862)<br>[src/track_data.c:2897–2899](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2897-L2899) |

A CWIGGLER or GFWIGGLER with nonzero DX, DY or DZ moves particles into the displaced magnet's frame at its entrance but never back at its exit: the exit transformation applies only to a particle with ID 0, which no beam contains. Every particle therefore leaves displaced by −DX and −DY, and DZ adds its path to the arrival time. An on-axis 3.000 GeV/c electron through a 2.000 m, 1.200 T CWIGGLER displaced by DX = 0.2500 mm, DY = −0.1500 mm and DZ = 2.000 mm exits 250.0 µm off horizontally, 150.0 µm off vertically and 6.671 ps late. The undisplaced magnet, entered and left through straight-line geometry, gives the correct exit; a field-free wiggler retains the same offset.

Run `python TRK-74.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-74.py"

    [Download TRK-74.py](TRK-74.py)

    ```python
    """TRK-74: CWIGGLER and GFWIGGLER leave particles displaced by DX, DY and DZ at their exit

    A CWIGGLER or GFWIGGLER with nonzero DX, DY or DZ moves particles into the displaced magnet's frame at its entrance but never back at its exit: the exit transformation applies only to a particle with ID 0, which no beam contains. Every particle therefore leaves displaced by −DX and −DY, and DZ adds its path to the arrival time. An on-axis 3.000 GeV/c electron through a 2.000 m, 1.200 T CWIGGLER displaced by DX = 0.2500 mm, DY = −0.1500 mm and DZ = 2.000 mm exits 250.0 µm off horizontally, 150.0 µm off vertically and 6.671 ps late. The undisplaced magnet, entered and left through straight-line geometry, gives the correct exit; a field-free wiggler retains the same offset.

    The script tracks fixed electrons at p = 5871 mₑc through one CWIGGLER or GFWIGGLER with
    radiation off. With the field off, a straight ray gives the expected exit exactly. With the
    field on, the same element without offsets tracks the rays launched at their coordinates in the
    displaced magnet frame, and straight-line projection between parallel planes brings its output
    back to the nominal frame; an aligned element between two all-particle MALIGN elements checks
    that expectation. The script compares each displaced element's exit against that projected
    expectation and, when discrepant, checks whether it matches the aligned element's raw magnet-frame
    output.
    """

    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    C = 299792458.0
    P0 = 5871.0  # electron momentum in units of m_e c (3.000 GeV/c)
    COLUMNS = ("x", "xp", "y", "yp", "t", "p")
    # Fixed rays (x, xp, y, yp, t, p); particle IDs 1..4 in this order.
    RAYS = np.array(
        [
            [0.0, 0.0, 0.0, 0.0, 0.0, P0],
            [3.0e-4, 1.2e-4, -2.0e-4, -8.0e-5, 4.0e-13, P0],
            [-1.5e-4, -5.0e-5, 2.5e-4, 1.0e-4, -3.0e-13, P0 * 1.002],
            [5.0e-5, 2.0e-4, 1.0e-4, -1.5e-4, 0.0, P0 * 0.998],
        ]
    )
    # Zero-slope rays for the field-free case.
    STRAIGHT = np.array(
        [
            [0.0, 0.0, 0.0, 0.0, 0.0, P0],
            [4.0e-4, 0.0, -3.0e-4, 0.0, 2.0e-13, P0],
        ]
    )
    OFFSETS = (2.5e-4, -1.5e-4, 2.0e-3)  # DX, DY, DZ in m
    TOL = np.array([1e-13, 1e-13, 1e-13, 1e-13, 1e-19, 1e-9])  # m, rad, m, rad, s, m_e c
    CWIGGLER = (
        "CWIGGLER,L=2.0,PERIODS=20,SINUSOIDAL=1,STEPS_PER_PERIOD=32,INTEGRATION_ORDER=4,"
        "SYNCH_RAD=0,ISR=0"
    )
    GFWIGGLER = (
        "GFWIGGLER,L=1.6,PERIODS=32,B_MAX=0.6,GAP0=0.02,X0=0.015,STEP=1,END_POLE=1,"
        'INPUT_FILE="harmonics.sdds",SYNCH_RAD=0,ISR=0'
    )
    # One horizontal-wiggler harmonic: By = -B0 cos(kz z) cosh(ky y), kx = 0, ky = kz.
    HARMONICS = """SDDS1
    &column name=Cmn, type=double &end
    &column name=KxOverKw, type=double &end
    &column name=KyOverKw, type=double &end
    &column name=KzOverKw, type=double &end
    &column name=Phase, type=double, units=rad &end
    &column name=xHarm, type=long &end
    &column name=zHarm, type=long &end
    &data mode=ascii &end
    1
    1 0 1 1 0 0 1
    """


    def speed(p):
        """Particle speed beta*c for momentum p in units of m c."""
        return C * p / np.sqrt(1 + p**2)


    def plane_shift(rays, dx, dy, dz):
        """Translate (x, y) by (dx, dy) and carry each straight ray to a plane dz further on.

        A ray of slopes (x', y') reaches a plane a signed distance dz downstream at
        (x + dz x', y + dz y') after the path dz sqrt(1 + x'^2 + y'^2), which adds that path
        divided by its speed to the arrival time; slopes and momentum are unchanged.
        """
        out = np.array(rays, dtype=float)
        out[:, 0] += dx + dz * out[:, 1]
        out[:, 2] += dy + dz * out[:, 3]
        out[:, 4] += dz * np.sqrt(1 + out[:, 1] ** 2 + out[:, 3] ** 2) / speed(out[:, 5])
        return out


    def track(mode, lattice, rays):
        """Exit coordinates (rows by particle ID) of the fixed rays through line BL of `lattice`."""
        ids = np.arange(1, len(rays) + 1)
        beam = {name: rays[:, i] for i, name in enumerate(COLUMNS)}
        beam["particleID"] = ids
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},output=out.sdds &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        result = run(
            {"lattice.lte": lattice, "run.ele": commands, "harmonics.sdds": HARMONICS},
            mode,
            {"beam.sdds": beam},
        )
        out = particles(result["out.sdds"])
        if not np.array_equal(out["particleID"], ids):
            sys.exit(f"{mode}: particles were lost")
        return np.column_stack([out[name] for name in COLUMNS])


    def agrees(a, b):
        return bool(np.all(np.abs(a - b) <= TOL))


    def spot(ray):
        """(x, y) in um and t in ps of one ray."""
        return f"({ray[0] * 1e6:+.6f} um, {ray[2] * 1e6:+.6f} um, {ray[4] * 1e12:+.6f} ps)"


    def line(mode, label, observed, expected, derivation):
        """Print the on-axis particle (ID 1) and the largest error over all particles."""
        err = observed - expected
        print(
            f"{mode} {label}: on-axis ID 1 (x, y, t) observed={spot(observed[0])} "
            f"expected={spot(expected[0])} error={spot(err[0])}; max |x, y, t error| over IDs "
            f"1-{len(observed)}=({np.max(np.abs(err[:, 0])) * 1e6:.6f} um, "
            f"{np.max(np.abs(err[:, 2])) * 1e6:.6f} um, {np.max(np.abs(err[:, 4])) * 1e12:.6f} ps) "
            f"({derivation})"
        )


    defect = False
    dx, dy, dz = OFFSETS
    for mode in modes():
        # Field off: the element is field-free space of length L = 2 m, so a zero-slope ray keeps
        # (x, y) and arrives L / (beta c) later wherever the magnet sits.
        fdx, fdy, fdz = 1.0e-3, -5.0e-4, 2.0e-3
        observed = track(
            mode, f"W: {CWIGGLER},B_MAX=0,DX={fdx!r},DY={fdy!r},DZ={fdz!r}\nBL: LINE=(W)\n", STRAIGHT
        )
        expected = plane_shift(STRAIGHT, 0.0, 0.0, 2.0)
        line(
            mode,
            "CWIGGLER B_MAX=0, DX=1 mm, DY=-0.5 mm, DZ=2 mm",
            observed,
            expected,
            "straight ray through L=2 m",
        )
        # Cause: the entrance transform is applied and the exit transform is not.
        kept = plane_shift(expected, -fdx, -fdy, fdz)
        correct = agrees(observed, expected)
        if not correct and not agrees(observed, kept):
            sys.exit(
                f"{mode}: field-free exit follows neither the straight ray nor the entrance offset"
            )
        print(f"{mode} CWIGGLER B_MAX=0: exit equals the straight ray: {correct}")
        defect |= not correct

        for name, element in (
            ("CWIGGLER B_MAX=1.2 T", f"{CWIGGLER},B_MAX=1.2"),
            ("GFWIGGLER", GFWIGGLER),
        ):
            displaced = f"W: {element},DX={dx!r},DY={dy!r},DZ={dz!r}\nBL: LINE=(W)\n"
            observed = track(mode, displaced, RAYS)
            # Same magnet without offsets, launched at the rays' coordinates in the displaced frame
            # (entrance plane DZ downstream, origin at (DX, DY)), then carried back to the nominal
            # exit plane with the outgoing slopes.
            local = track(mode, f"W: {element}\nBL: LINE=(W)\n", plane_shift(RAYS, -dx, -dy, dz))
            expected = plane_shift(local, dx, dy, -dz)
            wrapped = track(
                mode,
                f"W: {element}\n"
                f"A: MALIGN,DX={-dx!r},DY={-dy!r},DZ={dz!r}\n"
                f"B: MALIGN,DX={dx!r},DY={dy!r},DZ={-dz!r}\n"
                "BL: LINE=(A,W,B)\n",
                RAYS,
            )
            if not agrees(wrapped, expected):
                sys.exit(f"{mode} {name}: the MALIGN-wrapped control disagrees with the projection")
            line(
                mode,
                f"{name}, DX=0.25 mm, DY=-0.15 mm, DZ=2 mm",
                observed,
                expected,
                "aligned magnet with parallel-plane projection; MALIGN-wrapped control agrees",
            )
            correct = agrees(observed, expected)
            if not correct and not agrees(observed, local):
                sys.exit(f"{mode} {name}: exit is in neither the nominal nor the magnet frame")
            print(f"{mode} {name}: exit equals the projected aligned magnet: {correct}")
            defect |= not correct
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-sol`</span> | max | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial and 3-rank Pelegant |

