---
title: "TRK-75: Tilted KQUAD, KSEXT, KOCT, KQUSE and DQCOR precess the spin about an axis rolled by twice the tilt"
hide:
  - toc
---

# TRK-75 — Tilted KQUAD, KSEXT, KOCT, KQUSE and DQCOR precess the spin about an axis rolled by twice the tilt

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-28 on Elegant commit [`5643c5b`](https://github.com/rtsoliday/elegant/commit/5643c5b1344e), committed 2026-11-16 |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f) (head build) |
| Commit | [[gh:https://github.com/rtsoliday/elegant/commit/a105a57139738e8a0e49eb8588b5fa196a400250]], fix, opened by others from this evidence |
| Source | [src/multipole.c:1163–1166](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/multipole.c#L1163-L1166)<br>[src/multipole.c:1280–1283](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/multipole.c#L1280-L1283)<br>[src/malign_mat.c:563–576](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/malign_mat.c#L563-L576)<br>[src/tilt_matrices.c:169–211](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/tilt_matrices.c#L169-L211)<br>[src/spinUpdate.c:181–195](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/spinUpdate.c#L181-L195)<br>[src/multipole.c:1529–1535](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1529-L1535)<br>[src/multipole.c:1051–1064](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1051-L1064)<br>[src/multipole.c:416–422](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L416-L422)<br>[doc/elegant.tex:7573–7574](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7573-L7574)<br>[doc/elegant.tex:11599–11600](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L11599-L11600)<br>[src/track_data.c:4284](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4284)<br>[doc/rotate.tex:1–14](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/rotate.tex#L1-L14) |

With spin tracking, a tilted KQUAD, KSEXT, KOCT, KQUSE or DQCOR rotates the spin into the magnet frame twice at its entrance and back twice at its exit, precessing the spin about an axis rolled by twice the tilt. On the rolled magnet's horizontal midplane the field is vertical in the magnet frame, so the Thomas–BMT equation leaves a field-aligned spin unchanged; Elegant instead adds a longitudinal component. For a 2.000 GeV/c electron 1.500 mm off axis in a 0.4000 m quadrupole with K₁ = 1.500 m⁻², the exit spin direction errs by 3.386 mrad at 45° and 4.788 µrad at a 1.000 mrad roll. An untilted magnet between opposite ROTATE elements gives the exact result.

Run `python TRK-75.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-75.py"

    [Download TRK-75.py](TRK-75.py)

    ```python
    """TRK-75: Tilted KQUAD, KSEXT, KOCT, KQUSE and DQCOR precess the spin about an axis rolled by twice the tilt

    With spin tracking, a tilted KQUAD, KSEXT, KOCT, KQUSE or DQCOR rotates the spin into the magnet frame twice at its entrance and back twice at its exit, precessing the spin about an axis rolled by twice the tilt. On the rolled magnet's horizontal midplane the field is vertical in the magnet frame, so the Thomas–BMT equation leaves a field-aligned spin unchanged; Elegant instead adds a longitudinal component. For a 2.000 GeV/c electron 1.500 mm off axis in a 0.4000 m quadrupole with K₁ = 1.500 m⁻², the exit spin direction errs by 3.386 mrad at 45° and 4.788 µrad at a 1.000 mrad roll. An untilted magnet between opposite ROTATE elements gives the exact result.

    The script tracks an electron at 2 GeV/c that starts 1.5 mm off axis on the rolled magnet's
    horizontal midplane with zero slopes and its spin along the magnet's vertical axis. There the
    field is vertical in the magnet frame and the orbit stays in that plane, so the Thomas-BMT
    precession axis is the spin itself and the spin leaves unchanged. The same magnet untilted
    between ROTATE elements of +TILT and -TILT, the manual's equivalent, is a control that also
    supplies the body precession angle of a longitudinal spin on the same orbit; from it the script
    predicts the longitudinal spin component an extra roll of the spin frame produces. An on-axis
    particle in zero field checks that the face rotations cancel.
    """

    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 2000 / 0.51099906  # electron momentum in units of m_e c (2 GeV/c)
    R = 1.5e-3  # m, distance of the off-axis orbit from the magnet axis
    MIXED = np.array([0.28, -0.6, 0.748331477354788])  # unit spin of the on-axis particle
    ORBIT = ("x", "xp", "y", "yp", "t", "p")
    SPIN = ("spx", "spy", "spz")
    MAGNETS = {
        "KQUAD": "K1=1.5",
        "KSEXT": "K2=150",
        "KOCT": "K3=15000",
        "KQUSE": "K1=1.5,K2=150",
        "DQCOR": "K1=1.5",
    }
    TOL = 2e-13


    def beam(tilt):
        """Particles 1 and 2 on the magnet's horizontal midplane, 3 and 4 on axis.

        Elegant rolls a magnet by TILT so that a lab point (r cos TILT, r sin TILT) lies on its
        horizontal midplane at x = r, and its vertical unit vector is (-sin TILT, cos TILT, 0) in the
        lab. Particle 1 carries that vertical spin, particle 2 a longitudinal spin; particles 3 and 4
        sit on axis, in zero field, with a mixed and a vertical spin.
        """
        c, s = np.cos(tilt), np.sin(tilt)
        position = np.array([R * c, 0.0, R * s, 0.0, 0.0, P0])
        axis = np.array([0.0, 0.0, 0.0, 0.0, 0.0, P0])
        rows = np.array(
            [
                [*position, -s, c, 0.0],
                [*position, 0.0, 0.0, 1.0],
                [*axis, *MIXED],
                [*axis, -s, c, 0.0],
            ]
        )
        columns = {name: rows[:, i] for i, name in enumerate((*ORBIT, *SPIN))}
        columns["particleID"] = np.arange(1, 5)
        return columns


    def track(mode, magnet, tilt, wrapped):
        """Exit orbit and spin rows of particles 1-4 through the magnet, rolled or ROTATE-wrapped."""
        if wrapped:
            lattice = (
                f"M: {magnet}\nA: ROTATE,TILT={tilt!r}\nB: ROTATE,TILT={-tilt!r}\nBL: LINE=(A,M,B)\n"
            )
        else:
            lattice = f"M: {magnet},TILT={tilt!r}\nBL: LINE=(M)\n"
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},output=out.sdds,"
            "spin_tracking=1 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        result = run({"lattice.lte": lattice, "run.ele": commands}, mode, {"beam.sdds": beam(tilt)})
        out = particles(result["out.sdds"])
        if not np.array_equal(out["particleID"], np.arange(1, 5)):
            sys.exit(f"{mode}: particles were lost")
        orbit = np.column_stack([out[n] for n in ORBIT])
        spin = np.column_stack([out[n] for n in SPIN])
        if not np.all(np.isfinite(spin)):
            sys.exit(f"{mode}: nonfinite spin")
        return orbit, spin


    def fmt(v):
        return "(" + ", ".join(f"{x:+.9f}" for x in v) + ")"


    defect = False
    skew = np.pi / 4
    for mode in modes():
        cases = [(name, skew, 0) for name in MAGNETS]
        if mode == "serial":
            # KQUSE always uses the original misalignment method; the others take MALIGN_METHOD.
            cases += [
                (name, skew, method) for name in MAGNETS if name != "KQUSE" for method in (1, 2, 3, 4)
            ]
            cases += [("KQUAD", 1e-3, 0), ("KQUAD", -1e-3, 0)]
        for name, tilt, method in cases:
            magnet = f"{name},L=0.4,{MAGNETS[name]},N_SLICES=16,INTEGRATION_ORDER=4"
            if name != "KQUSE":
                magnet += f",MALIGN_METHOD={method}"
            orbit, spin = track(mode, magnet, tilt, wrapped=False)
            ref_orbit, ref_spin = track(mode, magnet, tilt, wrapped=True)
            c, s = np.cos(tilt), np.sin(tilt)
            expected = np.array([-s, c, 0.0])  # Thomas-BMT: the field-aligned spin is invariant
            if (
                np.max(np.abs(ref_spin[0] - expected)) > TOL
                or np.max(np.abs(orbit - ref_orbit)) > 1e-15
            ):
                sys.exit(f"{mode} {name}: the ROTATE-wrapped control fails")
            if np.max(np.abs(spin[2] - MIXED)) > TOL or np.max(np.abs(spin[3] - expected)) > TOL:
                sys.exit(f"{mode} {name}: the on-axis zero-field control fails")
            # Body map on this orbit: rotation by phi about the magnet's vertical axis, which takes
            # the longitudinal spin of particle 2 to (sin phi, 0, cos phi) in the magnet frame.
            sin_phi = c * ref_spin[1, 0] + s * ref_spin[1, 1]
            # A spin frame rolled once more presents (sin TILT, cos TILT, 0) to the body map, which
            # leaves -sin(TILT) sin(phi) along z; the exit rolls do not change z.
            predicted = -s * sin_phi
            error = 2 * np.arcsin(min(1.0, float(np.linalg.norm(spin[0] - expected)) / 2))
            print(
                f"{mode} {name} TILT={tilt:+.6g} MALIGN_METHOD={method}: field-aligned spin "
                f"observed={fmt(spin[0])} expected={fmt(expected)} (Thomas-BMT invariant); "
                f"direction error={error * 1e3:.6f} mrad; extra-roll prediction spz={predicted:+.9f}"
            )
            defect |= bool(np.max(np.abs(spin[0] - expected)) > 1e-10)
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source inspection |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-astra`</span> | max | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial and 3-rank Pelegant |

