---
title: "TRK-76: Zero-length KQUAD and FMULT turn every spin into NaN"
hide:
  - toc
---

# TRK-76 — Zero-length KQUAD and FMULT turn every spin into NaN

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-28 on Elegant commit [`5643c5b`](https://github.com/rtsoliday/elegant/commit/5643c5b1344e), committed 2026-11-16 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [src/multipole.c:439–441](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/multipole.c#L439-L441)<br>[src/multipole.c:1455–1459](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/multipole.c#L1455-L1459)<br>[src/multipole.c:1525–1531](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/multipole.c#L1525-L1531)<br>[src/track_data.c:1252](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/track_data.c#L1252)<br>[doc/fmult.tex:8–16](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/doc/fmult.tex#L8-L16)<br>[doc/elegant.tex:7309–7310](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/doc/elegant.tex#L7309-L7310)<br>[doc/elegant.tex:11307–11308](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/doc/elegant.tex#L11307-L11308) |

With spin tracking, a KQUAD or FMULT of zero length returns NaN in all three spin components of every particle, even with no strength or kick. A zero kick must leave every spin unchanged, and a vertical field on the horizontal midplane must leave a vertical spin unchanged; the orbit itself follows the thin kick correctly. At 2.000 GeV/c, a zero-length KQUAD without strength, the same with a 1.000 mrad HKICK and a zero-length FMULT of integrated quadrupole strength 0.5000 m⁻¹ each give NaN spins for all four test particles, while 0.3000 m versions of the KQUAD and FMULT leave the expected spins unchanged.

Run `python TRK-76.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-76.py"

    [Download TRK-76.py](TRK-76.py)

    ```python
    """TRK-76: Zero-length KQUAD and FMULT turn every spin into NaN

    With spin tracking, a KQUAD or FMULT of zero length returns NaN in all three spin components of every particle, even with no strength or kick. A zero kick must leave every spin unchanged, and a vertical field on the horizontal midplane must leave a vertical spin unchanged; the orbit itself follows the thin kick correctly. At 2.000 GeV/c, a zero-length KQUAD without strength, the same with a 1.000 mrad HKICK and a zero-length FMULT of integrated quadrupole strength 0.5000 m⁻¹ each give NaN spins for all four test particles, while 0.3000 m versions of the KQUAD and FMULT leave the expected spins unchanged.

    The script tracks four electrons at 2 GeV/c with spin tracking on: two on the horizontal
    midplane with vertical spins, one on axis with a mixed spin and one on axis with a
    longitudinal spin. A zero kick must leave every spin unchanged, and a vertical field on the
    midplane must leave a vertical spin unchanged whatever the kick, so the expected exit spins
    follow without integrating Thomas-BMT. The thin cases are a KQUAD of zero length without
    strength, the same with a 1 mrad HKICK, and an FMULT of zero length with an integrated
    quadrupole strength; a 0.3 m KQUAD with the same HKICK and a 0.3 m FMULT are controls. The
    orbit is checked against the thin-kick slopes.
    """

    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 2000 / 0.51099906  # electron momentum in units of m_e c (2 GeV/c)
    ORBIT = ("x", "xp", "y", "yp", "t", "p")
    SPIN = ("spx", "spy", "spz")
    X = 1.5e-3  # m
    MIXED = (0.28, -0.6, 0.748331477354788)
    START = np.array(
        [
            [X, 0, 0, 0, 0, P0, 0, 1, 0],  # midplane, vertical spin
            [-X, 0, 0, 0, 0, P0, 0, 1, 0],  # midplane, vertical spin
            [0, 0, 0, 0, 0, P0, *MIXED],  # on axis, mixed spin
            [0, 0, 0, 0, 0, P0, 0, 0, 1],  # on axis, longitudinal spin
        ]
    )
    K1L = 0.5  # 1/m, integrated quadrupole strength of the FMULT
    FIELD = f"""SDDS1
    &column name=order, type=long &end
    &column name=KnL, type=double &end
    &column name=JnL, type=double &end
    &data mode=ascii &end
    1
    1 {K1L!r} 0
    """
    TOL = 1e-13


    def track(mode, element):
        lattice = f"M: {element}\nBL: LINE=(M)\n"
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},output=out.sdds,"
            "spin_tracking=1 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        beam = {name: START[:, i] for i, name in enumerate((*ORBIT, *SPIN))}
        beam["particleID"] = np.arange(1, 5)
        result = run(
            {"lattice.lte": lattice, "run.ele": commands, "field.sdds": FIELD},
            mode,
            {"beam.sdds": beam},
        )
        out = particles(result["out.sdds"])  # refuses a nonfinite orbit
        if not np.array_equal(out["particleID"], np.arange(1, 5)):
            sys.exit(f"{mode}: particles were lost")
        return np.column_stack([out[n] for n in ORBIT]), np.column_stack([out[n] for n in SPIN])


    def slope(q):
        """Exit slope x' of a ray kicked to normalized transverse momentum q at p = p0."""
        return q / np.sqrt(1 - q**2)


    def fmt(v):
        return "(" + ", ".join(f"{x:+.9g}" for x in v) + ")"


    # (label, element, kick of each particle in normalized momentum, particles whose spin is fixed)
    CASES = (
        (
            "0.3 m KQUAD, HKICK=1 mrad (control)",
            "KQUAD,L=0.3,K1=0,HKICK=1e-3",
            np.full(4, 1e-3),
            (0, 1),
        ),
        ("0.3 m FMULT, K1L=0.5/m (control)", 'FMULT,L=0.3,FILENAME="field.sdds"', None, (0, 1, 2, 3)),
        ("zero-length KQUAD, no strength", "KQUAD,L=0,K1=0", np.zeros(4), (0, 1, 2, 3)),
        ("zero-length KQUAD, HKICK=1 mrad", "KQUAD,L=0,K1=0,HKICK=1e-3", np.full(4, 1e-3), (0, 1)),
        (
            "zero-length FMULT, K1L=0.5/m",
            'FMULT,L=0,FILENAME="field.sdds"',
            -K1L * START[:, 0],
            (0, 1, 2, 3),
        ),
    )
    defect = True
    for mode in modes():
        for label, element, kick, fixed in CASES:
            orbit, spin = track(mode, element)
            if kick is not None and np.max(np.abs(orbit[:, 1] - slope(kick))) > TOL:
                sys.exit(f"{mode} {label}: the orbit does not follow the thin kick")
            # A zero kick leaves every spin unchanged; on the midplane the field is vertical, so a
            # vertical spin is its own precession axis and stays vertical.
            expected = START[:, 6:]
            nan = int(np.sum(np.all(np.isnan(spin), axis=1)))
            error = np.max(np.abs(spin[list(fixed)] - expected[list(fixed)]))
            print(
                f"{mode} {label}: particle 1 spin observed={fmt(spin[0])} expected={fmt(expected[0])}; "
                f"particles with NaN spin={nan} of 4; max error over the fixed spins={error:.3g}"
            )
            if "control" in label:
                if not error <= TOL or nan:
                    sys.exit(f"{mode} {label}: the finite-length control fails")
            else:
                defect &= nan == 4
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-fable-5-2`</span> | high | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), upstream record src/gpu/PARITY-VALIDATION.md |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-astra`</span> | max | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial and 3-rank Pelegant |

