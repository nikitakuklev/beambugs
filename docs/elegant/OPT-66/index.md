---
title: "OPT-66: moments_output with radiation=1 aborts on GFWIGGLER"
hide:
  - toc
---

# OPT-66 — moments_output with radiation=1 aborts on GFWIGGLER

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">known-limitation</span> [?](../../methodology.md#tags) |
| Source | [`moments_output` defaults, src/moments.nl:15–18](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/moments.nl#L15-L18)<br>[`accumulateRadiationMatrices` radiation gate, src/compute_matrices.c:383–395](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L383-L395)<br>[`IS_RADIATOR` macro, src/track.h:4216–4220](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track.h#L4216-L4220)<br>[`determineRadiationMatrix` switch, src/analyze.c:1772–2131](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L1772-L2131)<br>[`determineRadiationMatrix` default abort, src/analyze.c:2126–2130](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L2126-L2130)<br>[`determineRadiationMatrix1` switch, src/analyze.c:2277–2355](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L2277-L2355)<br>[`APPLE_Track`, src/apple.c:25–145](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/apple.c#L25-L145)<br>[`apple_param` radiation flags, src/track_data.c:2908–2909](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2908-L2909)<br>[`GFWIGGLER` exclusion note, doc/gfwiggler.tex:1–2](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/gfwiggler.tex#L1-L2)<br>[`UKICKMAP` exclusion note, doc/ukickmap.tex:46–47](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ukickmap.tex#L46-L47) |

Running `moments_output` with `radiation=1` on a beamline containing `GFWIGGLER` terminates Elegant with exit status 1 and the internal error `determineRadiationMatrix called for element (...) that is not supported!`. The abort occurs even when `SYNCH_RAD=0`, `ISR=0` or peak field `B_MAX=0`, and on a storage ring with all `moments_output` flags left at their defaults (`radiation=1`, `equilibrium=1`, `matched=1`). The `IS_RADIATOR` macro includes `T_APPLE` (`GFWIGGLER`), so `accumulateRadiationMatrices` dispatches it to `determineRadiationMatrix`, where no `T_APPLE` branch exists. The `GFWIGGLER` manual states that the element is not included in `moments_output`. Setting `radiation=0` succeeds and writes output, and an equivalent `CWIGGLER` succeeds with `radiation=1`.

Run `python OPT-66.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-66.py"

    [Download OPT-66.py](OPT-66.py)

    ```python
    """OPT-66: moments_output with radiation=1 aborts on GFWIGGLER

    Running `moments_output` with `radiation=1` on a beamline containing `GFWIGGLER` terminates Elegant
    with exit status 1 and the internal error `determineRadiationMatrix called for element (...) that
    is not supported!`. The abort occurs even when `SYNCH_RAD=0`, `ISR=0` or peak field `B_MAX=0`, and
    on a storage ring with all `moments_output` flags left at their defaults (`radiation=1`,
    `equilibrium=1`, `matched=1`). The `IS_RADIATOR` macro includes `T_APPLE` (`GFWIGGLER`), so
    `accumulateRadiationMatrices` dispatches it to `determineRadiationMatrix`, where no `T_APPLE`
    branch exists. The `GFWIGGLER` manual states that the element is not included in `moments_output`.
    Setting `radiation=0` succeeds and writes output, and an equivalent `CWIGGLER` succeeds with
    `radiation=1`.

    The script runs `moments_output` in serial Elegant (and with `--mpi`, 3-rank Pelegant) on a single
    `GFWIGGLER` with `radiation=1` under `SYNCH_RAD=1`, `SYNCH_RAD=0`, and `B_MAX=0`, plus a 12-cell
    storage ring containing `GFWIGGLER` with default `moments_output` flags, confirming each aborts
    with exit status 1. Controls run the same `GFWIGGLER` beamline and storage ring with `radiation=0`,
    and an equivalent planar `CWIGGLER` beamline and storage ring with `radiation=1` (checked against
    `CWIGGLER` tracking loss and positive equilibrium emittance).
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import RunFailure, modes, particles, run, verdict

    P0 = 20000.0  # reference momentum beta*gamma (10.22 GeV electrons) for transport cases
    RING_P0 = 6000.0  # reference momentum (3.066 GeV electrons) for the 12-cell FODO ring
    C_LIGHT = 299792458.0
    W_L, W_PER, W_B = 2.0, 10, 1.0
    RTOL = 1e-3
    ERR_SUBSTR = "determineRadiationMatrix called for element"

    # Minimal valid planar GFWIGGLER harmonic table (one fundamental harmonic satisfying
    # KyOverKw = sqrt(KxOverKw^2 + KzOverKw^2)).
    GF_TABLE = (
        "SDDS1\n"
        "&column name=Cmn, type=double &end\n"
        "&column name=KxOverKw, type=double &end\n"
        "&column name=KyOverKw, type=double &end\n"
        "&column name=KzOverKw, type=double &end\n"
        "&column name=xHarm, type=long &end\n"
        "&column name=zHarm, type=long &end\n"
        "&data mode=ascii &end\n"
        "1\n"
        "1.0 0.0 1.0 1.0 0 1\n"
    )


    def transport_case(
        elem_def: str, radiation: int, mode: str
    ) -> tuple[bool, int, bool, tuple[float, float] | None]:
        lattice = f"M0: MARK\n{elem_def}\nBL: LINE=(M0,W)\n"
        commands = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0!r}, default_order=2 &end\n"
            "&run_control &end\n"
            "&twiss_output matched=0, beta_x=10, beta_y=10 &end\n"
            "&moments_output filename=mom.sdds, matrix_output=mat.sdds, matched=0, equilibrium=0,"
            f" radiation={radiation}, beta_x=10, beta_y=10, beta_z=10,"
            " emit_x=1e-16, emit_y=1e-16, emit_z=1e-18 &end\n"
            "&bunched_beam &end\n&track &end\n"
        )
        try:
            res = run(
                {"lattice.lte": lattice, "run.ele": commands, "gf.sdds": GF_TABLE},
                mode,
                outputs=("mom.sdds", "mat.sdds"),
            )
        except RunFailure as failure:
            return False, failure.status, ERR_SUBSTR in failure.log, None
        mat = res["mat.sdds"]
        c6 = float(np.asarray(mat[0, "C6"], float)[0])
        d66 = float(np.asarray(mat[0, "D66"], float)[0])
        return True, 0, False, (c6, d66)


    def cwiggler_track_loss(mode: str) -> float:
        lattice = (
            "M0: MARK\n"
            f"W: CWIGGLER,L={W_L},PERIODS={W_PER},B_MAX={W_B},SINUSOIDAL=1,"
            "SYNCH_RAD=1,ISR=0,STEPS_PER_PERIOD=20\n"
            "BL: LINE=(M0,W)\n"
        )
        commands = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0!r}, output=out.sdds &end\n"
            "&run_control &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        beam = {"x": np.zeros(6), "p": np.full(6, P0)}
        res = run(
            {"lattice.lte": lattice, "run.ele": commands},
            mode,
            beams={"beam.sdds": beam},
            outputs=("out.sdds",),
        )
        out = particles(res["out.sdds"])
        return float(out["p"][0] / P0 - 1.0)


    def ring_case(wiggler_line: str, moments_extra: str, mode: str) -> tuple[bool, int, bool, float | None]:
        # 12-cell FODO ring (circumference 68 m = 12 * 5.5 m + 2 m wiggler, harmonic h = 113).
        angle = 2.0 * math.pi / 24.0
        f_rf = 113.0 * C_LIGHT / 68.0
        lattice = (
            f"B: CSBEND,L=1.0,ANGLE={angle:.12g},SYNCH_RAD=1,ISR=1,N_SLICES=10\n"
            "QF: KQUAD,L=0.25,K1=1.2,SYNCH_RAD=1,ISR=1,N_SLICES=5\n"
            "QD: KQUAD,L=0.25,K1=-1.2,SYNCH_RAD=1,ISR=1,N_SLICES=5\n"
            "D1: DRIF,L=0.75\nD2: DRIF,L=0.75\n"
            f"RF: RFCA,VOLT=3e6,FREQ={f_rf:.12g},PHASE=170\n"
            f'WGF: GFWIGGLER,L={W_L},PERIODS={W_PER},B_MAX={W_B},GAP0=0.02,'
            'INPUT_FILE="gf.sdds",SYNCH_RAD=0,ISR=0\n'
            f"WCW: CWIGGLER,L={W_L},PERIODS={W_PER},B_MAX={W_B},SINUSOIDAL=1,"
            "SYNCH_RAD=1,ISR=1,STEPS_PER_PERIOD=12\n"
            "CELL: LINE=(QF,D1,B,D2,QD,D2,B,D1)\n"
            "RING_GF: LINE=(12*CELL,WGF,RF)\n"
            "RING_CW: LINE=(12*CELL,WCW,RF)\n"
        )
        commands = (
            f"&run_setup lattice=lattice.lte, use_beamline={wiggler_line},"
            f" p_central={RING_P0!r}, default_order=2 &end\n"
            "&run_control &end\n"
            "&twiss_output filename=twi.sdds, matched=1, radiation_integrals=1 &end\n"
            "&rf_setup harmonic=113, over_voltage=4 &end\n"
            f"&moments_output filename=mom.sdds{moments_extra} &end\n"
            "&bunched_beam &end\n&track &end\n"
        )
        try:
            res = run(
                {"lattice.lte": lattice, "run.ele": commands, "gf.sdds": GF_TABLE},
                mode,
                outputs=("mom.sdds",),
            )
        except RunFailure as failure:
            return False, failure.status, ERR_SUBSTR in failure.log, None
        mom = res["mom.sdds"]
        pnames = [p.name for p in mom.parameters]
        e1 = float(mom.parameters[pnames.index("e1")].data[0])
        return True, 0, False, e1


    defect = True
    for mode in modes():
        # Control 1: GFWIGGLER with radiation=0 finishes and writes zero C6, D66.
        ok, status, _, vals = transport_case(
            f'W: GFWIGGLER,L={W_L},PERIODS={W_PER},B_MAX={W_B},GAP0=0.02,'
            'INPUT_FILE="gf.sdds",SYNCH_RAD=1,ISR=1',
            0,
            mode,
        )
        if not ok or vals is None or vals != (0.0, 0.0):
            sys.exit(f"{mode} GFWIGGLER radiation=0 control failed (ok={ok}, vals={vals}): invalid.")
        print(
            f"{mode} control GFWIGGLER radiation=0: observed=exit 0 (C6={vals[0]:.6e}, D66={vals[1]:.6e})"
            " expected=exit 0"
        )

        # Control 2: equivalent CWIGGLER with radiation=1 finishes and matches tracking loss.
        cw_trk = cwiggler_track_loss(mode)
        ok, status, _, vals = transport_case(
            f"W: CWIGGLER,L={W_L},PERIODS={W_PER},B_MAX={W_B},SINUSOIDAL=1,"
            "SYNCH_RAD=1,ISR=1,STEPS_PER_PERIOD=20",
            1,
            mode,
        )
        if (
            not ok
            or vals is None
            or abs(vals[0] - cw_trk) > RTOL * abs(cw_trk)
            or not (vals[1] > 0.0)
        ):
            sys.exit(f"{mode} CWIGGLER radiation=1 control failed (ok={ok}, vals={vals}): invalid.")
        print(
            f"{mode} control CWIGGLER radiation=1: observed=exit 0 (C6={vals[0]:.6e}, D66={vals[1]:.6e})"
            f" expected=exit 0 (tracking dp={cw_trk:.6e})"
        )

        # Defect cases on transport line: GFWIGGLER with radiation=1 aborts regardless of SYNCH_RAD / B_MAX.
        for label, wdef in (
            (
                "GFWIGGLER radiation=1 SYNCH_RAD=1",
                (
                    f'W: GFWIGGLER,L={W_L},PERIODS={W_PER},B_MAX={W_B},GAP0=0.02,'
                    'INPUT_FILE="gf.sdds",SYNCH_RAD=1,ISR=1'
                ),
            ),
            (
                "GFWIGGLER radiation=1 SYNCH_RAD=0",
                (
                    f'W: GFWIGGLER,L={W_L},PERIODS={W_PER},B_MAX={W_B},GAP0=0.02,'
                    'INPUT_FILE="gf.sdds",SYNCH_RAD=0,ISR=0'
                ),
            ),
            (
                "GFWIGGLER radiation=1 B_MAX=0",
                (
                    f'W: GFWIGGLER,L={W_L},PERIODS={W_PER},B_MAX=0,GAP0=0.02,'
                    'INPUT_FILE="gf.sdds",SYNCH_RAD=0,ISR=0'
                ),
            ),
        ):
            ok, status, has_msg, _ = transport_case(wdef, 1, mode)
            print(
                f"{mode} {label}: observed=exit {status} (unsupported_msg={has_msg})"
                " expected=exit 0 (skip element per manual)"
            )
            # In serial, exit(1) flushes stdout deterministically; in MPI, rank teardown may truncate stdout.
            defect &= (not ok) and (status == 1) and (has_msg or mode == "mpi")

        # Control 3: ring with GFWIGGLER and radiation=0, and ring with CWIGGLER and default flags.
        ok_gf0, _, _, e1_gf0 = ring_case("RING_GF", ", radiation=0", mode)
        ok_cw, _, _, e1_cw = ring_case("RING_CW", "", mode)
        if not ok_gf0 or not ok_cw or e1_cw is None or not (e1_cw > 0.0):
            sys.exit(
                f"{mode} ring controls failed (ok_gf0={ok_gf0}, ok_cw={ok_cw}, e1_cw={e1_cw}): invalid."
            )
        print(
            f"{mode} control ring GFWIGGLER radiation=0: observed=exit 0 (e1={e1_gf0:.6e} m)"
            " expected=exit 0"
        )
        print(
            f"{mode} control ring CWIGGLER default flags: observed=exit 0 (e1={e1_cw:.6e} m)"
            " expected=exit 0 (e1 > 0)"
        )

        # Defect case on ring: GFWIGGLER with all default moments_output flags aborts.
        ok_ring, status_ring, has_msg_ring, _ = ring_case("RING_GF", "", mode)
        print(
            f"{mode} ring GFWIGGLER default flags: observed=exit {status_ring}"
            f" (unsupported_msg={has_msg_ring}) expected=exit 0 (skip element per manual)"
        )
        defect &= (not ok_ring) and (status_ring == 1) and (has_msg_ring or mode == "mpi")

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source reading |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

