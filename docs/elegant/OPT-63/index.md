---
title: "OPT-63: moments_output omits radiation of EHKICK, EVKICK, EKICKER, DQCOR and BOFFAXE"
hide:
  - toc
---

# OPT-63 — moments_output omits radiation of EHKICK, EVKICK, EKICKER, DQCOR and BOFFAXE

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`accumulateRadiationMatrices` radiation gate, src/compute_matrices.c:383–411](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L383-L411)<br>[`IS_RADIATOR` macro, src/track.h:4216–4220](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track.h#L4216-L4220)<br>[`DQCOR` slicing, src/analyze.c:1742–1746](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L1742-L1746)<br>[`DQCOR` setup, src/analyze.c:1914–1923](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L1914-L1923)<br>[exact-corrector setup, src/analyze.c:2029–2059](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L2029-L2059)<br>[`BOFFAXE` setup, src/analyze.c:2108–2116](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L2108-L2116)<br>[`DQCOR` tracking call, src/analyze.c:2302–2306](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L2302-L2306)<br>[exact-corrector tracking call, src/analyze.c:2329–2333](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L2329-L2333)<br>[`BOFFAXE` tracking call, src/analyze.c:2347–2349](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L2347-L2349)<br>[`moments_output` `radiation`, doc/elegant.tex:5885–5889](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L5885-L5889)<br>[`DQCOR` flags, src/track_data.c:4117–4118](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4117-L4118)<br>[`EHKICK`, doc/ehkick.tex:5](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ehkick.tex#L5)<br>[`EVKICK`, doc/evkick.tex:5](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/evkick.tex#L5)<br>[`EKICKER`, doc/ekicker.tex:5](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ekicker.tex#L5)<br>[`BOFFAXE`, doc/boffaxe.tex:1–3](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/boffaxe.tex#L1-L3) |

`moments_output` with `radiation=1` omits synchrotron radiation for `EHKICK`, `EVKICK`, `EKICKER`, `DQCOR` and `BOFFAXE`, returning zero energy loss C₆, damping 1 − R₆₆ and quantum diffusion D₆₆ even with `SYNCH_RAD=1` and `ISR=1`. All five have `determineRadiationMatrix` branches, but `IS_RADIATOR` omits them so `accumulateRadiationMatrices` uses non-radiating matrices. For a 0.5000 m, 0.01000 rad corrector at reference momentum p₀ = 20000 mₑc, analytic integrals give C₆ = −3.006×10⁻⁶, 1 − R₆₆ = 6.012×10⁻⁶ and D₆₆ = 1.843×10⁻¹¹; `HKICK` and tracking match, whereas `EHKICK`, `EVKICK` and `EKICKER` report zero. For a 0.06000 m, 100.0 T/m quadrupole offset 5.000 mm, `KQUAD` matches analytic C₆ = −1.933×10⁻⁷ and D₆₆ = 8.676×10⁻¹³, while `DQCOR` and `BOFFAXE` lose −1.933×10⁻⁷ and −1.914×10⁻⁷ in tracking yet report zero.

Run `python OPT-63.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-63.py"

    [Download OPT-63.py](OPT-63.py)

    ```python
    """OPT-63: moments_output omits radiation of EHKICK, EVKICK, EKICKER, DQCOR and BOFFAXE

    `moments_output` with `radiation=1` omits synchrotron radiation for `EHKICK`, `EVKICK`, `EKICKER`,
    `DQCOR` and `BOFFAXE`, returning zero energy loss C₆, damping 1 − R₆₆ and quantum diffusion D₆₆
    even with `SYNCH_RAD=1` and `ISR=1`. All five have `determineRadiationMatrix` branches, but
    `IS_RADIATOR` omits them so `accumulateRadiationMatrices` uses non-radiating matrices. For a
    0.5000 m, 0.01000 rad corrector at reference momentum p₀ = 20000 mₑc, analytic integrals give
    C₆ = −3.006×10⁻⁶, 1 − R₆₆ = 6.012×10⁻⁶ and D₆₆ = 1.843×10⁻¹¹; `HKICK` and tracking match, whereas
    `EHKICK`, `EVKICK` and `EKICKER` report zero. For a 0.06000 m, 100.0 T/m quadrupole offset
    5.000 mm, `KQUAD` matches analytic C₆ = −1.933×10⁻⁷ and D₆₆ = 8.676×10⁻¹³, while `DQCOR` and
    `BOFFAXE` lose −1.933×10⁻⁷ and −1.914×10⁻⁷ in tracking yet report zero.

    The script runs `moments_output` (`matched=0`, `equilibrium=0`, `radiation=1`) in serial Elegant
    (and with `--mpi`, 3-rank Pelegant) on `EHKICK`, `EVKICK`, `EKICKER`, `DQCOR` (displaced normal
    quadrupole with zero steering kicks), and `BOFFAXE` with `SYNCH_RAD=1` and `ISR=1`, reading C₆,
    1 − R₆₆, and D₆₆ from `matrix_output`. It compares the exact correctors against analytic
    uniform-field radiation integrals, an `HKICK` moments control, and six-particle tracking, and
    compares `DQCOR` and `BOFFAXE` against an equivalent displaced `KQUAD` moments control, RK4
    paraxial radiation integrals, and six-particle tracking.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 20000.0  # reference momentum beta*gamma (10.22 GeV electrons)
    GAMMA = math.hypot(1.0, P0)
    RE = 2.8179403205e-15  # classical electron radius (m), CODATA 2022
    LAMBDA_C = 3.8615926744e-13  # reduced Compton wavelength of the electron (m), CODATA 2022
    ME_EV = 0.51099895069e6  # electron rest energy (eV), CODATA 2022
    C_LIGHT = 299792458.0
    RTOL = 1e-3

    # Corrector parameters (0.5 m, 10 mrad uniform kick -> 1/rho = 0.02 m^-1).
    COR_L, COR_KICK = 0.5, 0.01
    COR_INV_RHO = COR_KICK / COR_L
    COR_C6 = -(2.0 / 3.0) * RE * GAMMA**3 * COR_L * COR_INV_RHO**2
    # Since loss scales as (1 + delta)^2 at fixed field curvature (kick ~ 1/(1+delta)), 1 - R66 = -2 * C6.
    COR_DR66 = -2.0 * COR_C6
    COR_D66 = (55.0 / (24.0 * math.sqrt(3.0))) * RE * LAMBDA_C * GAMMA**5 * COR_L * COR_INV_RHO**3

    # BOFFAXE quadrupole parameters (0.06 m, constant gradient G = 100 T/m, displaced DX = 5 mm).
    BOA_L, BOA_GRAD, BOA_DX = 0.06, 100.0, 0.005
    BRHO = P0 * ME_EV / C_LIGHT
    BOA_K1 = BOA_GRAD / BRHO


    def boffaxe_table() -> str:
        zs = np.linspace(0.0, BOA_L, 61)
        rows = [f"{z:.8f} {BOA_GRAD:.6f}" for z in zs]
        return (
            "SDDS1\n"
            "&column name=z, units=m, type=double &end\n"
            "&column name=Gradient, units=T/m, type=double &end\n"
            "&data mode=ascii &end\n"
            f"{len(rows)}\n" + "\n".join(rows) + "\n"
        )


    def quad_radiation_expected() -> tuple[float, float]:
        """RK4 paraxial orbit and radiation integrals through a displaced constant-gradient quad."""
        steps = 600
        ds = BOA_L / steps

        def rhs(state: np.ndarray) -> np.ndarray:
            h = BOA_K1 * (float(state[0]) - BOA_DX)
            return np.array([float(state[1]), -h, h * h, abs(h) ** 3], dtype=float)

        state = np.zeros(4, dtype=float)
        for _ in range(steps):
            k1 = rhs(state)
            k2 = rhs(state + 0.5 * ds * k1)
            k3 = rhs(state + 0.5 * ds * k2)
            k4 = rhs(state + ds * k3)
            state = state + (ds / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        c6 = -(2.0 / 3.0) * RE * GAMMA**3 * float(state[2])
        d66 = (55.0 / (24.0 * math.sqrt(3.0))) * RE * LAMBDA_C * GAMMA**5 * float(state[3])
        return c6, d66


    def run_moments(elem_def: str, mode: str) -> tuple[float, float, float]:
        lattice = f"M0: MARK\n{elem_def}\nBL: LINE=(M0,E)\n"
        commands = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0!r}, default_order=2 &end\n"
            "&run_control &end\n"
            "&twiss_output matched=0, beta_x=10, beta_y=10 &end\n"
            "&moments_output filename=mom.sdds, matrix_output=mat.sdds, matched=0, equilibrium=0,"
            " radiation=1, beta_x=10, beta_y=10, beta_z=10,"
            " emit_x=1e-16, emit_y=1e-16, emit_z=1e-18, n_slices=10 &end\n"
            "&bunched_beam &end\n&track &end\n"
        )
        res = run(
            {"lattice.lte": lattice, "run.ele": commands, "boa.sdds": boffaxe_table()},
            mode,
            outputs=("mat.sdds",),
        )
        mat = res["mat.sdds"]
        c6 = float(np.asarray(mat[0, "C6"], float)[0])
        dr66 = 1.0 - float(np.asarray(mat[0, "R66"], float)[0])
        d66 = float(np.asarray(mat[0, "D66"], float)[0])
        return c6, dr66, d66


    def track_first_loss(elem_def: str, npart: int, mode: str) -> float:
        """Fractional momentum change of particle 1 tracked through the element with SYNCH_RAD=1, ISR=0."""
        lattice = f"M0: MARK\n{elem_def}\nBL: LINE=(M0,E)\n"
        commands = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0!r}, output=out.sdds &end\n"
            "&run_control &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        beam = {"x": np.zeros(npart), "p": np.full(npart, P0)}
        res = run(
            {"lattice.lte": lattice, "run.ele": commands, "boa.sdds": boffaxe_table()},
            mode,
            beams={"beam.sdds": beam},
            outputs=("out.sdds",),
        )
        out = particles(res["out.sdds"])
        return float(out["p"][0] / P0 - 1.0)


    BOA_C6, BOA_D66 = quad_radiation_expected()
    print(
        f"analytic corrector (L={COR_L} m, kick={COR_KICK} rad, p0={P0:g} m_e c): "
        f"C6={COR_C6:.6e}, 1-R66={COR_DR66:.6e}, D66={COR_D66:.6e}"
    )
    print(
        f"analytic displaced quad (L={BOA_L} m, G={BOA_GRAD} T/m, DX={BOA_DX} m): "
        f"C6={BOA_C6:.6e}, D66={BOA_D66:.6e}"
    )

    defect = True
    for mode in modes():
        # Control 1: HKICK moments match analytic radiation.
        hc6, hdr66, hd66 = run_moments(
            f"E: HKICK,L={COR_L},KICK={COR_KICK},SYNCH_RAD=1,ISR=1", mode
        )
        print(
            f"{mode} control HKICK moments: observed=[{hc6:.6e}, {hdr66:.6e}, {hd66:.6e}] "
            f"expected=[{COR_C6:.6e}, {COR_DR66:.6e}, {COR_D66:.6e}]"
        )
        if (
            abs(hc6 - COR_C6) > RTOL * abs(COR_C6)
            or abs(hdr66 - COR_DR66) > RTOL * COR_DR66
            or abs(hd66 - COR_D66) > RTOL * COR_D66
        ):
            sys.exit(f"{mode} HKICK moments control failed: invalid.")

        # Defect 1: EHKICK, EVKICK, EKICKER give zero radiation in moments_output while radiating in tracking.
        mode_defect = True
        for label, elem_m, elem_t in (
            (
                "EHKICK",
                f"E: EHKICK,L={COR_L},KICK={COR_KICK},SYNCH_RAD=1,ISR=1",
                f"E: EHKICK,L={COR_L},KICK={COR_KICK},SYNCH_RAD=1,ISR=0",
            ),
            (
                "EVKICK",
                f"E: EVKICK,L={COR_L},KICK={COR_KICK},SYNCH_RAD=1,ISR=1",
                f"E: EVKICK,L={COR_L},KICK={COR_KICK},SYNCH_RAD=1,ISR=0",
            ),
            (
                "EKICKER",
                f"E: EKICKER,L={COR_L},HKICK={COR_KICK},SYNCH_RAD=1,ISR=1",
                f"E: EKICKER,L={COR_L},HKICK={COR_KICK},SYNCH_RAD=1,ISR=0",
            ),
        ):
            # Use 6 particles so particle 1 is never the last particle on any worker rank (avoids the off-by-one last-particle skip in exactCorrector.c).
            trk_dp = track_first_loss(elem_t, 6, mode)
            if abs(trk_dp - COR_C6) > RTOL * abs(COR_C6):
                sys.exit(f"{mode} {label} tracking control failed (dp={trk_dp:.6e}): invalid.")
            c6, dr66, d66 = run_moments(elem_m, mode)
            print(
                f"{mode} {label} moments: observed=[{c6:.6e}, {dr66:.6e}, {d66:.6e}] "
                f"expected=[{COR_C6:.6e}, {COR_DR66:.6e}, {COR_D66:.6e}] "
                f"(tracking dp={trk_dp:.6e})"
            )
            mode_defect &= c6 == 0.0 and abs(dr66) < 1e-14 and d66 == 0.0

        # Control 2: KQUAD moments match analytic radiation for the displaced quadrupole.
        kc6, kdr66, kd66 = run_moments(
            f"E: KQUAD,L={BOA_L},K1={BOA_K1:.12g},DX={BOA_DX},SYNCH_RAD=1,ISR=1,N_SLICES=60", mode
        )
        print(
            f"{mode} control KQUAD moments: observed=[C6={kc6:.6e}, 1-R66={kdr66:.6e}, D66={kd66:.6e}] "
            f"expected=[C6={BOA_C6:.6e}, D66={BOA_D66:.6e}]"
        )
        if abs(kc6 - BOA_C6) > RTOL * abs(BOA_C6) or abs(kd66 - BOA_D66) > RTOL * BOA_D66:
            sys.exit(f"{mode} KQUAD moments control failed: invalid.")

        # Defect 2: DQCOR (displaced K1, zero steering kicks to isolate quadrupole radiation from steering kicks)
        # radiates in tracking identically to KQUAD, but gives zero in moments_output.
        dq_trk = track_first_loss(
            f"E: DQCOR,L={BOA_L},K1={BOA_K1:.12g},DX={BOA_DX},SYNCH_RAD=1,ISR=0,N_SLICES=60",
            6,
            mode,
        )
        if abs(dq_trk - BOA_C6) > RTOL * abs(BOA_C6):
            sys.exit(f"{mode} DQCOR tracking control failed (dp={dq_trk:.6e}): invalid.")
        dc6, ddr66, dd66 = run_moments(
            f"E: DQCOR,L={BOA_L},K1={BOA_K1:.12g},DX={BOA_DX},SYNCH_RAD=1,ISR=1,N_SLICES=60",
            mode,
        )
        print(
            f"{mode} DQCOR moments: observed=[C6={dc6:.6e}, 1-R66={ddr66:.6e}, D66={dd66:.6e}] "
            f"expected=[C6={BOA_C6:.6e}, D66={BOA_D66:.6e}] (tracking dp={dq_trk:.6e})"
        )
        mode_defect &= dc6 == 0.0 and abs(ddr66) < 1e-14 and dd66 == 0.0

        # Defect 3: BOFFAXE radiates in tracking but gives zero C6 and D66 in moments_output.
        boa_trk = track_first_loss(
            'E: BOFFAXE,FILENAME="boa.sdds",FIELD_COLUMN="Gradient",ORDER=1,'
            f"DX={BOA_DX},SYNCH_RAD=1,ISR=0",
            6,
            mode,
        )
        if not (0.95 * abs(BOA_C6) < abs(boa_trk) < 1.05 * abs(BOA_C6)):
            sys.exit(f"{mode} BOFFAXE tracking control failed (dp={boa_trk:.6e}): invalid.")
        bc6, bdr66, bd66 = run_moments(
            'E: BOFFAXE,FILENAME="boa.sdds",FIELD_COLUMN="Gradient",ORDER=1,'
            f"DX={BOA_DX},SYNCH_RAD=1,ISR=1",
            mode,
        )
        print(
            f"{mode} BOFFAXE moments: observed=[C6={bc6:.6e}, 1-R66={bdr66:.6e}, D66={bd66:.6e}] "
            f"expected=[C6~{BOA_C6:.6e}, D66~{BOA_D66:.6e}] (tracking dp={boa_trk:.6e})"
        )
        mode_defect &= bc6 == 0.0 and abs(bdr66) < 1e-14 and bd66 == 0.0
        defect &= mode_defect

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">EHKICK, EVKICK and EKICKER</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed<br><small class="bb-scope">EHKICK, EVKICK and EKICKER executed; BOFFAXE by source reading</small> | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed<br><small class="bb-scope">EHKICK, EVKICK, EKICKER and BOFFAXE</small> | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed<br><small class="bb-scope">DQCOR</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed<br><small class="bb-scope">DQCOR</small> | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed<br><small class="bb-scope">DQCOR</small> | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

