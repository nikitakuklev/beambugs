---
title: "OPT-67: moments_output silently omits radiation of KSBEND, NIBEND, KQUSE, KOCT and MULT"
hide:
  - toc
---

# OPT-67 — moments_output silently omits radiation of KSBEND, NIBEND, KQUSE, KOCT and MULT

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">known-limitation</span> <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Source | [`accumulateRadiationMatrices` radiation gate, src/compute_matrices.c:383–411](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L383-L411)<br>[`IS_RADIATOR` macro, src/track.h:4216–4220](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track.h#L4216-L4220)<br>[`determineRadiationMatrix` switch, src/analyze.c:1772–2131](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L1772-L2131)<br>[`determineRadiationMatrix1` switch, src/analyze.c:2277–2355](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L2277-L2355)<br>[`KSBEND` `SYNCH_RAD`, src/track_data.c:1242](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1242)<br>[`track_through_kick_sbend`, src/kick_sbend.c:116–119](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/kick_sbend.c#L116-L119)<br>[`kick_sbend_derivs`, src/kick_sbend.c:445–446](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/kick_sbend.c#L445-L446)<br>[`NIBEND` `SYNCH_RAD`, src/track_data.c:1403](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1403)<br>[`track_through_lorentz` setup, src/lorentz.c:851–854](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lorentz.c#L851-L854)<br>[`lorentz` radiation derivative, src/lorentz.c:1429–1430](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lorentz.c#L1429-L1430)<br>[`KQUSE` flags, src/track_data.c:3427–3428](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3427-L3428)<br>[`KOCT` flags, src/track_data.c:1212–1213](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1212-L1213)<br>[`multipole_tracking2` `T_KOCT` and `T_KQUSE`, src/multipole.c:1017–1078](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1017-L1078)<br>[`MULT` `SYNCH_RAD`, src/track_data.c:515](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L515)<br>[`multipole_tracking` radiation setup, src/multipole.c:393–396](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L393-L396)<br>[`moments_output` `radiation`, doc/elegant.tex:5885–5889](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L5885-L5889)<br>[`moments_output` description, doc/elegant.tex:5924–5925](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L5924-L5925)<br>[`GFWIGGLER` exclusion, doc/gfwiggler.tex:1–2](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/gfwiggler.tex#L1-L2)<br>[`UKICKMAP` exclusion, doc/ukickmap.tex:46–47](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ukickmap.tex#L46-L47) |

Running `moments_output` with `radiation=1` silently returns zero energy loss C₆, damping 1 − R₆₆ and quantum diffusion D₆₆ for `KSBEND`, `NIBEND`, `KQUSE`, `KOCT` and `MULT`, even with `SYNCH_RAD=1` (and `ISR=1` on `KQUSE` and `KOCT`). None is in `IS_RADIATOR` or `determineRadiationMatrix`, and none carries a documented exclusion from `moments_output`, though all five radiate in tracking. At reference momentum p₀ = 20000 mₑc, a 0.5000 m, 0.01000 rad `KSBEND` or `NIBEND` loses −3.006×10⁻⁶ in tracking—matching analytic integrals, `CSBEND` and `SBEN` (D₆₆ = 1.843×10⁻¹¹)—yet reports zero in `moments_output`. Displaced by 5.000 mm over 0.06000 m, `KQUSE` and `MULT` (100.0 T/m) lose −1.933×10⁻⁷ and `KOCT` (octupole strength K₃ = 5.000×10⁵ m⁻⁴) loses −9.710×10⁻⁸ in tracking while `moments_output` reports zero.

Run `python OPT-67.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-67.py"

    [Download OPT-67.py](OPT-67.py)

    ```python
    """OPT-67: moments_output silently omits radiation of KSBEND, NIBEND, KQUSE, KOCT and MULT

    Running `moments_output` with `radiation=1` silently returns zero energy loss C₆, damping 1 − R₆₆
    and quantum diffusion D₆₆ for `KSBEND`, `NIBEND`, `KQUSE`, `KOCT` and `MULT`, even with
    `SYNCH_RAD=1` (and `ISR=1` on `KQUSE` and `KOCT`). None is in `IS_RADIATOR` or
    `determineRadiationMatrix`, and none carries a documented exclusion from `moments_output`, though
    all five radiate in tracking. At reference momentum p₀ = 20000 mₑc, a 0.5000 m, 0.01000 rad
    `KSBEND` or `NIBEND` loses −3.006×10⁻⁶ in tracking—matching analytic integrals, `CSBEND` and
    `SBEN` (D₆₆ = 1.843×10⁻¹¹)—yet reports zero in `moments_output`. Displaced by 5.000 mm over
    0.06000 m, `KQUSE` and `MULT` (100.0 T/m) lose −1.933×10⁻⁷ and `KOCT` (octupole strength
    K₃ = 5.000×10⁵ m⁻⁴) loses −9.710×10⁻⁸ in tracking while `moments_output` reports zero.

    The script runs `moments_output` (`matched=0`, `equilibrium=0`, `radiation=1`) in serial Elegant
    (and with `--mpi`, 3-rank Pelegant) on `KSBEND`, `NIBEND`, `KQUSE`, `KOCT`, and `MULT` with
    `SYNCH_RAD=1` (and `ISR=1` for `KQUSE` and `KOCT`), verifying zero C₆, 1 − R₆₆, and D₆₆ with exit
    status 0 and no radiation warning. Each element is checked against single-pass tracking (with
    `SYNCH_RAD=1`, `ISR=0`), analytic uniform-bend or RK4 paraxial-multipole radiation integrals, and
    `CSBEND`, `SBEN`, and `KQUAD` moments controls.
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
    BRHO = P0 * ME_EV / C_LIGHT
    RTOL = 1e-3

    # Uniform-bend parameters (L = 0.5 m, angle = 0.01 rad -> 1/rho = 0.02 m^-1).
    B_L, B_ANG = 0.5, 0.01
    B_INV_RHO = B_ANG / B_L
    B_C6 = -(2.0 / 3.0) * RE * GAMMA**3 * B_L * B_INV_RHO**2
    # Fixed-field loss scales as (1 + delta)^2, so 1 - R66 = -2 * C6.
    B_DR66 = -2.0 * B_C6
    B_D66 = (55.0 / (24.0 * math.sqrt(3.0))) * RE * LAMBDA_C * GAMMA**5 * B_L * B_INV_RHO**3

    # Displaced multipole parameters (L = 0.06 m, DX = 5 mm).
    M_L, M_DX = 0.06, 0.005
    Q_GRAD = 100.0  # T/m
    Q_K1 = Q_GRAD / BRHO
    O_K3 = 5.0e5  # m^-4


    def rk4_multipole_expected(order: int, kn: float) -> tuple[float, float]:
        """RK4 paraxial orbit and radiation integrals for normal multipole By/Brho = Kn/n! * (x - DX)^n."""
        steps = 1200
        ds = M_L / steps
        fact = float(math.factorial(order))

        def rhs(state: np.ndarray) -> np.ndarray:
            h = (kn / fact) * ((float(state[0]) - M_DX) ** order)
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


    def run_moments(elem_def: str, mode: str) -> tuple[float, float, float, list[str]]:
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
        res = run({"lattice.lte": lattice, "run.ele": commands}, mode, outputs=("mat.sdds",))
        mat = res["mat.sdds"]
        c6 = float(np.asarray(mat[0, "C6"], float)[0])
        dr66 = 1.0 - float(np.asarray(mat[0, "R66"], float)[0])
        d66 = float(np.asarray(mat[0, "D66"], float)[0])
        warns = [
            ln.strip()
            for ln in res["log"].splitlines()
            if any(tok in ln.lower() for tok in ("warning", "not supported", "omitted", "radiation"))
            and not ln.strip().startswith(("radiation", "&moments_output"))
        ]
        return c6, dr66, d66, warns


    def track_loss(elem_def: str, mode: str) -> float:
        lattice = f"M0: MARK\n{elem_def}\nBL: LINE=(M0,E)\n"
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


    Q_C6, Q_D66 = rk4_multipole_expected(1, Q_K1)
    O_C6, O_D66 = rk4_multipole_expected(3, O_K3)
    print(
        f"analytic bend (L={B_L} m, angle={B_ANG} rad, p0={P0:g} m_e c): "
        f"C6={B_C6:.6e}, 1-R66={B_DR66:.6e}, D66={B_D66:.6e}"
    )
    print(
        f"analytic displaced quad (L={M_L} m, G={Q_GRAD} T/m, DX={M_DX} m): "
        f"C6={Q_C6:.6e}, D66={Q_D66:.6e}"
    )
    print(
        f"analytic displaced oct (L={M_L} m, K3={O_K3:g} m^-4, DX={M_DX} m): "
        f"C6={O_C6:.6e}, D66={O_D66:.6e}"
    )

    defect = True
    for mode in modes():
        # Dipole controls: CSBEND and SBEN match analytic radiation in moments_output.
        for label, edef in (
            ("CSBEND", f"E: CSBEND,L={B_L},ANGLE={B_ANG},SYNCH_RAD=1,ISR=1,N_SLICES=20"),
            ("SBEN", f"E: SBEN,L={B_L},ANGLE={B_ANG}"),
        ):
            c6, dr66, d66, _ = run_moments(edef, mode)
            print(
                f"{mode} control {label} moments: observed=[{c6:.6e}, {dr66:.6e}, {d66:.6e}] "
                f"expected=[{B_C6:.6e}, {B_DR66:.6e}, {B_D66:.6e}]"
            )
            if (
                abs(c6 - B_C6) > RTOL * abs(B_C6)
                or abs(dr66 - B_DR66) > RTOL * B_DR66
                or abs(d66 - B_D66) > RTOL * B_D66
            ):
                sys.exit(f"{mode} {label} moments control failed: invalid.")

        # Quadrupole control: KQUAD matches RK4 displaced-quadrupole radiation in moments_output.
        kc6, kdr66, kd66, _ = run_moments(
            f"E: KQUAD,L={M_L},K1={Q_K1:.12g},DX={M_DX},SYNCH_RAD=1,ISR=1,N_SLICES=60", mode
        )
        print(
            f"{mode} control KQUAD moments: observed=[C6={kc6:.6e}, 1-R66={kdr66:.6e}, D66={kd66:.6e}] "
            f"expected=[C6={Q_C6:.6e}, D66={Q_D66:.6e}]"
        )
        if abs(kc6 - Q_C6) > RTOL * abs(Q_C6) or abs(kd66 - Q_D66) > RTOL * Q_D66:
            sys.exit(f"{mode} KQUAD moments control failed: invalid.")

        # Defect elements: all five radiate in tracking but silently report zero in moments_output.
        cases = (
            (
                "KSBEND",
                f"E: KSBEND,L={B_L},ANGLE={B_ANG},SYNCH_RAD=1,N_KICKS=40",
                f"E: KSBEND,L={B_L},ANGLE={B_ANG},SYNCH_RAD=1,N_KICKS=40",
                B_C6,
                B_D66,
            ),
            (
                "NIBEND",
                f'E: NIBEND,L={B_L},ANGLE={B_ANG},MODEL="hard-edge",SYNCH_RAD=1',
                f'E: NIBEND,L={B_L},ANGLE={B_ANG},MODEL="hard-edge",SYNCH_RAD=1',
                B_C6,
                B_D66,
            ),
            (
                "KQUSE",
                f"E: KQUSE,L={M_L},K1={Q_K1:.12g},DX={M_DX},SYNCH_RAD=1,ISR=1,N_SLICES=60",
                f"E: KQUSE,L={M_L},K1={Q_K1:.12g},DX={M_DX},SYNCH_RAD=1,ISR=0,N_SLICES=60",
                Q_C6,
                Q_D66,
            ),
            (
                "KOCT",
                f"E: KOCT,L={M_L},K3={O_K3:g},DX={M_DX},SYNCH_RAD=1,ISR=1,N_SLICES=60",
                f"E: KOCT,L={M_L},K3={O_K3:g},DX={M_DX},SYNCH_RAD=1,ISR=0,N_SLICES=60",
                O_C6,
                O_D66,
            ),
            (
                "MULT",
                f"E: MULT,L={M_L},ORDER=1,KNL={Q_K1 * M_L:.12g},DX={M_DX},SYNCH_RAD=1,N_SLICES=60",
                f"E: MULT,L={M_L},ORDER=1,KNL={Q_K1 * M_L:.12g},DX={M_DX},SYNCH_RAD=1,N_SLICES=60",
                Q_C6,
                Q_D66,
            ),
        )
        for label, edef_m, edef_t, exp_c6, exp_d66 in cases:
            dp = track_loss(edef_t, mode)
            if abs(dp - exp_c6) > RTOL * abs(exp_c6):
                sys.exit(
                    f"{mode} {label} tracking control failed (dp={dp:.6e}, expected={exp_c6:.6e}): invalid."
                )
            c6, dr66, d66, warns = run_moments(edef_m, mode)
            print(
                f"{mode} {label} moments: observed=[C6={c6:.6e}, 1-R66={dr66:.6e}, D66={d66:.6e}] "
                f"expected=[C6={exp_c6:.6e}, D66={exp_d66:.6e}] "
                f"(tracking dp={dp:.6e}, warnings={len(warns)})"
            )
            defect &= c6 == 0.0 and abs(dr66) < 1e-14 and d66 == 0.0 and len(warns) == 0

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

