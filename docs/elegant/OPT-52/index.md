---
title: "OPT-52: Unmatched momentum compaction (alphac, alphac2, alphac3 with matched=0) uses exit dispersion instead of entrance dispersion"
hide:
  - toc
---

# OPT-52 — Unmatched momentum compaction (alphac, alphac2, alphac3 with matched=0) uses exit dispersion instead of entrance dispersion

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`alpha1` contraction, src/twiss.cc:2370–2376](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L2370-L2376)<br>[`alpha2` and `alpha3` dispersion vector, src/twiss.cc:2377–2414](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L2377-L2414)<br>[momentum compaction parameters, doc/elegant.tex:8548–8551](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8548-L8551)<br>[matched parameter, doc/elegant.tex:8370–8372](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8370-L8372) |

With matched=0, twiss_output contracts the concatenated path-length map with the beamline's exit dispersion instead of the supplied entrance dispersion when computing momentum compaction (alphac, alphac2 and alphac3). For a 1 m, 0.1 rad sector bend (SBEN) entered with zero dispersion, exact circular geometry and tracking give alphac = 1.666×10⁻³ and alphac2 = 0, whereas Elegant writes 1.164×10⁻² (seven times too large) and 9.963×10⁻³. With entrance dispersion η₀ = 0.4 m and slope η₀′ = 0.03, exact geometry gives alphac = 4.310×10⁻² and alphac2 = 1.948×10⁻³, whereas Elegant writes 5.566×10⁻² and 1.417×10⁻². Periodic lines (matched=1) and unmatched lines with equal entrance and exit dispersion (such as η₀ = 10 m, η₀′ = 0 here) are unaffected.

Run `python OPT-52.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-52.py"

    [Download OPT-52.py](OPT-52.py)

    ```python
    """OPT-52: Unmatched momentum compaction (alphac, alphac2, alphac3 with matched=0) uses exit dispersion instead of entrance dispersion

    With matched=0, twiss_output contracts the concatenated path-length map with the beamline's exit
    dispersion instead of the supplied entrance dispersion when computing momentum compaction (alphac,
    alphac2 and alphac3). For a 1 m, 0.1 rad sector bend (SBEN) entered with zero dispersion, exact
    circular geometry and tracking give alphac = 1.666×10⁻³ and alphac2 = 0, whereas Elegant writes
    1.164×10⁻² (seven times too large) and 9.963×10⁻³. With entrance dispersion η₀ = 0.4 m and slope
    η₀′ = 0.03, exact geometry gives alphac = 4.310×10⁻² and alphac2 = 1.948×10⁻³, whereas Elegant
    writes 5.566×10⁻² and 1.417×10⁻². Periodic lines (matched=1) and unmatched lines with equal
    entrance and exit dispersion (such as η₀ = 10 m, η₀′ = 0 here) are unaffected.

    The script runs `twiss_output` (`matched=0`, `concat_order=2`) on a 1 m, 0.1 rad sector bend (SBEN)
    in serial (and 3-rank Pelegant with `--mpi`) at three entrance dispersion states: (0, 0), (0.4 m,
    0.03) and the fixed-point control (ρ = 10 m, 0) where entrance dispersion equals exit dispersion. It
    compares Elegant's `alphac` and `alphac2` against exact circular-arc path-length derivatives and
    polynomial fits to Elegant's own particle tracking, and verifies that contracting R₅j with the exit
    dispersion reproduces Elegant's erroneous `alphac`.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P_CENTRAL = 3000.0
    C_LIGHT = 299792458.0
    LENGTH = 1.0
    ANGLE = 0.1
    RHO = LENGTH / ANGLE
    DELTAS = np.linspace(-2e-3, 2e-3, 9)


    def exact_circle_compaction(eta0: float, etap0: float) -> tuple[float, float]:
        """Exact alphac and alphac2 of a sector bend from circular-arc geometry.

        Reference arc has radius RHO centered at (0, 0), entering at (RHO, 0) with tangent (0, 1) and
        exiting along the ray at angle ANGLE. A particle of momentum offset delta enters at
        (RHO + eta0*delta, 0) with slope dx/dz = etap0*delta and travels on a circle of radius
        R = RHO * (1 + delta).
        """
        s_vals = []
        for d in DELTAS:
            x0 = eta0 * d
            xp0 = etap0 * d
            r_part = RHO * (1.0 + d)
            a = math.atan(xp0)
            # Circle center for unit tangent (sin a, cos a) bending toward -x:
            xc = (RHO + x0) - r_part * math.cos(a)
            zc = r_part * math.sin(a)
            # Exit plane X*sin(ANGLE) - Z*cos(ANGLE) = 0 -> R*sin(ANGLE - psi1) = zc*cos(ANGLE) - xc*sin(ANGLE).
            rhs = (zc * math.cos(ANGLE) - xc * math.sin(ANGLE)) / r_part
            psi1 = ANGLE - math.asin(rhs)
            s_vals.append(r_part * (psi1 + a))
        coef = np.polynomial.polynomial.polyfit(DELTAS, (np.asarray(s_vals) - LENGTH) / LENGTH, 4)
        return float(coef[1]), float(coef[2])


    def run_case(mode: str, eta0: float, etap0: float) -> tuple[float, float, float, float, float, float]:
        """Return Twiss (alphac, alphac2, etax_out, etaxp_out) and tracked (alphac, alphac2)."""
        lte = f"B: SBEN,L={LENGTH!r},ANGLE={ANGLE!r}\nBL: LINE=(B)\n"
        ele_tw = (
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P_CENTRAL!r},"
            "default_order=2 &end\n"
            "&twiss_output filename=twiss.sdds,matched=0,concat_order=2,"
            f"beta_x=2,beta_y=2,eta_x={eta0!r},etap_x={etap0!r} &end\n"
        )
        tw = run({"lattice.lte": lte, "run.ele": ele_tw}, mode=mode, outputs=("twiss.sdds",))[
            "twiss.sdds"
        ]
        a1 = float(tw["alphac"][0])
        a2 = float(tw["alphac2"][0])
        ex_out = float(tw[0, "etax"][-1])
        exp_out = float(tw[0, "etaxp"][-1])

        beam = {
            "x": eta0 * DELTAS,
            "xp": etap0 * DELTAS,
            "p": P_CENTRAL * (1.0 + DELTAS),
            "particleID": np.arange(1, len(DELTAS) + 1),
        }
        ele_tr = (
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P_CENTRAL!r},"
            "default_order=2,output=out.sdds &end\n"
            "&run_control &end\n&sdds_beam input=beam.sdds &end\n&track &end\n"
        )
        out = particles(
            run({"lattice.lte": lte, "run.ele": ele_tr}, mode=mode, beams={"beam.sdds": beam})[
                "out.sdds"
            ]
        )
        p_abs = out["p"]
        beta_rel = p_abs / np.sqrt(1.0 + p_abs**2)
        s_trk = out["t"] * beta_rel * C_LIGHT
        coef_trk = np.polynomial.polynomial.polyfit(DELTAS, (s_trk - LENGTH) / LENGTH, 4)
        return a1, a2, ex_out, exp_out, float(coef_trk[1]), float(coef_trk[2])


    def main() -> None:
        defect = False
        r51 = math.sin(ANGLE)
        r52 = RHO * (1.0 - math.cos(ANGLE))
        r56 = RHO * (ANGLE - math.sin(ANGLE))

        for mode in modes():
            # Control: entrance (rho, 0) is a dispersion fixed point (eta_out == eta_in),
            # giving exact circular path s(delta) = L*(1 + delta) -> alphac = 1, alphac2 = 0.
            c_a1, c_a2, c_ex, c_exp, c_t1, c_t2 = run_case(mode, RHO, 0.0)
            g_c1, g_c2 = exact_circle_compaction(RHO, 0.0)
            if not (
                np.isclose(c_ex, RHO, rtol=1e-12)
                and abs(c_exp) < 1e-12
                and np.isclose(c_a1, 1.0, rtol=1e-12)
                and abs(c_a2) < 1e-12
                and np.isclose(c_t1, g_c1, rtol=1e-7)
                and abs(c_t2 - g_c2) < 1e-7
            ):
                sys.exit(f"{mode} fixed-point control (eta0=rho, etap0=0) failed")
            print(
                f"{mode} control eta0=(10, 0) [eta_out=eta_in]: "
                f"alphac={c_a1:.10g} (exact={g_c1:.10g}), alphac2={c_a2:.6g} (exact=0)"
            )

            # Trigger cases: entrance dispersion differs from exit dispersion.
            for eta0, etap0 in ((0.0, 0.0), (0.4, 0.03)):
                a1, a2, ex_out, exp_out, t1, t2 = run_case(mode, eta0, etap0)
                g1, g2 = exact_circle_compaction(eta0, etap0)
                if not (np.isclose(t1, g1, rtol=1e-7, atol=1e-9) and np.isclose(t2, g2, rtol=1e-5, atol=1e-8)):
                    sys.exit(f"{mode} eta0=({eta0},{etap0}): tracked oracle disagrees with exact geometry")
                exit_pred = (r56 + r51 * ex_out + r52 * exp_out) / LENGTH
                print(
                    f"{mode} eta0=({eta0:g}, {etap0:g}): "
                    f"alphac observed={a1:.10g} expected={g1:.10g} "
                    f"(tracked={t1:.10g}, exit-eta formula={exit_pred:.10g}); "
                    f"alphac2 observed={a2:.10g} expected={g2:.10g} (tracked={t2:.10g})"
                )
                defect |= abs(a1 - g1) > 1e-4 or abs(a2 - g2) > 1e-4

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

