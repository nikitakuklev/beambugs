---
title: "OPT-51: LGBEND radiation integral I4 evaluates the sextupole term at the wrong position for negative bends and for DX"
hide:
  - toc
---

# OPT-51 — LGBEND radiation integral I4 evaluates the sextupole term at the wrong position for negative bends and for DX

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [entrance misalignment offset, src/lgbend.c:474–478](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L474-L478)<br>[saving lastX and lastXp, src/lgbend.c:585–587](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L585-L587)<br>[negative-angle sign flip, src/lgbend.c:666–672](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L666-L672)<br>[`addLgbendRadiationIntegrals`, src/lgbend.c:923–933](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L923-L933)<br>[LGBEND description, doc/lgbend.tex:1–5](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/lgbend.tex#L1-L5)<br>[misalignments, doc/lgbend.tex:44–49](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/lgbend.tex#L44-L49)<br>[radiation integrals, doc/elegant.tex:8556](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8556) |

In twiss_output with radiation_integrals=1, LGBEND evaluates the sextupole gradient in radiation integral I₄ as (x − DX)K₂, leaving internal position x unflipped for negative bends and subtracting horizontal offset DX twice (x is already in the displaced magnet frame). For a 1.3 m, ±0.12 rad single-segment LGBEND with K₂ = ±4.000 m⁻³ and entrance dispersion η = ±0.4 m, η′ = ±0.03, Elegant writes I₄ = 5.906×10⁻³ m⁻¹ for positive angle and −4.993×10⁻³ m⁻¹ for its mirror image, where Lorentz integration gives 5.453×10⁻³ m⁻¹ for both. Adding DX = 5.000 mm shifts Elegant's positive-bend I₄ by −4.227×10⁻³ m⁻¹ instead of −2.099×10⁻³ m⁻¹ (excess −2K₂·DX·I₁ = −2.131×10⁻³ m⁻¹). K₂ = 0 bends are unaffected.

Run `python OPT-51.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-51.py"

    [Download OPT-51.py](OPT-51.py)

    ```python
    """OPT-51: LGBEND radiation integral I4 evaluates the sextupole term at the wrong position for negative bends and for DX

    In twiss_output with radiation_integrals=1, LGBEND evaluates the sextupole gradient in radiation
    integral I₄ as (x − DX)K₂, leaving internal position x unflipped for negative bends and subtracting
    horizontal offset DX twice (x is already in the displaced magnet frame). For a 1.3 m, ±0.12 rad
    single-segment LGBEND with K₂ = ±4.000 m⁻³ and entrance dispersion η = ±0.4 m, η′ = ±0.03, Elegant
    writes I₄ = 5.906×10⁻³ m⁻¹ for positive angle and −4.993×10⁻³ m⁻¹ for its mirror image, where
    Lorentz integration gives 5.453×10⁻³ m⁻¹ for both. Adding DX = 5.000 mm shifts Elegant's
    positive-bend I₄ by −4.227×10⁻³ m⁻¹ instead of −2.099×10⁻³ m⁻¹ (excess
    −2K₂·DX·I₁ = −2.131×10⁻³ m⁻¹). K₂ = 0 bends are unaffected.

    The script runs `twiss_output` (`matched=0`, `radiation_integrals=1`) on a single-segment 1.3 m,
    ±0.12 rad LGBEND with K₂ = ±4 m⁻³ (isolating this defect from multi-segment un-rotation) in serial
    (and 3-rank Pelegant with `--mpi`), at DX = 0 and DX = 5 mm, plus a K₂ = 0 control. It builds two
    independent oracles — RK4 planar Lorentz integration of the hard-edge Cartesian field and tracked
    classical synchrotron-radiation loss along the dispersion orbit (`I4 = I2·(d ln(loss)/dδ − 2)`) —
    and checks both mirror asymmetry at DX = 0 and the doubled DX shift `I4(DX) − I4(0)` (in which the
    separate omitted rectangular-face term cancels).
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P_MEV = 3000.0
    P0 = P_MEV / 0.51099906  # reference momentum in m_e c
    LENGTH = 1.3
    ANGLE = 0.12
    K2_TEST = 4.0
    DX_TEST = 0.005  # 5 mm horizontal offset
    BETA_X0, ALPHA_X0 = 3.2, 0.3
    BETA_Y0, ALPHA_Y0 = 2.8, -0.1
    ETA0, ETAP0 = 0.4, 0.03
    OFFSETS = np.linspace(-2e-3, 2e-3, 5)


    def single_segment_config(sign: int, k2: float) -> str:
        """Single-segment rectangular LGBEND configuration in ASCII SDDS."""
        ang = sign * ANGLE
        rho = LENGTH / ang
        chord = 2.0 * rho * math.sin(ang / 2.0)
        half = ang / 2.0
        params = {
            "LONGIT_L": chord,
            "ANGLE": ang,
            "ENTRY_X": 0.0,
            "ENTRY_ANGLE": half,
            "EXIT_X": 0.0,
            "EXIT_ANGLE": -half,
            "K1": 0.0,
            "K2": sign * k2,
            "PREDRIFT": 0.0,
            "POSTDRIFT": 0.0,
            "ZEntry": 0.0,
            "XEntry": 0.0,
            "ZExit": chord,
            "XExit": 0.0,
            "ZVertex": chord / 2.0,
            "XVertex": chord / 2.0 * math.tan(half),
        }
        body = f"{len(params)}\n" + "".join(f"{k} {v:.17g}\n" for k, v in params.items())
        return (
            "SDDS1\n&column name=ParameterName,type=string &end\n"
            "&column name=ParameterValue,type=double &end\n&data mode=ascii &end\n" + body
        )


    def run_twiss(mode: str, sign: int, k2: float, dx: float) -> dict[str, float]:
        cfg = single_segment_config(sign, k2)
        lte = (
            f'B: LGBEND,CONFIGURATION="bend.sdds",N_SLICES=64,OPTIMIZE_FSE=0,DX={dx!r}\n'
            "BL: LINE=(B)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central_mev={P_MEV!r} &end\n"
            f"&twiss_output filename=twiss.sdds,matched=0,beta_x={BETA_X0!r},alpha_x={ALPHA_X0!r},"
            f"beta_y={BETA_Y0!r},alpha_y={ALPHA_Y0!r},eta_x={sign * ETA0!r},etap_x={sign * ETAP0!r},"
            "radiation_integrals=1 &end\n"
        )
        tw = run({"lattice.lte": lte, "run.ele": ele, "bend.sdds": cfg}, mode=mode, outputs=("twiss.sdds",))[
            "twiss.sdds"
        ]
        out = {k: float(tw[k][0]) for k in ("I1", "I2", "I3", "I4", "I5")}
        out["etax_out"] = float(tw[0, "etax"][-1])
        if not all(math.isfinite(v) for v in out.values()):
            sys.exit(f"{mode} sign={sign} k2={k2} dx={dx}: nonfinite Twiss output")
        return out


    def tracked_i4(mode: str, sign: int, k2: float, dx: float, i2: float) -> float:
        """I4 from classical synchrotron-radiation loss tracked along the dispersion orbit."""
        cfg = single_segment_config(sign, k2)
        lte = (
            f'B: LGBEND,CONFIGURATION="bend.sdds",N_SLICES=64,OPTIMIZE_FSE=0,DX={dx!r},SYNCH_RAD=1\n'
            "BL: LINE=(B)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central_mev={P_MEV!r},"
            "output=out.sdds &end\n&run_control &end\n&sdds_beam input=beam.sdds &end\n&track &end\n"
        )
        beam = {
            "x": sign * ETA0 * OFFSETS,
            "xp": sign * ETAP0 * OFFSETS,
            "p": P0 * (1.0 + OFFSETS),
            "particleID": np.arange(1, len(OFFSETS) + 1),
        }
        out = particles(
            run(
                {"lattice.lte": lte, "run.ele": ele, "bend.sdds": cfg},
                mode=mode,
                beams={"beam.sdds": beam},
            )["out.sdds"]
        )
        loss = 1.0 + OFFSETS - out["p"] / P0
        slope = float(
            np.polynomial.polynomial.polyfit(OFFSETS, np.log(loss / loss[len(OFFSETS) // 2]), 4)[1]
        )
        return i2 * (slope - 2.0)


    def lorentz_oracle(sign: int, k2: float, dx: float) -> tuple[float, float, float]:
        """Planar RK4 Lorentz integration of b(X) = h0 + (k2/2)*(X - dx)^2 across the rectangular magnet.

        Integrates int b(X(Z))^2 dl along rays entering with (x_b, xp_b) = sign*(eta0, etap0)*delta.
        Then I2 = int b^2 dl at delta = 0 and I4 = d/ddelta [int b^2 dl] at delta = 0 (exact including
        rectangular face terms).
        """
        ang = sign * ANGLE
        h0 = ang / LENGTH
        chord = 2.0 * abs(LENGTH / ang) * math.sin(abs(ang) / 2.0)
        a0 = ang / 2.0
        k2s = sign * k2

        def trace(delta: float) -> tuple[float, float]:
            xb = sign * ETA0 * delta
            xpb = sign * ETAP0 * delta
            ain = a0 + math.atan(xpb)
            # Drift from the tilted entrance beam plane to the Z = 0 magnet face.
            x = xb * math.cos(a0) + xb * math.sin(a0) * math.tan(ain)
            sa = math.sin(ain)
            n_steps = 512
            dz = chord / n_steps
            int_b2 = 0.0

            def deriv(xv: float, sav: float) -> tuple[float, float, float]:
                ca = math.sqrt(1.0 - sav * sav)
                b = h0 + 0.5 * k2s * (xv - dx) ** 2
                return sav / ca, -b / (1.0 + delta), (b * b) / ca

            for _ in range(n_steps):
                k1x, k1s, k1b = deriv(x, sa)
                k2x, k2s_, k2b = deriv(x + 0.5 * dz * k1x, sa + 0.5 * dz * k1s)
                k3x, k3s, k3b = deriv(x + 0.5 * dz * k2x, sa + 0.5 * dz * k2s_)
                k4x, k4s, k4b = deriv(x + dz * k3x, sa + dz * k3s)
                x += (dz / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
                sa += (dz / 6.0) * (k1s + 2.0 * k2s_ + 2.0 * k3s + k4s)
                int_b2 += (dz / 6.0) * (k1b + 2.0 * k2b + 2.0 * k3b + k4b)

            aout = math.asin(sa)
            t = x * math.sin(a0) / math.cos(aout + a0)
            xb_out = (x + t * math.sin(aout)) * math.cos(a0) + (t * math.cos(aout)) * math.sin(a0)
            return int_b2, xb_out

        b0, _ = trace(0.0)
        dh = 1e-4
        bp, xp = trace(+dh)
        bm, xm = trace(-dh)
        return b0, (bp - bm) / (2.0 * dh), (xp - xm) / (2.0 * dh)


    def main() -> None:
        defect = False
        i2_l_pos, i4_l_pos, eta_l_pos = lorentz_oracle(+1, K2_TEST, 0.0)
        i2_l_neg, i4_l_neg, eta_l_neg = lorentz_oracle(-1, K2_TEST, 0.0)
        i2_l_dx, i4_l_dx, eta_l_dx = lorentz_oracle(+1, K2_TEST, DX_TEST)
        if not (np.isclose(i2_l_pos, i2_l_neg, rtol=1e-10) and np.isclose(i4_l_pos, i4_l_neg, rtol=1e-10)):
            sys.exit("Lorentz oracle broke mirror symmetry")

        for mode in modes():
            # Control: K2 = 0 single-segment mirror pair has identical I4, and DX has no effect.
            c_pos = run_twiss(mode, +1, 0.0, 0.0)
            c_neg = run_twiss(mode, -1, 0.0, 0.0)
            c_dx = run_twiss(mode, +1, 0.0, DX_TEST)
            if not (
                np.isclose(c_pos["I4"], c_neg["I4"], rtol=1e-12)
                and np.isclose(c_pos["I4"], c_dx["I4"], rtol=1e-12)
            ):
                sys.exit(f"{mode} K2=0 control failed")
            print(
                f"{mode} K2=0 control: I4(+)={c_pos['I4']:.7g}, I4(-)={c_neg['I4']:.7g}, "
                f"I4(DX=5mm)={c_dx['I4']:.7g} 1/m"
            )

            # Part B: K2 = +-4, DX = 0 mirror asymmetry (unflipped lastX for negative bend).
            pos = run_twiss(mode, +1, K2_TEST, 0.0)
            neg = run_twiss(mode, -1, K2_TEST, 0.0)
            trk_pos = tracked_i4(mode, +1, K2_TEST, 0.0, pos["I2"])
            trk_neg = tracked_i4(mode, -1, K2_TEST, 0.0, neg["I2"])
            for k in ("I1", "I2", "I3", "I5"):
                if not np.isclose(pos[k], neg[k], rtol=1e-12, atol=1e-15):
                    sys.exit(f"{mode} K2 mirror pair differs in {k}: {pos[k]} vs {neg[k]}")
            if not (
                np.isclose(pos["etax_out"], eta_l_pos, rtol=1e-6)
                and np.isclose(neg["etax_out"], eta_l_neg, rtol=1e-6)
                and np.isclose(pos["I2"], i2_l_pos, rtol=1e-5)
                and np.isclose(trk_pos, i4_l_pos, rtol=2e-3)
                and np.isclose(trk_neg, i4_l_neg, rtol=2e-3)
            ):
                sys.exit(f"{mode} Lorentz/tracked-loss oracle validation failed at DX=0")
            print(
                f"{mode} negative-bend mirror pair (K2=+-4, DX=0): "
                f"I4(+)={pos['I4']:.7g} 1/m, I4(-)={neg['I4']:.7g} 1/m, "
                f"diff={neg['I4'] - pos['I4']:.7g} 1/m (expected=0; "
                f"Lorentz={i4_l_pos:.7g}, tracked loss={trk_pos:.7g} 1/m)"
            )
            defect |= abs(neg["I4"] - pos["I4"]) > 1e-3

            # Part C: DX = 5 mm on positive bend (DX subtracted twice in (lastX - dx)*K2).
            dx_res = run_twiss(mode, +1, K2_TEST, DX_TEST)
            trk_dx = tracked_i4(mode, +1, K2_TEST, DX_TEST, dx_res["I2"])
            if not (
                np.isclose(dx_res["etax_out"], eta_l_dx, rtol=1e-6)
                and np.isclose(dx_res["I2"], i2_l_dx, rtol=1e-5)
                and np.isclose(trk_dx, i4_l_dx, rtol=2e-3)
            ):
                sys.exit(f"{mode} Lorentz/tracked-loss oracle validation failed at DX=5mm")
            d_obs = dx_res["I4"] - pos["I4"]
            d_lor = i4_l_dx - i4_l_pos
            d_trk = trk_dx - trk_pos
            excess_pred = -2.0 * K2_TEST * DX_TEST * dx_res["I1"]
            print(
                f"{mode} DX=5mm shift dI4 = I4(DX)-I4(0): observed={d_obs:.7g} 1/m, "
                f"expected(Lorentz)={d_lor:.7g} 1/m, tracked loss={d_trk:.7g} 1/m; "
                f"excess={d_obs - d_lor:.7g} vs -2*K2*DX*I1={excess_pred:.7g} 1/m"
            )
            defect |= abs(d_obs - d_lor) > 0.5 * abs(excess_pred)

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

