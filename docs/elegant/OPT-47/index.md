---
title: "OPT-47: LGBEND gradients and sextupoles are omitted from resonance driving terms"
hide:
  - toc
---

# OPT-47 — LGBEND gradients and sextupoles are omitted from resonance driving terms

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`computeSDrivingTerms`, src/twiss.cc:5291–5336](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L5291-L5336)<br>[`computeDrivingTerms`, src/twiss.cc:5495–5547](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L5495-L5547)<br>[compute_driving_terms, doc/elegant.tex:8470–8473](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8470-L8473)<br>[s_dependent_driving_terms_file, doc/elegant.tex:8478–8483](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8478-L8483)<br>[LGBEND description, doc/lgbend.tex:1–5](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/lgbend.tex#L1-L5) |

With compute_driving_terms or s_dependent_driving_terms_file, twiss_output omits all LGBEND (multi-segment straight-pole bend) elements from resonance driving terms and driving-term tune shifts with amplitude. In a periodic FODO cell with two 1 m, 0.1 rad, two-segment LGBEND magnets carrying sextupole strength K₂ = 2.000 m⁻³, horizontal chromaticity moves from −0.3060 to +0.04411, yet |h₂₁₀₀₀|, |h₃₀₀₀₀|, dνₓ/dJₓ and the s-dependent peak |f₃₀₀₀₀| are all zero, where ν is tune and J is betatron action; analytic driving-term sums and an equivalent CCBEND give 1.274, 0.1193, −8.440 m⁻¹ and 0.3563. With segment gradient K₁ = −0.2500 m⁻² and K₂ = 0, Re h₁₁₀₀₁ is −2.463 (the quadrupoles alone) instead of −1.204. CCBEND and the other bend types are included.

Run `python OPT-47.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-47.py"

    [Download OPT-47.py](OPT-47.py)

    ```python
    """OPT-47: LGBEND gradients and sextupoles are omitted from resonance driving terms

    With compute_driving_terms or s_dependent_driving_terms_file, twiss_output omits all LGBEND
    (multi-segment straight-pole bend) elements from resonance driving terms and driving-term tune
    shifts with amplitude. In a periodic FODO cell with two 1 m, 0.1 rad, two-segment LGBEND magnets
    carrying sextupole strength K₂ = 2.000 m⁻³, horizontal chromaticity moves from −0.3060 to +0.04411,
    yet |h₂₁₀₀₀|, |h₃₀₀₀₀|, dνₓ/dJₓ and the s-dependent peak |f₃₀₀₀₀| are all zero, where ν is tune and
    J is betatron action; analytic driving-term sums and an equivalent CCBEND give 1.274, 0.1193,
    −8.440 m⁻¹ and 0.3563. With segment gradient K₁ = −0.2500 m⁻² and K₂ = 0, Re h₁₁₀₀₁ is −2.463 (the
    quadrupoles alone) instead of −1.204. CCBEND and the other bend types are included.

    The script runs `twiss_output` with `matched=1`, `compute_driving_terms=1` and
    `s_dependent_driving_terms_file` on a periodic FODO cell containing two 1 m, 0.1 rad, two-segment
    LGBEND magnets in serial (and 3-rank Pelegant with `--mpi`). It tests a uniform control (K₁ = K₂ =
    0), a sextupole-bearing LGBEND (K₂ = 2 m⁻³) and a gradient LGBEND (K₁ = −0.25 m⁻²), comparing global
    and s-dependent driving terms against endpoint-averaged analytic sums from the cell's Twiss
    functions and against an equivalent CCBEND (with `FRINGEMODEL=1`) whose linear optics and
    chromaticities match the LGBEND cell.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, run, verdict

    P_CENTRAL = 3000.0
    L_BEND = 1.0
    ANGLE = 0.1
    K1_QF = 2.2
    K1_QD = -1.8
    L_QUAD = 0.3
    K2_TEST = 2.0
    K1_TEST = -0.25


    def two_segment_lgbend_config(length: float, angle: float, k1: float, k2: float) -> str:
        """Two-segment uniform-geometry rectangular LGBEND configuration in ASCII SDDS."""
        rho = length / angle
        chord = 2.0 * rho * math.sin(angle / 2.0)
        half = angle / 2.0
        seg1 = {
            "LONGIT_L": chord / 2.0,
            "ANGLE": half,
            "ENTRY_X": 0.0,
            "ENTRY_ANGLE": half,
            "EXIT_X": rho * (1.0 - math.cos(half)),
            "EXIT_ANGLE": 0.0,
            "K1": k1,
            "K2": k2,
            "PREDRIFT": 0.0,
            "ZEntry": 0.0,
            "XEntry": 0.0,
            "ZExit": chord,
            "XExit": 0.0,
            "ZVertex": chord / 2.0,
            "XVertex": chord / 2.0 * math.tan(half),
        }
        seg2 = {
            "LONGIT_L": chord / 2.0,
            "ANGLE": half,
            "EXIT_X": 0.0,
            "EXIT_ANGLE": -half,
            "K1": k1,
            "K2": k2,
            "POSTDRIFT": 0.0,
        }
        pages = "".join(
            f"{len(seg)}\n" + "".join(f"{k} {v:.17g}\n" for k, v in seg.items()) for seg in (seg1, seg2)
        )
        return (
            "SDDS1\n&column name=ParameterName,type=string &end\n"
            "&column name=ParameterValue,type=double &end\n&data mode=ascii &end\n" + pages
        )


    def run_cell(mode: str, kind: str, k1: float, k2: float) -> tuple[dict[str, float], dict[str, float]]:
        """Run one matched FODO cell and return observed parameters plus analytic driving-term sums."""
        files: dict[str, str] = {}
        if kind == "LGBEND":
            files["bend.sdds"] = two_segment_lgbend_config(L_BEND, ANGLE, k1, k2)
            bend_def = 'B: LGBEND,CONFIGURATION="bend.sdds",N_SLICES=32,OPTIMIZE_FSE=0'
        else:
            bend_def = (
                f"B: CCBEND,L={L_BEND!r},ANGLE={ANGLE!r},K1={k1!r},K2={k2!r},"
                "N_SLICES=32,OPTIMIZE_FSE=0,OPTIMIZE_DX=0,FRINGEMODEL=1"
            )
        lte = (
            f"QF: QUAD,L={L_QUAD!r},K1={K1_QF!r}\n"
            f"QD: QUAD,L={L_QUAD!r},K1={K1_QD!r}\n"
            "D: DRIF,L=0.5\n"
            f"{bend_def}\n"
            "O: MARK\n"
            "BL: LINE=(QF,D,B,D,QD,D,B,D,O)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P_CENTRAL!r} &end\n"
            "&twiss_output filename=twiss.sdds,matched=1,compute_driving_terms=1,"
            "s_dependent_driving_terms_file=f.sdds &end\n"
        )
        files["lattice.lte"] = lte
        files["run.ele"] = ele
        res = run(files, mode=mode, outputs=("twiss.sdds", "f.sdds"))
        tw, fs = res["twiss.sdds"], res["f.sdds"]

        obs = {
            "nux": float(tw["nux"][0]),
            "nuy": float(tw["nuy"][0]),
            "dnux/dp": float(tw["dnux/dp"][0]),
            "dnuy/dp": float(tw["dnuy/dp"][0]),
            "h21000": float(tw["h21000"][0]),
            "h30000": float(tw["h30000"][0]),
            "h10110": float(tw["h10110"][0]),
            "dnux/dJx": float(tw["dnux/dJx"][0]),
            "Reh11001": float(tw["Reh11001"][0]),
            "Reh00111": float(tw["Reh00111"][0]),
            "max_f30000": float(np.max(np.asarray(fs[0, "f30000"], dtype=float))),
        }
        if not all(math.isfinite(v) for v in obs.values()):
            sys.exit(f"{mode} {kind} K1={k1} K2={k2}: nonfinite Twiss/driving-term output")

        # Endpoint-averaged analytic driving-term formulas from Bengtsson / Elegant twiss.cc:
        # b2L = K1*L, b3L = K2*L/2;
        # h21000 = sum b3L * betax^(3/2) * exp(i*phix) / 8,
        # h30000 = sum b3L * betax^(3/2) * exp(3i*phix) / 24,
        # Re h11001 = sum (b3L*betax*etax/2 - b2L*betax/4),
        # Re h00111 = sum (b2L*betay/4 - b3L*betay*etax/2).
        names = list(tw[0, "ElementName"])
        bx = np.asarray(tw[0, "betax"], dtype=float)
        by = np.asarray(tw[0, "betay"], dtype=float)
        px = np.asarray(tw[0, "psix"], dtype=float)
        ex = np.asarray(tw[0, "etax"], dtype=float)
        qx = obs["nux"]

        h21 = 0j
        h30 = 0j
        h11_quad = 0.0
        h11_bend = 0.0
        h00_quad = 0.0
        h00_bend = 0.0
        bend_src: list[tuple[float, float]] = []
        for i in range(1, len(names)):
            bxb = 0.5 * (bx[i] + bx[i - 1])
            byb = 0.5 * (by[i] + by[i - 1])
            pxb = 0.5 * (px[i] + px[i - 1])
            exb = 0.5 * (ex[i] + ex[i - 1])
            if names[i] == "QF":
                h11_quad += -(K1_QF * L_QUAD) * bxb / 4.0
                h00_quad += +(K1_QF * L_QUAD) * byb / 4.0
            elif names[i] == "QD":
                h11_quad += -(K1_QD * L_QUAD) * bxb / 4.0
                h00_quad += +(K1_QD * L_QUAD) * byb / 4.0
            elif names[i] == "B":
                b2l = k1 * L_BEND
                b3l = k2 * L_BEND / 2.0
                h21 += b3l * (bxb**1.5) * np.exp(1j * pxb) / 8.0
                h30 += b3l * (bxb**1.5) * np.exp(3j * pxb) / 24.0
                h11_bend += b3l * bxb * exb / 2.0 - b2l * bxb / 4.0
                h00_bend += b2l * byb / 4.0 - b3l * byb * exb / 2.0
                if k2 != 0.0:
                    bend_src.append((bxb, pxb))

        # Peak s-dependent |f30000| over all observation elements (same phase-wrapping convention).
        f30_vals = []
        denom = 48.0 * (1.0 - np.exp(2j * math.pi * 3.0 * qx))
        for i in range(1, len(names)):
            obs_px = 0.5 * (px[i] + px[i - 1])
            total = 0j
            for bxb, pxb in bend_src:
                dpx = obs_px - pxb
                if dpx < 0.0:
                    dpx += 2.0 * math.pi * qx
                total += (k2 * L_BEND) * (bxb**1.5) * np.exp(3j * dpx)
            f30_vals.append(abs(total / denom))

        ana = {
            "h21000": float(abs(h21)),
            "h30000": float(abs(h30)),
            "Reh11001_quad": h11_quad,
            "Reh11001_full": h11_quad + h11_bend,
            "Reh00111_quad": h00_quad,
            "Reh00111_full": h00_quad + h00_bend,
            "max_f30000": float(max(f30_vals)) if f30_vals else 0.0,
        }
        return obs, ana


    def main() -> None:
        defect = False
        for mode in modes():
            # Baseline control: uniform LGBEND (K1=0, K2=0).
            lg0, ana0 = run_cell(mode, "LGBEND", 0.0, 0.0)
            if not np.isclose(lg0["Reh11001"], ana0["Reh11001_quad"], rtol=1e-10, atol=1e-12):
                sys.exit(f"{mode} baseline LGBEND Reh11001 mismatch against quadrupole-only analytic sum")
            print(
                f"{mode} baseline LGBEND (K1=0, K2=0): nux={lg0['nux']:.6f}, "
                f"dnux/dp={lg0['dnux/dp']:.6f}, Reh11001={lg0['Reh11001']:.6g}"
            )

            # Case 1: sextupole-bearing LGBEND (K2 = 2 m^-3) vs analytic sums and equivalent CCBEND.
            lg_k2, ana_k2 = run_cell(mode, "LGBEND", 0.0, K2_TEST)
            cc_k2, ana_cc_k2 = run_cell(mode, "CCBEND", 0.0, K2_TEST)
            if abs(lg_k2["dnux/dp"] - cc_k2["dnux/dp"]) > 1e-4 or abs(lg_k2["nux"] - cc_k2["nux"]) > 1e-5:
                sys.exit(f"{mode} K2 control: LGBEND and CCBEND linear optics/chromaticity differ")
            # Verify CCBEND control matches analytic sums.
            for key in ("h21000", "h30000", "max_f30000"):
                if not np.isclose(cc_k2[key], ana_cc_k2[key], rtol=1e-9, atol=1e-12):
                    sys.exit(f"{mode} CCBEND K2 control {key}={cc_k2[key]} != analytic {ana_cc_k2[key]}")
            if not np.isclose(cc_k2["Reh11001"], ana_cc_k2["Reh11001_full"], rtol=1e-9, atol=1e-12):
                sys.exit(f"{mode} CCBEND K2 control Reh11001 mismatch")
            print(
                f"{mode} K2=2 control CCBEND: dnux/dp={cc_k2['dnux/dp']:.6f}, "
                f"h21000={cc_k2['h21000']:.6g}, h30000={cc_k2['h30000']:.6g}, "
                f"dnux/dJx={cc_k2['dnux/dJx']:.6g}, max_f30000={cc_k2['max_f30000']:.6g}, "
                f"Reh11001={cc_k2['Reh11001']:.6g}"
            )
            print(
                f"{mode} K2=2 LGBEND: dnux/dp={lg_k2['dnux/dp']:.6f}; "
                f"h21000 observed={lg_k2['h21000']:.6g} expected={ana_k2['h21000']:.6g}; "
                f"h30000 observed={lg_k2['h30000']:.6g} expected={ana_k2['h30000']:.6g}; "
                f"dnux/dJx observed={lg_k2['dnux/dJx']:.6g} expected(CCBEND)={cc_k2['dnux/dJx']:.6g}; "
                f"max_f30000 observed={lg_k2['max_f30000']:.6g} expected={ana_k2['max_f30000']:.6g} "
                "(analytic endpoint-averaged sum and equivalent CCBEND)"
            )
            defect |= (
                abs(lg_k2["h21000"] - ana_k2["h21000"]) > 1e-3
                or abs(lg_k2["h30000"] - ana_k2["h30000"]) > 1e-3
                or abs(lg_k2["max_f30000"] - ana_k2["max_f30000"]) > 1e-3
                or abs(lg_k2["dnux/dJx"] - cc_k2["dnux/dJx"]) > 1e-2
            )

            # Case 2: gradient LGBEND (K1 = -0.25 m^-2, K2 = 0) vs analytic sums and equivalent CCBEND.
            lg_k1, ana_k1 = run_cell(mode, "LGBEND", K1_TEST, 0.0)
            cc_k1, ana_cc_k1 = run_cell(mode, "CCBEND", K1_TEST, 0.0)
            if not np.isclose(cc_k1["Reh11001"], ana_cc_k1["Reh11001_full"], rtol=1e-9, atol=1e-12):
                sys.exit(f"{mode} CCBEND K1 control Reh11001 mismatch")
            if not np.isclose(cc_k1["Reh00111"], ana_cc_k1["Reh00111_full"], rtol=1e-9, atol=1e-12):
                sys.exit(f"{mode} CCBEND K1 control Reh00111 mismatch")
            print(
                f"{mode} K1=-0.25 control CCBEND: Reh11001={cc_k1['Reh11001']:.6g} "
                f"(analytic={ana_cc_k1['Reh11001_full']:.6g}), "
                f"Reh00111={cc_k1['Reh00111']:.6g} (analytic={ana_cc_k1['Reh00111_full']:.6g})"
            )
            print(
                f"{mode} K1=-0.25 LGBEND: Reh11001 observed={lg_k1['Reh11001']:.6g} "
                f"expected={ana_k1['Reh11001_full']:.6g} (quads-only={ana_k1['Reh11001_quad']:.6g}); "
                f"Reh00111 observed={lg_k1['Reh00111']:.6g} "
                f"expected={ana_k1['Reh00111_full']:.6g} (quads-only={ana_k1['Reh00111_quad']:.6g})"
            )
            defect |= (
                abs(lg_k1["Reh11001"] - ana_k1["Reh11001_full"]) > 1e-3
                or abs(lg_k1["Reh00111"] - ana_k1["Reh00111_full"]) > 1e-3
            )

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

