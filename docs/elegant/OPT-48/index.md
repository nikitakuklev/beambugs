---
title: "OPT-48: Driving terms omit the K1 and J1 components of SEXT and KSEXT"
hide:
  - toc
---

# OPT-48 — Driving terms omit the K1 and J1 components of SEXT and KSEXT

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">known-limitation</span> <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`multipoleStrengths`, src/track_data.c:4468–4487](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4468-L4487)<br>[`propagate_twiss_parameters`, src/twiss.cc:889–891](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L889-L891)<br>[`computeSDrivingTerms`, src/twiss.cc:5292–5305](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L5292-L5305)<br>[`computeDrivingTerms`, src/twiss.cc:5503–5521](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L5503-L5521)<br>[SEXT description, doc/sext.tex:3–6](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/sext.tex#L3-L6)<br>[SEXT parameters, src/track_data.c:479–480](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L479-L480)<br>[KSEXT description, doc/ksext.tex:58–63](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ksext.tex#L58-L63)<br>[KSEXT parameters, src/track_data.c:1153–1154](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1153-L1154)<br>[compute_driving_terms, doc/elegant.tex:8470–8473](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8470-L8473) |

With compute_driving_terms or s_dependent_driving_terms_file, twiss_output omits the normal quadrupole error K₁ and skew quadrupole error J₁ of SEXT and KSEXT elements, even though tracking, matrices and the coupling integral include them. In a periodic FODO cell containing a 0.2 m SEXT or KSEXT with K₂ = 0 and J₁ = 0.05000 m⁻², the linear coupling integral equals 9.095×10⁻³ as for a π/4-rolled KQUAD of K₁ = 0.05000 m⁻², yet the coupling driving term |h₁₀₀₁₀| and peak s-dependent |f₁₀₀₁₀| are zero instead of 0.01429 and 0.09922. With K₁ = 0.05000 m⁻² and K₂ = 0, the chromaticity matches an equivalent KQUAD while Re h₁₁₀₀₁ is −0.2090 instead of −0.2209. QUAD, KQUAD and KQUSE gradients are included.

Run `python OPT-48.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-48.py"

    [Download OPT-48.py](OPT-48.py)

    ```python
    """OPT-48: Driving terms omit the K1 and J1 components of SEXT and KSEXT

    With compute_driving_terms or s_dependent_driving_terms_file, twiss_output omits the normal
    quadrupole error K₁ and skew quadrupole error J₁ of SEXT and KSEXT elements, even though tracking,
    matrices and the coupling integral include them. In a periodic FODO cell containing a 0.2 m SEXT or
    KSEXT with K₂ = 0 and J₁ = 0.05000 m⁻², the linear coupling integral equals 9.095×10⁻³ as for a
    π/4-rolled KQUAD of K₁ = 0.05000 m⁻², yet the coupling driving term |h₁₀₀₁₀| and peak s-dependent
    |f₁₀₀₁₀| are zero instead of 0.01429 and 0.09922. With K₁ = 0.05000 m⁻² and K₂ = 0, the chromaticity
    matches an equivalent KQUAD while Re h₁₁₀₀₁ is −0.2090 instead of −0.2209. QUAD, KQUAD and KQUSE
    gradients are included.

    The script places a 0.2 m SEXT, KSEXT or equivalent KQUAD inside a periodic FODO cell and runs
    `twiss_output` (`matched=1`, `compute_driving_terms=1`, `s_dependent_driving_terms_file`) and
    `matrix_output` in serial (and 3-rank Pelegant with `--mpi`). For J₁ = 0.05 m⁻², it checks that
    SEXT and KSEXT match a π/4-rolled KQUAD in R₄₁, R₂₃ and `couplingIntegral` while comparing
    |h₁₀₀₁₀|, |h₁₀₁₀₀| and peak |f₁₀₀₁₀| against analytic endpoint-averaged sums and the KQUAD control.
    For K₁ = 0.05 m⁻², it checks that R₂₁ and `dnux/dp` match an unrolled KQUAD while comparing
    Re h₁₁₀₀₁ and Re h₀₀₁₁₁ against the analytic sums and KQUAD control.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, run, verdict

    P_CENTRAL = 3000.0
    L_ELEM = 0.2
    STRENGTH = 0.05
    K1_QF = 1.6
    K1_QD = -1.5
    L_QUAD = 0.25


    def run_case(mode: str, elem_def: str, k1_eff: float, j1_eff: float) -> tuple[dict[str, float], dict[str, float]]:
        """Run one FODO cell and return observed matrix/Twiss values and analytic driving terms."""
        lte = (
            f"QF: QUAD,L={L_QUAD!r},K1={K1_QF!r}\n"
            f"QD: QUAD,L={L_QUAD!r},K1={K1_QD!r}\n"
            "D1: DRIF,L=0.4\n"
            "D2: DRIF,L=0.5\n"
            "D3: DRIF,L=0.9\n"
            f"{elem_def}\n"
            "BL: LINE=(QF,D1,E,D2,QD,D3)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P_CENTRAL!r} &end\n"
            "&twiss_output filename=twiss.sdds,matched=1,compute_driving_terms=1,"
            "s_dependent_driving_terms_file=f.sdds &end\n"
            "&matrix_output SDDS_output=mat.sdds,individual_matrices=1,SDDS_output_order=1 &end\n"
        )
        res = run({"lattice.lte": lte, "run.ele": ele}, mode=mode, outputs=("twiss.sdds", "f.sdds", "mat.sdds"))
        tw, fs, mt = res["twiss.sdds"], res["f.sdds"], res["mat.sdds"]
        m_names = list(mt[0, "ElementName"])
        e_idx = m_names.index("E")

        obs = {
            "R21": float(mt[0, "R21"][e_idx]),
            "R41": float(mt[0, "R41"][e_idx]),
            "R23": float(mt[0, "R23"][e_idx]),
            "dnux/dp": float(tw["dnux/dp"][0]),
            "couplingIntegral": float(tw["couplingIntegral"][0]),
            "h10010": float(tw["h10010"][0]),
            "h10100": float(tw["h10100"][0]),
            "max_f10010": float(np.max(np.asarray(fs[0, "f10010"], dtype=float))),
            "Reh11001": float(tw["Reh11001"][0]),
            "Reh00111": float(tw["Reh00111"][0]),
        }
        if not all(math.isfinite(v) for v in obs.values()):
            sys.exit(f"{mode} {elem_def}: nonfinite output")

        # Analytic endpoint-averaged driving terms matching twiss.cc:
        # |h10010| = |h10100| = |J1 * L| * sqrt(betax * betay) / 4,
        # |f10010| = |J1 * L| * sqrt(betax * betay) / |4 * (1 - exp(2pi i (qx - qy)))|,
        # Re h11001 = -sum K1*L*betax / 4, Re h00111 = +sum K1*L*betay / 4.
        names = list(tw[0, "ElementName"])
        bx = np.asarray(tw[0, "betax"], dtype=float)
        by = np.asarray(tw[0, "betay"], dtype=float)
        qx = float(tw["nux"][0])
        qy = float(tw["nuy"][0])
        h11_quad = 0.0
        h00_quad = 0.0
        h11_e = 0.0
        h00_e = 0.0
        bx_e = by_e = 0.0
        for i in range(1, len(names)):
            bxb = 0.5 * (bx[i] + bx[i - 1])
            byb = 0.5 * (by[i] + by[i - 1])
            if names[i] == "QF":
                h11_quad += -(K1_QF * L_QUAD) * bxb / 4.0
                h00_quad += +(K1_QF * L_QUAD) * byb / 4.0
            elif names[i] == "QD":
                h11_quad += -(K1_QD * L_QUAD) * bxb / 4.0
                h00_quad += +(K1_QD * L_QUAD) * byb / 4.0
            elif names[i] == "E":
                bx_e, by_e = bxb, byb
                h11_e = -(k1_eff * L_ELEM) * bxb / 4.0
                h00_e = +(k1_eff * L_ELEM) * byb / 4.0

        h_coup = abs(j1_eff * L_ELEM) * math.sqrt(bx_e * by_e) / 4.0
        f10010_exp = h_coup / abs(1.0 - np.exp(2j * math.pi * (qx - qy)))
        ana = {
            "h10010": h_coup,
            "h10100": h_coup,
            "max_f10010": float(f10010_exp),
            "Reh11001_quad": h11_quad,
            "Reh11001_full": h11_quad + h11_e,
            "Reh00111_quad": h00_quad,
            "Reh00111_full": h00_quad + h00_e,
        }
        return obs, ana


    def main() -> None:
        defect = False
        for mode in modes():
            # Part 1: skew quadrupole J1 = 0.05 m^-2 vs pi/4-rolled KQUAD control.
            kq_j1, ana_kq_j1 = run_case(
                mode,
                f"E: KQUAD,L={L_ELEM!r},K1={STRENGTH!r},TILT={math.pi / 4!r},N_KICKS=8",
                0.0,
                STRENGTH,
            )
            for key in ("h10010", "h10100", "max_f10010"):
                if not np.isclose(kq_j1[key], ana_kq_j1[key], rtol=1e-9, atol=1e-12):
                    sys.exit(f"{mode} KQUAD skew control {key}={kq_j1[key]} != analytic {ana_kq_j1[key]}")
            print(
                f"{mode} control KQUAD (TILT=pi/4): R41={kq_j1['R41']:.6g}, "
                f"couplingIntegral={kq_j1['couplingIntegral']:.6g}, "
                f"h10010={kq_j1['h10010']:.6g}, max_f10010={kq_j1['max_f10010']:.6g}"
            )

            for label, elem_def in (
                ("SEXT J1=0.05", f"E: SEXT,L={L_ELEM!r},K2=0,J1={STRENGTH!r}"),
                ("KSEXT J1=0.05", f"E: KSEXT,L={L_ELEM!r},K2=0,J1={STRENGTH!r},N_KICKS=8"),
            ):
                obs, ana = run_case(mode, elem_def, 0.0, STRENGTH)
                if not (
                    np.isclose(obs["R41"], kq_j1["R41"], rtol=1e-6)
                    and np.isclose(obs["R23"], kq_j1["R23"], rtol=1e-6)
                    and np.isclose(obs["couplingIntegral"], kq_j1["couplingIntegral"], rtol=1e-9)
                ):
                    sys.exit(f"{mode} {label}: linear coupling disagrees with KQUAD skew control")
                print(
                    f"{mode} {label}: couplingIntegral={obs['couplingIntegral']:.6g}; "
                    f"h10010 observed={obs['h10010']:.6g} expected={ana['h10010']:.6g}; "
                    f"h10100 observed={obs['h10100']:.6g} expected={ana['h10100']:.6g}; "
                    f"max_f10010 observed={obs['max_f10010']:.6g} expected={ana['max_f10010']:.6g} "
                    "(analytic |J1*L|*sqrt(betax*betay)/4 and KQUAD control)"
                )
                defect |= (
                    abs(obs["h10010"] - ana["h10010"]) > 1e-4
                    or abs(obs["max_f10010"] - ana["max_f10010"]) > 1e-4
                )

            # Part 2: normal quadrupole K1 = 0.05 m^-2 vs unrolled KQUAD control.
            kq_k1, ana_kq_k1 = run_case(
                mode,
                f"E: KQUAD,L={L_ELEM!r},K1={STRENGTH!r},N_KICKS=8",
                STRENGTH,
                0.0,
            )
            if not np.isclose(kq_k1["Reh11001"], ana_kq_k1["Reh11001_full"], rtol=1e-9, atol=1e-12):
                sys.exit(f"{mode} KQUAD normal control Reh11001 mismatch")
            print(
                f"{mode} control KQUAD (K1=0.05): R21={kq_k1['R21']:.6g}, "
                f"dnux/dp={kq_k1['dnux/dp']:.6f}, Reh11001={kq_k1['Reh11001']:.6g} "
                f"(analytic={ana_kq_k1['Reh11001_full']:.6g})"
            )

            for label, elem_def in (
                ("SEXT K1=0.05", f"E: SEXT,L={L_ELEM!r},K2=0,K1={STRENGTH!r}"),
                ("KSEXT K1=0.05", f"E: KSEXT,L={L_ELEM!r},K2=0,K1={STRENGTH!r},N_KICKS=8"),
            ):
                obs, ana = run_case(mode, elem_def, STRENGTH, 0.0)
                if not (
                    np.isclose(obs["R21"], kq_k1["R21"], rtol=1e-6)
                    and np.isclose(obs["dnux/dp"], kq_k1["dnux/dp"], rtol=1e-6)
                ):
                    sys.exit(f"{mode} {label}: linear focusing/chromaticity disagrees with KQUAD control")
                print(
                    f"{mode} {label}: dnux/dp={obs['dnux/dp']:.6f}; "
                    f"Reh11001 observed={obs['Reh11001']:.6g} expected={ana['Reh11001_full']:.6g} "
                    f"(quads-only={ana['Reh11001_quad']:.6g}); "
                    f"Reh00111 observed={obs['Reh00111']:.6g} expected={ana['Reh00111_full']:.6g}"
                )
                defect |= (
                    abs(obs["Reh11001"] - ana["Reh11001_full"]) > 1e-4
                    or abs(obs["Reh00111"] - ana["Reh00111_full"]) > 1e-4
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

