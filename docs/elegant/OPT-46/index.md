---
title: "OPT-46: Bend radiation integrals omit FSE, FSE_DIPOLE and FSE_QUADRUPOLE that the matrix and tracking apply"
hide:
  - toc
---

# OPT-46 — Bend radiation integrals omit FSE, FSE_DIPOLE and FSE_QUADRUPOLE that the matrix and tracking apply

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">partly-source-only</span> <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Source | [src/twiss.cc:3213–3252](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L3213-L3252)<br>[src/ccbend.c:1886–1895](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L1886-L1895)<br>[src/ccbend.c:498–515](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L498-L515)<br>[src/lgbend.c:924–933](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L924-L933)<br>[src/lgbend.c:402–404](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L402-L404)<br>[src/bend_matrix.c:80–88](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/bend_matrix.c#L80-L88)<br>[src/csbend.c:1229–1235](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L1229-L1235)<br>[src/csbend.c:3080–3087](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L3080-L3087)<br>[src/twiss.cc:3133](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L3133)<br>[src/track_data.c:4454–4486](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4454-L4486)<br>[doc/csbend.tex:125–140](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/csbend.tex#L125-L140)<br>[doc/ccbend.tex:96–108](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ccbend.tex#L96-L108)<br>[doc/lgbend.tex:41–47](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/lgbend.tex#L41-L47)<br>[doc/elegant.tex:8386–8389](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8386-L8389)<br>[8556–8562](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8556-L8562) |

With `radiation_integrals=1`, `twiss_output` evaluates `SBEN`, `RBEN`, `KSBEND`, `CSBEND` and `CSRCSBEND` from nominal `ANGLE` and `K1`, omitting `FSE`, `FSE_DIPOLE` and `FSE_QUADRUPOLE` applied by matrices and tracking. `CCBEND` includes `FSE` and `FSE_DIPOLE` in `I₂` via tracked curvature, yet both `CCBEND` and `LGBEND` form the `I₄` gradient term from bare `K1` and `K2`, omitting `FSE`, `FSE_QUADRUPOLE` and `COMPENSATE_KN`. On a 1.000 m, 0.1000 rad `CSBEND` with `FSE` or `FSE_DIPOLE = 0.05000`, `I₂` stays `0.01000 m⁻¹` while `SYNCH_RAD=1` tracking and `CCBEND` give `1.102×10⁻² m⁻¹` (+10.25%) and dispersion η shifts. With `K₁ = 0.5000 m⁻²` and `FSE_QUADRUPOLE = 0.5000`, `I₄` is `0.04796` vs `0.06872 m⁻¹` on `CSBEND` (tracked `0.06872`) and `0.04885` vs `0.07300 m⁻¹` on `CCBEND`.

Run `python OPT-46.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-46.py"

    [Download OPT-46.py](OPT-46.py)

    ```python
    """OPT-46: Bend radiation integrals omit FSE, FSE_DIPOLE and FSE_QUADRUPOLE that the matrix and tracking apply

    With `radiation_integrals=1`, `twiss_output` evaluates `SBEN`, `RBEN`, `KSBEND`, `CSBEND` and `CSRCSBEND` from nominal `ANGLE` and `K1`, omitting `FSE`, `FSE_DIPOLE` and `FSE_QUADRUPOLE` applied by matrices and tracking. `CCBEND` includes `FSE` and `FSE_DIPOLE` in `I₂` via tracked curvature, yet both `CCBEND` and `LGBEND` form the `I₄` gradient term from bare `K1` and `K2`, omitting `FSE`, `FSE_QUADRUPOLE` and `COMPENSATE_KN`. On a 1.000 m, 0.1000 rad `CSBEND` with `FSE` or `FSE_DIPOLE = 0.05000`, `I₂` stays `0.01000 m⁻¹` while `SYNCH_RAD=1` tracking and `CCBEND` give `1.102×10⁻² m⁻¹` (+10.25%) and dispersion η shifts. With `K₁ = 0.5000 m⁻²` and `FSE_QUADRUPOLE = 0.5000`, `I₄` is `0.04796` vs `0.06872 m⁻¹` on `CSBEND` (tracked `0.06872`) and `0.04885` vs `0.07300 m⁻¹` on `CCBEND`.

    Run `twiss_output` with `radiation_integrals=1` on a single 1 m, 0.1 rad bend (`CSBEND` and `CCBEND`) with `FSE`, `FSE_DIPOLE` and `FSE_QUADRUPOLE`, and compare against equivalent explicitly scaled `K1` fields and against classical synchrotron-radiation energy loss tracked with `SYNCH_RAD=1` on the central and dispersion orbits (`I2` from on-axis loss, `I4 = I2 (d ln(Delta E)/d delta - 2)` from off-momentum loss).
    """

    from __future__ import annotations

    import numpy as np
    from _elegant import modes, particles, run, verdict

    R_E = 2.81794092e-15
    P0 = 6000.0
    GAMMA0 = float(np.sqrt(P0**2 + 1.0))
    BETA0 = P0 / GAMMA0
    LENGTH = 1.0
    ANGLE = 0.1
    ETA0 = 0.5
    ETAP0 = 0.0


    def run_twiss(mode: str, bend_def: str) -> tuple[dict[str, float], float, float]:
        lte = f"B: {bend_def}\nBL: LINE=(B)\n"
        ele = f"""\
    &run_setup lattice="line.lte", use_beamline=BL, p_central={P0}, default_order=2 &end
    &run_control n_steps=1 &end
    &twiss_output filename="twiss.sdds", matched=0,
     beta_x=5.0, alpha_x=0.0, eta_x={ETA0}, etap_x={ETAP0},
     beta_y=5.0, alpha_y=0.0, radiation_integrals=1 &end
    """
        res = run({"line.lte": lte, "run.ele": ele}, mode=mode, outputs=("twiss.sdds",))
        tw = res["twiss.sdds"]
        params = {p.name: float(p.data[0]) for p in tw.parameters if isinstance(p.data[0], (int, float, np.number))}
        bx_out = float(tw[0, "betax"][-1])
        etax_out = float(tw[0, "etax"][-1])
        return params, bx_out, etax_out


    def tracked_i2_i4(mode: str, bend_def: str) -> tuple[float, float, dict[str, np.ndarray]]:
        """Extract I2 and I4 from SYNCH_RAD=1 tracking on the central and dispersion orbits."""
        lte = f"B: {bend_def}, SYNCH_RAD=1, ISR=0\nBL: LINE=(B)\n"
        ele = f"""\
    &run_setup lattice="line.lte", use_beamline=BL, p_central={P0}, default_order=2, output="out.sdds" &end
    &run_control n_steps=1 &end
    &sdds_beam input="in.sdds" &end
    &track &end
    """
        d = 1e-4
        deltas = np.array([0.0, d, -d], dtype=float)
        p_in = P0 * (1.0 + deltas)
        beam = {
            "x": ETA0 * deltas,
            "xp": ETAP0 * deltas,
            "y": np.zeros(3),
            "yp": np.zeros(3),
            "t": np.zeros(3),
            "p": p_in,
            "particleID": np.arange(1, 4),
        }
        res = run({"line.lte": lte, "run.ele": ele}, mode=mode, beams={"in.sdds": beam}, outputs=("out.sdds",))
        out = particles(res["out.sdds"])
        g_in = np.sqrt(p_in**2 + 1.0)
        g_out = np.sqrt(out["p"] ** 2 + 1.0)
        dgamma = g_in - g_out
        i2_trk = float(dgamma[0] / ((2.0 / 3.0) * R_E * BETA0**3 * GAMMA0**4))
        # Delta E(delta) = (1 + delta)^2 (I2 + delta I4) + O(delta^2), so I4 = I2 (d ln(Delta E)/d delta - 2).
        dln_ddelta = float((np.log(dgamma[1]) - np.log(dgamma[2])) / (2.0 * d))
        i4_trk = i2_trk * (dln_ddelta - 2.0)
        return i2_trk, i4_trk, out


    def main() -> None:
        defect = False
        for mode in modes():
            # Control: nominal CSBEND (FSE=0, K1=0).
            p0, bx0, ex0 = run_twiss(mode, f"CSBEND, L={LENGTH}, ANGLE={ANGLE}, N_SLICES=64")
            i2_0_trk, i4_0_trk, _ = tracked_i2_i4(mode, f"CSBEND, L={LENGTH}, ANGLE={ANGLE}, N_SLICES=64")
            i2_nom = LENGTH * (ANGLE / LENGTH) ** 2
            np.testing.assert_allclose(p0["I2"], i2_nom, rtol=1e-12)
            np.testing.assert_allclose(i2_0_trk, i2_nom, rtol=1e-3)
            np.testing.assert_allclose(i4_0_trk, p0["I4"], rtol=1e-2)
            print(
                f"{mode} CSBEND nominal (control): Twiss I2={p0['I2']:.6e}, tracked I2={i2_0_trk:.6e}, "
                f"Twiss I4={p0['I4']:.6e}, tracked I4={i4_0_trk:.6e}"
            )

            # Dipole FSE and FSE_DIPOLE on CSBEND vs CCBEND.
            for field in ("FSE", "FSE_DIPOLE"):
                bdef = f"CSBEND, L={LENGTH}, ANGLE={ANGLE}, {field}=0.05, N_SLICES=64"
                p_err, bx_err, ex_err = run_twiss(mode, bdef)
                i2_trk, _, _ = tracked_i2_i4(mode, bdef)
                # Confirm the transfer matrix actually applies the strength error.
                if abs(ex_err - ex0) < 1e-4 and abs(bx_err - bx0) < 1e-4:
                    raise RuntimeError(f"Matrix did not change for CSBEND {field}=0.05")
                i2_exp = i2_nom * 1.05**2
                np.testing.assert_allclose(i2_trk, i2_exp, rtol=2e-3)
                if not np.isclose(p_err["I2"], i2_exp, rtol=1e-3):
                    defect = True
                print(
                    f"{mode} CSBEND {field}=0.05: Twiss I2={p_err['I2']:.6e}, "
                    f"expected={i2_exp:.6e} (L*h_eff^2), tracked I2={i2_trk:.6e}; "
                    f"exit etax={ex_err:.6f} vs nominal {ex0:.6f}"
                )

            # Contrast: CCBEND with FSE=0.05 includes FSE in I2 (unlike CSBEND).
            cc_fse = (
                f"CCBEND, L={LENGTH}, ANGLE={ANGLE}, FSE=0.05, "
                "OPTIMIZE_FSE=0, OPTIMIZE_DX=0, N_SLICES=64"
            )
            p_cc_fse, _, _ = run_twiss(mode, cc_fse)
            np.testing.assert_allclose(p_cc_fse["I2"], i2_nom * 1.05**2, rtol=2e-3)
            print(
                f"{mode} CCBEND FSE=0.05 (I2 contrast): Twiss I2={p_cc_fse['I2']:.6e} "
                f"(matches L*h_eff^2={i2_nom * 1.05**2:.6e})"
            )

            # FSE_QUADRUPOLE on CSBEND (K1=0.5, FSE_QUADRUPOLE=0.5 vs equivalent K1=0.75).
            cs_fq = f"CSBEND, L={LENGTH}, ANGLE={ANGLE}, K1=0.5, FSE_QUADRUPOLE=0.5, N_SLICES=64"
            cs_eq = f"CSBEND, L={LENGTH}, ANGLE={ANGLE}, K1=0.75, N_SLICES=64"
            p_cs_fq, bx_fq, ex_fq = run_twiss(mode, cs_fq)
            p_cs_eq, bx_eq, ex_eq = run_twiss(mode, cs_eq)
            np.testing.assert_allclose([bx_fq, ex_fq], [bx_eq, ex_eq], rtol=1e-11)
            _, i4_cs_fq_trk, out_fq = tracked_i2_i4(mode, cs_fq)
            _, _, out_eq = tracked_i2_i4(mode, cs_eq)
            for key in ("x", "xp", "p"):
                np.testing.assert_allclose(out_fq[key], out_eq[key], rtol=1e-12, atol=1e-15)
            np.testing.assert_allclose(i4_cs_fq_trk, p_cs_eq["I4"], rtol=2e-3)
            if not np.isclose(p_cs_fq["I4"], p_cs_eq["I4"], rtol=1e-3):
                defect = True
            print(
                f"{mode} CSBEND K1=0.5 FSE_QUADRUPOLE=0.5: Twiss I4={p_cs_fq['I4']:.6e}, "
                f"equivalent K1=0.75 I4={p_cs_eq['I4']:.6e}, tracked I4={i4_cs_fq_trk:.6e}"
            )

            # FSE_QUADRUPOLE on CCBEND (K1=0.5, FSE_QUADRUPOLE=0.5 vs equivalent K1=0.75).
            cc_fq = (
                f"CCBEND, L={LENGTH}, ANGLE={ANGLE}, K1=0.5, FSE_QUADRUPOLE=0.5, "
                "OPTIMIZE_FSE=0, OPTIMIZE_DX=0, N_SLICES=64"
            )
            cc_eq = (
                f"CCBEND, L={LENGTH}, ANGLE={ANGLE}, K1=0.75, "
                "OPTIMIZE_FSE=0, OPTIMIZE_DX=0, N_SLICES=64"
            )
            p_cc_fq, bx_cfq, ex_cfq = run_twiss(mode, cc_fq)
            p_cc_eq, bx_ceq, ex_ceq = run_twiss(mode, cc_eq)
            np.testing.assert_allclose([bx_cfq, ex_cfq, p_cc_fq["I2"]], [bx_ceq, ex_ceq, p_cc_eq["I2"]], rtol=1e-10)
            _, _, out_cfq = tracked_i2_i4(mode, cc_fq)
            _, _, out_ceq = tracked_i2_i4(mode, cc_eq)
            for key in ("x", "xp", "p"):
                np.testing.assert_allclose(out_cfq[key], out_ceq[key], rtol=1e-12, atol=1e-15)
            if not np.isclose(p_cc_fq["I4"], p_cc_eq["I4"], rtol=1e-3):
                defect = True
            print(
                f"{mode} CCBEND K1=0.5 FSE_QUADRUPOLE=0.5: Twiss I4={p_cc_fq['I4']:.6e}, "
                f"equivalent K1=0.75 I4={p_cc_eq['I4']:.6e} (identical matrix, tracking and I2)"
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

