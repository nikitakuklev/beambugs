---
title: "OPT-44: Radiation integrals evaluate KQUAD, KSEXT and MULT pole-tip strengths at the initial momentum instead of the local momentum"
hide:
  - toc
---

# OPT-44 — Radiation integrals evaluate KQUAD, KSEXT and MULT pole-tip strengths at the initial momentum instead of the local momentum

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/twiss.cc:628–633](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L628-L633)<br>[src/twiss.cc:3130–3134](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L3130-L3134)<br>[src/track_data.c:4435–4440](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4435-L4440)<br>[4448–4486](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4448-L4486)<br>[4510–4522](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4510-L4522)<br>[src/twiss.cc:873](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L873)<br>[5299](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L5299)<br>[5506](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L5506)<br>[src/compute_matrices.c:1679](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L1679)<br>[1726](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L1726)<br>[2037](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L2037)<br>[src/compute_matrices.c:1649–1650](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/compute_matrices.c#L1649-L1650)<br>[1706–1707](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/compute_matrices.c#L1706-L1707)<br>[src/twiss.cc:3122–3128](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/twiss.cc#L3122-L3128)<br>[src/track_data.c:508–509](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L508-L509)<br>[1158–1159](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1158-L1159)<br>[1258–1259](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1258-L1259)<br>[doc/mult.tex:12–16](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/mult.tex#L12-L16) |

With `radiation_integrals=1`, `twiss_output` passes the beamline's initial momentum rather than each element's local momentum when converting pole-tip fields (`B`/`BORE` on `KQUAD` and `KSEXT`, `BTIPL`/`BORE` on `MULT`) to geometric strengths. Matrices, tracking, coupling integrals and driving terms use the local momentum, so acceleration by a factor `r` inflates the curvature `h` by `r`, scaling `dI₂ = Lh²` by `r²` and `dI₃ = L|h|³` by `r³`. Doubling momentum from 1000 to 2000 mₑc on a 2.000 mm orbit into a 0.2000 m magnet (`BORE = 20.00 mm`, `B = 0.2000 T`) inflates `dI₂` by 4.000× (`2.754×10⁻⁵` vs `6.884×10⁻⁶ m⁻¹` for `KQUAD`/`MULT`) and `dI₃` by 8.000× despite identical exit β functions. Without acceleration, both forms agree.

Run `python OPT-44.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-44.py"

    [Download OPT-44.py](OPT-44.py)

    ```python
    """OPT-44: Radiation integrals evaluate KQUAD, KSEXT and MULT pole-tip strengths at the initial momentum instead of the local momentum

    With `radiation_integrals=1`, `twiss_output` passes the beamline's initial momentum rather than each element's local momentum when converting pole-tip fields (`B`/`BORE` on `KQUAD` and `KSEXT`, `BTIPL`/`BORE` on `MULT`) to geometric strengths. Matrices, tracking, coupling integrals and driving terms use the local momentum, so acceleration by a factor `r` inflates the curvature `h` by `r`, scaling `dI₂ = Lh²` by `r²` and `dI₃ = L|h|³` by `r³`. Doubling momentum from 1000 to 2000 mₑc on a 2.000 mm orbit into a 0.2000 m magnet (`BORE = 20.00 mm`, `B = 0.2000 T`) inflates `dI₂` by 4.000× (`2.754×10⁻⁵` vs `6.884×10⁻⁶ m⁻¹` for `KQUAD`/`MULT`) and `dI₃` by 8.000× despite identical exit β functions. Without acceleration, both forms agree.

    Transport an off-axis orbit (`x = 2 mm`) through a zero-length on-crest RFCA cavity that doubles the reference momentum from 1000 to 2000 m_e c and into a KQUAD (`B`/`BORE`), KSEXT (`B`/`BORE`) or MULT (`BTIPL`/`BORE`, orders 1 and 2). Compare the element's radiation integrals `dI2` and `dI3` against both the analytically equivalent geometric-strength (`K1`, `K2`, `KNL`) magnet with identical exit optics and the exact entrance-curvature formulas `L h^2` and `L |h|^3`, plus a zero-acceleration control.
    """

    from __future__ import annotations

    import numpy as np
    from _elegant import modes, run, verdict

    # Physical constants matching SDDS/include/constants.h used by Elegant.
    ME_C2_EV = 510999.06
    C_MKS = 299792458.0
    E_MKS = 1.60217733e-19
    ME_MKS = 9.1093897e-31

    P_INIT = 1000.0
    P_LOCAL = 2000.0
    X0 = 0.002
    LENGTH = 0.2
    BORE = 0.02
    B_TIP = 0.2
    BTIPL = B_TIP * LENGTH
    # Exact on-crest RFCA voltage to accelerate from P_INIT to P_LOCAL.
    VOLT_DOUBLE = (float(np.sqrt(P_LOCAL**2 + 1.0)) - float(np.sqrt(P_INIT**2 + 1.0))) * ME_C2_EV


    def brho(p_mc: float) -> float:
        return p_mc * ME_MKS * C_MKS / E_MKS


    def run_case(mode: str, *, p_start: float, volt: float, magnet_def: str) -> dict[str, float]:
        lte = (
            f"OFF: MALIGN, DX={X0}\n"
            f"CAV: RFCA, L=0.0, VOLT={volt:.16e}, PHASE=90, FREQ=1e9, CHANGE_P0=1\n"
            f"M: {magnet_def}\n"
            "BL: LINE=(OFF, CAV, M)\n"
        )
        ele = f"""\
    &run_setup lattice="line.lte", use_beamline=BL, p_central={p_start}, default_order=2 &end
    &run_control n_steps=1 &end
    &twiss_output filename="twiss.sdds", matched=0,
     beta_x=4.0, alpha_x=0.0, eta_x=0.2, etap_x=0.0,
     beta_y=4.0, alpha_y=0.0, radiation_integrals=1 &end
    """
        res = run({"line.lte": lte, "run.ele": ele}, mode=mode, outputs=("twiss.sdds",))
        tw = res["twiss.sdds"]
        names = np.asarray(tw[0, "ElementName"])
        (idx,) = np.flatnonzero(names == "M")
        return {
            "pCentral0": float(tw[0, "pCentral0"][idx]),
            "betax": float(tw[0, "betax"][idx]),
            "alphax": float(tw[0, "alphax"][idx]),
            "betay": float(tw[0, "betay"][idx]),
            "dI2": float(tw[0, "dI2"][idx]),
            "dI3": float(tw[0, "dI3"][idx]),
        }


    def main() -> None:
        defect = False
        brho_loc = brho(P_LOCAL)
        k1_loc = B_TIP / (BORE * brho_loc)
        k2_loc = 2.0 * B_TIP / (BORE**2 * brho_loc)

        cases = [
            (
                "KQUAD B/BORE",
                f"KQUAD, L={LENGTH}, B={B_TIP}, BORE={BORE}, N_SLICES=16",
                f"KQUAD, L={LENGTH}, K1={k1_loc:.16e}, N_SLICES=16",
                k1_loc * X0,
            ),
            (
                "MULT(O1) BTIPL/BORE",
                f"MULT, L={LENGTH}, ORDER=1, BTIPL={BTIPL}, BORE={BORE}, N_SLICES=16",
                f"MULT, L={LENGTH}, ORDER=1, KNL={k1_loc * LENGTH:.16e}, N_SLICES=16",
                k1_loc * X0,
            ),
            (
                "KSEXT B/BORE",
                f"KSEXT, L={LENGTH}, B={B_TIP}, BORE={BORE}, N_SLICES=16",
                f"KSEXT, L={LENGTH}, K2={k2_loc:.16e}, N_SLICES=16",
                0.5 * k2_loc * X0**2,
            ),
            (
                "MULT(O2) BTIPL/BORE",
                f"MULT, L={LENGTH}, ORDER=2, BTIPL={BTIPL}, BORE={BORE}, N_SLICES=16",
                f"MULT, L={LENGTH}, ORDER=2, KNL={k2_loc * LENGTH:.16e}, N_SLICES=16",
                0.5 * k2_loc * X0**2,
            ),
        ]

        for mode in modes():
            for label, pole_def, geom_def, h_loc in cases:
                di2_exp = LENGTH * h_loc**2
                di3_exp = LENGTH * abs(h_loc) ** 3

                # Control without acceleration (p_start = P_LOCAL, volt = 0).
                ctrl_pole = run_case(mode, p_start=P_LOCAL, volt=0.0, magnet_def=pole_def)
                ctrl_geom = run_case(mode, p_start=P_LOCAL, volt=0.0, magnet_def=geom_def)
                np.testing.assert_allclose(ctrl_pole["pCentral0"], P_LOCAL, rtol=1e-12)
                np.testing.assert_allclose(
                    [ctrl_pole["dI2"], ctrl_pole["dI3"]], [di2_exp, di3_exp], rtol=1e-11
                )
                np.testing.assert_allclose(
                    [ctrl_geom["dI2"], ctrl_geom["dI3"]], [di2_exp, di3_exp], rtol=1e-11
                )

                # Accelerated case (p: P_INIT -> P_LOCAL).
                acc_pole = run_case(mode, p_start=P_INIT, volt=VOLT_DOUBLE, magnet_def=pole_def)
                acc_geom = run_case(mode, p_start=P_INIT, volt=VOLT_DOUBLE, magnet_def=geom_def)
                np.testing.assert_allclose(acc_pole["pCentral0"], P_LOCAL, rtol=1e-7)
                # Linear exit optics must agree between pole-tip and geometric forms at local momentum.
                np.testing.assert_allclose(
                    [acc_pole["betax"], acc_pole["alphax"], acc_pole["betay"]],
                    [acc_geom["betax"], acc_geom["alphax"], acc_geom["betay"]],
                    rtol=1e-6,
                    atol=1e-10,
                )
                # Geometric form must match the local-momentum analytic integrals.
                np.testing.assert_allclose(
                    [acc_geom["dI2"], acc_geom["dI3"]], [di2_exp, di3_exp], rtol=1e-11
                )

                ratio_i2 = acc_pole["dI2"] / di2_exp
                ratio_i3 = acc_pole["dI3"] / di3_exp
                if not (np.isclose(ratio_i2, 1.0, rtol=1e-6) and np.isclose(ratio_i3, 1.0, rtol=1e-6)):
                    defect = True
                print(
                    f"{mode} {label:20s}: pLocal={acc_pole['pCentral0']:.2f}; "
                    f"dI2 pole={acc_pole['dI2']:.6e} geom={acc_geom['dI2']:.6e} analytic={di2_exp:.6e} (ratio={ratio_i2:.6f}); "
                    f"dI3 pole={acc_pole['dI3']:.6e} analytic={di3_exp:.6e} (ratio={ratio_i3:.6f}); "
                    f"no-accel control ratio={ctrl_pole['dI2'] / di2_exp:.6f}"
                )
        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">KQUAD and MULT</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed<br><small class="bb-scope">KQUAD, KSEXT and MULT</small> | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

