---
title: "OPT-43: Radiation integrals skip displaced quadrupoles, sextupoles and MULT magnets whose entrance orbit is exactly zero"
hide:
  - toc
---

# OPT-43 — Radiation integrals skip displaced quadrupoles, sextupoles and MULT magnets whose entrance orbit is exactly zero

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/twiss.cc:2997–2998](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L2997-L2998)<br>[src/twiss.cc:3137–3142](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L3137-L3142)<br>[3184–3189](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L3184-L3189)<br>[src/twiss.cc:3173–3181](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L3173-L3181)<br>[3204–3211](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L3204-L3211)<br>[src/twiss.cc:3133](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/twiss.cc#L3133)<br>[3168](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/twiss.cc#L3168)<br>[doc/elegant.tex:8386–8389](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8386-L8389)<br>[8514–8515](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8514-L8515)<br>[8556–8562](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8556-L8562) |

In `twiss_output` with `radiation_integrals=1`, the quadrupole (`QUAD`, `KQUAD`, first-order `MULT`) and sextupole (`SEXT`, `KSEXT`, second-order `MULT`) branches skip any element whose entrance horizontal orbit `x` is identically zero, even when the magnet has a nonzero horizontal offset `DX`. Because curvature depends on `x − DX`, displaced magnets on an on-axis trajectory still radiate, as `SYNCH_RAD=1` tracking confirms. For a 0.2000 m quadrupole (`K₁ = 2.000 m⁻²`) or sextupole (`K₂ = 400.0 m⁻³`) at `DX = 5.000 mm` and 10000 mₑc, Elegant writes `I₂ = I₃ = U0 = 0`, whereas a 1 pm offset restores `I₂ = 2.000×10⁻⁵ m⁻¹` (tracked `1.948×10⁻⁵`) and `5.000×10⁻⁶ m⁻¹` (tracked `5.136×10⁻⁶`). Magnets downstream of a deflection radiate normally.

Run `python OPT-43.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-43.py"

    [Download OPT-43.py](OPT-43.py)

    ```python
    """OPT-43: Radiation integrals skip displaced quadrupoles, sextupoles and MULT magnets whose entrance orbit is exactly zero

    In `twiss_output` with `radiation_integrals=1`, the quadrupole (`QUAD`, `KQUAD`, first-order `MULT`) and sextupole (`SEXT`, `KSEXT`, second-order `MULT`) branches skip any element whose entrance horizontal orbit `x` is identically zero, even when the magnet has a nonzero horizontal offset `DX`. Because curvature depends on `x − DX`, displaced magnets on an on-axis trajectory still radiate, as `SYNCH_RAD=1` tracking confirms. For a 0.2000 m quadrupole (`K₁ = 2.000 m⁻²`) or sextupole (`K₂ = 400.0 m⁻³`) at `DX = 5.000 mm` and 10000 mₑc, Elegant writes `I₂ = I₃ = U0 = 0`, whereas a 1 pm offset restores `I₂ = 2.000×10⁻⁵ m⁻¹` (tracked `1.948×10⁻⁵`) and `5.000×10⁻⁶ m⁻¹` (tracked `5.136×10⁻⁶`). Magnets downstream of a deflection radiate normally.

    Run `twiss_output` with `radiation_integrals=1` on horizontally displaced QUAD, KQUAD, SEXT, KSEXT and MULT (orders 1 and 2) magnets at an entrance orbit of exactly zero and with a 1 pm upstream offset, plus a two-quadrupole line where the first magnet deflects the orbit into the second. Compare the reported integrals against the analytic entrance-curvature formulas `L h^2` and `L |h|^3` and against classical synchrotron-radiation energy loss tracked with `SYNCH_RAD=1`.
    """

    from __future__ import annotations

    import numpy as np
    from _elegant import modes, particles, run, verdict

    # Electron classical radius matching SDDS/include/constants.h used by Elegant.
    R_E = 2.81794092e-15
    P0 = 10000.0
    GAMMA0 = float(np.sqrt(P0**2 + 1.0))
    BETA0 = P0 / GAMMA0
    LENGTH = 0.2
    DX = 0.005


    def run_twiss(mode: str, lte: str) -> tuple[dict[str, float], dict[str, np.ndarray]]:
        ele = f"""\
    &run_setup lattice="line.lte", use_beamline=BL, p_central={P0}, default_order=2 &end
    &run_control n_steps=1 &end
    &twiss_output filename="twiss.sdds", matched=0,
     beta_x=4.0, alpha_x=0.0, eta_x=0.2, etap_x=0.0,
     beta_y=4.0, alpha_y=0.0, radiation_integrals=1 &end
    """
        res = run({"line.lte": lte, "run.ele": ele}, mode=mode, outputs=("twiss.sdds",))
        tw = res["twiss.sdds"]
        params = {p.name: float(p.data[0]) for p in tw.parameters if isinstance(p.data[0], (int, float, np.number))}
        cols = {c.name: np.asarray(c.data[0]) for c in tw.columns}
        return params, cols


    def tracked_i2(mode: str, elem_def: str) -> float:
        lte = f"M: {elem_def}\nBL: LINE=(M)\n"
        ele = f"""\
    &run_setup lattice="line.lte", use_beamline=BL, p_central={P0}, default_order=2, output="out.sdds" &end
    &run_control n_steps=1 &end
    &sdds_beam input="in.sdds" &end
    &track &end
    """
        beam = {
            "x": np.zeros(3),
            "xp": np.zeros(3),
            "y": np.zeros(3),
            "yp": np.zeros(3),
            "t": np.zeros(3),
            "p": np.full(3, P0),
            "particleID": np.arange(1, 4),
        }
        res = run({"line.lte": lte, "run.ele": ele}, mode=mode, beams={"in.sdds": beam}, outputs=("out.sdds",))
        out = particles(res["out.sdds"])
        p_out = float(out["p"][0])
        gamma_out = float(np.sqrt(p_out**2 + 1.0))
        # Classical radiation energy loss: d(gamma) = -(2/3) r_e beta^3 gamma^4 I2.
        return (GAMMA0 - gamma_out) / ((2.0 / 3.0) * R_E * BETA0**3 * GAMMA0**4)


    def main() -> None:
        defect = False
        cases = [
            ("QUAD", f"QUAD, L={LENGTH}, K1=2.0, DX={DX}", None, -2.0 * DX),
            (
                "KQUAD",
                f"KQUAD, L={LENGTH}, K1=2.0, DX={DX}, N_SLICES=64",
                f"KQUAD, L={LENGTH}, K1=2.0, DX={DX}, N_SLICES=64, SYNCH_RAD=1, ISR=0",
                -2.0 * DX,
            ),
            (
                "MULT(O1)",
                f"MULT, L={LENGTH}, ORDER=1, KNL={2.0 * LENGTH}, DX={DX}, N_SLICES=64",
                f"MULT, L={LENGTH}, ORDER=1, KNL={2.0 * LENGTH}, DX={DX}, N_SLICES=64, SYNCH_RAD=1",
                -2.0 * DX,
            ),
            ("SEXT", f"SEXT, L={LENGTH}, K2=400.0, DX={DX}", None, 0.5 * 400.0 * DX**2),
            (
                "KSEXT",
                f"KSEXT, L={LENGTH}, K2=400.0, DX={DX}, N_SLICES=64",
                f"KSEXT, L={LENGTH}, K2=400.0, DX={DX}, N_SLICES=64, SYNCH_RAD=1, ISR=0",
                0.5 * 400.0 * DX**2,
            ),
            (
                "MULT(O2)",
                f"MULT, L={LENGTH}, ORDER=2, KNL={400.0 * LENGTH}, DX={DX}, N_SLICES=64",
                f"MULT, L={LENGTH}, ORDER=2, KNL={400.0 * LENGTH}, DX={DX}, N_SLICES=64, SYNCH_RAD=1",
                0.5 * 400.0 * DX**2,
            ),
        ]

        for mode in modes():
            for label, tw_def, trk_def, h in cases:
                i2_exp = LENGTH * h**2
                i3_exp = LENGTH * abs(h) ** 3

                p_zero, _ = run_twiss(mode, f"M: {tw_def}\nBL: LINE=(M)\n")
                p_tiny, _ = run_twiss(mode, f"OFF: MALIGN, DX=1e-12\nM: {tw_def}\nBL: LINE=(OFF, M)\n")

                # Control: 1 pm upstream offset restores the exact entrance-curvature integrals.
                np.testing.assert_allclose(
                    [p_tiny["I2"], p_tiny["I3"]], [i2_exp, i3_exp], rtol=1e-8, atol=0.0
                )
                trk_str = ""
                if trk_def is not None:
                    i2_trk = tracked_i2(mode, trk_def)
                    if abs(i2_trk - i2_exp) / i2_exp > 0.05:
                        raise RuntimeError(f"Tracked SYNCH_RAD control failed for {label}: {i2_trk} vs {i2_exp}")
                    trk_str = f", tracked I2={i2_trk:.6e}"

                if not np.isclose(p_zero["I2"], i2_exp, rtol=1e-6, atol=0.0):
                    defect = True
                print(
                    f"{mode} {label:9s}: zero-orbit (I2={p_zero['I2']:.6e}, I3={p_zero['I3']:.6e}, U0={p_zero['U0']:.6e}), "
                    f"1pm-orbit (I2={p_tiny['I2']:.6e}, I3={p_tiny['I3']:.6e}), "
                    f"expected (I2={i2_exp:.6e}, I3={i3_exp:.6e} from L*h^2, L*|h|^3){trk_str}"
                )

            # Two displaced QUADs separated by a 0.5 m drift: first is skipped, second radiates.
            lte_two = (
                f"Q1: QUAD, L={LENGTH}, K1=2.0, DX={DX}\n"
                "D: DRIF, L=0.5\n"
                f"Q2: QUAD, L={LENGTH}, K1=2.0, DX={DX}\n"
                "BL: LINE=(Q1, D, Q2)\n"
            )
            p_two, c_two = run_twiss(mode, lte_two)
            names = c_two["ElementName"]
            (i1,) = np.flatnonzero(names == "Q1")
            (i2,) = np.flatnonzero(names == "Q2")
            di2_q1 = float(c_two["dI2"][i1])
            di2_q2 = float(c_two["dI2"][i2])
            # Exact thick-quadrupole trajectory leaving Q1 and drifting 0.5 m to Q2 entrance.
            w = float(np.sqrt(2.0))
            x_q1_exit = DX * (1.0 - np.cos(w * LENGTH))
            xp_q1_exit = DX * w * np.sin(w * LENGTH)
            x_q2_ent = x_q1_exit + 0.5 * xp_q1_exit
            di2_q1_exp = LENGTH * (2.0 * (0.0 - DX)) ** 2
            di2_q2_exp = LENGTH * (2.0 * (x_q2_ent - DX)) ** 2
            np.testing.assert_allclose(di2_q2, di2_q2_exp, rtol=1e-6, atol=0.0)
            if not np.isclose(di2_q1, di2_q1_exp, rtol=1e-6, atol=0.0):
                defect = True
            print(
                f"{mode} two-QUAD line: Q1 dI2={di2_q1:.6e} (expected {di2_q1_exp:.6e}), "
                f"Q2 dI2={di2_q2:.6e} (expected {di2_q2_exp:.6e}), "
                f"total I2={p_two['I2']:.6e} (expected {di2_q1_exp + di2_q2_exp:.6e})"
            )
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

