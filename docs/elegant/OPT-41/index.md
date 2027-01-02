---
title: "OPT-41: Driving-term parameters are written five slots early under the wrong names when radiation integrals are also requested"
hide:
  - toc
---

# OPT-41 — Driving-term parameters are written five slots early under the wrong names when radiation integrals are also requested

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P1 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/twiss.cc:1116–1122](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L1116-L1122)<br>[1753–1757](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L1753-L1757)<br>[src/twiss.cc:1212–1314](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L1212-L1314)<br>[1758–1770](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L1758-L1770)<br>[src/twiss.cc:1413–1428](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L1413-L1428)<br>[src/twiss.cc:1501–1527](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L1501-L1527)<br>[doc/elegant.tex:8386–8419](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8386-L8419)<br>[8470–8474](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8470-L8474)<br>[8537–8545](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8537-L8545)<br>[src/optimize.c:2443–2467](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/optimize.c#L2443-L2467) |

When `twiss_output` enables both `radiation_integrals=1` and `compute_driving_terms=1`, Elegant anchors the driving-term SDDS parameter index after `U0` even though five Sokolov–Ternov polarization parameters follow `U0`. Every driving-term parameter is written five slots early: the first five values (`dnux/dJx`, `dnux/dJy`, `dnuy/dJy`, `h11001`, `h00111`) are overwritten by the polarization outputs, the next 67 appear under names five entries earlier, and the last five (`Imh11200` to `Imh00400`) remain zero. In a periodic FODO cell whose `radiation_integrals=0` baseline matches analytic Bengtsson sextupole sums, all 72 driving-term parameters disagree: `dnux/dJx` reports 0.001509 m⁻¹ (the `h10100` value) against 24.87 m⁻¹, `h21000` reports 2.297 m⁻¹/² (`h20001`) against 1.399 m⁻¹/², and `Imh00400` reports 0 against 6.773 m⁻¹. The radiation and polarization parameters themselves are unaffected.

Run `python OPT-41.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-41.py"

    [Download OPT-41.py](OPT-41.py)

    ```python
    """OPT-41: Driving-term parameters are written five slots early under the wrong names when radiation integrals are also requested

    When `twiss_output` enables both `radiation_integrals=1` and `compute_driving_terms=1`, Elegant anchors the driving-term SDDS parameter index after `U0` even though five Sokolov–Ternov polarization parameters follow `U0`. Every driving-term parameter is written five slots early: the first five values (`dnux/dJx`, `dnux/dJy`, `dnuy/dJy`, `h11001`, `h00111`) are overwritten by the polarization outputs, the next 67 appear under names five entries earlier, and the last five (`Imh11200` to `Imh00400`) remain zero. In a periodic FODO cell whose `radiation_integrals=0` baseline matches analytic Bengtsson sextupole sums, all 72 driving-term parameters disagree: `dnux/dJx` reports 0.001509 m⁻¹ (the `h10100` value) against 24.87 m⁻¹, `h21000` reports 2.297 m⁻¹/² (`h20001`) against 1.399 m⁻¹/², and `Imh00400` reports 0 against 6.773 m⁻¹. The radiation and polarization parameters themselves are unaffected.

    Build a periodic combined-function FODO ring containing two sextupole families, a tilted quadrupole and an octupole so all 72 driving-term parameters are nonzero, and run `twiss_output` with driving terms alone, radiation integrals alone and both together. Verify the driving-term baseline against analytic leading-order sextupole sums, check that radiation and polarization parameters survive unchanged, and verify the exact five-slot parameter shift and trailing zeros when both flags are set.
    """

    from __future__ import annotations

    import numpy as np
    from _elegant import modes, run, verdict

    DT_NAMES = [
        "dnux/dJx",
        "dnux/dJy",
        "dnuy/dJy",
        "h11001",
        "h00111",
        "h10100",
        "h10010",
        "h21000",
        "h30000",
        "h10110",
        "h10020",
        "h10200",
        "h20001",
        "h00201",
        "h10002",
        "h22000",
        "h11110",
        "h00220",
        "h31000",
        "h40000",
        "h20110",
        "h11200",
        "h20020",
        "h20200",
        "h00310",
        "h00400",
    ]
    DT_NAMES += [f"Re{n}" for n in DT_NAMES[3:]] + [f"Im{n}" for n in DT_NAMES[3:]]
    RAD_NAMES = [
        "I1",
        "I2",
        "I3",
        "I4",
        "I5",
        "ex0",
        "enx0",
        "taux",
        "Jx",
        "tauy",
        "Jy",
        "Sdelta0",
        "taudelta",
        "Jdelta",
        "U0",
        "I3pos",
        "I3neg",
        "tauP",
        "Peq",
        "PstLimit",
    ]

    LATTICE = """\
    B1: SBEN, L=1.0, ANGLE=0.19634954084936207
    B2: SBEN, L=1.0, ANGLE=0.19634954084936207
    QF: QUAD, L=0.25, K1=1.35
    QD: QUAD, L=0.25, K1=-1.18
    QT: QUAD, L=0.10, K1=0.04, TILT=0.12
    S1: KSEXT, L=0.15, K2=12.0, N_SLICES=8
    S2: KSEXT, L=0.15, K2=-16.0, N_SLICES=8
    O1: KOCT, L=0.10, K3=180.0, N_SLICES=8
    D1: DRIF, L=0.35
    D2: DRIF, L=0.45
    D3: DRIF, L=0.30
    D4: DRIF, L=0.55
    D5: DRIF, L=0.40
    CELL: LINE=(QF, D1, S1, D2, B1, D3, QD, D4, S2, D5, B2, D1, QT, D3, O1, D2)
    """


    def run_twiss(mode: str, *, rad: int, dt: int) -> tuple[dict[str, float], dict[str, np.ndarray]]:
        ele = f"""\
    &run_setup lattice="line.lte", use_beamline=CELL, p_central=6000, default_order=2 &end
    &run_control n_steps=1 &end
    &twiss_output filename="twiss.sdds", matched=1,
     radiation_integrals={rad}, compute_driving_terms={dt},
     leading_order_driving_terms_only=0 &end
    """
        res = run({"line.lte": LATTICE, "run.ele": ele}, mode=mode, outputs=("twiss.sdds",))
        tw = res["twiss.sdds"]
        params = {p.name: float(p.data[0]) for p in tw.parameters if isinstance(p.data[0], (int, float, np.number))}
        cols = {c.name: np.asarray(c.data[0]) for c in tw.columns}
        return params, cols


    def analytic_sext_h(cols: dict[str, np.ndarray]) -> tuple[complex, complex]:
        """Bengtsson leading-order h21000 and h30000 summed over the two sextupoles."""
        names = cols["ElementName"]
        betax = cols["betax"]
        psix = cols["psix"]
        h21000 = 0.0j
        h30000 = 0.0j
        for ename, k2l in (("S1", 12.0 * 0.15), ("S2", -16.0 * 0.15)):
            (idx,) = np.flatnonzero(names == ename)
            bx = 0.5 * (betax[idx - 1] + betax[idx])
            px = 0.5 * (psix[idx - 1] + psix[idx])
            b3l = 0.5 * k2l
            h21000 += (b3l / 8.0) * bx**1.5 * np.exp(1j * px)
            h30000 += (b3l / 24.0) * bx**1.5 * np.exp(3j * px)
        return h21000, h30000


    def main() -> None:
        defect = False
        for mode in modes():
            p_dt, cols_dt = run_twiss(mode, rad=0, dt=1)
            p_rad, _ = run_twiss(mode, rad=1, dt=0)
            p_both, _ = run_twiss(mode, rad=1, dt=1)

            # Control 1: analytic leading-order sextupole driving terms match baseline.
            h21_exp, h30_exp = analytic_sext_h(cols_dt)
            h21_base = complex(p_dt["Reh21000"], p_dt["Imh21000"])
            h30_base = complex(p_dt["Reh30000"], p_dt["Imh30000"])
            np.testing.assert_allclose([h21_base, h30_base], [h21_exp, h30_exp], rtol=1e-12, atol=1e-14)
            print(
                f"{mode} baseline analytic control (rad=0, dt=1): "
                f"h21000={h21_base:.6g} (analytic {h21_exp:.6g}), "
                f"h30000={h30_base:.6g} (analytic {h30_exp:.6g})"
            )

            # Control 2: all 72 baseline driving terms are finite, and all 67 non-real-invariant
            # terms (every term except the five purely real Imh11001, Imh00111, Imh22000, Imh11110,
            # Imh00220) are strictly nonzero, including the first five and last five slots.
            real_only_im = {"Imh11001", "Imh00111", "Imh22000", "Imh11110", "Imh00220"}
            base_vals = np.array([p_dt[n] for n in DT_NAMES], dtype=float)
            both_vals = np.array([p_both[n] for n in DT_NAMES], dtype=float)
            if not (np.all(np.isfinite(base_vals)) and np.all(np.isfinite(both_vals))):
                raise RuntimeError("Nonfinite driving-term parameter")
            unexpected_zeros = [
                n
                for n, v in zip(DT_NAMES, base_vals, strict=True)
                if n not in real_only_im and abs(v) < 1e-12
            ]
            if unexpected_zeros:
                raise RuntimeError(f"Baseline driving terms unexpectedly near zero: {unexpected_zeros}")

            # Control 3: radiation and polarization parameters are unchanged when dt=1 is added.
            rad_base = np.array([p_rad[n] for n in RAD_NAMES], dtype=float)
            rad_both = np.array([p_both[n] for n in RAD_NAMES], dtype=float)
            np.testing.assert_allclose(rad_both, rad_base, rtol=1e-13, atol=1e-15)
            print(
                f"{mode} radiation/polarization control (rad=1, dt=1 vs dt=0): "
                f"max rel err={np.max(np.abs(rad_both - rad_base) / np.maximum(np.abs(rad_base), 1e-30)):.3e} "
                f"(I3pos={p_both['I3pos']:.6g}, PstLimit={p_both['PstLimit']:.6g})"
            )

            # Defect check: compare all 72 driving terms by name and verify exact 5-slot shift.
            n_wrong = int(np.sum(~np.isclose(both_vals, base_vals, rtol=1e-12, atol=1e-14)))
            shift_match = bool(
                np.allclose(both_vals[:67], base_vals[5:], rtol=1e-13, atol=1e-15)
                and np.all(both_vals[67:] == 0.0)
            )
            print(
                f"{mode} combined (rad=1, dt=1): {n_wrong}/72 driving terms wrong; "
                f"exact 5-slot shift + 5 trailing zeros={shift_match}"
            )
            for name, shifted_src in (
                ("dnux/dJx", "h10100"),
                ("h21000", "h20001"),
                ("h30000", "h00201"),
                ("Reh11001", "Reh30000"),
                ("Imh00400", "(unwritten)"),
            ):
                src_val = p_dt.get(shifted_src, 0.0)
                print(
                    f"{mode}   {name:10s}: observed={p_both[name]:.10g}, "
                    f"expected={p_dt[name]:.10g} (rad=0 baseline); "
                    f"5-slot source {shifted_src}={src_val:.10g}"
                )
            if n_wrong > 0:
                defect = True
        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

