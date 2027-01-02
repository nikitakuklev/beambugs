---
title: "OPT-45: Bend radiation integrals and driving terms ignore gradients and sextupoles given by USE_BN B1/B2 or F1/F2"
hide:
  - toc
---

# OPT-45 — Bend radiation integrals and driving terms ignore gradients and sextupoles given by USE_BN B1/B2 or F1/F2

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [src/twiss.cc:3213–3222](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L3213-L3222)<br>[src/twiss.cc:3233–3242](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L3233-L3242)<br>[src/twiss.cc:3243–3252](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L3243-L3252)<br>[src/twiss.cc:5306–5333](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L5306-L5333)<br>[src/twiss.cc:5528–5544](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L5528-L5544)<br>[src/compute_matrices.c:1220–1231](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L1220-L1231)<br>[1473–1479](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L1473-L1479)<br>[1908–1909](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L1908-L1909)<br>[src/csbend.c:1201–1259](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L1201-L1259)<br>[3024–3034](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L3024-L3034)<br>[src/track_data.c:429–431](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L429-L431)<br>[456–458](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L456-L458)<br>[1982–1993](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1982-L1993)<br>[2070–2074](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2070-L2074)<br>[doc/csbend.tex:29–37](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/csbend.tex#L29-L37)<br>[doc/elegant.tex:8470–8474](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8470-L8474) |

In `twiss_output`, bend radiation integrals and global and s-dependent driving terms read raw `K1` and `K2` on `SBEN`, `RBEN`, `CSBEND` and `CSRCSBEND`, ignoring gradients and sextupoles from `USE_BN=1` (`B1`/`B2`) or `CSBEND` `F1`/`F2` at `XREFERENCE`. Matrices and tracking apply both parameterizations, so tunes, chromaticities, β functions and dispersion η match the `K1`/`K2` lattice. In a matched FODO cell with two 1.000 m, 0.1000 rad bends (`K₁ = −0.6000 m⁻²`, `K₂ = 6.000 m⁻³`), the `K1`/`K2` form matches exact `I₄ = −0.09402 m⁻¹`, `Jₓ = 5.701` and analytic driving terms (`h₂₁₀₀₀ = 3.873`, `h₃₀₀₀₀ = 0.6626`, `dnux/dJx = −96.21`, `|f₃₀₀₀₀| = 0.3807`). Equivalent `USE_BN` and `F1`/`F2` forms report `I₄ = 7.098×10⁻⁴ m⁻¹`, `Jₓ = 0.9645` and zero driving terms.

Run `python OPT-45.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-45.py"

    [Download OPT-45.py](OPT-45.py)

    ```python
    """OPT-45: Bend radiation integrals and driving terms ignore gradients and sextupoles given by USE_BN B1/B2 or F1/F2

    In `twiss_output`, bend radiation integrals and global and s-dependent driving terms read raw `K1` and `K2` on `SBEN`, `RBEN`, `CSBEND` and `CSRCSBEND`, ignoring gradients and sextupoles from `USE_BN=1` (`B1`/`B2`) or `CSBEND` `F1`/`F2` at `XREFERENCE`. Matrices and tracking apply both parameterizations, so tunes, chromaticities, β functions and dispersion η match the `K1`/`K2` lattice. In a matched FODO cell with two 1.000 m, 0.1000 rad bends (`K₁ = −0.6000 m⁻²`, `K₂ = 6.000 m⁻³`), the `K1`/`K2` form matches exact `I₄ = −0.09402 m⁻¹`, `Jₓ = 5.701` and analytic driving terms (`h₂₁₀₀₀ = 3.873`, `h₃₀₀₀₀ = 0.6626`, `dnux/dJx = −96.21`, `|f₃₀₀₀₀| = 0.3807`). Equivalent `USE_BN` and `F1`/`F2` forms report `I₄ = 7.098×10⁻⁴ m⁻¹`, `Jₓ = 0.9645` and zero driving terms.

    Build a matched periodic FODO cell with two combined-function bends (`L = 1 m`, `ANGLE = 0.1 rad`, `K1 = -0.6 m^-2`, `K2 = 6 m^-3`) written in equivalent `K1`/`K2`, `USE_BN` `B1`/`B2` (for CSBEND, SBEN and CSRCSBEND) and `F1`/`F2` at `XREFERENCE` (for CSBEND) forms. Run radiation integrals and driving terms in separate `twiss_output` calls (avoiding parameter-slot interference), confirm identical tunes, chromaticities and optics across forms, and compare `I4`, `Jx`, `h21000`, `h30000`, `dnux/dJx` and `f30000` against exact combined-function bend integrals and analytic Hamiltonian sums.
    """

    from __future__ import annotations

    import numpy as np
    from _elegant import modes, run, verdict

    LENGTH = 1.0
    ANGLE = 0.1
    RHO = LENGTH / ANGLE
    K1_VAL = -0.6
    K2_VAL = 6.0
    B1_VAL = K1_VAL * RHO
    B2_VAL = K2_VAL * RHO
    XREF = 0.01
    F1_VAL = K1_VAL * RHO * XREF
    F2_VAL = 0.5 * K2_VAL * RHO * XREF**2


    def cell_lattice(bend_def: str) -> str:
        return f"""\
    B1: {bend_def}
    B2: {bend_def}
    QF1: QUAD, L=0.25, K1=2.80
    QF2: QUAD, L=0.25, K1=2.40
    D1: DRIF, L=0.35
    D2: DRIF, L=0.55
    D3: DRIF, L=0.45
    D4: DRIF, L=0.65
    CELL: LINE=(QF1, D1, B1, D2, QF2, D3, B2, D4)
    """


    def run_pair(mode: str, lte: str) -> tuple[dict[str, float], dict[str, np.ndarray], dict[str, float], complex]:
        """Run radiation integrals and driving terms separately to avoid parameter-slot interference."""
        ele_rad = """\
    &run_setup lattice="line.lte", use_beamline=CELL, p_central=6000, default_order=2 &end
    &run_control n_steps=1 &end
    &twiss_output filename="twiss.sdds", matched=1, radiation_integrals=1 &end
    """
        ele_dt = """\
    &run_setup lattice="line.lte", use_beamline=CELL, p_central=6000, default_order=2 &end
    &run_control n_steps=1 &end
    &twiss_output filename="twiss.sdds", matched=1,
     compute_driving_terms=1, leading_order_driving_terms_only=0,
     s_dependent_driving_terms_file="f.sdds" &end
    """
        r_rad = run({"line.lte": lte, "run.ele": ele_rad}, mode=mode, outputs=("twiss.sdds",))
        r_dt = run({"line.lte": lte, "run.ele": ele_dt}, mode=mode, outputs=("twiss.sdds", "f.sdds"))
        tw_r = r_rad["twiss.sdds"]
        tw_d = r_dt["twiss.sdds"]
        fs = r_dt["f.sdds"]
        p_rad = {p.name: float(p.data[0]) for p in tw_r.parameters if isinstance(p.data[0], (int, float, np.number))}
        c_rad = {c.name: np.asarray(c.data[0]) for c in tw_r.columns}
        p_dt = {p.name: float(p.data[0]) for p in tw_d.parameters if isinstance(p.data[0], (int, float, np.number))}
        f30_end = complex(float(fs[0, "Ref30000"][-1]), float(fs[0, "Imf30000"][-1]))
        return p_rad, c_rad, p_dt, f30_end


    def analytic_bend_i4_and_dt(
        cols: dict[str, np.ndarray],
        nux: float,
    ) -> tuple[float, complex, complex, complex]:
        """Exact thick sector-bend I4 and leading-order bend h21000, h30000, f30000."""
        names = cols["ElementName"]
        etax = cols["etax"]
        etaxp = cols["etaxp"]
        betax = cols["betax"]
        psix = cols["psix"]
        h = 1.0 / RHO
        kx2 = K1_VAL + h**2
        k = float(np.sqrt(abs(kx2)))
        i4_total = 0.0
        h21 = 0.0j
        h30 = 0.0j
        f30_sum = 0.0j
        obs_phix = 0.5 * float(psix[-2] + psix[-1])
        for bname in ("B1", "B2"):
            (idx,) = np.flatnonzero(names == bname)
            e0 = float(etax[idx - 1])
            ep0 = float(etaxp[idx - 1])
            # Exact dispersion integral over a sector bend with kx^2 = K1 + 1/rho^2 < 0:
            # eta(s) = e0 cosh(ks) + (ep0/k) sinh(ks) + (1 - cosh(ks))/(rho kx^2).
            if kx2 < 0:
                eta_int = (
                    e0 * np.sinh(k * LENGTH) / k
                    + ep0 * (np.cosh(k * LENGTH) - 1.0) / (k**2)
                    + (LENGTH - np.sinh(k * LENGTH) / k) / (RHO * kx2)
                )
            else:
                eta_int = (
                    e0 * np.sin(k * LENGTH) / k
                    + ep0 * (1.0 - np.cos(k * LENGTH)) / (k**2)
                    + (LENGTH - np.sin(k * LENGTH) / k) / (RHO * kx2)
                )
            i4_total += eta_int * h * (h**2 + 2.0 * K1_VAL)

            bx = 0.5 * float(betax[idx - 1] + betax[idx])
            px = 0.5 * float(psix[idx - 1] + psix[idx])
            b3l = 0.5 * K2_VAL * LENGTH
            h21 += (b3l / 8.0) * bx**1.5 * np.exp(1j * px)
            h30 += (b3l / 24.0) * bx**1.5 * np.exp(3j * px)
            dphi = obs_phix - px
            if dphi < 0:
                dphi += 2.0 * np.pi * nux
            f30_sum += (K2_VAL * LENGTH) * bx**1.5 * np.exp(3j * dphi)
        f30_exp = f30_sum / (48.0 * (1.0 - np.exp(2j * np.pi * 3.0 * nux)))
        return float(i4_total), h21, h30, f30_exp


    def main() -> None:
        defect = False
        families = [
            (
                "CSBEND",
                f"CSBEND, L={LENGTH}, ANGLE={ANGLE}, K1={K1_VAL}, K2={K2_VAL}, N_SLICES=16",
                [
                    (
                        "USE_BN B1/B2",
                        f"CSBEND, L={LENGTH}, ANGLE={ANGLE}, USE_BN=1, B1={B1_VAL}, B2={B2_VAL}, N_SLICES=16",
                    ),
                    (
                        "F1/F2 XREFERENCE",
                        f"CSBEND, L={LENGTH}, ANGLE={ANGLE}, F1={F1_VAL}, F2={F2_VAL}, XREFERENCE={XREF}, N_SLICES=16",
                    ),
                ],
            ),
            (
                "SBEN",
                f"SBEN, L={LENGTH}, ANGLE={ANGLE}, K1={K1_VAL}, K2={K2_VAL}",
                [
                    (
                        "USE_BN B1/B2",
                        f"SBEN, L={LENGTH}, ANGLE={ANGLE}, USE_BN=1, B1={B1_VAL}, B2={B2_VAL}",
                    ),
                ],
            ),
            (
                "CSRCSBEND",
                f"CSRCSBEND, L={LENGTH}, ANGLE={ANGLE}, K1={K1_VAL}, K2={K2_VAL}, N_SLICES=16, BINS=32, CSR=0, ISR=0, SYNCH_RAD=0",
                [
                    (
                        "USE_BN B1/B2",
                        f"CSRCSBEND, L={LENGTH}, ANGLE={ANGLE}, USE_BN=1, B1={B1_VAL}, B2={B2_VAL}, N_SLICES=16, BINS=32, CSR=0, ISR=0, SYNCH_RAD=0",
                    ),
                ],
            ),
        ]

        for mode in modes():
            for elem_type, k_def, alt_defs in families:
                pr_k, cr_k, pd_k, f30_k = run_pair(mode, cell_lattice(k_def))
                if not np.all(np.isfinite([pr_k["nux"], pr_k["nuy"], pr_k["I4"], pd_k["h21000"], pd_k["h30000"], pd_k["dnux/dJx"], abs(f30_k)])):
                    raise RuntimeError(f"Unstable or nonfinite K1/K2 control for {elem_type}")
                i4_ana, h21_ana, h30_ana, f30_ana = analytic_bend_i4_and_dt(cr_k, pr_k["nux"])
                # Control: K1/K2 form matches exact combined-function I4 and analytic driving terms.
                np.testing.assert_allclose(pr_k["I4"], i4_ana, rtol=1e-11, atol=1e-13)
                np.testing.assert_allclose(
                    [pd_k["h21000"], pd_k["h30000"], abs(f30_k)],
                    [abs(h21_ana), abs(h30_ana), abs(f30_ana)],
                    rtol=1e-11,
                    atol=1e-13,
                )
                print(
                    f"{mode} {elem_type:9s} K1/K2 control: "
                    f"I4={pr_k['I4']:.6e} (analytic {i4_ana:.6e}), Jx={pr_k['Jx']:.5f}, "
                    f"h21000={pd_k['h21000']:.5f} ({abs(h21_ana):.5f}), "
                    f"h30000={pd_k['h30000']:.5f} ({abs(h30_ana):.5f}), "
                    f"dnux/dJx={pd_k['dnux/dJx']:.4f}, |f30000|={abs(f30_k):.5f} ({abs(f30_ana):.5f})"
                )

                for alt_label, alt_def in alt_defs:
                    pr_a, _, pd_a, f30_a = run_pair(mode, cell_lattice(alt_def))
                    # Control: linear and chromatic optics are identical across parameterizations.
                    np.testing.assert_allclose(
                        [pr_a["nux"], pr_a["nuy"], pr_a["dnux/dp"], pr_a["dnuy/dp"]],
                        [pr_k["nux"], pr_k["nuy"], pr_k["dnux/dp"], pr_k["dnuy/dp"]],
                        rtol=1e-11,
                        atol=1e-13,
                    )
                    mismatch = not (
                        np.isclose(pr_a["I4"], pr_k["I4"], rtol=1e-6)
                        and np.isclose(pd_a["h21000"], pd_k["h21000"], rtol=1e-6)
                        and np.isclose(pd_a["h30000"], pd_k["h30000"], rtol=1e-6)
                        and np.isclose(pd_a["dnux/dJx"], pd_k["dnux/dJx"], rtol=1e-6)
                        and np.isclose(abs(f30_a), abs(f30_k), rtol=1e-6)
                    )
                    if mismatch:
                        defect = True
                    print(
                        f"{mode} {elem_type:9s} {alt_label:16s}: "
                        f"I4={pr_a['I4']:.6e} (expected {pr_k['I4']:.6e}), "
                        f"Jx={pr_a['Jx']:.5f} ({pr_k['Jx']:.5f}), "
                        f"h21000={pd_a['h21000']:.5f} ({pd_k['h21000']:.5f}), "
                        f"h30000={pd_a['h30000']:.5f} ({pd_k['h30000']:.5f}), "
                        f"dnux/dJx={pd_a['dnux/dJx']:.4f} ({pd_k['dnux/dJx']:.4f}), "
                        f"|f30000|={abs(f30_a):.5f} ({abs(f30_k):.5f})"
                    )
        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">bend radiation integrals</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Found<br><small class="bb-scope">bend resonance driving terms</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

