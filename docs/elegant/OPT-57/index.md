---
title: "OPT-57: sasefel slice normalized emittances use the whole-beam mean momentum instead of the slice's"
hide:
  - toc
---

# OPT-57 — sasefel slice normalized emittances use the whole-beam mean momentum instead of the slice's

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [whole-beam emittances, src/sasefel.c:561–564](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sasefel.c#L561-L564)<br>[slice normalized emittances, src/sasefel.c:713–716](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sasefel.c#L713-L716)<br>[FEL slice call, src/sasefel.c:723–738](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sasefel.c#L723-L738)<br>[`slice_fraction` and `n_slices`, doc/elegant.tex:7610–7619](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7610-L7619)<br>[`exact_normalized_emittance`, doc/elegant.tex:4386–4387](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L4386-L4387) |

In `sasefel` slice analysis (`n_slices > 1`), Elegant computes each slice's mean momentum `pCentralSlice` correctly but multiplies each slice's geometric emittances by the whole-beam mean momentum `pCentral` when writing normalized slice emittances `enxSlice` and `enySlice`. For any chirped bunch, each slice's normalized emittance errs by the ratio of whole-beam momentum to slice momentum. For 4000 electrons at 1000 mₑc with geometric emittance 2.400×10⁻⁷ m, four equal slices and a 20.00% full-width linear chirp, the physical normalized emittances are 2.220×10⁻⁴, 2.340×10⁻⁴, 2.460×10⁻⁴ and 2.580×10⁻⁴ m; Elegant writes 2.400×10⁻⁴ m for every slice (+8.117% to −6.975%, and +0.3768% to −0.3735% at 1.000% chirp). Whole-beam emittances, unchirped bunches and FEL gain parameters are unaffected.

Run `python OPT-57.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-57.py"

    [Download OPT-57.py](OPT-57.py)

    ```python
    """OPT-57: sasefel slice normalized emittances use the whole-beam mean momentum instead of the slice's

    In `sasefel` slice analysis (`n_slices > 1`), Elegant computes each slice's mean momentum
    `pCentralSlice` correctly but multiplies each slice's geometric emittances by the whole-beam mean
    momentum `pCentral` when writing normalized slice emittances `enxSlice` and `enySlice`. For any
    chirped bunch, each slice's normalized emittance errs by the ratio of whole-beam momentum to slice
    momentum. For 4000 electrons at 1000 mₑc with geometric emittance 2.400×10⁻⁷ m, four equal slices
    and a 20.00% full-width linear chirp, the physical normalized emittances are 2.220×10⁻⁴,
    2.340×10⁻⁴, 2.460×10⁻⁴ and 2.580×10⁻⁴ m; Elegant writes 2.400×10⁻⁴ m for every slice (+8.117% to
    −6.975%, and +0.3768% to −0.3735% at 1.000% chirp). Whole-beam emittances, unchirped bunches and
    FEL gain parameters are unaffected.

    The script tracks 4000 electrons through `CHARGE` and a zero-length drift with `sasefel`
    (`n_slices=4, slice_fraction=0.25`) in serial Elegant (and 3-rank Pelegant with `--mpi`) for linear
    energy chirps of 0% (control), 1% and 20% full width. Each of the 1000 evenly spaced time levels
    carries a complete symmetric four-particle phase-space quartet of exact geometric emittance
    ε = 2.4×10⁻⁷ m in both planes, so every slice selected by time percentiles has exact geometric
    emittance ε regardless of boundary placement. The script compares `enxSlice` and `enySlice` against
    ε × `pCentralSlice` and checks the unchirped run, whole-beam `enx`/`eny` and FEL wavelength scaling
    as controls.
    """

    from __future__ import annotations

    import sys

    import numpy as np
    from _elegant import modes, run, verdict

    N_LEVELS = 1000  # 1000 time levels x 4 particles per quartet = 4000 electrons
    P_MEAN = 1000.0  # reference and mean momentum (m_e c)
    A, B = 8e-4, 3e-4  # m, rad: quartet geometric emittance = A * B = 2.4e-7 m
    EMIT_GEOM = A * B
    CHIRPS = (0.0, 0.01, 0.20)
    RTOL_CTRL = 1e-10
    RTOL_DEFECT = 1e-5


    def make_beam(chirp: float) -> dict[str, np.ndarray]:
        """4000 electrons: 1000 time levels, each holding a complete zero-covariance quartet.

        Because all four particles of a quartet share one arrival time t and one momentum p(t), any
        strict time-percentile window (xLimit[0] < t < xLimit[1]) selects an integer number of
        complete quartets, keeping geometric emittance exact (A * B) in both serial and MPI.
        """
        t_levels = np.linspace(-1e-12, 1e-12, N_LEVELS)
        t = np.repeat(t_levels, 4)
        x = np.tile([A, A, -A, -A], N_LEVELS)
        xp = np.tile([B, -B, B, -B], N_LEVELS)
        y = 2.0 * x
        yp = 0.5 * xp
        p = P_MEAN * (1.0 + chirp * (t / 2e-12))
        return {"x": x, "xp": xp, "y": y, "yp": yp, "t": t, "p": p}


    def run_sasefel(mode: str, chirp: float):
        lte = "Q: CHARGE,TOTAL=1e-9\nD: EDRIFT,L=0\nBL: LINE=(Q,D)\n"
        ele = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P_MEAN!r} &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sasefel output=sase.sdds, beta=10, undulator_K=3.1, undulator_period=0.033, "
            "n_slices=4, slice_fraction=0.25 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        return run(
            {"lattice.lte": lte, "run.ele": ele},
            mode,
            {"beam.sdds": make_beam(chirp)},
            outputs=("sase.sdds",),
        )["sase.sdds"]


    def main() -> None:
        defect = False
        print(f"N={4 * N_LEVELS}, P_mean={P_MEAN:g} m_e c, geometric emit={EMIT_GEOM:.4g} m, 4 slices")
        for mode in modes():
            for chirp in CHIRPS:
                s = run_sasefel(mode, chirp)
                p_whole = float(s["pCentral"].data[0])
                enx_whole = float(s["enx"].data[0])
                eny_whole = float(s["eny"].data[0])
                exp_whole = p_whole * EMIT_GEOM
                if not (
                    np.isclose(p_whole, P_MEAN, rtol=RTOL_CTRL, atol=0.0)
                    and np.isclose(enx_whole, exp_whole, rtol=RTOL_CTRL, atol=0.0)
                    and np.isclose(eny_whole, exp_whole, rtol=RTOL_CTRL, atol=0.0)
                ):
                    sys.exit(f"{mode} chirp={chirp}: whole-beam control disagrees")

                p_slices = [float(s[f"pCentralSlice{i:02d}"].data[0]) for i in range(1, 5)]
                enx_slices = [float(s[f"enxSlice{i:02d}"].data[0]) for i in range(1, 5)]
                eny_slices = [float(s[f"enySlice{i:02d}"].data[0]) for i in range(1, 5)]
                wl_slices = [float(s[f"lightWavelengthSlice{i:02d}"].data[0]) for i in range(1, 5)]
                exp_slices = [ps * EMIT_GEOM for ps in p_slices]

                # Control: FEL resonance wavelength scales as 1 / p_slice^2 (pCentralSlice is used there).
                wl_ratio_obs = wl_slices[0] / wl_slices[3]
                wl_ratio_exp = (p_slices[3] / p_slices[0]) ** 2
                if not np.isclose(wl_ratio_obs, wl_ratio_exp, rtol=1e-6, atol=0.0):
                    sys.exit(f"{mode} chirp={chirp}: slice wavelength ratio disagrees with pCentralSlice")

                errs_pct = [(obs / exp - 1.0) * 100.0 for obs, exp in zip(enx_slices, exp_slices, strict=True)]
                label = f"{mode} chirp={chirp * 100:g}%" + (" (control)" if chirp == 0.0 else "")
                print(
                    f"{label}: pCentralSlice={[round(v, 3) for v in p_slices]}, "
                    f"enxSlice observed={[float(f'{v:.6g}') for v in enx_slices]} "
                    f"expected={[float(f'{v:.6g}') for v in exp_slices]} "
                    f"err%={[round(e, 4) for e in errs_pct]} "
                    f"(whole-p*eps={exp_whole:.6g}, wl1/wl4={wl_ratio_obs:.6f})"
                )

                if chirp == 0.0:
                    if not (
                        np.allclose(enx_slices, exp_slices, rtol=RTOL_CTRL, atol=0.0)
                        and np.allclose(eny_slices, exp_slices, rtol=RTOL_CTRL, atol=0.0)
                    ):
                        sys.exit(f"{mode}: unchirped control disagrees")
                else:
                    defect |= not np.allclose(enx_slices, exp_slices, rtol=RTOL_DEFECT, atol=0.0)
                    defect |= not np.allclose(eny_slices, exp_slices, rtol=RTOL_DEFECT, atol=0.0)

        print(
            f"comparison: whole-beam and unchirped controls rtol={RTOL_CTRL:g}; "
            f"defect if chirped slice enx/eny misses pCentralSlice*eps by >{RTOL_DEFECT:g} relative"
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

