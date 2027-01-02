---
title: "SCT-27: IBSCATTER omits each segment's first element from the averaged growth rate"
hide:
  - toc
---

# SCT-27 — IBSCATTER omits each segment's first element from the averaged growth rate

| | |
|---|---|
| Code | [Elegant](../index.md) · Scattering and pressure |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`init_IBS` segment time and length, ibs_tracking.c:833–855](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibs_tracking.c#L833-L855)<br>[`init_IBS` exit sampling, ibs_tracking.c:893–900](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibs_tracking.c#L893-L900)<br>[`IBSRate` trapezoidal weights, zibs.c:79–89](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/zibs.c#L79-L89)<br>[IBSCATTER, ibscatter.tex:5–8](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ibscatter.tex#L5-L8) |

IBSCATTER records only element-exit positions and Twiss values for each segment, so its trapezoidal growth-rate average spans from the first element's exit to the segment's end, omitting the first element. The applied growth still multiplies that average by the full segment transit time, including the omitted element. In a 6 m drift line starting with a 4 m drift followed by twenty 0.1 m drifts (1 nC at 200 mₑc, FORCE_MATCHED_TWISS=1), the longitudinal growth rate is 1.336×10⁴ s⁻¹, matching the final 2 m alone instead of the 2.720×10⁴ s⁻¹ full-segment average (49.12%). The same omission recurs in segments after an upstream IBSCATTER; inserting a zero-length element at the segment start includes the first element.

Run `python SCT-27.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: SCT-27.py"

    [Download SCT-27.py](SCT-27.py)

    ```python
    """SCT-27: IBSCATTER omits each segment's first element from the averaged growth rate

    IBSCATTER records only element-exit positions and Twiss values for each segment, so its trapezoidal
    growth-rate average spans from the first element's exit to the segment's end, omitting the first
    element. The applied growth still multiplies that average by the full segment transit time,
    including the omitted element. In a 6 m drift line starting with a 4 m drift followed by twenty
    0.1 m drifts (1 nC at 200 mₑc, FORCE_MATCHED_TWISS=1), the longitudinal growth rate is
    1.336×10⁴ s⁻¹, matching the final 2 m alone instead of the 2.720×10⁴ s⁻¹ full-segment average
    (49.12%). The same omission recurs in segments after an upstream IBSCATTER; inserting a zero-length
    element at the segment start includes the first element.

    The script runs IBSCATTER with `FORCE_MATCHED_TWISS=1` on a 6 m drift segment starting with a 4 m
    drift followed by twenty 0.1 m drifts, both as the first segment of a line and as a second segment
    immediately after an upstream IBSCATTER. It compares the tracked fractional rms momentum-spread
    increment (serial and three-rank Pelegant with `--mpi`) and the serial integrated longitudinal
    growth rate against a finely subdivided 60-drift reference and trapezoidal integration of its local
    rates over both the full 6 m segment and the truncated 2 m tail. Inserting a zero-length
    element (`CHARGE` or `MARK`) before the 4 m drift serves as the inclusion control.
    """

    from __future__ import annotations

    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    C = 299792458.0
    P0 = 200.0
    Q_C = 1e-9
    EX, EY = 1e-8, 2e-9
    SIGMA_DELTA, SIGMA_Z = 5e-4, 1e-3
    BETA_X0, BETA_Y0 = 2.0, 2.0
    COUNT = 1024


    def make_beam() -> dict[str, np.ndarray]:
        rng = np.random.default_rng(2701)
        s = rng.normal(size=(COUNT, 6))
        s -= s.mean(axis=0)
        s = np.linalg.qr(s)[0] * np.sqrt(COUNT)
        return {
            "x": np.sqrt(EX * BETA_X0) * s[:, 0],
            "xp": np.sqrt(EX / BETA_X0) * s[:, 1],
            "y": np.sqrt(EY * BETA_Y0) * s[:, 2],
            "yp": np.sqrt(EY / BETA_Y0) * s[:, 3],
            "t": SIGMA_Z / C * s[:, 4],
            "p": P0 * (1.0 + SIGMA_DELTA * s[:, 5]),
        }


    def run_line(mode: str, beam: dict[str, np.ndarray], line_expr: str, factor2: float, two_seg: bool = False):
        lte = (
            f"Q: CHARGE,TOTAL={Q_C!r}\n"
            "M: MARK\n"
            "D0: DRIF,L=4\n"
            "DF: DRIF,L=0.1\n"
            'IBS1: IBSCATTER,ISRING=0,BUNCHED_BEAM_MODE=0,SMOOTH=1,FORCE_MATCHED_TWISS=1,'
            f'FACTOR={(1e-12 if two_seg else factor2)!r},FILENAME="ibs1.sdds"\n'
            'IBS2: IBSCATTER,ISRING=0,BUNCHED_BEAM_MODE=0,SMOOTH=1,FORCE_MATCHED_TWISS=1,'
            f'FACTOR={factor2!r},FILENAME="ibs2.sdds"\n'
            f"BL: LINE={line_expr}\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},output=out.sdds &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            f"&twiss_output matched=0,beta_x={BETA_X0!r},alpha_x=0,beta_y={BETA_Y0!r},alpha_y=0 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        target_ibs = "ibs2.sdds" if two_seg else "ibs1.sdds"
        outs = ("out.sdds",) if factor2 == 0 else ("out.sdds", target_ibs)
        res = run({"lattice.lte": lte, "run.ele": ele}, mode, {"beam.sdds": beam}, outputs=outs)
        out = particles(res["out.sdds"])
        if len(out["p"]) != COUNT:
            sys.exit(f"{mode}: particle loss")
        return out, res.get(target_ibs)


    def main() -> None:
        beam = make_beam()
        defect = False
        for mode in modes():
            # --- Segment 1: 6 m total (s in [0, 6] m) ---
            ref1_0, _ = run_line(mode, beam, "(Q,60*DF,IBS1)", 0.0, two_seg=False)
            sd_ref1 = float(np.std(ref1_0["p"]))
            out1_fine, ibs1_fine = run_line(mode, beam, "(Q,60*DF,IBS1)", 1.0, two_seg=False)
            out1_d0, ibs1_d0 = run_line(mode, beam, "(D0,Q,20*DF,IBS1)", 1.0, two_seg=False)
            out1_ctrl, ibs1_ctrl = run_line(mode, beam, "(Q,D0,20*DF,IBS1)", 1.0, two_seg=False)

            inc1_fine = float(np.std(out1_fine["p"])) / sd_ref1 - 1.0
            inc1_d0 = float(np.std(out1_d0["p"])) / sd_ref1 - 1.0
            inc1_ctrl = float(np.std(out1_ctrl["p"])) / sd_ref1 - 1.0

            # --- Segment 2: 6 m total after a 2 m upstream segment (s in [2, 8] m) ---
            ref2_0, _ = run_line(mode, beam, "(Q,20*DF,IBS1,M,60*DF,IBS2)", 0.0, two_seg=True)
            sd_ref2 = float(np.std(ref2_0["p"]))
            out2_fine, ibs2_fine = run_line(mode, beam, "(Q,20*DF,IBS1,M,60*DF,IBS2)", 1.0, two_seg=True)
            out2_d0, ibs2_d0 = run_line(mode, beam, "(Q,20*DF,IBS1,D0,20*DF,IBS2)", 1.0, two_seg=True)
            out2_ctrl, ibs2_ctrl = run_line(mode, beam, "(Q,20*DF,IBS1,M,D0,20*DF,IBS2)", 1.0, two_seg=True)

            inc2_fine = float(np.std(out2_fine["p"])) / sd_ref2 - 1.0
            inc2_d0 = float(np.std(out2_d0["p"])) / sd_ref2 - 1.0
            inc2_ctrl = float(np.std(out2_ctrl["p"])) / sd_ref2 - 1.0

            if mode == "serial":
                assert ibs1_fine is not None and ibs1_d0 is not None and ibs1_ctrl is not None
                assert ibs2_fine is not None and ibs2_d0 is not None and ibs2_ctrl is not None
                # From the finely sampled local rate column dIBSRatez(s), integrate over the full 6 m
                # segment and over the truncated 2 m tail [s_start+4, s_end] independently with trapezoid.
                for seg_label, ibs_f, ibs_d, ibs_c, s_start, s_cut in (
                    ("segment 1 [0,6] m", ibs1_fine, ibs1_d0, ibs1_ctrl, 0.0, 4.0),
                    ("segment 2 [2,8] m", ibs2_fine, ibs2_d0, ibs2_ctrl, 2.0, 6.0),
                ):
                    sf = np.asarray(ibs_f[0, "s"])
                    rf = np.asarray(ibs_f[0, "dIBSRatez"])
                    mask = sf >= s_cut - 1e-12
                    full_avg = float(np.trapezoid(rf, sf) / (sf[-1] - sf[0]))
                    tail_avg = float(np.trapezoid(rf[mask], sf[mask]) / (sf[-1] - s_cut))
                    gz_f = float(ibs_f["zGrowthRate"].data[0])
                    gz_d = float(ibs_d["zGrowthRate"].data[0])
                    gz_c = float(ibs_c["zGrowthRate"].data[0])
                    s0_d = float(np.asarray(ibs_d[0, "s"])[0])
                    ds_d = float(ibs_d["ds"].data[0])
                    if not np.isclose(gz_f, full_avg, rtol=1e-10, atol=0.0):
                        sys.exit(f"serial {seg_label}: fine rate {gz_f} != trapezoid {full_avg}")
                    print(
                        f"serial {seg_label} zGrowthRate [1/s]: "
                        f"D0-first observed={gz_d:.10g} (s[0]={s0_d:g} m, ds={ds_d:g} m) "
                        f"expected(fine full)={gz_f:.10g} "
                        f"leading-zero-len={gz_c:.10g} "
                        f"tail-only [{s_cut:g},{s_start + 6:g}] m={tail_avg:.10g}"
                    )
                    # Confirm the omitted-element diagnosis if the rate is far below the full-segment average.
                    omitted = abs(gz_d / gz_f - 1.0) > 0.1
                    if omitted and not np.isclose(gz_d, tail_avg, rtol=5e-3, atol=0.0):
                        sys.exit(
                            f"serial {seg_label}: D0-first rate {gz_d} does not match tail-only integral {tail_avg}"
                        )
                    defect |= omitted

            print(
                f"{mode} segment 1 d_sigma_p/sigma_p: "
                f"D0-first observed={inc1_d0:.10g} expected(fine)={inc1_fine:.10g} "
                f"CHARGE-first={inc1_ctrl:.10g} ratio={inc1_d0 / inc1_fine:.10g}"
            )
            print(
                f"{mode} segment 2 d_sigma_p/sigma_p: "
                f"D0-first observed={inc2_d0:.10g} expected(fine)={inc2_fine:.10g} "
                f"MARK-first={inc2_ctrl:.10g} ratio={inc2_d0 / inc2_fine:.10g}"
            )
            # Inclusion control stays within 5% of the fine full-segment reference.
            if abs(inc1_ctrl / inc1_fine - 1.0) > 0.05:
                sys.exit(f"{mode} segment 1 CHARGE-first control missed fine reference by >5%")
            defect |= abs(inc1_d0 / inc1_fine - 1.0) > 0.1
            defect |= abs(inc2_d0 / inc2_fine - 1.0) > 0.1

        print(
            "comparison: fine reference trapezoid rtol=1e-10; defect if D0-first misses full-segment rate by >10%"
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

