---
title: "SCT-26: IBSCATTER propagates the first segment's Twiss from the first element's exit values"
hide:
  - toc
---

# SCT-26 — IBSCATTER propagates the first segment's Twiss from the first element's exit values

| | |
|---|---|
| Code | [Elegant](../index.md) · Scattering and pressure |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`init_IBS` initialization, ibs_tracking.c:901–910](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibs_tracking.c#L901-L910)<br>[`FORCE_MATCHED_TWISS` default, track_data.c:2517](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2517)<br>[`track_IBS` Twiss call, ibs_tracking.c:372–373](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibs_tracking.c#L372-L373)<br>[`forth_propagate_twiss`, ibs_tracking.c:1151–1159](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibs_tracking.c#L1151-L1159)<br>[IBSCATTER, ibscatter.tex:5–8](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ibscatter.tex#L5-L8) |

With default FORCE_MATCHED_TWISS=0, IBSCATTER initializes first-segment Twiss propagation from the first element's exit values and propagates them through that element again. When the first element has nonzero length, every first-pass beta function is wrong, distorting the integrated intrabeam-scattering (IBS) growth rates. For a 1 nC, 200 mₑc electron bunch entering a 6 m drift line (entrance Twiss βx = 2.000 m, αx = 0) starting with a 4 m drift, IBSCATTER uses βx = 34.00, 42.50, and 52.00 m at 4, 5, and 6 m instead of 10.00, 14.50, and 20.00 m, reducing the momentum-spread increment to 40.57% of the matched value. A zero-length first element such as CHARGE avoids this on pass 1.

Run `python SCT-26.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: SCT-26.py"

    [Download SCT-26.py](SCT-26.py)

    ```python
    """SCT-26: IBSCATTER propagates the first segment's Twiss from the first element's exit values

    With default FORCE_MATCHED_TWISS=0, IBSCATTER initializes first-segment Twiss propagation from the
    first element's exit values and propagates them through that element again. When the first element
    has nonzero length, every first-pass beta function is wrong, distorting the integrated
    intrabeam-scattering (IBS) growth rates. For a 1 nC, 200 mₑc electron bunch entering a 6 m drift
    line (entrance Twiss βx = 2.000 m, αx = 0) starting with a 4 m drift, IBSCATTER uses βx = 34.00,
    42.50, and 52.00 m at 4, 5, and 6 m instead of 10.00, 14.50, and 20.00 m, reducing the
    momentum-spread increment to 40.57% of the matched value. A zero-length first element such as
    CHARGE avoids this on pass 1.

    The script tracks a matched 1024-particle electron bunch through a 6 m drift line starting with a
    4 m drift (`D0, Q, D1, D2, IBS`) and compares the default `FORCE_MATCHED_TWISS=0` against
    `FORCE_MATCHED_TWISS=1` and analytic drift propagation. It checks both the horizontal beta values
    recorded in the IBS diagnostic output (serial) and the tracked beam's fractional rms momentum-spread
    increment relative to `FACTOR=0` (serial and three-rank Pelegant with `--mpi`). Placing the
    zero-length `CHARGE` first (`Q, D0, D1, D2, IBS`) serves as the control where both settings agree.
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
    BETA_X0, ALPHA_X0 = 2.0, 0.0
    BETA_Y0, ALPHA_Y0 = 2.0, 0.0
    COUNT = 1024
    RTOL_CTRL = 1e-12


    def make_beam() -> dict[str, np.ndarray]:
        rng = np.random.default_rng(2601)
        s = rng.normal(size=(COUNT, 6))
        s -= s.mean(axis=0)
        s = np.linalg.qr(s)[0] * np.sqrt(COUNT)
        return {
            "x": np.sqrt(EX * BETA_X0) * s[:, 0],
            "xp": np.sqrt(EX / BETA_X0) * (s[:, 1] - ALPHA_X0 * s[:, 0]),
            "y": np.sqrt(EY * BETA_Y0) * s[:, 2],
            "yp": np.sqrt(EY / BETA_Y0) * (s[:, 3] - ALPHA_Y0 * s[:, 2]),
            "t": SIGMA_Z / C * s[:, 4],
            "p": P0 * (1.0 + SIGMA_DELTA * s[:, 5]),
        }


    def run_case(mode: str, beam: dict[str, np.ndarray], charge_first: bool, force_matched: int, factor: float):
        order = "(Q,D0,D1,D2,IBS)" if charge_first else "(D0,Q,D1,D2,IBS)"
        lte = (
            f"Q: CHARGE,TOTAL={Q_C!r}\n"
            "D0: DRIF,L=4\n"
            "D1: DRIF,L=1\n"
            "D2: DRIF,L=1\n"
            "IBS: IBSCATTER,ISRING=0,BUNCHED_BEAM_MODE=0,SMOOTH=1,"
            f'FORCE_MATCHED_TWISS={force_matched},FACTOR={factor!r},FILENAME="ibs.sdds"\n'
            f"BL: LINE={order}\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},output=out.sdds &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            f"&twiss_output matched=0,beta_x={BETA_X0!r},alpha_x={ALPHA_X0!r},"
            f"beta_y={BETA_Y0!r},alpha_y={ALPHA_Y0!r},filename=twi.sdds &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        outs = ("out.sdds", "twi.sdds") if factor == 0 else ("out.sdds", "ibs.sdds", "twi.sdds")
        res = run({"lattice.lte": lte, "run.ele": ele}, mode, {"beam.sdds": beam}, outputs=outs)
        out = particles(res["out.sdds"])
        if len(out["p"]) != COUNT:
            sys.exit(f"{mode}: particle loss in IBSCATTER run")
        return out, res.get("ibs.sdds"), res["twi.sdds"]


    def fmt(vals) -> str:
        return "[" + ", ".join(f"{float(v):.10g}" for v in np.ravel(vals)) + "]"


    def main() -> None:
        beam = make_beam()
        defect = False
        # Analytic drift beta(s) = beta0 + s^2 / beta0 for alpha0 = 0 at element exits s = [4, 4, 5, 6] m.
        s_exits = np.array([4.0, 4.0, 5.0, 6.0])
        beta_expected = BETA_X0 + s_exits**2 / BETA_X0
        # Propagating D0's exit Twiss (beta=10, alpha=-2) through D0 again shifts effective drift length by +4 m.
        beta_double = BETA_X0 + (s_exits + 4.0) ** 2 / BETA_X0

        for mode in modes():
            # Control: zero-length CHARGE first; its exit Twiss equals entrance Twiss.
            ref_ctrl, _, _ = run_case(mode, beam, charge_first=True, force_matched=1, factor=0.0)
            sd_ref_ctrl = float(np.std(ref_ctrl["p"]))
            out_c0, ibs_c0, _ = run_case(mode, beam, charge_first=True, force_matched=0, factor=1.0)
            out_c1, _, _ = run_case(mode, beam, charge_first=True, force_matched=1, factor=1.0)
            inc_c0 = float(np.std(out_c0["p"])) / sd_ref_ctrl - 1.0
            inc_c1 = float(np.std(out_c1["p"])) / sd_ref_ctrl - 1.0
            if inc_c1 <= 1e-4:
                sys.exit(f"{mode} control: IBS increment too small ({inc_c1})")
            if not np.isclose(inc_c0, inc_c1, rtol=RTOL_CTRL, atol=0.0):
                sys.exit(f"{mode} CHARGE-first control disagrees: {inc_c0} vs {inc_c1}")
            print(
                f"{mode} CHARGE-first control (d_sigma_p/sigma_p): "
                f"default observed={inc_c0:.10g} expected(matched)={inc_c1:.10g}"
            )

            # Trigger case: 4 m drift D0 first.
            ref_d0, _, twi_d0 = run_case(mode, beam, charge_first=False, force_matched=1, factor=0.0)
            sd_ref_d0 = float(np.std(ref_d0["p"]))
            out_d0_0, ibs_d0_0, _ = run_case(mode, beam, charge_first=False, force_matched=0, factor=1.0)
            out_d0_1, ibs_d0_1, _ = run_case(mode, beam, charge_first=False, force_matched=1, factor=1.0)
            inc_0 = float(np.std(out_d0_0["p"])) / sd_ref_d0 - 1.0
            inc_1 = float(np.std(out_d0_1["p"])) / sd_ref_d0 - 1.0

            # Verify twiss_output matches analytic drift propagation.
            twi_bx = np.asarray(twi_d0[0, "betax"])[1:5]
            if not np.allclose(twi_bx, beta_expected, rtol=1e-12, atol=0.0):
                sys.exit(f"{mode}: twiss_output betax {fmt(twi_bx)} != analytic {fmt(beta_expected)}")

            if mode == "serial":
                assert ibs_d0_0 is not None and ibs_d0_1 is not None and ibs_c0 is not None
                bx_0 = np.asarray(ibs_d0_0[0, "betax"])
                bx_1 = np.asarray(ibs_d0_1[0, "betax"])
                gz_0 = float(ibs_d0_0["zGrowthRate"].data[0])
                gz_1 = float(ibs_d0_1["zGrowthRate"].data[0])
                gx_0 = float(ibs_d0_0["xGrowthRate"].data[0])
                gx_1 = float(ibs_d0_1["xGrowthRate"].data[0])
                if not np.allclose(bx_1, beta_expected, rtol=1e-12, atol=0.0):
                    sys.exit(f"serial FORCE_MATCHED_TWISS=1 betax {fmt(bx_1)} != analytic {fmt(beta_expected)}")
                print(
                    f"serial D0-first betax at exits [4,4,5,6] m: "
                    f"default observed={fmt(bx_0)} expected={fmt(beta_expected)} "
                    f"(exit-propagated prediction={fmt(beta_double)})"
                )
                print(
                    f"serial D0-first (xGrowthRate, zGrowthRate) [1/s]: "
                    f"default observed=[{gx_0:.10g}, {gz_0:.10g}] expected(matched)=[{gx_1:.10g}, {gz_1:.10g}]"
                )
                bx_mismatch = not np.allclose(bx_0, beta_expected, rtol=1e-9, atol=0.0)
                if bx_mismatch and not np.allclose(bx_0, beta_double, rtol=1e-9, atol=0.0):
                    sys.exit(f"serial D0-first betax {fmt(bx_0)} matches neither expected nor double-propagated prediction")
                defect |= bx_mismatch

            print(
                f"{mode} D0-first d_sigma_p/sigma_p: "
                f"default observed={inc_0:.10g} expected(matched)={inc_1:.10g} ratio={inc_0 / inc_1:.10g}"
            )
            defect |= not np.isclose(inc_0, inc_1, rtol=1e-6, atol=0.0)

        print("comparison: CHARGE-first control rtol=1e-12; defect if D0-first default differs from matched by >1e-6 relative")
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

