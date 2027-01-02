---
title: "TRK-53: RFCA and RFCW lose transverse drift through weak-gain logarithmic cancellation"
hide:
  - toc
---

# TRK-53 — RFCA and RFCW lose transverse drift through weak-gain logarithmic cancellation

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-06 on Elegant commit [`0355dd6`](https://github.com/rtsoliday/elegant/commit/0355dd6aca12), committed 2026-11-03 |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f) (head build) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Commit | [[gh:https://github.com/rtsoliday/elegant/commit/07072b973cbcd64f9c5959891688d12735f81a0a]], fix<br>[[gh:https://github.com/rtsoliday/elegant/commit/108e3d9ed23a08abb695fe7c1d99c474c6bdfed4]], fix<br>[[gh:https://github.com/rtsoliday/elegant/commit/e40b6a3e1a150ce1c390e796a7c2b75704027016]], fix |
| Source | [src/simple_rfca.c:1053–1082](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/simple_rfca.c#L1053-L1082)<br>[src/compute_matrices.c:2535–2554](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/compute_matrices.c#L2535-L2554)<br>[src/compute_matrices.c:3116–3123](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L3116-L3123)<br>[src/track_data.c:608–612](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L608-L612)<br>[src/simple_rfca.c:995–1000](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L995-L1000)<br>[RFCA contract](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/doc/rfca.tex#L1-L17)<br>[src/simple_rfca.c:1037–1038](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1037-L1038)<br>[src/simple_rfca.c:622–635](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/simple_rfca.c#L622-L635)<br>[src/simple_rfca.c:1025–1036](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/simple_rfca.c#L1025-L1036)<br>[src/simple_rfca.c:530–542](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/simple_rfca.c#L530-L542)<br>[src/compute_matrices.c:3032–3033](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L3032-L3033) |

RFCA's default matrix tracker can corrupt transverse drift near zero net acceleration, including at ordinary RF voltage. In a 0.4 m, 1 MV, 500 MHz cavity at 180°, a 3 GeV/c electron with 10 µrad initial slope moves 3.996 µm instead of 4.000 µm, a 4.480 nm error. Independent momentum-profile quadrature identifies cancellation in the logarithmic transport coefficient, and kick tracking preserves the near-drift result. RFCW shares the failure; exactly zero voltage bypasses it.

Run `python TRK-53.py` with [_precision.py](../helpers/_precision.py) and [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-53.py"

    [Download TRK-53.py](TRK-53.py)

    ```python
    """TRK-53: RFCA and RFCW lose transverse drift through weak-gain logarithmic cancellation

    RFCA's default matrix tracker can corrupt transverse drift near zero net acceleration, including at ordinary RF voltage. In a 0.4 m, 1 MV, 500 MHz cavity at 180°, a 3 GeV/c electron with 10 µrad initial slope moves 3.996 µm instead of 4.000 µm, a 4.480 nm error. Independent momentum-profile quadrature identifies cancellation in the logarithmic transport coefficient, and kick tracking preserves the near-drift result. RFCW shares the failure; exactly zero voltage bypasses it.

    Track fixed rays through ordinary-voltage zero crossings and compare with 70-digit momentum-profile quadrature. Check a zero-voltage drift, aligned 16-kick tracking and finite-gain controls with cavity-center T_REFERENCE.
    """

    import math

    from _precision import (
        LENGTH,
        P0,
        C,
        mp,
        native,
        position_line,
        require_close,
        rf_transport,
        verdict,
    )


    def cavity(kind, p0, voltage, phase, frequency, kicks, model="none"):
        beta = p0 / math.sqrt(1 + p0 * p0)
        # T_REFERENCE is the reference particle's arrival time at the cavity center for both methods.
        reference = LENGTH / (2 * C * beta)
        extra = f",CELL_LENGTH={LENGTH},LSC=0" if kind == "RFCW" else ""
        return (
            f"{kind},L={LENGTH},VOLT={voltage:.17g},FREQ={frequency:.17g},PHASE={phase},"
            f"T_REFERENCE={reference:.17g},END1_FOCUS=0,END2_FOCUS=0,CHANGE_P0=0,"
            f'N_KICKS={kicks},BODY_FOCUS_MODEL="{model}",STANDING_WAVE={int(model == "srs")}' + extra
        )


    def main():
        defect = False
        for kind, voltage, phase, slope, kicks in (
            ("RFCA", 0.0, 180, 1e-5, 0),
            ("RFCA", 1e6, 180, 1e-5, 0),
            ("RFCW", 1e6, 180, 1e-5, 0),
            ("RFCA", 1e6, 0, 3e-5, 0),
            ("RFCA", 1e6, 180, 1e-5, 16),
            ("RFCA", 1e6, 90, 1e-5, 0),
        ):
            out, _ = native(
                cavity(kind, P0, voltage, phase, 5e8, kicks),
                [{"xp": 0.0}, {"xp": slope}, {"xp": -slope}],
            )
            expected = mp.mpf(slope) * rf_transport(P0, voltage, phase, 5e8, slope)
            error = position_line(
                f"{kind}/V={voltage:.0e}/phase={phase}/kicks={kicks}",
                out["x"][1],
                expected,
                "70-digit momentum-profile integral",
            )
            if voltage == 0 or kicks or phase == 90:
                require_close(out["x"][1], expected, 5e-14)
            else:
                defect |= error > 1e-12
            require_close(out["x"][2], -mp.mpf(float(out["x"][1])), 2e-17)

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, double, serial |

