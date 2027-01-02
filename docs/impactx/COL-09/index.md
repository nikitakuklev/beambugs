---
title: "COL-09: Zero-bunch-charge Gaussian space charge returns nonfinite coordinates"
hide:
  - toc
---

# COL-09 — Zero-bunch-charge Gaussian space charge returns nonfinite coordinates

| | |
|---|---|
| Code | [ImpactX](../index.md) · Collective effects |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Source | [`InitDistribution.cpp:303–320`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/initialization/InitDistribution.cpp#L303-L320)<br>[zero-weight diagnostic contract](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/dataanalysis/dataanalysis.rst#L138-L142)<br>[Gaussian-model contract](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/parameters.rst#L2600-L2606)<br>[`ReducedBeamCharacteristics.cpp:297–298`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/diagnostics/ReducedBeamCharacteristics.cpp#L297-L298)<br>[`ReducedBeamCharacteristics.cpp:545–567`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/diagnostics/ReducedBeamCharacteristics.cpp#L545-L567)<br>[`Gauss2p5dPush.cpp:163–172`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/Gauss2p5dPush.cpp#L163-L172)<br>[`Gauss2p5dPush.cpp:243–246`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/Gauss2p5dPush.cpp#L243-L246)<br>[`Gauss2p5dPush.cpp:284–309`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/Gauss2p5dPush.cpp#L284-L309)<br>[`Gauss3dPush.cpp:121–134`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/Gauss3dPush.cpp#L121-L134)<br>[`Gauss3dPush.cpp:152–157`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/Gauss3dPush.cpp#L152-L157)<br>[`Gauss3dPush.cpp:194–199`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/Gauss3dPush.cpp#L194-L199)<br>[`HandleSpacecharge.cpp:37–47`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/HandleSpacecharge.cpp#L37-L47) |

Tracking a zero-bunch-charge test beam with `Gauss2p5D` or `Gauss3D` returns nonfinite particle coordinates instead of the field-free map. Zero bunch charge is accepted with an advisory warning, yet the Gaussian pushers consume undefined weighted beam sizes before multiplying by zero source charge. An independent linear-drift calculation predicts finite coordinates for every particle. For 128 initially finite particles through a 3.7 cm drift, `Gauss2p5D` produces 768 nonfinite coordinate entries and `Gauss3D` produces 640. The three particle-in-cell models and disabled space charge remain finite and match the analytic drift with a maximum error of 4.940×10⁻¹⁶ in reference-normalized momentum.

Run `python COL-09.py` with [_precision.py](../helpers/_precision.py) in the same directory.

??? example "Reproducer: COL-09.py"

    [Download COL-09.py](COL-09.py)

    ```python
    """COL-09: Zero-bunch-charge Gaussian space charge returns nonfinite coordinates

    Tracking a zero-bunch-charge test beam with `Gauss2p5D` or `Gauss3D` returns nonfinite particle coordinates instead of the field-free map. Zero bunch charge is accepted with an advisory warning, yet the Gaussian pushers consume undefined weighted beam sizes before multiplying by zero source charge. An independent linear-drift calculation predicts finite coordinates for every particle. For 128 initially finite particles through a 3.7 cm drift, `Gauss2p5D` produces 768 nonfinite coordinate entries and `Gauss3D` produces 640. The three particle-in-cell models and disabled space charge remain finite and match the analytic drift with a maximum error of 4.940×10⁻¹⁶ in reference-normalized momentum.

    Setup: run pinned to one CPU (`taskset -c <n>`); the shared `_precision` helper refuses to run on more, and child processes inherit that CPU.

    The script initializes Gaussian zero-charge test beams with both species signs and compares their trajectories with an independent linear Drift calculation. Fresh serial children cover Gaussian and PIC models, disabled space charge, Strang splitting, and disabled longitudinal kicks. Positive-charge and single-particle controls isolate the exactly zero-source boundary.
    """

    from _precision import environment, run


    def cases():
        for mode in ("Gauss2p5D", "Gauss3D", "3D", "2D", "2p5D", "off"):
            for sign in (1, -1):
                yield dict(kind="zero", mode=mode, charge=0.0, sign=sign)
        yield dict(kind="zero", mode="Gauss2p5D", charge=0.0, longitudinal=False)
        for mode in ("Gauss2p5D", "Gauss3D"):
            yield dict(kind="zero", mode=mode, charge=0.0, strang=True)
            yield dict(kind="zero", mode=mode, charge=1e-12, weights_after=True)
            yield dict(kind="zero", mode=mode, charge=0.0, n=1)
            yield dict(kind="zero", mode=mode, charge=1e-12)
            yield dict(kind="zero", mode=mode, charge=1e-30)


    def main():
        environment()
        failures = []
        for spec in cases():
            r = run(spec)
            assert r["before"] == r["retained"] == r["requested"]
            is_zero = spec["charge"] == 0.0 or spec.get("weights_after", False)
            gaussian_zero = is_zero and spec["mode"].startswith("Gauss") and r["requested"] > 1
            label = (
                f"{spec['mode']} sign={spec.get('sign', 1):+d} charge={spec['charge']:g} C "
                f"N={r['requested']} Strang={spec.get('strang', False)} "
                f"longitudinal={spec.get('longitudinal', True)} zero_weights_after={spec.get('weights_after', False)}"
            )
            if is_zero:
                assert r["expected_nonfinite"] == 0
                assert r["q_after"] == 0.0
                detail = (
                    f" by_coordinate={r['nonfinite_by_coordinate']}"
                    if r["nonfinite"]
                    else f" drift_max_abs_error={r['drift_max_abs_error']:.17g}"
                )
                print(
                    f"{label}: nonfinite={r['nonfinite']}/{6 * r['requested']} expected_nonfinite=0"
                    f"{detail}; oracle=zero self-field and linear Drift, t'=pt/3"
                )
            else:
                print(
                    f"{label}: nonfinite={r['nonfinite']} expected_nonfinite=0; oracle=finite positive-source control"
                )
            if gaussian_zero:
                failures.append(r["nonfinite"] > 0)
            else:
                assert r["nonfinite"] == 0
        print("DEFECT REPRODUCED" if all(failures) else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | 26.10 (`615921c6867c895cf3a8fcf1d12991079d0f7d75`), impactx-noacc wheel, CPU NOACC, double, serial, SIMD 4, FFT, openPMD |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | 26.10 (`615921c6867c895cf3a8fcf1d12991079d0f7d75`), impactx-noacc wheel, CPU NOACC, double, serial, SIMD 4, FFT, openPMD |

