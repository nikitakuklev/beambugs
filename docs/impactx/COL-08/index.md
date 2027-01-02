---
title: "COL-08: Automatic mesh bounds discard their own upper-extremum particles"
hide:
  - toc
---

# COL-08 — Automatic mesh bounds discard their own upper-extremum particles

| | |
|---|---|
| Code | [ImpactX](../index.md) · Collective effects |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Discussed in | [[gh:https://github.com/BLAST-ImpactX/impactx/pull/1822]] |
| Source | [`InitMeshRefinement.cpp:62–63`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/initialization/InitMeshRefinement.cpp#L62-L63)<br>[`InitMeshRefinement.cpp:117–131`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/initialization/InitMeshRefinement.cpp#L117-L131)<br>[dynamic-domain contract](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/parameters.rst#L2709-L2731)<br>[`InitDistribution.cpp:432–433`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/initialization/InitDistribution.cpp#L432-L433)<br>[`HandleSpacecharge.cpp:72–77`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/HandleSpacecharge.cpp#L72-L77)<br>[`src/python/ImpactX.cpp:829–832`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/ImpactX.cpp#L829-L832)<br>[`AMReX_Geometry.cpp:566–569`](https://github.com/AMReX-Codes/amrex/blob/72d668eb80d1737e4550a5abf2fca5fcbc8ba637/Src/Base/AMReX_Geometry.cpp#L566-L569)<br>[`AMReX_Geometry.H:509–524`](https://github.com/AMReX-Codes/amrex/blob/72d668eb80d1737e4550a5abf2fca5fcbc8ba637/Src/Base/AMReX_Geometry.H#L509-L524)<br>[`AMReX_Geometry.cpp:708–716`](https://github.com/AMReX-Codes/amrex/blob/72d668eb80d1737e4550a5abf2fca5fcbc8ba637/Src/Base/AMReX_Geometry.cpp#L708-L716)<br>[`AMReX_ParticleContainerI.H:451–459`](https://github.com/AMReX-Codes/amrex/blob/72d668eb80d1737e4550a5abf2fca5fcbc8ba637/Src/Particle/AMReX_ParticleContainerI.H#L451-L459) |

Automatic mesh sizing with `geometry.prob_relative=1` silently deletes particles although this setting is documented to cover the beam exactly. Upper-extremum particles fall outside AMReX's accepted particle cells and redistribution removes them before deposition; initialization with any enabled space-charge model is also affected. In 3D space-charge tracking, a 1.000 nC beam of 8192 particles loses 267 particles across 100 slices of a 1 cm drift, leaving 0.9674 nC without any aperture or loss process, as established by charge conservation and an independent boundary calculation. Near-unit positive padding can also fail through rounding; factors 1.2 and the default 3 preserve this beam.

Run `python COL-08.py` with [_precision.py](../helpers/_precision.py) in the same directory.

??? example "Reproducer: COL-08.py"

    [Download COL-08.py](COL-08.py)

    ```python
    """COL-08: Automatic mesh bounds discard their own upper-extremum particles

    Automatic mesh sizing with `geometry.prob_relative=1` silently deletes particles although this setting is documented to cover the beam exactly. Upper-extremum particles fall outside AMReX's accepted particle cells and redistribution removes them before deposition; initialization with any enabled space-charge model is also affected. In 3D space-charge tracking, a 1.000 nC beam of 8192 particles loses 267 particles across 100 slices of a 1 cm drift, leaving 0.9674 nC without any aperture or loss process, as established by charge conservation and an independent boundary calculation. Near-unit positive padding can also fail through rounding; factors 1.2 and the default 3 preserve this beam.

    Setup: run pinned to one CPU (`taskset -c <n>`); the shared `_precision` helper refuses to run on more, and child processes inherit that CPU.

    The script uses public deposition, isolated resize and redistribution, high-level Gaussian initialization, and a 100-slice drift. Exact input populations and charges supply conservation oracles, and a 90-digit bound calculation isolates padding lost to rounding. Fresh serial children compare factors 1 and nextafter(1,+∞) with padded and space-charge-disabled controls.
    """

    import math

    from _precision import environment, run


    def main():
        environment()
        failures = []
        factors = (1.0, math.nextafter(1.0, math.inf), 1.2, 3.0)
        for factor in factors:
            r = run(dict(kind="grid", factor=factor))
            expected = r["q_before"]
            print(
                f"deposit factor={factor:.17g}: retained={r['retained']}/27 "
                f"live_charge={r['q_after']:.17g} C deposited_charge={r['q_deposited']:.17g} C "
                f"expected_charge={expected:.17g} C; oracle=input population and species charge times summed weights"
            )
            if factor >= 1.2:
                assert r["retained"] == 27
                assert abs(r["q_deposited"] - expected) <= 8 * math.ulp(expected)
            else:
                failures.append(r["retained"] < 27)
        for factor in factors:
            r = run(dict(kind="boundary", mode="2D", factor=factor))
            assert r["retained"] == r["predicted_accepted"]
            print(
                f"boundary factor={factor:.17g}: retained={r['retained']}/27 "
                f"AMReX_accepted={r['predicted_accepted']} rounded_upper_x={r['rounded_hi_x']:.17g} m "
                f"exact_padding_x={r['exact_padding_x']} m; oracle=27 input particles, 90-digit bound arithmetic"
            )
            if factor < 1.2:
                failures.append(r["retained"] < 27)
            else:
                assert r["retained"] == 27
        for mode, factor in [
            ("3D", 1.0),
            ("2D", 1.0),
            ("2p5D", 1.0),
            ("Gauss2p5D", 1.0),
            ("Gauss3D", 1.0),
            ("Gauss2p5D", 1.2),
            ("Gauss3D", 1.2),
            ("off", 1.0),
        ]:
            r = run(dict(kind="initialize", mode=mode, factor=factor, n=4096))
            print(
                f"initialize {mode} factor={factor:g}: retained={r['retained']}/4096 "
                f"charge={r['q_after']:.17g} C expected_charge=1e-09 C; oracle=requested population and charge"
            )
            if factor == 1.0 and mode != "off":
                failures.append(r["retained"] < 4096)
            else:
                assert r["retained"] == 4096
        for mode, factor in [("3D", 1.0), ("2D", 1.0), ("2p5D", 1.0), ("3D", 1.2), ("3D", 3.0)]:
            r = run(dict(kind="track", mode=mode, factor=factor))
            print(
                f"track {mode} factor={factor:g} L=0.01 m slices=100: retained={r['retained']}/8192 "
                f"charge={r['q_after']:.17g} C expected_charge={r['q_before']:.17g} C; "
                "oracle=particle and charge conservation without apertures"
            )
            if factor == 1.0:
                failures.append(r["retained"] < 8192)
            else:
                assert r["retained"] == 8192
                assert abs(r["q_after"] - r["q_before"]) <= math.ulp(r["q_before"])
        print("DEFECT REPRODUCED" if all(failures) else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | 26.10 (`615921c6867c895cf3a8fcf1d12991079d0f7d75`), impactx-noacc wheel, CPU NOACC, double, serial, SIMD 4, FFT, openPMD |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | 26.10 (`615921c6867c895cf3a8fcf1d12991079d0f7d75`), impactx-noacc wheel, CPU NOACC, double, serial, SIMD 4, FFT, openPMD |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-07</span> | development (`f9c2a82e24b700be2fbe9196a8c7404eaab09dfc`), source, CPU NOACC, double, serial, FFT, no openPMD or SIMD; also the impactx-noacc 26.10 wheel |

