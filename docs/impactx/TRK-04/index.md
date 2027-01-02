---
title: "TRK-04: Soft-edge elements and their reverse() do not cancel in a lattice"
hide:
  - toc
---

# TRK-04 — Soft-edge elements and their `reverse()` do not cancel in a lattice

| | |
|---|---|
| Code | [ImpactX](../index.md) · Tracking |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Issue | [[gh:https://github.com/BLAST-ImpactX/impactx/issues/1731]], filed from this evidence |
| Pull request | [[gh:https://github.com/BLAST-ImpactX/impactx/pull/1732]], filed from this evidence |
| Source | [`SoftQuad.H#L548-L555`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/SoftQuad.H#L548-L555)<br>[`SoftSol.H#L648-L655`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/SoftSol.H#L648-L655)<br>[`RFCavity.H#L619-L626`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/RFCavity.H#L619-L626)<br>[`ChrSoftQuad.H#L254-L258`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/ChrSoftQuad.H#L254-L258)<br>[`ChrSoftQuad.H#L885-L889`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/ChrSoftQuad.H#L885-L889)<br>[`tracking/common.H#L168-L170`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/tracking/common.H#L168-L170)<br>[`ChrSoftQuad.H#L622`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/ChrSoftQuad.H#L622)<br>[`ChrSoftQuad.H#L378-L386`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/ChrSoftQuad.H#L378-L386)<br>[`ChrSoftQuad.H#L723`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/ChrSoftQuad.H#L723) |

A `SoftQuadrupole`, `ChrSoftQuadrupole`, `SoftSolenoid` or `RFCavity` followed by its `reverse()` copy in a lattice does not return particles to their initial coordinates, although `reverse()` is documented as undoing the element. Lattice tracking resets the profile origin at each element, so the reversed element (negative `ds`) integrates outside its profile; direct pushing keeps the origin and closes to 2.1e-16. With a constant profile (`cos_coefficients=[2]`, `ds` = 0.7 m), the largest coordinate error after the pair is 0.01080 (`SoftQuadrupole`), 0.01068 (`ChrSoftQuadrupole`), 0.004498 (`SoftSolenoid`) and 0.002723 (`RFCavity`). For a lone reversed `ChrSoftQuadrupole`, envelope tracking uses the clamped end field while particles get no kick, giving σₓ = 8.857e-5 m against 2.119e-4 m.

Run `python TRK-04.py`.

??? example "Reproducer: TRK-04.py"

    [Download TRK-04.py](TRK-04.py)

    ```python
    """TRK-04: Soft-edge elements and their `reverse()` do not cancel in a lattice

    A `SoftQuadrupole`, `ChrSoftQuadrupole`, `SoftSolenoid` or `RFCavity` followed by its `reverse()`
    copy in a lattice does not return particles to their initial coordinates, although `reverse()` is
    documented as undoing the element. Lattice tracking resets the profile origin at each element, so
    the reversed element (negative `ds`) integrates outside its profile; direct pushing keeps the origin
    and closes to 2.1e-16. With a constant profile (`cos_coefficients=[2]`, `ds` = 0.7 m), the largest
    coordinate error after the pair is 0.01080 (`SoftQuadrupole`), 0.01068 (`ChrSoftQuadrupole`),
    0.004498 (`SoftSolenoid`) and 0.002723 (`RFCavity`). For a lone reversed `ChrSoftQuadrupole`,
    envelope tracking uses the clamped end field while particles get no kick, giving σₓ = 8.857e-5 m
    against 2.119e-4 m.

    For each of the four classes, the script tracks one proton (938.3 MeV kinetic energy) with all six
    coordinates nonzero through a two-element lattice, the element and its `reverse()` copy, with a
    constant profile, `ds` = 0.7 m and 100 map steps, and reports the largest difference between final
    and initial coordinates (expected 0). It also tracks a 250 MeV proton beam through a lone reversed
    constant-profile `ChrSoftQuadrupole` (`ds` = 0.7 m, `gscale` = 3, 200 map steps) in envelope mode
    and compares σₓ with the value from the particle-tracked linear map. The constant profile rules out
    profile asymmetry as an explanation.
    """
    import numpy as np
    from impactx import ImpactX, distribution, elements

    COLS = ["position_x", "momentum_x", "position_y", "momentum_y", "position_t", "momentum_t"]

    sim = ImpactX()
    sim.particle_shape = 1
    sim.space_charge = False
    sim.diagnostics = False
    sim.slice_step_diagnostics = False
    sim.tiny_profiler = False
    sim.memory_profiler = False
    sim.verbose = 0
    sim.init_grids()


    def track(lattice, coords, kin_MeV=938.27208816):
        """Track proton(s) with (x, px, y, py, t, pt) through a lattice; return survivors."""
        beam = sim.beam
        beam.clear_particles()
        ref = beam.ref
        ref.reset()
        ref.set_species("proton").set_kin_energy_MeV(kin_MeV)
        u = np.atleast_2d(np.asarray(coords, dtype=float))
        beam.add_n_particles(
            x=u[:, 0].copy(), px=u[:, 1].copy(), y=u[:, 2].copy(),
            py=u[:, 3].copy(), t=u[:, 4].copy(), pt=u[:, 5].copy(),
            qm=ref.qm_ratio_SI, bunch_charge=1e-12,
        )
        sim.lattice.clear()
        sim.lattice.extend(lattice)
        sim.track_particles()
        df = beam.to_df(local=True).sort_index()
        return np.zeros((0, 6)) if df is None else df[COLS].to_numpy(copy=True)


    u = [0.013, 0.021, -0.017, 0.008, 0.015, -0.03]
    profile = dict(ds=0.7, cos_coefficients=[2.0], sin_coefficients=[0.0], mapsteps=100)
    cases = [
        ("SoftQuadrupole", dict(gscale=0.8)),
        ("ChrSoftQuadrupole", dict(gscale=0.8)),
        ("SoftSolenoid", dict(bscale=0.8)),
        ("RFCavity", dict(escale=0.2, freq=1e8, phase=0.0)),
    ]
    bad = False
    try:
        by_name = {name: getattr(elements, name) for name, _ in cases}
        for name, kw in cases:
            el = by_name[name](**profile, **kw)
            inv = el.copy()
            inv.reverse()
            out = track([el, inv], u)
            err = np.max(np.abs(out[0] - u))
            print(f"{name}: max |final - initial| = {err:.4g}, expected 0")
            bad |= bool(err > 1e-12)

        # For a lone reversed constant-profile ChrSoftQuadrupole, the linear map uses the clamped end
        # field while the particle kick takes the difference of the clamped integral (zero).
        ref = sim.beam.ref
        ref.reset()
        ref.set_species("proton").set_kin_energy_MeV(250.0)
        dist = distribution.Waterbag(
            lambdaX=2e-4, lambdaY=2e-4, lambdaT=1e-3, lambdaPx=1e-4, lambdaPy=1e-4, lambdaPt=1e-3
        )
        sim.init_envelope(ref, dist)
        s0 = sim.envelope.envelope.to_numpy().copy()
        rev = by_name["ChrSoftQuadrupole"](
            ds=0.7, gscale=3.0, cos_coefficients=[2.0], sin_coefficients=[0.0], mapsteps=200
        )
        rev.reverse()
        sim.lattice.clear()
        sim.lattice.append(rev)
        sim.track_envelope()
        sigma_x_env = float(np.sqrt(sim.envelope.envelope.to_numpy()[0, 0]))
        eps = 1e-6
        probes = np.zeros((4, 6))
        for i in range(4):
            probes[i, i] = eps
        R_part = (track([rev], probes, kin_MeV=250.0)[:, :4] / eps).T
        sigma_x_part = float(np.sqrt((R_part @ s0[:4, :4] @ R_part.T)[0, 0]))
        print(
            f"ChrSoftQuadrupole reversed: envelope sigma_x = {sigma_x_env:.4g} m, "
            f"particle-map sigma_x = {sigma_x_part:.4g} m (expected equal)"
        )
        bad |= bool(abs(sigma_x_env - sigma_x_part) > 1e-6)
        print("DEFECT REPRODUCED" if bad else "NOT REPRODUCED")
    finally:
        sim.finalize()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-27</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-27</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |

