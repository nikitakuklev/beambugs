---
title: "TRK-07: ExactCFbend with k_normal[0]=0 returns NaN"
hide:
  - toc
---

# TRK-07 — `ExactCFbend` with `k_normal[0]=0` returns NaN

| | |
|---|---|
| Code | [ImpactX](../index.md) · Tracking |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Issue | [[gh:https://github.com/BLAST-ImpactX/impactx/issues/1771]], opened by others from this evidence |
| Pull request | [[gh:https://github.com/BLAST-ImpactX/impactx/pull/1774]], fix, opened by others from this evidence |
| Source | [`ExactCFbend.H#L142-L143`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/ExactCFbend.H#L142-L143)<br>[`#L237-L243`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/ExactCFbend.H#L237-L243)<br>[`#L338-L340`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/ExactCFbend.H#L338-L340)<br>[`#L448-L450`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/ExactCFbend.H#L448-L450)<br>[`#L527`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/ExactCFbend.H#L527) |

An `ExactCFbend` with `k_normal[0]=0` divides by a zero bend radius in its multipole and spin maps: orbit coordinates (`x`, `px`, `y`, `py`, `t`) become NaN whenever any higher coefficient slot is present (even zero), and with spin tracking (experimental) all spin components become NaN even for `k_normal=[0]`, `k_skew=[0]`. At zero curvature the element must reduce to the straight multipole or exact drift with unchanged spin. For a proton with six nonzero coordinates, `ExactCFbend(ds=0.7, k_normal=[0, 0.8], k_skew=[0, 0])` gives NaN orbit where `ExactQuad(ds=0.7, k=0.8)` gives `x` = 0.02394 m, `px` = 0.01032 and `y` = −0.01456 m. With `k_normal=[0]`, `k_skew=[0]`, the orbit matches `ExactDrift` while spin becomes NaN.

Run `python TRK-07.py`.

??? example "Reproducer: TRK-07.py"

    [Download TRK-07.py](TRK-07.py)

    ```python
    """TRK-07: `ExactCFbend` with `k_normal[0]=0` returns NaN

    An `ExactCFbend` with `k_normal[0]=0` divides by a zero bend radius in its multipole and spin maps:
    orbit coordinates (`x`, `px`, `y`, `py`, `t`) become NaN whenever any higher coefficient slot is
    present (even zero), and with spin tracking (experimental) all spin components become NaN even for
    `k_normal=[0]`, `k_skew=[0]`. At zero curvature the element must reduce to the straight multipole or
    exact drift with unchanged spin. For a proton with six nonzero coordinates, `ExactCFbend(ds=0.7,
    k_normal=[0, 0.8], k_skew=[0, 0])` gives NaN orbit where `ExactQuad(ds=0.7, k=0.8)` gives `x` =
    0.02394 m, `px` = 0.01032 and `y` = −0.01456 m. With `k_normal=[0]`, `k_skew=[0]`, the orbit matches
    `ExactDrift` while spin becomes NaN.

    The script tracks one proton (938.3 MeV kinetic energy) with all six coordinates nonzero through
    `ExactCFbend(ds=0.7, k_normal=[0, 0.8], k_skew=[0, 0])` against `ExactQuad(ds=0.7, k=0.8)` with spin
    off, and through `ExactCFbend(ds=0.7, k_normal=[0], k_skew=[0])` against `ExactDrift(ds=0.7)` with
    spin off and with spin on (initial spin (0, 0, 1)), using a sixth-order integrator and 50 map steps.
    """
    import numpy as np
    from impactx import ImpactX, elements

    COLS = ["position_x", "momentum_x", "position_y", "momentum_y", "position_t", "momentum_t"]
    SPIN = ["spin_x", "spin_y", "spin_z"]

    sim = ImpactX()
    sim.particle_shape = 1
    sim.space_charge = False
    sim.diagnostics = False
    sim.slice_step_diagnostics = False
    sim.tiny_profiler = False
    sim.memory_profiler = False
    sim.verbose = 0
    sim.init_grids()


    def track(lattice, coords, kin_MeV=938.27208816, spin=None):
        """Track proton(s) with (x, px, y, py, t, pt) through a lattice; return orbit and spin."""
        beam = sim.beam
        beam.clear_particles()
        ref = beam.ref
        ref.reset()
        ref.set_species("proton").set_kin_energy_MeV(kin_MeV)
        sim.spin = spin is not None
        u = np.atleast_2d(np.asarray(coords, dtype=float))
        kwargs = dict(
            x=u[:, 0].copy(), px=u[:, 1].copy(), y=u[:, 2].copy(),
            py=u[:, 3].copy(), t=u[:, 4].copy(), pt=u[:, 5].copy(),
            qm=ref.qm_ratio_SI, bunch_charge=1e-12,
        )
        if spin is not None:
            s = np.broadcast_to(spin, (len(u), 3))
            kwargs.update(sx=s[:, 0].copy(), sy=s[:, 1].copy(), sz=s[:, 2].copy())
        beam.add_n_particles(**kwargs)
        sim.lattice.clear()
        sim.lattice.extend(lattice)
        sim.track_particles()
        df = beam.to_df(local=True)
        orb = df[COLS].to_numpy(copy=True)
        sp = df[SPIN].to_numpy(copy=True) if spin is not None else None
        return orb, sp


    u = [0.013, 0.021, -0.017, 0.008, 0.015, -0.03]
    bad = False
    try:
        out, _ = track(
            [elements.ExactCFbend(ds=0.7, k_normal=[0.0, 0.8], k_skew=[0.0, 0.0], int_order=6, mapsteps=50)],
            u,
        )
        exp, _ = track([elements.ExactQuad(ds=0.7, k=0.8, int_order=6, mapsteps=50)], u)
        print(f"quadrupole orbit observed {np.round(out[0], 4).tolist()}\n                 expected {np.round(exp[0], 4).tolist()}")
        bad |= not np.allclose(out[0], exp[0], atol=1e-8)

        # Zero curvature with only the dipole slot takes the exact-drift orbit branch, but the spin
        # push still divides by m_rc = 0.
        cf0 = elements.ExactCFbend(ds=0.7, k_normal=[0.0], k_skew=[0.0], int_order=6, mapsteps=50)
        drift = elements.ExactDrift(ds=0.7)
        orb_off, _ = track([cf0], u)
        orb_dr, _ = track([drift], u)
        assert np.allclose(orb_off[0], orb_dr[0], atol=1e-12)
        orb_on, spin_on = track([cf0], u, spin=[0.0, 0.0, 1.0])
        orb_dr_on, spin_dr = track([drift], u, spin=[0.0, 0.0, 1.0])
        assert np.allclose(orb_on[0], orb_dr_on[0], atol=1e-12)
        assert spin_on is not None and spin_dr is not None
        print(
            f"dipole-only spin=off max|orbit - ExactDrift| = {np.max(np.abs(orb_off[0] - orb_dr[0])):.3e}"
        )
        print(
            f"dipole-only spin=on  max|orbit - ExactDrift| = {np.max(np.abs(orb_on[0] - orb_dr_on[0])):.3e}, "
            f"spin observed {spin_on[0].tolist()}, expected {spin_dr[0].tolist()}"
        )
        bad |= not np.allclose(spin_on[0], spin_dr[0], atol=1e-12)
        print("DEFECT REPRODUCED" if bad else "NOT REPRODUCED")
    finally:
        sim.finalize()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-27</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-27</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |

