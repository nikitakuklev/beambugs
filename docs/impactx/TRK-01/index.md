---
title: "TRK-01: ExactCFbend ignores the skew dipole k_skew[0]"
hide:
  - toc
---

# TRK-01 — `ExactCFbend` ignores the skew dipole `k_skew[0]`

| | |
|---|---|
| Code | [ImpactX](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-27 on ImpactX release [26.10](https://github.com/BLAST-ImpactX/impactx/tree/26.10) (`615921c`) |
| Status | **Fixed upstream**: not reproduced on 2026-11-28 with ImpactX release [26.11](https://github.com/BLAST-ImpactX/impactx/tree/26.11) (`f2d3bf8`) (head build) |
| Issue | [[gh:https://github.com/BLAST-ImpactX/impactx/issues/1733]], filed from this evidence |
| Pull request | [[gh:https://github.com/BLAST-ImpactX/impactx/pull/1734]], filed from this evidence |
| Discussed in | [[gh:https://github.com/BLAST-ImpactX/impactx/issues/1761]] |
| Source | [`ExactCFbend.H#L349-L366`](https://github.com/BLAST-ImpactX/impactx/blob/b701a6e9d1f9e30cefb9a3e18e82ae7e02b9d943/src/elements/ExactCFbend.H#L349-L366) |

`ExactCFbend` leaves the skew-dipole coefficient `k_skew[0]` out of its orbital kick, so a skew dipole produces no vertical steering. In the element's curvilinear field model the skew dipole gives Bₓ/(Bρ) = kₛ/(1 + hx), with Bρ the magnetic rigidity, h the curvature and kₛ = `k_skew[0]`, so an on-axis particle must leave a body of length L with `py` = kₛ·L. For an on-axis proton in `ExactCFbend(ds=0.7, k_normal=[0.3], k_skew=[0.02])`, `py` is 0 instead of 0.01400, with one and with four slices.

Run `python TRK-01.py`.

??? example "Reproducer: TRK-01.py"

    [Download TRK-01.py](TRK-01.py)

    ```python
    """TRK-01: `ExactCFbend` ignores the skew dipole `k_skew[0]`

    `ExactCFbend` leaves the skew-dipole coefficient `k_skew[0]` out of its orbital kick, so a skew
    dipole produces no vertical steering. In the element's curvilinear field model the skew dipole gives
    Bₓ/(Bρ) = kₛ/(1 + hx), with Bρ the magnetic rigidity, h the curvature and kₛ = `k_skew[0]`, so an
    on-axis particle must leave a body of length L with `py` = kₛ·L. For an on-axis proton in
    `ExactCFbend(ds=0.7, k_normal=[0.3], k_skew=[0.02])`, `py` is 0 instead of 0.01400, with one and
    with four slices.

    The script tracks one on-axis proton at 938.3 MeV kinetic energy (γ = 2) through
    `ExactCFbend(ds=0.7, k_normal=[0.3], k_skew=[0.02])` with a fourth-order integrator and 20 map
    steps, and compares the exit `py` with kₛ·L = 0.014.
    """
    import numpy as np
    from impactx import ImpactX, elements

    COLS = ["position_x", "momentum_x", "position_y", "momentum_y", "position_t", "momentum_t"]

    sim = ImpactX()
    sim.particle_shape = 1
    sim.space_charge = False
    sim.diagnostics = False
    sim.slice_step_diagnostics = False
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
        df = beam.to_df(local=True)
        return np.zeros((0, 6)) if df is None else df[COLS].to_numpy(copy=True)


    # Curvilinear skew dipole: Bx/(B rho) = ks/(1 + h x), so dpy/ds = (1 + h x) Bx/(B rho) = ks and an
    # on-axis particle leaves with py = ks*L.
    L, ks = 0.7, 0.02
    try:
        out = track([elements.ExactCFbend(ds=L, k_normal=[0.3], k_skew=[ks], int_order=4, mapsteps=20)], np.zeros(6))
        print(f"py observed {out[0, 3]:.4g}, expected ks*L = {ks * L:.4g}")
        print("DEFECT REPRODUCED" if abs(out[0, 3] - ks * L) > 1e-6 else "NOT REPRODUCED")
    finally:
        sim.finalize()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-27</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-27</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |

