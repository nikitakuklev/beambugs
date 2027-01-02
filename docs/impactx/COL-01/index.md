---
title: "COL-01: PIC 2p5D longitudinal kick uses a fixed 1 m reference length r0, which Gauss2p5D exposes"
hide:
  - toc
---

# COL-01 — PIC `2p5D` longitudinal kick uses a fixed 1 m reference length `r0`, which `Gauss2p5D` exposes

| | |
|---|---|
| Code | [ImpactX](../index.md) · Collective effects |
| Priority | P1 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-28 on ImpactX commit [`b701a6e`](https://github.com/BLAST-ImpactX/impactx/commit/b701a6e9d1f9), committed 2026-10-23 |
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad) (head build) |
| Issue | [[gh:https://github.com/BLAST-ImpactX/impactx/issues/1718]], filed from this evidence |
| Pull request | [[gh:https://github.com/BLAST-ImpactX/impactx/pull/1816]], fix, opened by others from this evidence |
| Source | [`GatherAndPush.cpp#L222-L229`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/particles/spacecharge/GatherAndPush.cpp#L222-L229) |

With `2p5D` particle-in-cell space charge, the longitudinal kick multiplies the absolute 2D potential, whose logarithmic kernel fixes a reference length r₀ = 1 m that `2p5D` cannot change. Scaling all lengths at fixed charge and energy leaves the length-scaled kick invariant; for a 1 pC electron bunch at Lorentz factor γ = 10 the transverse kick obeys this, while the longitudinal kick changes by 7.879% when lengths double. Against the exact 3D field of a long round Gaussian bunch with γσz/σ⊥ = 50 (σz, σ⊥ the rms length and width), the on-axis longitudinal field has L2 errors of 73.62% (σ⊥ = 1 mm), 131.1% (σ⊥ = 0.1 mm) and 149.9% in a 25 mm pipe.

Run `python COL-01.py`.

??? example "Reproducer: COL-01.py"

    [Download COL-01.py](COL-01.py)

    ```python
    """COL-01: PIC `2p5D` longitudinal kick uses a fixed 1 m reference length `r0`, which `Gauss2p5D`
    exposes

    With `2p5D` particle-in-cell space charge, the longitudinal kick multiplies the absolute 2D
    potential, whose logarithmic kernel fixes a reference length r₀ = 1 m that `2p5D` cannot change.
    Scaling all lengths at fixed charge and energy leaves the length-scaled kick invariant; for a 1 pC
    electron bunch at Lorentz factor γ = 10 the transverse kick obeys this, while the longitudinal kick
    changes by 7.879% when lengths double. Against the exact 3D field of a long round Gaussian bunch
    with γσz/σ⊥ = 50 (σz, σ⊥ the rms length and width), the on-axis longitudinal field has L2 errors of
    73.62% (σ⊥ = 1 mm), 131.1% (σ⊥ = 0.1 mm) and 149.9% in a 25 mm pipe.

    The script gives 16384 Gaussian-distributed electrons (σx = σy = 0.1 mm, σt = 1 mm, 1 pC) at
    γ = 10 one `2p5D` space-charge kick over 1 mm with no transport, then repeats with every length
    (bunch, mesh and kick length) doubled. It compares the length-scaled kicks a·Δp of the two runs,
    which must agree for every component; the transverse kick serves as the control that passes. The
    random positions use a fixed seed.
    """
    import numpy as np
    from impactx import ImpactX, elements

    sim = ImpactX()
    sim.verbose = 0
    sim.tiny_profiler = False
    sim.diagnostics = False
    sim.space_charge = "2p5D"
    sim.poisson_solver = "fft"
    sim.particle_shape = 2
    sim.strang_split = False
    sim.n_cell = [64, 64, 8]
    sim.space_charge_num_longitudinal_bins = 65
    sim.init_grids()

    rng = np.random.default_rng(1)
    xyz = rng.normal(size=(16384, 3)) * [1e-4, 1e-4, 1e-3]  # sigma x, y, t in m
    xyz -= xyz.mean(axis=0)


    def scaled_kicks(a):
        beam = sim.beam
        beam.clear_particles()
        ref = beam.ref
        ref.reset()
        ref.set_species("electron").set_kin_energy_MeV(4.59899055)  # gamma = 10
        z = np.zeros(len(xyz))
        beam.add_n_particles(x=a * xyz[:, 0], y=a * xyz[:, 1], t=a * xyz[:, 2], px=z, py=z, pt=z,
                             qm=ref.qm_ratio_SI, bunch_charge=1e-12)
        kick_only = elements.Programmable(ds=1e-3 * a)  # one collective kick, no transport
        kick_only.push = lambda pc, step, period: None
        sim.lattice.clear()
        sim.lattice.append(kick_only)
        sim.track_particles()
        df = beam.to_df(local=True).reset_index(drop=True).sort_values("idcpu")
        # Coulomb fields scale as 1/a^2 and the kick length as a, so a*(kick) is invariant for
        # every component; the longitudinal kick instead multiplies the absolute 2D potential,
        # whose log reference is 1 m.
        return a * df[["momentum_x", "momentum_t"]].to_numpy()


    try:
        k1, k2 = scaled_kicks(1.0), scaled_kicks(2.0)
        rel = np.linalg.norm(k2 - k1, axis=0) / np.linalg.norm(k1, axis=0)
        print(f"relative change of a*kick under a=1 -> 2: px {rel[0]:.4g}, pt {rel[1]:.4g}; expected 0 for both")
        print("DEFECT REPRODUCED" if rel[1] > 1e-6 and rel[0] < 1e-9 else "NOT REPRODUCED")
    finally:
        sim.finalize()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-27</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-27</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |
| Confirmed<br><small class="bb-scope">physics review of the reference length</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-27</span> | 26.10 (`615921c6867c`) |
| Confirmed<br><small class="bb-scope">validity review</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |
| Confirmed<br><small class="bb-scope">validity review</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-28</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |
| Confirmed<br><small class="bb-scope">development-build numbers</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | development (`b701a6e9d1f9`), source, CPU, double, serial |

