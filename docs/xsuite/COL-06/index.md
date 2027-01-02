---
title: "COL-06: 2.5D FFT space charge longitudinal kick depends on a fixed 1 m reference length"
hide:
  - toc
---

# COL-06 — 2.5D FFT space charge longitudinal kick depends on a fixed 1 m reference length

| | |
|---|---|
| Code | [Xsuite](../index.md) · Collective effects |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on xfields release [v0.28.2](https://github.com/xsuite/xfields/tree/v0.28.2) (`005368b`) |
| Tags | <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Source | [`primitive_func_2p5d`, fftsolvers.py:321–327](https://github.com/xsuite/xfields/blob/005368b944f52cd75e540a0684513cd2f7c81a45/xfields/solvers/fftsolvers.py#L321-L327)<br>[:173](https://github.com/xsuite/xfields/blob/005368b944f52cd75e540a0684513cd2f7c81a45/xfields/solvers/fftsolvers.py#L173)<br>[:230](https://github.com/xsuite/xfields/blob/005368b944f52cd75e540a0684513cd2f7c81a45/xfields/solvers/fftsolvers.py#L230)<br>[`SpaceCharge3D_track_local_particle`, spacecharge3d.h:55–60](https://github.com/xsuite/xfields/blob/005368b944f52cd75e540a0684513cd2f7c81a45/xfields/beam_elements/spacecharge_src/spacecharge3d.h#L55-L60)<br>[manual's modulated-2D kick](https://github.com/xsuite/xsuite/blob/e0913e0a18028b2fce06991aebed6150876124b3/docs/physics_manual/xfields.tex#L302-L310)<br>[xfields.tex:3907–3936](https://github.com/xsuite/xsuite/blob/e0913e0a18028b2fce06991aebed6150876124b3/docs/physics_manual/xfields.tex#L3907-L3936) |

With either 2.5D FFT solver and `apply_z_kick=True` (direct `SpaceCharge3D` default; `PICCollection` disables it), `SpaceCharge3D` differentiates slice potentials referenced to 1 m, adding a reference-dependent longitudinal force where line density varies. Doubling all lengths of a Lorentz-factor γ = 10 electron bunch changes the scaled longitudinal kick by 7.868% instead of 0 under free-space Coulomb similarity. For a γ = 7 electron bunch (0.4 mm transverse, 20 mm longitudinal RMS), the on-axis kick in relative momentum deviation δ at 0.75 longitudinal RMS is 9.177 × 10⁻¹⁰ versus 6.680 × 10⁻¹⁰ from the exact 3D field (+37.38%). The error changes sign across machines (+24% linac, −21% to −36% synchrotrons); transverse kicks, constant line density and `apply_z_kick=False` are unaffected.

Run `python COL-06.py` with [_common.py](../helpers/_common.py) in the same directory.

??? example "Reproducer: COL-06.py"

    [Download COL-06.py](COL-06.py)

    ```python
    """COL-06: 2.5D FFT space charge longitudinal kick depends on a fixed 1 m reference length

    With either 2.5D FFT solver and `apply_z_kick=True` (direct `SpaceCharge3D` default; `PICCollection`
    disables it), `SpaceCharge3D` differentiates slice potentials referenced to 1 m, adding a
    reference-dependent longitudinal force where line density varies. Doubling all lengths of a
    Lorentz-factor γ = 10 electron bunch changes the scaled longitudinal kick by 7.868% instead of 0
    under free-space Coulomb similarity. For a γ = 7 electron bunch (0.4 mm transverse, 20 mm longitudinal
    RMS), the on-axis kick in relative momentum deviation δ at 0.75 longitudinal RMS is 9.177 × 10⁻¹⁰
    versus 6.680 × 10⁻¹⁰ from the exact 3D field (+37.38%). The error changes sign across machines
    (+24% linac, −21% to −36% synchrotrons); transverse kicks, constant line density and
    `apply_z_kick=False` are unaffected.

    The script applies one `SpaceCharge3D` kick (`FFTSolver2p5D`, 64³ mesh, kick length 1 mm) to a
    20,000-macroparticle, 1 pC electron bunch at γ = 10 with transverse RMS sizes 0.1 mm and
    longitudinal RMS 1 mm, then repeats it with the bunch, mesh ranges and kick length all doubled.
    Scaling every length by a at fixed charge and energy scales Coulomb fields by 1/a² and the kick
    length by a, so a times each kick is invariant: the transverse kick passes as the control, and the
    longitudinal kick exhibits the reference-length discrepancy.
    """

    import numpy as np
    import xfields as xf
    import xtrack as xt

    N_PARTICLES, CHARGE = 20000, 1e-12  # macroparticles, bunch charge in C


    def scaled_kicks(xyz, a):
        """a*(px, delta) after one kick of a bunch with every length multiplied by a."""
        p = xt.Particles(
            mass0=xt.ELECTRON_MASS_EV,
            gamma0=10.0,
            x=a * xyz[:, 0],
            y=a * xyz[:, 1],
            zeta=a * xyz[:, 2],
            weight=CHARGE / 1.602176634e-19 / len(xyz),
        )
        sc = xf.SpaceCharge3D(
            length=1e-3 * a,
            update_on_track=True,
            apply_z_kick=True,
            x_range=(-8e-4 * a, 8e-4 * a),
            y_range=(-8e-4 * a, 8e-4 * a),
            z_range=(-8e-3 * a, 8e-3 * a),
            nx=64,
            ny=64,
            nz=64,
            solver="FFTSolver2p5D",
        )
        sc.track(p)
        assert np.all(p.state == 1)
        return a * np.stack([p.px, p.delta], axis=1)


    def evaluate():
        rng = np.random.default_rng(1)
        xyz = rng.normal(size=(N_PARTICLES, 3)) * [1e-4, 1e-4, 1e-3]  # sigma x, y, zeta in m
        xyz -= xyz.mean(axis=0)
        k1, k2 = scaled_kicks(xyz, 1.0), scaled_kicks(xyz, 2.0)
        change = np.linalg.norm(k2 - k1, axis=0) / np.linalg.norm(k1, axis=0)
        return {
            "a*px, relative change for a = 1 -> 2": (change[0], 0.0),
            "a*delta, relative change for a = 1 -> 2": (change[1], 0.0),
        }


    if __name__ == "__main__":
        from _common import prepare, report

        prepare(random_seed=1)
        print(
            "Expected: 0. Scaling every length by a at fixed charge and energy scales Coulomb "
            "fields by 1/a**2 and the kick length by a, so a*(kick) is invariant."
        )
        report(evaluate(), rtol=0, atol=1e-12)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-27</span> | xfields 0.27.5 (`223b4fa134a1`), installed wheel, CPU, serial |
| Confirmed<br><small class="bb-scope">2.5D longitudinal reference-length dependence; source only</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-27</span> | xfields 0.27.5 (`223b4fa134a1`) |
| Confirmed<br><small class="bb-scope">both 2.5D solvers' free-space longitudinal kick, nonuniform line density</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-30</span> | xfields 0.27.5 (`223b4fa134a1`), installed packages, kernels compiled from installed source, CPU, double, serial |

