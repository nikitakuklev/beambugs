---
title: "TRK-13: Built-in H⁻ species has the wrong magnetic-anomaly sign"
hide:
  - toc
---

# TRK-13 — Built-in H⁻ species has the wrong magnetic-anomaly sign

| | |
|---|---|
| Code | [ImpactX](../index.md) · Tracking |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-28 on ImpactX release [26.10](https://github.com/BLAST-ImpactX/impactx/tree/26.10) (`615921c`) |
| Status | **Fixed upstream**: not reproduced on 2026-11-28 with ImpactX release [26.11](https://github.com/BLAST-ImpactX/impactx/tree/26.11) (`f2d3bf8`) (head build) |
| Tags | <span class="bb-tag">experimental</span> [?](../../methodology.md#tags) |
| Pull request | [[gh:https://github.com/BLAST-ImpactX/impactx/pull/1760]], fix, opened by others from this evidence |
| Source | [`ReferenceParticle.H#L123-L126`](https://github.com/BLAST-ImpactX/impactx/blob/b701a6e9d1f9e30cefb9a3e18e82ae7e02b9d943/src/particles/ReferenceParticle.H#L123-L126) |

With spin tracking enabled (experimental in ImpactX), the built-in `Hminus` species uses the proton's magnetic anomaly a = 1.793 together with its negative charge, which reverses the ion's magnetic moment and its spin precession. Ground-state H⁻ has a closed electron shell and keeps the positive, slightly shielded proton moment; since the moment is (1 + a)qS/m for charge q, mass m and spin S, the negative charge requires 1 + a < 0, giving a ≈ −3.796. In a 0.1 T longitudinal field over 0.1 m at γ = 2, the built-in species precesses by +0.005146 rad instead of the Thomas–BMT value −0.005152 rad. Mass and charge are not affected, and an explicitly supplied anomaly gives the correct precession.

Run `python TRK-13.py`.

??? example "Reproducer: TRK-13.py"

    [Download TRK-13.py](TRK-13.py)

    ```python
    """TRK-13: Built-in H⁻ species has the wrong magnetic-anomaly sign

    With spin tracking enabled (experimental in ImpactX), the built-in `Hminus` species uses the
    proton's magnetic anomaly a = 1.793 together with its negative charge, which reverses the ion's
    magnetic moment and its spin precession. Ground-state H⁻ has a closed electron shell and keeps the
    positive, slightly shielded proton moment; since the moment is (1 + a)qS/m for charge q, mass m and
    spin S, the negative charge requires 1 + a < 0, giving a ≈ −3.796. In a 0.1 T longitudinal field
    over 0.1 m at γ = 2, the built-in species precesses by +0.005146 rad instead of the Thomas–BMT value
    −0.005152 rad. Mass and charge are not affected, and an explicitly supplied anomaly gives the
    correct precession.

    The script first computes the magnetic moment implied by the built-in `Hminus` anomaly and charge,
    which must have the proton moment's sign; a reversed moment is the defect. It then tracks an on-axis particle at γ = 2 with spin (1,
    0, 0) through a 0.1 m `ChrAcc` with zero electric field and a 0.1 T longitudinal magnetic field, and
    compares the spin rotation with the Thomas–BMT angle −(1 + a)qBL/(mcβγ) for a proton, the built-in
    `Hminus`, and `Hminus` with the anomaly set to the values derived from the proton moment and the H⁻
    mass, with and without electronic shielding.
    """

    import os

    for name in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "NPROC",
        "PJRT_NPROC",
    ):
        os.environ[name] = "1"

    import numpy as np
    from impactx import ImpactX, RefPart, elements

    COORDS = (
        "position_x",
        "momentum_x",
        "position_y",
        "momentum_y",
        "position_t",
        "momentum_t",
    )


    class Oracle:
        def __init__(self):
            self.sim = ImpactX()
            self.sim.particle_shape = 1
            self.sim.space_charge = False
            self.sim.diagnostics = False
            self.sim.slice_step_diagnostics = False
            self.sim.verbose = 0
            self.sim.init_grids()
            self.ref = self.sim.beam.ref

        def load(self, u, weights=None, species="proton", gamma=2.0, anomaly=None, spin=None):
            self.sim.beam.clear_particles()
            self.ref.reset()
            self.ref.set_species(species)
            self.ref.set_kin_energy_MeV((gamma - 1) * self.ref.mass_MeV)
            if anomaly is not None:
                self.ref.set_gyromagnetic_anomaly(anomaly)
            self.sim.spin = spin is not None
            u = np.atleast_2d(np.asarray(u, dtype=float))
            kwargs = dict(zip(("x", "px", "y", "py", "t", "pt"), u.T.copy()))
            kwargs["qm"] = self.ref.qm_ratio_SI
            kwargs["w"] = np.ones(len(u)) if weights is None else np.asarray(weights, dtype=float)
            if spin is not None:
                kwargs.update({k: np.full(len(u), v) for k, v in zip(("sx", "sy", "sz"), spin)})
            self.sim.beam.add_n_particles(**kwargs)

        def push(self, element):
            self.sim.lattice.clear()
            self.sim.lattice.append(element)
            self.sim.track_particles()
            return self.sim.beam.to_df(local=True)

        def close(self):
            self.sim.finalize()


    o = Oracle()
    c, magnetic_field, length = 299792458.0, 0.1, 0.1
    proton = RefPart().set_species("proton")
    anion = RefPart().set_species("Hminus")
    ratio = anion.mass_MeV / proton.mass_MeV
    bare = -(1 + proton.gyromagnetic_anomaly) * ratio - 1
    # Kilich & Pachucki, PRA 112, 042813 (2025), sigma=24.243189(9) ppm.
    shield = 24.243189e-6
    shielded = -(1 + proton.gyromagnetic_anomaly) * ratio * (1 - shield) - 1
    print(
        f"mass_ratio={ratio:.15g} stored_a={anion.gyromagnetic_anomaly:.15g} "
        f"bare_a={bare:.15g} shielded_a={shielded:.15g}"
    )
    implied_mu_ratio = (
        (1 + anion.gyromagnetic_anomaly)
        * anion.qm_ratio_SI
        / ((1 + proton.gyromagnetic_anomaly) * proton.qm_ratio_SI)
    )
    print(f"implied_mu_Hminus_over_mu_proton={implied_mu_ratio:.15g}; expected={1 - shield:.15g}")
    bad = implied_mu_ratio < 0
    if not bad:
        # The stored anomaly carries eleven significant digits.
        assert abs(implied_mu_ratio - (1 - shield)) < 1e-10, implied_mu_ratio
    try:
        for label, species, anomaly in (
            ("proton", "proton", None),
            ("builtin", "Hminus", None),
            ("bare_override", "Hminus", bare),
            ("shielded_override", "Hminus", shielded),
        ):
            o.load(np.zeros(6), species=species, anomaly=anomaly, spin=(1, 0, 0))
            bz = o.ref.qm_ratio_SI * magnetic_field / c
            expected = -(1 + o.ref.gyromagnetic_anomaly) * bz * length / o.ref.beta_gamma
            df = o.push(elements.ChrAcc(ds=length, ez=0, bz=bz))
            angle = np.arctan2(df.spin_y.iloc[0], df.spin_x.iloc[0])
            np.testing.assert_allclose(angle, expected, rtol=2e-14, atol=1e-16)
            print(f"{label}: spin_angle={angle:.15g} BMT={expected:.15g}", flush=True)
    finally:
        o.close()
    print("DEFECT REPRODUCED" if bad else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |

