---
title: "TRK-16: Rolled ThinDipole, Sbend, ExactSbend, CFbend and ExactCFbend omit vertical steering"
hide:
  - toc
---

# TRK-16 — Rolled `ThinDipole`, `Sbend`, `ExactSbend`, `CFbend` and `ExactCFbend` omit vertical steering

| | |
|---|---|
| Code | [ImpactX](../index.md) · Tracking |
| Priority | P1 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-28 on ImpactX release [26.11](https://github.com/BLAST-ImpactX/impactx/tree/26.11) (`f2d3bf8`) |
| Tags | <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Issue | [[gh:https://github.com/BLAST-ImpactX/impactx/issues/1725]], filed from this evidence |
| Source | [`ThinDipole.H#L154-L193`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/elements/ThinDipole.H#L154-L193)<br>[`Sbend.H#L178-L284`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/elements/Sbend.H#L178-L284)<br>[`ExactSbend.H#L166-L305`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/elements/ExactSbend.H#L166-L305)<br>[orbital dispatcher](https://github.com/BLAST-ImpactX/impactx/blob/615921c6867c895cf3a8fcf1d12991079d0f7d75/src/elements/ExactCFbend.H#L160-L199)<br>[`map1`](https://github.com/BLAST-ImpactX/impactx/blob/615921c6867c895cf3a8fcf1d12991079d0f7d75/src/elements/ExactCFbend.H#L255-L286)<br>[`map2`](https://github.com/BLAST-ImpactX/impactx/blob/615921c6867c895cf3a8fcf1d12991079d0f7d75/src/elements/ExactCFbend.H#L344-L365)<br>[reference push](https://github.com/BLAST-ImpactX/impactx/blob/615921c6867c895cf3a8fcf1d12991079d0f7d75/src/elements/ExactCFbend.H#L718-L775)<br>[multipole submap](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/elements/ExactCFbend.H#L339-L369)<br>[linear focusing](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/elements/ExactCFbend.H#L804-L817)<br>[particle push](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/elements/CFbend.H#L225-L239)<br>[reference push](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/elements/CFbend.H#L264-L286)<br>[matrix](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/elements/CFbend.H#L392-L412)<br>[alignment wrapper](https://github.com/BLAST-ImpactX/impactx/blob/615921c6867c895cf3a8fcf1d12991079d0f7d75/src/elements/mixin/beamoptic.H#L440-L507)<br>[`alignment.H#L85-L161`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/elements/mixin/alignment.H#L85-L161)<br>[`Sbend`](https://github.com/BLAST-ImpactX/impactx/blob/615921c6867c895cf3a8fcf1d12991079d0f7d75/docs/source/usage/parameters.rst#L1855-L1859)<br>[`ExactSbend`](https://github.com/BLAST-ImpactX/impactx/blob/615921c6867c895cf3a8fcf1d12991079d0f7d75/docs/source/usage/parameters.rst#L1910-L1914)<br>[`ThinDipole`](https://github.com/BLAST-ImpactX/impactx/blob/615921c6867c895cf3a8fcf1d12991079d0f7d75/docs/source/usage/parameters.rst#L2325-L2329)<br>[`CFbend` API](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/docs/source/usage/python.rst#L1937-L1952)<br>[reference-trajectory contract](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/docs/source/theory/concepts.rst#L9-L20)<br>[`ExactCFbend` API contract](https://github.com/BLAST-ImpactX/impactx/blob/615921c6867c895cf3a8fcf1d12991079d0f7d75/docs/source/usage/python.rst#L2071-L2104)<br>[coordinate contract](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/docs/source/theory/coordinates_units.rst#L6-L17) |

Setting `rotation`, a roll α about the beam axis, on `ThinDipole`, `Sbend`, `ExactSbend`, `CFbend` with a nonzero gradient, or `ExactCFbend` with or without a normal quadrupole omits vertical steering. Under the documented rotation-error contract, a bend of angle θ should give normalized vertical momentum py ≈ −θ sin α; a 3.000 mrad bend rolled by 20.00 mrad gives zero instead of −6.000e−5. An independent Lorentz integration, including the quadrupole field of the combined-function bends, confirms this leading effect. Under the design-roll interpretation used by examples, the reference should bend vertically, yet its vertical position and momentum stay zero.

Run `python TRK-16.py`.

??? example "Reproducer: TRK-16.py"

    [Download TRK-16.py](TRK-16.py)

    ```python
    """TRK-16: Rolled `ThinDipole`, `Sbend`, `ExactSbend`, `CFbend` and `ExactCFbend` omit vertical steering

    Setting `rotation`, a roll α about the beam axis, on `ThinDipole`, `Sbend`, `ExactSbend`, `CFbend`
    with a nonzero gradient, or `ExactCFbend` with or without a normal quadrupole omits vertical
    steering. Under the documented rotation-error contract, a bend of angle θ should give normalized
    vertical momentum py ≈ −θ sin α; a 3.000 mrad bend rolled by 20.00 mrad gives zero instead of
    −6.000e−5. An independent Lorentz integration, including the quadrupole field of the
    combined-function bends, confirms this leading effect. Under the design-roll interpretation used by
    examples, the reference should bend vertically, yet its vertical position and momentum stay zero.

    The script tracks 16 deterministic on-axis particles through signed bends, rolls, energies and
    slices, comparing vertical momentum with the Lorentz impulse and exact tilted-circle exit.
    Pure-dipole ExactCFbend cases use matched ExactSbend controls, both coefficient units and
    integration orders 2/4/6. CFbend with gradients of +1, −2 and 10⁻⁸ m⁻², ExactCFbend with a +1 or
    −2 m⁻² normal quadrupole, and both models with k = 1.35 m⁻² in a 0.24 m bend of radius 40 m rolled
    by −0.11 rad are also compared with a DOP853 Lorentz integration through the rolled dipole and
    quadrupole field. Zero-roll and off-axis controls check that alignment and gradients act, CFbend at
    k = 0 shows the separate TRK-06 NaN, and a rolled Kicker, an off-energy ThinDipole and an electron
    in an explicit ExactSbend field check the shared sign and field conventions."""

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

    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})

    import importlib.metadata
    import math
    import sys
    from typing import Any

    import numpy as np
    from impactx import Config, ImpactX, RefPart, elements
    from scipy.integrate import solve_ivp
    from scipy.linalg import expm
    from scipy.optimize import newton

    ORBIT = [
        "position_x",
        "position_y",
        "position_t",
        "momentum_x",
        "momentum_y",
        "momentum_t",
    ]
    SPIN = ["spin_x", "spin_y", "spin_z"]


    class Runtime:
        def __init__(self):
            print(
                f"Python {sys.version.split()[0]} numpy={np.__version__} "
                f"scipy={importlib.metadata.version('scipy')} "
                f"impactx-noacc={importlib.metadata.version('impactx-noacc')}"
            )
            print("build", Config.to_dict())
            config = Config.to_dict()
            assert not any(config[key] for key in ("have_mpi", "have_gpu", "have_omp"))
            assert config["precision"] == config["precision_particles"] == "DOUBLE"
            self.sim = ImpactX()
            self.sim.tiny_profiler = False
            self.sim.memory_profiler = False
            self.sim.particle_shape = 1
            self.sim.space_charge = "off"
            self.sim.csr = False
            self.sim.isr = False
            self.sim.diagnostics = False
            self.sim.slice_step_diagnostics = False
            self.sim.verbose = 0
            self.sim.init_grids()

        def run(self, lattice, phase, *, gamma=2.0, species="proton", anomaly=None, spin=None):
            beam = self.sim.beam
            beam.clear_particles()
            ref = beam.ref
            ref.reset()
            ref.set_species(species)
            ref.set_kin_energy_MeV((gamma - 1) * ref.mass_MeV)
            if anomaly is not None:
                ref.set_gyromagnetic_anomaly(anomaly)
            self.sim.spin = spin is not None
            phase = np.asarray(phase)
            args = dict(zip(("x", "y", "t", "px", "py", "pt"), phase.T.copy()))
            args.update(qm=ref.qm_ratio_SI, w=np.ones(len(phase)))
            if spin is not None:
                spin = np.broadcast_to(spin, (len(phase), 3))
                args.update(dict(zip(("sx", "sy", "sz"), spin.T.copy())))
            beam.add_n_particles(**args)
            self.sim.lattice.clear()
            self.sim.lattice.extend(lattice)
            self.sim.track_particles()
            # These probes have pt=0 (or a common thin kick) and distinct arrival
            # times; sorting by t preserves the input correspondence across tiles.
            frame = beam.to_df(local=True).sort_values("position_t")
            assert len(frame) == len(phase)
            return frame[ORBIT].to_numpy(), frame[SPIN].to_numpy(), ref.copy()

        def close(self):
            self.sim.finalize()


    def phase_space():
        result = np.zeros((16, 6))
        result[:, 2] = np.linspace(-0.003, 0.003, len(result))
        return result


    def circular_oracle(theta, alpha, radius):
        """Uniform tilted B; intersect its helix with the ideal exit plane.

        qB/P0 = (-sin(alpha), cos(alpha), 0)/radius. For initial n=(0,0,1),
        n(u)=(-cos(alpha)*sin(u), -sin(alpha)*sin(u), cos(u)).
        The nominal exit plane has normal (-sin(theta),0,cos(theta)).
        """
        st, ct = math.sin(theta), math.cos(theta)
        ca, sa = math.cos(alpha), math.sin(alpha)
        u = newton(
            lambda u: ca * st * 2 * math.sin(u / 2) ** 2 + ct * math.sin(u) - st,
            theta,
            fprime=lambda u: ca * st * math.sin(u) + ct * math.cos(u),
            tol=2e-15,
        )
        d = st * ca
        closed_form = math.atan2(d, ct) + math.asin(st * (1 - ca) / math.hypot(ct, d))
        np.testing.assert_allclose(u, closed_form, rtol=2e-15, atol=0)
        return -sa * math.sin(u), -2 * radius * sa * math.sin(u / 2) ** 2


    def lorentz_exit(theta, alpha, radius, k):
        """Cartesian Lorentz transport of the on-axis, on-energy ray to the nominal exit plane.

        In the unrolled magnet frame (X, Y, Z) the curvature axis passes through (-R, 0, 0)
        parallel to Y and rho = hypot(R + X, Z). The normalized scalar potential
        Psi = Y/R + k*R*Y*log(rho/R) solves Laplace's equation; its gradient qB/P0 has radial
        component k*R*Y/rho and vertical component 1/R + k*R*log(rho/R), i.e. curvature 1/R
        and midplane gradient d(qB_Y/P0)/drho = k at rho = R (k > 0 focuses horizontally).
        The roll Q = Rz(alpha) about the entrance tangent turns the field together with its
        spatial dependence, qB/P0(r) = Q b(Q^T r). With unit direction n, dr/dl = n and
        dn/dl = n x qB/P0, integrated until the plane through the nominal exit point with
        normal (-sin(theta), 0, cos(theta)). That frame's vertical axis is the lab Y axis.
        """
        st, ct = math.sin(theta), math.cos(theta)
        ca, sa = math.cos(alpha), math.sin(alpha)
        q = np.array([[ca, -sa, 0.0], [sa, ca, 0.0], [0.0, 0.0, 1.0]])
        exit_r = np.array([-2 * radius * math.sin(theta / 2) ** 2, 0.0, radius * st])
        exit_n = np.array([-st, 0.0, ct])

        def rhs(_, state):
            u, v, w = q.T @ state[:3]
            rho = math.hypot(radius + u, w)
            b = (k * radius * v / rho**2) * np.array([radius + u, 0.0, w])
            b[1] = 1 / radius + k * radius * math.log(rho / radius)
            return np.r_[state[3:], np.cross(state[3:], q @ b)]

        class ExitPlane:
            terminal = True
            direction = 1

            def __call__(self, _, state):
                return float((state[:3] - exit_r) @ exit_n)

        length = radius * theta
        sol = solve_ivp(
            rhs,
            (0.0, 1.25 * length),
            [0.0, 0.0, 0.0, 0.0, 0.0, 1.0],
            method="DOP853",
            rtol=3e-14,
            atol=2e-16,
            max_step=length / 16,
            events=ExitPlane(),
        )
        assert sol.status == 1, sol.message
        r, n = sol.y_events[0][0].reshape(2, 3)
        return float(n[1]), float(r[1])


    def rolled_dpy_dx(radius, length, alpha, k):
        """dpy/dx of the aligned on-energy linear map Q exp(L G) Q^T.

        G is the unrolled transverse generator on (x, px, y, py): x'=px, px'=-(1/R^2+k)x,
        y'=py, py'=k*y. Q rotates both the (x, y) and (px, py) pairs by the roll.
        """
        g = np.zeros((4, 4))
        g[0, 1] = g[2, 3] = 1
        g[1, 0] = -(1 / radius**2 + k)
        g[3, 2] = k
        c, s = math.cos(alpha), math.sin(alpha)
        q = np.zeros((4, 4))
        for pair in ([0, 2], [1, 3]):
            q[np.ix_(pair, pair)] = [[c, -s], [s, c]]
        return float((q @ expm(length * g) @ q.T)[3, 0])


    def steering_missing(out, ref, expected_py):
        """Neither the particles nor the reference acquire the expected vertical direction.

        Particle py is normalized by P0; the reference direction is ref.py/(beta0*gamma0).
        """
        observed = max(np.max(abs(out[:, 4])), abs(ref.py / ref.beta_gamma))
        return bool(observed < 0.01 * abs(expected_py))


    def assert_unsteered(out, ref, theta, radius):
        """On-axis particles stay at the origin and the reference follows the nominal arc."""
        assert np.max(abs(out[:, [0, 1, 3, 4]])) < 2e-14
        assert np.max(abs(out[:, 4])) < 2e-18
        assert np.max(abs(out[:, 1])) < 2e-16
        assert ref.py == ref.y == 0
        # The nominal reference arc stays horizontal under the error-roll contract.
        # The design-roll alternative requires its vertical rotation.
        nominal = [-2 * radius * math.sin(theta / 2) ** 2, 0, radius * math.sin(theta)]
        np.testing.assert_allclose([ref.x, ref.y, ref.z], nominal, rtol=0, atol=2e-14)
        np.testing.assert_allclose(
            np.array([ref.px, ref.py, ref.pz]) / ref.beta_gamma,
            [-math.sin(theta), 0, math.cos(theta)],
            rtol=0,
            atol=2e-14,
        )


    def combined_bend(model, cfg):
        """CFbend (linear map) or ExactCFbend with k_normal=[1/R, k], k_skew=[0, 0]."""
        ds, nslice, rotation = cfg["length"], cfg["nslice"], math.degrees(cfg["alpha"])
        if model == "CFbend":
            return elements.CFbend(
                ds=ds, nslice=nslice, rotation=rotation, rc=cfg["radius"], k=cfg["k"]
            )
        return elements.ExactCFbend(
            ds=ds,
            nslice=nslice,
            rotation=rotation,
            k_normal=[1 / cfg["radius"], cfg["k"]],
            k_skew=[0.0, 0.0],
            int_order=cfg["order"],
            mapsteps=cfg["steps"],
        )


    # One flag per rolled case: True when its leading vertical steering is absent.
    missing = []
    r = Runtime()
    try:
        for model in ("ThinDipole", "Sbend", "ExactSbend"):
            for theta, alpha, radius, slices, gamma in (
                (0.003, 0.02, 0.8, 1, 3.5),
                (0.003, -0.02, 0.8, 4, 3.5),
                (0.003, 0.04, 0.8, 1, 3.5),
                (0.006, 0.02, 1.6, 4, 1.2),
                (-0.003, 0.02, -0.8, 7, 7.0),
                (0.003, 0.0, 0.8, 1, 3.5),
            ):
                rotation = math.degrees(alpha)
                if model == "ThinDipole":
                    el = elements.ThinDipole(theta=math.degrees(theta), rc=radius, rotation=rotation)
                elif model == "Sbend":
                    el = elements.Sbend(ds=radius * theta, rc=radius, nslice=slices, rotation=rotation)
                else:
                    el = elements.ExactSbend(
                        ds=radius * theta,
                        phi=math.degrees(theta),
                        nslice=slices,
                        rotation=rotation,
                    )
                out, _, ref = r.run([el], phase_space(), gamma=gamma)
                py, y = circular_oracle(theta, alpha, radius)
                if alpha:
                    missing.append(steering_missing(out, ref, py))
                if not alpha or missing[-1]:
                    assert np.max(abs(out[:, 4])) == 0
                    assert ref.py == ref.y == 0
                row = dict(
                    model=model,
                    theta=theta,
                    alpha=alpha,
                    radius=radius,
                    nslice=el.nslice,
                    gamma=gamma,
                    got_py=float(out[0, 4]),
                    thin_py=-theta * math.sin(alpha),
                    circular_py=py,
                    circular_y=y,
                    got_y=float(out[0, 1]),
                    ref_py=ref.py,
                )
                print(
                    f"{model} theta={theta:g} alpha={alpha:g} radius={radius:g} "
                    f"nslice={el.nslice} gamma={gamma:g} py={row['got_py']:.15g} "
                    f"impulse={row['thin_py']:.15g} circular={py:.15g} ref_py={ref.py:g}",
                    flush=True,
                )

        # A pure normal dipole excludes the independent skew-dipole and higher-
        # multipole faults. Reference momenta use mc; particle momenta use P0.
        base: dict[str, Any] = dict(
            radius=0.8,
            length=0.0024,
            alpha=0.02,
            gamma=3.5,
            species="proton",
            unit=0,
            nslice=1,
            order=2,
            steps=10,
            dx=0.0,
        )
        for label, changes in (
            ("baseline", {}),
            ("zero_roll", dict(alpha=0.0)),
            ("negative_roll", dict(alpha=-0.02)),
            ("negative_curvature", dict(radius=-0.8)),
            ("low_gamma", dict(gamma=1.2)),
            ("electron_SI", dict(species="electron", gamma=7.0, unit=1)),
            ("order4_slices4", dict(order=4, steps=3, nslice=4)),
            ("order6_slices7", dict(order=6, steps=5, nslice=7)),
            ("single_step", dict(steps=1)),
            ("small_dx", dict(dx=1e-16)),
            ("long_radius", dict(radius=100.0, length=0.3)),
            ("half_bend", dict(length=0.0012)),
            ("half_roll", dict(alpha=0.01)),
        ):
            cfg: dict[str, Any] = base | changes
            radius, length, alpha = cfg["radius"], cfg["length"], cfg["alpha"]
            theta = length / radius
            ref0 = RefPart().set_species(cfg["species"])
            ref0.set_kin_energy_MeV((cfg["gamma"] - 1) * ref0.mass_MeV)
            coefficient = (ref0.rigidity_Tm if cfg["unit"] == 1 else 1.0) / radius
            common: dict[str, Any] = dict(
                ds=length, nslice=cfg["nslice"], rotation=math.degrees(alpha), dx=cfg["dx"]
            )
            bend = elements.ExactCFbend(
                **common,
                k_normal=[coefficient],
                k_skew=[0.0],
                unit=cfg["unit"],
                int_order=cfg["order"],
                mapsteps=cfg["steps"],
            )
            control = elements.ExactSbend(**common, phi=math.degrees(theta))
            out, _, ref = r.run([bend], phase_space(), species=cfg["species"], gamma=cfg["gamma"])
            matched, _, matched_ref = r.run(
                [control], phase_space(), species=cfg["species"], gamma=cfg["gamma"]
            )
            expected_py, expected_y = circular_oracle(theta, alpha, radius)
            if alpha:
                assert abs(expected_py) > 1e-5
                missing.append(steering_missing(out, ref, expected_py))
            # Zero roll is a control; a rolled case missing its steering must be
            # the unsteered sector map of ExactSbend with a nominal reference.
            if not alpha or missing[-1]:
                np.testing.assert_allclose(out, matched, rtol=0, atol=2e-14)
                assert matched_ref.py == matched_ref.y == 0
                assert_unsteered(out, ref, theta, radius)
            print(
                f"ExactCFbend {label} py={out[0, 4]:.17g} circular_py={expected_py:.17g} "
                f"y={out[0, 1]:.17g} circular_y={expected_y:.17g} "
                f"ref_ny={ref.py / ref.beta_gamma:.17g} design_ny={-math.sin(alpha) * math.sin(theta):.17g} "
                f"matched_py={matched[0, 4]:.17g} match_max={np.max(abs(out - matched)):.3g} "
                "derivation=tilted_circle_at_nominal_exit;matched_ExactSbend",
                flush=True,
            )

        # A nonzero input deviation makes alignment's roll mixing observable even
        # though neither pure-dipole map supplies the missing constant orbit term.
        phase = phase_space()
        phase[:, 0] = 1e-4
        offaxis = []
        for alpha in (0.02, 0.0):
            common = dict(ds=0.0024, rotation=math.degrees(alpha))
            out, _, _ = r.run(
                [elements.ExactCFbend(**common, k_normal=[1.25], k_skew=[0.0])], phase, gamma=3.5
            )
            matched, _, _ = r.run(
                [elements.ExactSbend(**common, phi=math.degrees(0.003))], phase, gamma=3.5
            )
            if not alpha or all(missing):
                np.testing.assert_allclose(out, matched, rtol=0, atol=2e-14)
            offaxis.append(out[0, 4])
            print(
                f"EXACTCFBEND_OFFAXIS_CONTROL alpha={alpha:g} py={out[0, 4]:.17g} "
                f"matched_py={matched[0, 4]:.17g} derivation=matched_ExactSbend",
                flush=True,
            )
        assert abs(offaxis[0]) > 1e-10
        assert offaxis[1] == 0

        # Combined-function bends add a normal quadrupole gradient k (m^-2): CFbend's
        # linear map and ExactCFbend with k_normal=[1/R, k], k_skew=[0, 0]. The on-axis
        # ray enters along the rolled magnet's centerline and stays on it, where the
        # quadrupole field vanishes, so the tilted-circle exit still applies; the Lorentz
        # integration includes the quadrupole field.
        short: dict[str, Any] = dict(
            radius=0.8, length=0.0024, alpha=0.02, k=1.0, nslice=1, order=2, steps=10
        )
        long_bend = dict(radius=40.0, length=0.24, alpha=-0.11, k=1.35, nslice=3)
        for model, label, changes in (
            ("CFbend", "baseline", {}),
            ("CFbend", "negative_k", dict(k=-2.0)),
            ("CFbend", "near_pure", dict(k=1e-8)),
            ("CFbend", "long", long_bend),
            ("CFbend", "zero_roll", dict(alpha=0.0)),
            ("ExactCFbend", "quad_baseline", dict(nslice=3)),
            ("ExactCFbend", "quad_negative_k", dict(k=-2.0, nslice=2)),
            ("ExactCFbend", "quad_long", long_bend | dict(order=6, steps=16)),
            ("ExactCFbend", "quad_zero_roll", dict(alpha=0.0, nslice=3)),
        ):
            cfg = short | changes
            radius, length, alpha, k = cfg["radius"], cfg["length"], cfg["alpha"], cfg["k"]
            theta = length / radius
            el = combined_bend(model, cfg)
            out, _, ref = r.run([el], phase_space(), gamma=3.5)
            expected_py, expected_y = circular_oracle(theta, alpha, radius)
            lorentz_py, lorentz_y = lorentz_exit(theta, alpha, radius, k)
            np.testing.assert_allclose(
                [lorentz_py, lorentz_y], [expected_py, expected_y], rtol=1e-13, atol=0
            )
            if alpha:
                missing.append(steering_missing(out, ref, expected_py))
            if not alpha or missing[-1]:
                assert_unsteered(out, ref, theta, radius)
            # Design roll turns the nominal exit point and direction about the entrance axis.
            design_y = -2 * radius * math.sin(theta / 2) ** 2 * math.sin(alpha)
            order = f" int_order={cfg['order']}" if model == "ExactCFbend" else ""
            print(
                f"{model} {label} k={k:g} theta={theta:g} alpha={alpha:g} radius={radius:g} "
                f"nslice={el.nslice}{order} py={out[0, 4]:.17g} circular_py={expected_py:.17g} "
                f"lorentz_py={lorentz_py:.17g} y={out[0, 1]:.17g} circular_y={expected_y:.17g} "
                f"lorentz_y={lorentz_y:.17g} ref_y={ref.y:g} design_y={design_y:.17g} "
                f"ref_ny={ref.py / ref.beta_gamma:.17g} "
                f"design_ny={-math.sin(alpha) * math.sin(theta):.17g} "
                "derivation=tilted_circle_at_nominal_exit;lorentz_dipole_quadrupole_DOP853",
                flush=True,
            )

        # Opposite 10 um horizontal offsets give dpy/dx by central difference, in which
        # a constant orbit term cancels. A nonzero value requires the roll; its departure
        # from the pure-dipole (k=0) value requires the quadrupole. The first eight
        # probes (earliest t) carry +x.
        phase = phase_space()
        phase[:8, 0] = 1e-5
        phase[8:, 0] = -1e-5
        for model in ("CFbend", "ExactCFbend"):
            cfg = short | (dict(nslice=3) if model == "ExactCFbend" else {})
            out, _, _ = r.run([combined_bend(model, cfg)], phase, gamma=3.5)
            assert np.ptp(out[:8, 4]) == np.ptp(out[8:, 4]) == 0
            dpy_dx = (out[0, 4] - out[-1, 4]) / 2e-5
            geometry = cfg["radius"], cfg["length"], cfg["alpha"]
            expected = rolled_dpy_dx(*geometry, cfg["k"])
            pure = rolled_dpy_dx(*geometry, 0.0)
            assert abs(expected - pure) > 0.5 * abs(pure) > 1e-5
            if all(missing):
                np.testing.assert_allclose(dpy_dx, expected, rtol=1e-6, atol=0)
            print(
                f"COMBINED_OFFAXIS_CONTROL {model} k={cfg['k']:g} alpha={cfg['alpha']:g} "
                f"dpy_dx={dpy_dx:.17g} expected={expected:.17g} pure_dipole={pure:.17g} "
                "derivation=rolled_linear_generator",
                flush=True,
            )

        # CFbend at k=0 divides by its zero vertical focusing frequency (TRK-06) and
        # returns NaN; it is not one of the rolled cases.
        out, _, ref = r.run(
            [elements.CFbend(ds=0.0024, rc=0.8, k=0.0, rotation=math.degrees(0.02))],
            phase_space(),
            gamma=3.5,
        )
        print(
            f"TRK06_CONTROL CFbend k=0 alpha=0.02 py={out[0, 4]:g} y={out[0, 1]:g} "
            f"ref_ny={ref.py / ref.beta_gamma:g}",
            flush=True,
        )

        # Exercise the explicit SI-field branch and a negative-charge reference.
        ref0 = RefPart().set_species("electron")
        ref0.set_kin_energy_MeV(4 * ref0.mass_MeV)
        el = elements.ExactSbend(
            ds=0.0024,
            phi=math.degrees(0.003),
            B=ref0.rigidity_Tm / 0.8,
            rotation=math.degrees(0.02),
            nslice=3,
        )
        out, _, ref = r.run([el], phase_space(), species="electron", gamma=5)
        missing.append(steering_missing(out, ref, 0.003 * math.sin(0.02)))
        if missing[-1]:
            assert np.max(abs(out[:, 4])) == 0
        print("SI_FIELD_ELECTRON", out[0, [1, 4]].tolist(), "B_T", el.B, flush=True)

        # Shared alignment sign control; this element retains its constant impulse.
        out, _, _ = r.run(
            [elements.Kicker(xkick=-0.003, ykick=0, rotation=math.degrees(0.02))],
            phase_space(),
        )
        expected = -0.003 * math.sin(0.02)
        np.testing.assert_allclose(out[:, 4], expected, rtol=2e-15, atol=0)
        print("KICKER_CONTROL", out[0, 4], "expected", expected, flush=True)

        # A nonzero energy deviation proves that roll is active for deviation terms.
        phase = phase_space()
        phase[:, 5] = -0.002
        out, _, ref = r.run(
            [elements.ThinDipole(theta=math.degrees(0.003), rc=0.8, rotation=math.degrees(0.02))],
            phase,
            gamma=3.5,
        )
        f = math.sqrt(1 + 0.004 / ref.beta + 0.002**2) - 1
        expected = 0.003 * f * math.sin(0.02)
        np.testing.assert_allclose(out[:, 4], expected, rtol=1e-12, atol=1e-19)
        print("CHROMATIC_ROLL_CONTROL", out[0, 4], "expected", expected, flush=True)
        print(f"ROLLED_CASES_WITHOUT_STEERING {sum(missing)}/{len(missing)}", flush=True)
        print("DEFECT REPRODUCED" if any(missing) else "NOT REPRODUCED", flush=True)
    finally:
        r.close()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |
| Found<br><small class="bb-scope">pure-dipole ExactCFbend roll extension</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU NOACC, double, serial, SIMD 4 |
| Found<br><small class="bb-scope">rolled CFbend (k ≠ 0) and combined-function ExactCFbend</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-07</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU NOACC, double, serial, SIMD 4 |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |
| Confirmed<br><small class="bb-scope">pure-dipole ExactCFbend roll extension</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU NOACC, double, serial, SIMD 4 |
| Confirmed<br><small class="bb-scope">pure-dipole ExactCFbend roll extension on development</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | development (`f9c2a82e24b7`), source, CPU NOACC, double, serial, FFT, no SIMD/openPMD |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-07</span> | development (`f9c2a82e24b700be2fbe9196a8c7404eaab09dfc`), source, CPU NOACC, double, serial, FFT, no openPMD or SIMD; also the impactx-noacc 26.10 wheel |
| Confirmed<br><small class="bb-scope">rolled CFbend (k ≠ 0) and combined-function ExactCFbend</small> | <span class="bb-nowrap">`gpt-6.2-sol`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |

