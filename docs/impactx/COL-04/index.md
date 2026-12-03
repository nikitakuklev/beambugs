---
title: "COL-04: Gauss2p5D underweights the initial quadrature interval"
hide:
  - toc
---

# COL-04 — `Gauss2p5D` underweights the initial quadrature interval

| | |
|---|---|
| Code | [ImpactX](../index.md) · Collective effects |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-28 on ImpactX release [26.11](https://github.com/BLAST-ImpactX/impactx/tree/26.11) (`f2d3bf8`) |
| Source | [`Gauss2p5dPush.cpp#L62-L147`](https://github.com/BLAST-ImpactX/impactx/blob/615921c6867c895cf3a8fcf1d12991079d0f7d75/src/particles/spacecharge/Gauss2p5dPush.cpp#L62-L147)<br>[caller](https://github.com/BLAST-ImpactX/impactx/blob/615921c6867c895cf3a8fcf1d12991079d0f7d75/src/particles/spacecharge/Gauss2p5dPush.cpp#L240-L299)<br>[manual](https://github.com/BLAST-ImpactX/impactx/blob/615921c6867c895cf3a8fcf1d12991079d0f7d75/docs/source/usage/parameters.rst#L2462-L2480)<br>[`Gauss2p5dPush.cpp#L146`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/particles/spacecharge/Gauss2p5dPush.cpp#L146)<br>[initial-interval estimate](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/particles/spacecharge/Gauss2p5dPush.cpp#L63-L70)<br>[`pz −= (eintz + pz_push_const)·Fz·push_consts`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/particles/spacecharge/Gauss2p5dPush.cpp#L303-L309)<br>[lines 242–246](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/particles/spacecharge/Gauss2p5dPush.cpp#L242-L246)<br>[`HandleSpacecharge.cpp`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/particles/spacecharge/HandleSpacecharge.cpp#L48-L63) |

`Gauss2p5D` space charge evaluates its transverse forces and longitudinal kick with a quadrature that treats the initial interval [0, δ], δ = `gauss_taylor_delta`, separately, then divides that interval's contribution by three a second time when completing the Simpson sum. The resulting bias does not vanish as the number of quadrature points grows. Direct integration of the Gaussian Coulomb convolution and its potential gives the correct values. With δ = 0.01, 4001 points and aspect ratio σy/σx = 4, a particle at (x, y) = (σx, 0.6σy) has relative errors of −2.312×10⁻⁴ in px and −8.103×10⁻⁴ in py, and the transverse-position-dependent part of the longitudinal kick at (0, σy) has −7.684×10⁻⁴. At the default 101 points, ordinary Simpson discretization error adds to this bias.

Run `python COL-04.py`.

??? example "Reproducer: COL-04.py"

    [Download COL-04.py](COL-04.py)

    ```python
    """COL-04: `Gauss2p5D` underweights the initial quadrature interval

    `Gauss2p5D` space charge evaluates its transverse forces and longitudinal kick with a quadrature
    that treats the initial interval [0, δ], δ = `gauss_taylor_delta`, separately, then divides that
    interval's contribution by three a second time when completing the Simpson sum. The resulting bias
    does not vanish as the number of quadrature points grows. Direct integration of the Gaussian Coulomb
    convolution and its potential gives the correct values. With δ = 0.01, 4001 points and aspect ratio
    σy/σx = 4, a particle at (x, y) = (σx, 0.6σy) has relative errors of −2.312×10⁻⁴ in px and
    −8.103×10⁻⁴ in py, and the transverse-position-dependent part of the longitudinal kick at (0, σy)
    has −7.684×10⁻⁴. At the default 101 points, ordinary Simpson discretization error adds to this bias.

    The script builds deterministic sources from eight-point elliptical rings in longitudinal bins,
    so that the model's measured widths are exact, and records one `Gauss2p5D` kick on zero-weight
    test particles for a round beam and aspect ratios 0.25 and 4, with δ = 2×10⁻⁶, where the bias is
    negligible, as a control. It compares the transverse kicks over a scan of δ and quadrature points
    with adaptive quadrature of the Coulomb convolution (checked by Gauss's law for the round beam)
    and with a prediction that applies the extra factor of one third to the initial interval; a
    proton case with every length tripled is a second control. For the longitudinal kick, a linear
    charge ramp gives the line density a slope; runs at `gauss_long_scale` = 1 m and 10 m and a test
    particle on the axis separate the slope factor and the constant that carries this reference
    length from the position-dependent part. That part is compared with adaptive quadrature of the Gaussian
    potential's convolution integral (checked against the round-beam closed form), with the predicted
    bias δ²(x² + y²)/(3σx²) and with a transcription of the quadrature that restores the initial
    interval's weight.
    """

    import os

    for variable in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "NPROC",
        "PJRT_NPROC",
    ):
        os.environ[variable] = "1"
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})

    import importlib.metadata
    import json
    import math
    import subprocess
    import sys
    from pathlib import Path

    import amrex.space3d as amr
    import impactx
    import numpy as np
    from impactx import Config, ImpactX, RefPart, elements
    from scipy.constants import c
    from scipy.integrate import quad
    from scipy.special import exp1


    def environment():
        print(
            f"Python {sys.version.split()[0]} numpy={np.__version__} scipy={importlib.metadata.version('scipy')}"
        )
        config = Config.to_dict()
        assert all(not config[k] for k in ("have_mpi", "have_omp", "have_gpu"))
        assert config["precision"] == config["precision_particles"] == "DOUBLE"
        print(
            json.dumps(
                {
                    "impactx": impactx.__version__,
                    "impactx_file": impactx.__file__,
                    "impactx-noacc": importlib.metadata.version("impactx-noacc"),
                    "pyamrex": amr.__version__,
                    "config": config,
                }
            )
        )


    def simulation(**options):
        sim = ImpactX()
        settings = dict(
            particle_shape=1,
            diagnostics=False,
            slice_step_diagnostics=False,
            tiny_profiler=False,
            memory_profiler=False,
            csr=False,
            isr=False,
            spin=False,
            strang_split=False,
            verbose=0,
        )
        settings.update(options)
        for key, value in settings.items():
            setattr(sim, key, value)
        try:
            sim.init_grids()
        except BaseException:
            sim.finalize()
            raise
        return sim


    def insert(sim, ref, positions, weights):
        phase = np.zeros((len(positions), 6))
        phase[:, :3] = positions
        sim.beam.set_ref_particle(ref)
        sim.beam.add_n_particles(*phase.T.copy(), qm=ref.qm_ratio_SI, w=weights)


    def momenta(sim, count):
        frame = sim.beam.to_df(local=True).reset_index(drop=True).sort_values("idcpu")
        return frame[["momentum_x", "momentum_y", "momentum_t"]].to_numpy()[-count:]


    def case(sim, aspect, scale=1.0, species="positron", gamma=7.0):
        sx, sy = 0.0007 * scale, 0.0007 * scale * aspect
        extent, bins = 0.48 * scale, 25
        length, charge = 0.027 * scale, 3e-11
        ref = RefPart().set_species(species)
        ref.set_kin_energy_MeV((gamma - 1) * ref.mass_MeV)
        # An eight-point ellipse has the exact prescribed weighted central widths.
        angles = 2 * np.pi * np.arange(8) / 8
        ring = np.c_[math.sqrt(2) * sx * np.cos(angles), math.sqrt(2) * sy * np.sin(angles)]
        source = np.array(
            [
                [x, y, -extent / 2 + (j + 0.5) * extent / (bins - 1)]
                for j in range(bins - 1)
                for x, y in ring
            ]
        )
        probes_xy = np.array([[1, 0], [0, 1], [1, 0.6], [3, 1.5], [-1, -0.6]]) * [sx, sy]
        probes = np.c_[probes_xy, np.full(len(probes_xy), 0.003 * scale)]
        positions = np.vstack([source, [0, 0, -extent / 2], [0, 0, extent / 2], probes])
        weights = np.r_[
            np.full(len(source), charge / abs(ref.charge) / len(source)), np.zeros(2 + len(probes))
        ]
        # With lambda_ct=Q/extent and p0=beta*gamma*m*c, the Coulomb coefficient
        # is k*q*lambda_ct*L/(m*c^2*(beta*gamma)^3). Use the kernel's k=c^2*1e-7
        # to separate its quadrature error from the small SI-constant convention gap.
        coefficient = (
            c**2
            * 1e-7
            * abs(ref.charge)
            * charge
            * length
            / (extent * ref.mass * c**2 * ref.beta_gamma**3)
        )
        oracle = np.zeros((len(probes), 2))
        for row, (x, y) in enumerate(probes_xy):
            # u=s/sigma_x^2; this integral follows from the Gaussian Coulomb
            # convolution, with physical denominators sigma_i^2+s.
            for component in range(2):

                def integrand(u, x=x, y=y, component=component):
                    ax, ay = 1 + u, aspect**2 + u
                    exponent = -0.5 * ((x / sx) ** 2 / ax + (y / sx) ** 2 / ay)
                    return math.exp(exponent) / (math.sqrt(ax * ay) * (ax if component == 0 else ay))

                value, error = quad(integrand, 0, np.inf, epsabs=2e-13, epsrel=2e-13)
                assert error < 2e-11
                oracle[row, component] = coefficient * (x if component == 0 else y) / sx**2 * value
        if aspect == 1:
            # Cylindrical Gauss law is a closed-form check on the Coulomb quadrature.
            radius2 = np.sum(probes_xy**2, axis=1)
            closed = (
                coefficient
                * 2
                * (-np.expm1(-radius2 / (2 * sx * sx)))[:, None]
                * probes_xy
                / radius2[:, None]
            )
            valid = oracle != 0
            closed_error = np.max(np.abs((oracle[valid] - closed[valid]) / closed[valid]))
            assert closed_error < 2e-14
            print(f"round_Gauss_law_oracle_residual={closed_error:.12g}")
        sim.lattice.clear()
        sim.lattice.append(elements.Drift(ds=length))
        print(
            f"particles={len(positions)} long_bunch_aspect={math.hypot(sx, sy) / (ref.beta_gamma * np.std(source[:, 2])):.12g}"
        )
        results = []
        for delta, nint in [
            (0.01, 101),
            (0.02, 1001),
            (0.02, 4001),
            (0.01, 4001),
            (0.005, 4001),
            (2e-6, 4001),
        ]:
            sim.space_charge_gauss_taylor_delta = delta
            sim.space_charge_gauss_nint = nint
            sim.beam.clear_particles()
            insert(sim, ref, positions, weights)
            moments = sim.beam.beam_moments()
            assert abs(moments["sig_x"] / sx - 1) < 2e-14
            assert abs(moments["sig_y"] / sy - 1) < 2e-14
            sim.track_particles()
            assert sim.beam.ref.gamma == ref.gamma
            measured = momenta(sim, len(probes))
            assert np.isfinite(measured).all()
            assert np.all(measured[:, 2] == 0)
            observed = measured[:, :2]
            assert np.max(np.abs(observed[2] + observed[4])) < np.max(np.abs(observed)) * 2e-14
            valid = oracle != 0
            relative = np.zeros_like(oracle)
            relative[valid] = observed[valid] / oracle[valid] - 1
            # Secondary source check: integrate the omitted interval independently.
            predicted = np.zeros_like(oracle)
            corrected = np.zeros_like(oracle)
            inverse_aspect = sx / sy
            for row, (x, y) in enumerate(probes_xy):
                for component in range(2):

                    def tail(u, x=x, y=y, component=component, aspect=inverse_aspect):
                        a = aspect**2 + (1 - aspect**2) * u * u
                        e = math.exp(-u * u * ((x / sx) ** 2 + (y / sy) ** 2 / a) / 2)
                        return u * e / (math.sqrt(a) * (1 if component == 0 else a))

                    exact_low = quad(tail, 0, delta, epsabs=1e-15)[0]
                    trapezoid = delta * tail(delta) / 2
                    multiplier = (
                        coefficient
                        * 2
                        * inverse_aspect
                        * (x / sx if component == 0 else y / sy)
                        / (sx if component == 0 else sy)
                    )
                    predicted[row, component] = oracle[row, component] + multiplier * (
                        trapezoid / 3 - exact_low
                    )
                    corrected[row, component] = oracle[row, component] + multiplier * (
                        trapezoid - exact_low
                    )
            source_mismatch = float(
                np.max(np.abs((observed[valid] - predicted[valid]) / oracle[valid]))
            )
            entry = dict(
                delta=delta,
                nint=nint,
                observed=observed.tolist(),
                oracle=oracle.tolist(),
                relative=relative.tolist(),
                source_mismatch=source_mismatch,
                corrected_relative=((corrected[valid] - oracle[valid]) / oracle[valid]).tolist(),
            )
            results.append(entry)
            print(
                f"aspect={aspect:g} species={species} scale={scale:g} gamma={gamma:g} "
                f"delta={delta:g} nint={nint} px={observed[2, 0]:.16g} py={observed[2, 1]:.16g} "
                f"oracle_px={oracle[2, 0]:.16g} oracle_py={oracle[2, 1]:.16g} "
                f"rel_px={relative[2, 0]:.12g} rel_py={relative[2, 1]:.12g} "
                f"source_residual={source_mismatch:.12g} "
                f"restored_weight_max_error={np.max(np.abs((corrected[valid] - oracle[valid]) / oracle[valid])):.12g}"
            )
            if nint == 4001:
                assert source_mismatch < 2e-10
            if delta == 2e-6:
                assert np.max(np.abs(relative)) < 4e-9
        result = dict(
            settings=dict(aspect=aspect, scale=scale, species=species, gamma=gamma),
            sx=sx,
            sy=sy,
            gamma=ref.gamma,
            particles=len(positions),
            probes=probes.tolist(),
            cases=results,
        )
        return result


    def transverse():
        sim = simulation(
            space_charge="Gauss2p5D",
            space_charge_gauss_charge_z_bins=25,
            space_charge_apply_longitudinal_kick=False,
        )
        try:
            runs = [case(sim, aspect) for aspect in (1.0, 0.25, 4.0)]
            scaled = case(sim, 0.25, scale=3.0, species="proton", gamma=19.0)
            scaling_error = max(
                float(np.max(np.abs(np.asarray(a["relative"]) - b["relative"])))
                for a, b in zip(runs[1]["cases"], scaled["cases"], strict=True)
            )
            assert scaling_error < 2e-14
            print(f"length_mass_energy_control_relative_difference={scaling_error:.12g}")
            present = all(abs(run["cases"][3]["relative"][2][0]) > 3e-5 for run in runs)
            print("RESULT " + json.dumps({"transverse_bias_present": present}))
        finally:
            sim.finalize()


    def potential(x, y, aspect):
        """Position-dependent 2D potential of a transverse Gaussian line charge, Iz(x, y).

        phi(x, y) - phi(0, 0) = lambda/(4 pi eps0) Iz is the Gaussian convolution of the 2D log
        kernel. With x, y in units of sigma_x, aspect = sigma_y/sigma_x and the transverse oracle's
        variable u = s/sigma_x^2 (physical denominators D_i = sigma_i^2 + s),
            Iz = int_0^inf [exp(-x^2/(2(1 + u)) - y^2/(2(aspect^2 + u))) - 1]
                 / sqrt((1 + u)(aspect^2 + u)) du;
        -dIz/dx and -dIz/dy are x and y times the transverse oracle's integrals. Gauss2p5D's push
        pt -= (eintz + C(r0)) Fz K multiplies the line-density slope Fz by its model of
        4 pi eps0 phi/lambda = 2 ln r0 - E[ln |r - r'|^2] (r' Gaussian), in which eintz is Iz and
        C(r0) is the value on the axis.
        """

        def integrand(u):
            ax, ay = 1 + u, aspect**2 + u
            return math.expm1(-0.5 * (x * x / ax + y * y / ay)) / math.sqrt(ax * ay)

        value, error = quad(integrand, 0, np.inf, epsabs=2e-13, epsrel=2e-13)
        assert error < 1e-12
        return value


    def ez_quadrature(delta, nint, xp, yp, asp, initial_weight):
        """Transcription of the eintz branch of potInt() in Gauss2p5dPush.cpp.

        xp = x/sigma_x, yp = y/sigma_y, asp = sigma_x/sigma_y. With q = 2s, the substitution
        v^2 = 2 sigma_x^2/(2 sigma_x^2 + q) turns Iz into
            2 asp int_0^1 [exp(v^2 exparg) - 1]/(v sqrt(t2)) dv,
            t2 = asp^2 + (1 - asp^2) v^2, exparg = -(xp^2 + yp^2/t2)/2.
        The code adds the trapezoid estimate of [0, delta] for the far-field integrand
        v exparg/sqrt(t2) to the Simpson numerator h (f_0 + 4 f_1 + 2 f_2 + ... + f_n) on [delta, 1]
        and divides the sum by three. initial_weight=1 is the shipped code; initial_weight=3 keeps
        [0, delta] at full weight.
        """
        nint += 1 - nint % 2
        h = (1 - delta) / (nint - 1)
        v = delta + np.arange(nint) * h
        t2 = asp * asp + (1 - asp * asp) * v * v
        fz = (np.exp(-v * v * (xp * xp + yp * yp / t2) / 2) - 1) / (v * np.sqrt(t2))
        weights = np.where(np.arange(nint) % 2 == 0, 2.0, 4.0)
        weights[[0, -1]] = 1.0
        exparg = -(xp * xp + yp * yp / t2[0]) / 2
        initial = delta * (delta * exparg) / math.sqrt(t2[0]) / 2
        return 2 * asp * (initial_weight * initial + math.fsum(weights * fz * h)) / 3


    def longitudinal():
        sim = simulation(
            space_charge="Gauss2p5D",
            space_charge_gauss_charge_z_bins=25,
            space_charge_apply_longitudinal_kick=True,
        )
        try:
            # Round-beam closed form: with w = r^2/(2(1 + u)), Iz = -Ein(r^2/2), and
            # Ein(a) = int_0^a (1 - e^-w)/w dw = gamma_E + ln a + E1(a).
            closed_error = max(
                abs(potential(r, 0, 1) / -(np.euler_gamma + math.log(r * r / 2) + exp1(r * r / 2)) - 1)
                for r in (1, 3, 5)
            )
            assert closed_error < 1e-14
            print(f"round_potential_closed_form_oracle_residual={closed_error:.12g}")
            sx, extent, bins, length, charge, t0 = 0.0007, 0.48, 25, 0.027, 3e-11, 0.05
            # The transverse cases' positron bunch at gamma = 7, with a charge ramp added below.
            ref = RefPart().set_species("positron")
            ref.set_kin_energy_MeV((7.0 - 1) * ref.mass_MeV)
            sim.lattice.clear()
            sim.lattice.append(elements.Drift(ds=length))
            angles = 2 * np.pi * np.arange(8) / 8
            slices = -extent / 2 + (np.arange(bins - 1) + 0.5) * extent / (bins - 1)
            # Slice charges rising 1:2:...:24 give the line density a nonzero slope at t0.
            ramp = np.repeat(np.arange(1.0, bins), 8)
            weights_source = ramp / ramp.sum() * charge / abs(ref.charge)
            # (sigma_y/sigma_x, delta, nint, test particles in units of (sigma_x, sigma_y))
            cases = [
                (1.0, 0.01, 4001, [(1, 0), (5, 0)]),
                (0.25, 0.01, 4001, [(1, 0)]),
                (4.0, 0.01, 4001, [(0, 1)]),
                (4.0, 0.05, 4001, [(0, 1)]),
                (1.0, 0.01, 101, [(1, 0)]),
                (1.0, 2e-6, 4001, [(1, 0)]),
                (4.0, 2e-6, 4001, [(0, 1)]),
            ]
            constant_error = r0_change = 0.0
            present = absent = True
            for aspect, delta, nint, units in cases:
                sy = sx * aspect
                ring = np.c_[math.sqrt(2) * sx * np.cos(angles), math.sqrt(2) * sy * np.sin(angles)]
                source = np.array([[x, y, t] for t in slices for x, y in ring])
                # The first test particle sits on the axis, where eintz is exactly zero.
                tracers = np.array([(0, 0), *units]) * [sx, sy]
                positions = np.vstack(
                    [
                        source,
                        [0, 0, -extent / 2],
                        [0, 0, extent / 2],
                        np.c_[tracers, np.full(len(tracers), t0)],
                    ]
                )
                weights = np.r_[weights_source, np.zeros(2 + len(tracers))]
                pt = {}
                for r0 in (1.0, 10.0):
                    sim.space_charge_gauss_taylor_delta = delta
                    sim.space_charge_gauss_nint = nint
                    sim.space_charge_gauss_long_scale = r0
                    sim.beam.clear_particles()
                    insert(sim, ref, positions, weights)
                    moments = sim.beam.beam_moments()
                    assert abs(moments["sig_x"] / sx - 1) < 2e-14
                    assert abs(moments["sig_y"] / sy - 1) < 2e-14
                    sim.track_particles()
                    pt[r0] = momenta(sim, len(tracers))[:, 2]
                # Test particles share t0, so the push pt = -(eintz + C(r0)) S has one slope factor
                # S = Fz K, and C(r0) = -ln 2 + 0.577216 - 2 ln((sigma_x + sigma_y)/(2 r0)) changes
                # by 2 ln 10 between the runs. With eintz = 0 on the axis,
                # S = -(pt_axis(10 m) - pt_axis(1 m))/(2 ln 10) and eintz = -(pt - pt_axis)/S.
                slope = -(pt[10.0][0] - pt[1.0][0]) / (2 * math.log(10))
                constant = -pt[1.0][0] / slope
                constant_source = -math.log(2) + 0.577216 - 2 * math.log((sx + sy) / 2)
                constant_error = max(constant_error, abs(constant - constant_source))
                eintz = {r0: -(values - values[0]) / slope for r0, values in pt.items()}
                r0_change = max(r0_change, float(np.max(np.abs(eintz[10.0] - eintz[1.0]))))
                for i, (a, b) in enumerate(units, start=1):
                    x, y = tracers[i]
                    observed = eintz[1.0][i]
                    exact = potential(x / sx, y / sx, aspect)
                    shipped = ez_quadrature(delta, nint, x / sx, y / sy, 1 / aspect, 1)
                    restored = ez_quadrature(delta, nint, x / sx, y / sy, 1 / aspect, 3)
                    source_residual = abs(observed - shipped) / abs(exact)
                    assert source_residual < 1e-13
                    # Near v = 0 (q -> inf) the integrand is v exparg/sqrt(t2) with
                    # exparg/sqrt(t2) -> -(x^2 + y^2)/(2 sigma_x^2 asp), so [0, delta] contributes
                    # 2 asp int_0^delta ... dv = -delta^2 (x^2 + y^2)/(2 sigma_x^2). The extra division
                    # by three keeps one third of it: bias = +delta^2 (x^2 + y^2)/(3 sigma_x^2).
                    predicted = delta**2 * (x * x + y * y) / (3 * sx * sx)
                    bias = observed - exact
                    relative = observed / exact - 1
                    if delta == 2e-6:
                        absent &= bool(abs(relative) < 1e-9)
                    else:
                        present &= bool(abs(bias / predicted - 1) < 0.1)
                    print(
                        f"longitudinal aspect={aspect:g} delta={delta:g} nint={nint} "
                        f"x/sx={a:g} y/sy={b:g} eintz={observed:.16g} oracle={exact:.16g} "
                        f"rel={relative:.12g} bias={bias:.12g} predicted_bias={predicted:.12g} "
                        f"source_residual={source_residual:.12g} "
                        f"restored_weight_rel={restored / exact - 1:.12g} "
                        f"kick_rel_r0_1m={bias / (exact + constant):.12g}"
                    )
            assert constant_error < 1e-13
            assert r0_change < 1e-13
            print(
                f"r0_separation constant_vs_source={constant_error:.12g} "
                f"eintz_r0_10m_vs_1m={r0_change:.12g}"
            )
            print(
                "RESULT "
                + json.dumps(
                    {"longitudinal_bias_present": present, "longitudinal_control_bias_absent": absent}
                )
            )
        finally:
            sim.finalize()


    def main():
        environment()
        flags = {}
        # One simulation per process: each part runs in its own child process.
        for part in ("transverse", "longitudinal"):
            child = subprocess.run(
                [sys.executable, str(Path(__file__).resolve()), part],
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=280,
                check=False,
            )
            for line in child.stdout.splitlines():
                if line.startswith("RESULT "):
                    flags.update(json.loads(line[len("RESULT ") :]))
                else:
                    print(line)
            if child.returncode != 0:
                raise RuntimeError(f"{part} child failed with exit status {child.returncode}")
        assert len(flags) == 3
        print(" ".join(f"{key}={value}" for key, value in flags.items()))
        print("DEFECT REPRODUCED" if all(flags.values()) else "NOT REPRODUCED")


    if __name__ == "__main__":
        if len(sys.argv) == 1:
            main()
        elif sys.argv[1:] == ["transverse"]:
            transverse()
        elif sys.argv[1:] == ["longitudinal"]:
            longitudinal()
        else:
            raise ValueError("Run without arguments; 'transverse' and 'longitudinal' run one part")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-29</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-29</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |
| Confirmed<br><small class="bb-scope">potential/longitudinal quadrature extension</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |

