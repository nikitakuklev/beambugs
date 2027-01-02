---
title: "COL-05: The 3D PIC beta interface loses the supplied Lorentz factor"
hide:
  - toc
---

# COL-05 — The 3D PIC beta interface loses the supplied Lorentz factor

| | |
|---|---|
| Code | [ImpactX](../index.md) · Collective effects |
| Priority | P5 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Tags | <span class="bb-tag">extreme-regime</span> [?](../../methodology.md#tags) |
| Discussed in | [[gh:https://github.com/BLAST-WarpX/warpx/pull/7178]]<br>[[gh:https://github.com/BLAST-ImpactX/impactx/pull/1621]] |
| Source | [`PoissonSolve.cpp#L53-L62`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/PoissonSolve.cpp#L53-L62)<br>[`PoissonSolve.cpp#L136-L139`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/PoissonSolve.cpp#L136-L139)<br>[`PoissonSolver.H#L274-L289`](https://github.com/BLAST-WarpX/warpx/blob/93aa1ad4e58f1d2a6e0d3685aa51ca127a394962/Source/ablastr/fields/PoissonSolver.H#L274-L289)<br>[integrated Green function](https://github.com/BLAST-WarpX/warpx/blob/93aa1ad4e58f1d2a6e0d3685aa51ca127a394962/Source/ablastr/fields/IntegratedGreenFunctionSolver.H#L83-L96)<br>[kick normalization](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/GatherAndPush.cpp#L134-L155)<br>[`PoissonSolve.cpp#L64-L67`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/PoissonSolve.cpp#L64-L67)<br>[`PoissonSolver.H#L384-L391`](https://github.com/BLAST-WarpX/warpx/blob/93aa1ad4e58f1d2a6e0d3685aa51ca127a394962/Source/ablastr/fields/PoissonSolver.H#L384-L391)<br>[`MLNodeTensorLaplacian::setBeta`](https://github.com/AMReX-Codes/amrex/blob/72d668eb80d1737e4550a5abf2fca5fcbc8ba637/Src/LinearSolvers/MLMG/AMReX_MLNodeTensorLaplacian.cpp#L24-L41)<br>[`scaledSigma`](https://github.com/AMReX-Codes/amrex/blob/72d668eb80d1737e4550a5abf2fca5fcbc8ba637/Src/LinearSolvers/MLMG/AMReX_MLNodeTensorLaplacian.cpp#L44-L60)<br>[manual](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/parameters.rst#L2773-L2778)<br>[3D model contract](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/parameters.rst#L2596-L2600)<br>[equation](https://github.com/BLAST-WarpX/warpx/blob/93aa1ad4e58f1d2a6e0d3685aa51ca127a394962/Source/ablastr/fields/PoissonSolver.H#L155-L172) |

For 3D particle-in-cell space charge, ImpactX passes only the rounded speed β = √(1 − 1/γ²) to the WarpX/ABLASTR Poisson solver, whose FFT and multigrid solvers reconstruct the Lorentz factor γ from β while ImpactX's transforms retain γ. Lorentz similarity requires the transverse kick scaled by (βγ)² to remain invariant for a fixed rest-frame source and mesh. At γ = 6.000×10⁷ (30.66 TeV electrons) the solvers reconstruct γ = 4.745×10⁷. For a uniform sphere on a 64³ mesh, the FFT rescaled transverse kick is 9.642% low (normalized kick 1.735×10⁻²⁰), and the multigrid kick is 11.91% low with grounded walls at twice the radius. At γ = 10⁴ the error drops to 2.716×10⁻⁹–3.214×10⁻⁹ depending on fused multiply-add contraction.

Run `python COL-05.py`.

??? example "Reproducer: COL-05.py"

    [Download COL-05.py](COL-05.py)

    ```python
    """COL-05: The 3D PIC beta interface loses the supplied Lorentz factor

    For 3D particle-in-cell space charge, ImpactX passes only the rounded speed β = √(1 − 1/γ²) to the
    WarpX/ABLASTR Poisson solver, whose FFT and multigrid solvers reconstruct the Lorentz factor γ from
    β while ImpactX's transforms retain γ. Lorentz similarity requires the transverse kick scaled by
    (βγ)² to remain invariant for a fixed rest-frame source and mesh. At γ = 6.000×10⁷ (30.66 TeV
    electrons) the solvers reconstruct γ = 4.745×10⁷. For a uniform sphere on a 64³ mesh, the FFT
    rescaled transverse kick is 9.642% low (normalized kick 1.735×10⁻²⁰), and the multigrid kick is
    11.91% low with grounded walls at twice the radius. At γ = 10⁴ the error drops to
    2.716×10⁻⁹–3.214×10⁻⁹ depending on fused multiply-add contraction.

    Setup: Python 3.13 or later; the γ = 10⁴ control evaluates the fused reconstruction with
    `math.fma`.

    The script gives a cold uniform electron sphere (radius 1.3 mm, 0.7 pC) one 19 mm 3D space-charge
    kick at γ = 7 and at high γ, with identical rest-frame sources, meshes and boxes, using the FFT
    solver and the multigrid solver with grounded walls at ±2R and ±4R, and compares the (βγ)²-scaled
    kicks on zero-weight tracers, which must be equal. For each solver it reproduces the high-γ result
    with a γ = 7 source and box squeezed longitudinally and scaled in charge by the ratio of
    reconstructed to true γ; the FFT deficit is compared with the exact interior field of the
    corresponding ellipsoid, the sphere's exact field checks the FFT baseline, and a multigrid rerun at
    relative tolerance 10⁻¹² shows that the deficit is not solver tolerance. A γ = 10⁴ control measures
    whether the build uses fused or separately rounded reconstruction, with the same surrogate tolerance
    for either choice. Each native case runs in a fresh child process.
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
    import re
    import subprocess
    import sys
    from pathlib import Path

    import amrex.space3d as amr
    import impactx
    import numpy as np
    from impactx import Config, ImpactX, RefPart, elements
    from scipy.constants import c, epsilon_0
    from scipy.integrate import quad

    # Zero-weight tracers in the transverse central plane, in units of the sphere radius. The
    # longitudinal kick there is zero by reflection symmetry; COMPONENTS lists the (tracer, axis)
    # transverse kicks that the source's symmetry leaves nonzero.
    PROBES = np.array(
        [[0.25, 0, 0], [0.5, 0, 0], [1.25, 0, 0], [-0.5, 0, 0], [0, 0.5, 0], [0.3, 0.4, 0]]
    )
    COMPONENTS = ((0, 0), (1, 0), (2, 0), (3, 0), (4, 1), (5, 0), (5, 1))


    def simulation(**options):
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


    def case(cells, gamma, squeeze=1.0, charge_factor=1.0, solver="fft", pad=2, mlmg_rtol=None):
        ref = RefPart().set_species("electron")
        ref.set_kin_energy_MeV((gamma - 1) * ref.mass_MeV)
        gamma, bg = ref.gamma, ref.beta_gamma
        radius, charge, length = 0.0013, 7e-13 * charge_factor, 0.019
        axis = (np.arange(cells) + 0.5) * 2 / cells - 1
        xyz = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), axis=-1).reshape(-1, 3)
        xyz = xyz[(xyz**2).sum(axis=1) < 1] * radius
        # The uniform sphere has an exact linear interior field.
        probes = radius * PROBES
        positions = np.vstack([xyz, probes])
        positions[:, 2] *= -squeeze / bg
        weights = np.r_[np.full(len(xyz), charge / abs(ref.charge) / len(xyz)), np.zeros(len(probes))]
        options = dict(space_charge="3D", poisson_solver=solver, n_cell=[cells] * 3, max_level=0)
        settings = dict(cells=cells, gamma=gamma, squeeze=squeeze, charge_factor=charge_factor)
        if solver == "multigrid":
            # Verbosity 1 prints the final MLMG iteration count and residual; the parent reads them.
            options["mlmg_verbosity"] = 1
            if mlmg_rtol is not None:
                options["mlmg_relative_tolerance"] = mlmg_rtol
            settings.update(solver=solver, pad=pad, mlmg_rtol=mlmg_rtol)
        sim = simulation(**options)
        try:
            insert(sim, ref, positions, weights)
            # Box +-pad*R in the rest frame, contracted by gamma (and the squeeze) in lab z.
            half = pad * radius
            sim.domain = amr.RealBox(
                [-half, -half, -half * squeeze / gamma], [half, half, half * squeeze / gamma]
            )
            sim.lattice.append(elements.Drift(ds=length))
            sim.track_particles()
            assert sim.beam.ref.gamma == gamma
            observed = momenta(sim, len(probes))[:, :2]
            assert np.isfinite(observed).all()
            scaled = observed * bg**2
            # Exact continuum field of a uniform sphere, including exterior probes.
            r = np.linalg.norm(probes, axis=1)
            field = (
                charge / (4 * np.pi * epsilon_0) * probes[:, :2] / np.maximum(radius, r)[:, None] ** 3
            )
            spherical_oracle = abs(ref.charge) * length / (ref.mass * c * c) * field
            beta_solver = math.sqrt(1 - 1 / gamma**2)
            # Keep both rounding models: compiler contraction changes across builds.
            # A measured gamma=1e4 control selects the model before the defect cases.
            # The supplied-gamma model also permits a solver that preserves the input.
            reconstructed = 1 / math.sqrt(math.fma(-beta_solver, beta_solver, 1.0))
            result = dict(
                settings=settings,
                gamma=gamma,
                bg=bg,
                beta_solver=beta_solver,
                gamma_solver_fused=reconstructed,
                gamma_solver_separate=1 / math.sqrt(1 - beta_solver**2),
                supplied_gamma=gamma,
                particles=len(positions),
                observed=observed.tolist(),
                scaled=scaled.tolist(),
                sphere_oracle=spherical_oracle.tolist(),
            )
            print("RESULT " + json.dumps(result), flush=True)
        finally:
            sim.finalize()


    def run(cells, gamma, squeeze=1.0, charge_factor=1.0, **multigrid):
        spec = dict(cells=cells, gamma=gamma, squeeze=squeeze, charge_factor=charge_factor, **multigrid)
        completed = subprocess.run(
            [sys.executable, str(Path(__file__).resolve()), "--case", json.dumps(spec)],
            env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"),
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=290,
            check=False,
        )
        # MLMG also prints wall-clock timers at verbosity 1; drop them to keep the output deterministic.
        output = completed.stdout.splitlines(keepends=True)
        print("".join(line for line in output if not line.startswith("MLMG: Timers")), end="")
        sys.stdout.flush()
        completed.check_returncode()
        rows = [
            line.removeprefix("RESULT ")
            for line in completed.stdout.splitlines()
            if line.startswith("RESULT ")
        ]
        assert len(rows) == 1
        result = json.loads(rows[0])
        if multigrid:
            # One drift slice gives exactly one Poisson solve per child.
            pattern = r"^MLMG: Final Iter\. (\d+) resid, resid/\w+ = \S+, (\S+)$"
            final = re.findall(pattern, completed.stdout, re.MULTILINE)
            assert len(final) == 1, final
            result["mlmg_iterations"], result["mlmg_residual"] = int(final[0][0]), float(final[0][1])
        return result


    def matched(cells, gamma, model, **multigrid):
        """Baseline at gamma=7, the high-gamma case and the gamma=7 surrogate of its solver problem."""
        low, high = run(cells, 7.0, **multigrid), run(cells, gamma, **multigrid)
        # Match both the effective stretched geometry and source charge. Include
        # the low-energy reconstruction error when constructing the surrogate.
        squeeze = (high[model] / high["gamma"]) / (low[model] / low["gamma"])
        surrogate = run(cells, 7.0, squeeze, squeeze, **multigrid)
        base, elevated, mimicked = (np.asarray(r["scaled"]) for r in (low, high, surrogate))
        valid = np.abs(base) > np.max(np.abs(base)) * 1e-10
        residual = float(np.max(np.abs((elevated[valid] - mimicked[valid]) / base[valid])))
        assert residual < 5e-13
        return low, high, base, elevated, residual


    def ellipsoid_ratio(a):
        # Lorentz similarity requires (beta*gamma)^2*delta_px to stay constant.
        # A sphere squeezed to aR with charge aQ gives an ellipsoid whose
        # interior transverse field ratio is 3*Ax, Ax=a/2*integral below.
        integral, error = quad(
            lambda u: 1 / ((1 + u) ** 2 * math.sqrt(a * a + u)),
            0,
            np.inf,
            epsabs=2e-13,
            epsrel=2e-13,
        )
        assert error < 1e-12
        return 1.5 * a * integral


    def tracer_ratios(base, elevated):
        return np.array([elevated[i, k] / base[i, k] for i, k in COMPONENTS])


    def labelled(ratios):
        def where(value):
            return f"{value:g}R" if value else "0"

        return ",".join(
            f"{'xy'[k]}({where(PROBES[i, 0])},{where(PROBES[i, 1])}):{ratio:.10f}"
            for (i, k), ratio in zip(COMPONENTS, ratios, strict=True)
        )


    def main():
        # Determine arithmetic from native kicks, never from a version or source label.
        low_control, high_control = run(32, 7.0), run(32, 1e4)
        base_control = np.asarray(low_control["scaled"])
        elevated_control = np.asarray(high_control["scaled"])
        valid_control = np.abs(base_control) > np.max(np.abs(base_control)) * 1e-10
        residuals = {}
        for key in ("gamma_solver_fused", "gamma_solver_separate", "supplied_gamma"):
            squeeze = (high_control[key] / high_control["gamma"]) / (
                low_control[key] / low_control["gamma"]
            )
            surrogate = np.asarray(run(32, 7.0, squeeze, squeeze)["scaled"])
            residuals[key] = float(
                np.max(
                    np.abs(
                        (elevated_control[valid_control] - surrogate[valid_control])
                        / base_control[valid_control]
                    )
                )
            )
        matches = [key for key, residual in residuals.items() if residual < 5e-13]
        assert len(matches) == 1, residuals
        model = matches[0]
        assert all(residual > 1e-10 for key, residual in residuals.items() if key != model), residuals
        print(f"gamma10000_arithmetic_control model={model} residuals={residuals}", flush=True)
        reproduced = True
        for cells, gamma in ((32, 6e7), (48, 6e7), (64, 6e7), (32, 2e7), (32, 4e7), (32, 1e4)):
            low, high, base, elevated, residual = matched(cells, gamma, model)
            a = high[model] / high["gamma"]
            wrong_limit = ellipsoid_ratio(a)
            ratio = elevated[1, 0] / base[1, 0]
            oracle = np.asarray(low["sphere_oracle"])
            print(
                f"cells={cells} gamma={gamma:g} sources={low['particles'] - 6} "
                f"gamma_solver={high[model]:.16g} stretch_ratio={a:.16g} "
                f"low_scaled={base[1, 0]:.16g} high_scaled={elevated[1, 0]:.16g} "
                f"ratio={ratio:.16g} required_ratio=1 wrong_ellipsoid_limit={wrong_limit:.16g} "
                f"surrogate_residual={residual:.12g} "
                f"low_continuum_error={base[1, 0] / oracle[1, 0] - 1:.12g} "
                f"raw_high={high['observed'][1][0]:.16g} "
                f"same_mesh_expected={base[1, 0] / high['bg'] ** 2:.16g}",
                flush=True,
            )
            if gamma == 6e7:
                reproduced &= abs(ratio - 1) > 0.08
                assert abs(ratio - wrong_limit) < 4e-4
        # Multigrid holds phi = 0 on the domain boundary, and the walls contract with the source.
        # MLNodeTensorLaplacian divides sigma_zz by dz^2, so sigma_zz = 1/gamma^2 would give the
        # rest-frame operator at every gamma, for any box, and equal scaled kicks. AMReX's setBeta
        # instead sets sigma_zz = 1 - beta*beta = 1/gamma_solver^2, so the solve squeezes source and
        # walls together by a = gamma_solver/gamma. The deficit therefore depends on the padding and
        # approaches the free-space ellipsoid limit only as the walls recede; (32, 2) and (64, 4)
        # share dx = R/8.
        # The fused and separate models differ by at most 2.2e-16 at gamma = 7 and 6e7, far below
        # the surrogate tolerance, so the FFT arithmetic control also serves the multigrid surrogate.
        multigrid_ratios = {}
        for cells, pad in ((32, 2), (64, 2), (64, 4)):
            low, high, base, elevated, residual = matched(
                cells, 6e7, model, solver="multigrid", pad=pad
            )
            a = high[model] / high["gamma"]
            ratio = elevated[1, 0] / base[1, 0]
            multigrid_ratios[cells, pad] = tracer_ratios(base, elevated)
            print(
                f"multigrid cells={cells} pad={pad} gamma=6e+07 sources={low['particles'] - 6} "
                f"gamma_solver={high[model]:.16g} stretch_ratio={a:.16g} "
                f"low_scaled={base[1, 0]:.16g} high_scaled={elevated[1, 0]:.16g} "
                f"ratio={ratio:.16g} required_ratio=1 "
                f"tracer_ratios={labelled(multigrid_ratios[cells, pad])} "
                f"surrogate_residual={residual:.12g} "
                f"free_space_ellipsoid_limit={ellipsoid_ratio(a):.16g} "
                f"mlmg_iterations={low['mlmg_iterations']}/{high['mlmg_iterations']} "
                f"mlmg_residual={low['mlmg_residual']:.3g}/{high['mlmg_residual']:.3g}",
                flush=True,
            )
            reproduced &= abs(ratio - 1) > 0.08
        # MLMG stops at relative residual 1e-7 by default. A deficit from solver tolerance would
        # move when the solve is converged to 1e-12; the residual check shows the option took effect.
        tight = dict(solver="multigrid", pad=2, mlmg_rtol=1e-12)
        tight_low, tight_high = run(64, 7.0, **tight), run(64, 6e7, **tight)
        assert max(tight_low["mlmg_residual"], tight_high["mlmg_residual"]) < 1e-12
        tight_ratios = tracer_ratios(*(np.asarray(r["scaled"]) for r in (tight_low, tight_high)))
        change = float(np.max(np.abs(tight_ratios - multigrid_ratios[64, 2])))
        assert change < 1e-6
        print(
            f"multigrid_tolerance_control cells=64 pad=2 mlmg_rtol=1e-12 "
            f"mlmg_iterations={tight_low['mlmg_iterations']}/{tight_high['mlmg_iterations']} "
            f"mlmg_residual={tight_low['mlmg_residual']:.3g}/{tight_high['mlmg_residual']:.3g} "
            f"tracer_ratios={labelled(tight_ratios)} max_change_from_default_tolerance={change:.3g}",
            flush=True,
        )
        print("DEFECT REPRODUCED" if reproduced else "NOT REPRODUCED")


    if __name__ == "__main__":
        if len(sys.argv) == 1:
            main()
        elif len(sys.argv) == 3 and sys.argv[1] == "--case":
            case(**json.loads(sys.argv[2]))
        else:
            raise ValueError("Run without arguments, or with --case JSON for a native child")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-29</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-29</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |
| Confirmed<br><small class="bb-scope">multigrid extension</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |

