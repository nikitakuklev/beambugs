---
title: "COL-10: Unset algo.poisson_solver runs multigrid instead of the documented default fft"
hide:
  - toc
---

# COL-10 — Unset `algo.poisson_solver` runs `multigrid` instead of the documented default `fft`

| | |
|---|---|
| Code | [ImpactX](../index.md) · Collective effects |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Source | [`parameters.rst#L2755-L2762`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/parameters.rst#L2755-L2762)<br>[`python.rst#L153-L160`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L153-L160)<br>[`AmrCoreData.cpp#L155-L160`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/initialization/AmrCoreData.cpp#L155-L160)<br>[`PoissonSolve.cpp#L64-L76`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/PoissonSolve.cpp#L64-L76)<br>[`InitMeshRefinement.cpp#L43-L44`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/initialization/InitMeshRefinement.cpp#L43-L44)<br>[`InitMeshRefinement.H#L39-L40`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/initialization/InitMeshRefinement.H#L39-L40)<br>[`ImpactX.cpp#L571-L583`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/ImpactX.cpp#L571-L583) |

Leaving `algo.poisson_solver` (`sim.poisson_solver`) unset runs the Dirichlet `multigrid` solver, although both manuals document open-boundary `fft` as the default. During grid setup `AmrCoreData` writes `multigrid` into `ParmParse` when the key is absent, and `PoissonSolve` uses the same fallback. Against the exact open-boundary interior field of a uniform 1.000 nC prolate spheroid of 10 MeV protons on 64³ cells with default padding, the unset longitudinal kick slope matches `multigrid` bit for bit and is low by 47.02% at rest-frame aspect ratio 20 and 59.61% at aspect ratio 50, whereas `fft` is within 2.964%. Leaving the solver unset also causes `2D` and `2p5D` space charge to fail with a `RuntimeError` requiring `fft`.

Run `python COL-10.py`.

??? example "Reproducer: COL-10.py"

    [Download COL-10.py](COL-10.py)

    ```python
    """COL-10: Unset `algo.poisson_solver` runs `multigrid` instead of the documented default `fft`

    Leaving `algo.poisson_solver` (`sim.poisson_solver`) unset runs the Dirichlet `multigrid` solver, although both manuals document open-boundary `fft` as the default. During grid setup `AmrCoreData` writes `multigrid` into `ParmParse` when the key is absent, and `PoissonSolve` uses the same fallback. Against the exact open-boundary interior field of a uniform 1.000 nC prolate spheroid of 10 MeV protons on 64³ cells with default padding, the unset longitudinal kick slope matches `multigrid` bit for bit and is low by 47.02% at rest-frame aspect ratio 20 and 59.61% at aspect ratio 50, whereas `fft` is within 2.964%. Leaving the solver unset also causes `2D` and `2p5D` space charge to fail with a `RuntimeError` requiring `fft`.

    The script runs each case in a fresh child process for a 200,000-particle uniform prolate spheroid at rest-frame aspect ratios 1, 20 and 50, comparing unset, explicit `multigrid` and explicit `fft` kicks against exact depolarization-factor slopes in both Python and inputs-file modes. It also tests `2D` and `2p5D` space charge with the solver unset against explicit `fft` controls.
    """

    import os

    for _var in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "NPROC",
        "PJRT_NPROC",
    ):
        os.environ[_var] = "1"
    os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})

    import json
    import math
    import platform
    import subprocess
    import sys
    import tempfile

    import numpy as np

    NPART = 200_000
    SEED = 20270102
    KIN_MEV = 10.0
    Q_C = 1.0e-9
    A_M = 1.0e-3
    DS_M = 1.0e-3
    EPS0 = 8.8541878188e-12
    QE = 1.602176634e-19


    def analytic_spheroid_slopes(aspect, gamma, beta, beta_gamma, mass_MeV):
        """Exact open-boundary interior kick slopes (dpx/dx, dpt/dt) for a uniform prolate spheroid.

        In the beam rest frame, semi-axes are (a, a, c) with c = aspect * a and uniform charge density
        rho' = 3 Q / (4 pi a^2 c). The interior rest-frame field is E'_x = (rho'/eps0) n_perp x' and
        E'_z = (rho'/eps0) n_par z', where n_par = ((1-e^2)/e^3)(atanh(e) - e), e = sqrt(1 - 1/aspect^2)
        (n_par = 1/3 for aspect = 1), and n_perp = (1 - n_par)/2. Boosting back to the lab frame and
        integrating over path DS_M gives:
            dpx/dx = (q * DS_M / (gamma^2 * beta * p0c * eps0)) * rho_lab * n_perp
            dpt/dt = (q * beta * DS_M / (p0c * eps0)) * rho_lab * n_par
        with rho_lab = gamma * rho' = 3 Q / (4 pi a^2 (beta * b_t)) and b_t = c / (gamma * beta).
        """
        b_z = (aspect * A_M) / gamma
        rho_lab = 3.0 * Q_C / (4.0 * math.pi * A_M * A_M * b_z)
        p0c = beta_gamma * mass_MeV * 1.0e6 * QE
        if abs(aspect - 1.0) < 1.0e-12:
            n_par = 1.0 / 3.0
        else:
            ecc = math.sqrt(1.0 - 1.0 / (aspect * aspect))
            n_par = ((1.0 - ecc * ecc) / (ecc**3)) * (math.atanh(ecc) - ecc)
        n_perp = 0.5 * (1.0 - n_par)
        kx = (QE * DS_M / (gamma * gamma * beta * p0c * EPS0)) * rho_lab * n_perp
        kt = (QE * beta * DS_M / (p0c * EPS0)) * rho_lab * n_par
        return kx, kt


    def sample_uniform_spheroid(aspect, gamma, beta):
        rng = np.random.default_rng(SEED)
        u = rng.normal(size=(NPART, 3))
        u /= np.linalg.norm(u, axis=1, keepdims=True)
        r = rng.random(NPART) ** (1.0 / 3.0)
        pts = u * r[:, None]
        b_t = (aspect * A_M) / (gamma * beta)
        return A_M * pts[:, 0], A_M * pts[:, 1], b_t * pts[:, 2]


    def child(mode, sc, solver, aspect):
        import amrex.space3d as amr
        import impactx
        from impactx import Config, ImpactX, elements

        config = Config.to_dict()
        if any(config[k] for k in ("have_mpi", "have_gpu", "have_omp")):
            raise RuntimeError("This reproducer requires a serial CPU build")
        if config["precision"] != "DOUBLE" or config["precision_particles"] != "DOUBLE":
            raise RuntimeError("This reproducer requires double precision")
        if not config["have_fft"]:
            raise RuntimeError("This reproducer requires FFT support")

        own_amrex = mode == "inputs"
        if own_amrex:
            amr.initialize([])

        sim = ImpactX()
        try:
            if mode == "python":
                sim.tiny_profiler = False
                sim.memory_profiler = False
                sim.verbose = 0
                sim.diagnostics = False
                sim.slice_step_diagnostics = False
                sim.particle_shape = 2
                sim.space_charge = sc
                sim.n_cell = [64, 64, 64]
                sim.blocking_factor_x = [16]
                sim.blocking_factor_y = [16]
                sim.blocking_factor_z = [16]
                sim.max_level = 0
                sim.dynamic_size = True
                sim.prob_relative = [3.0]
                sim.strang_split = False
                if solver != "unset":
                    sim.poisson_solver = solver
                sim.init_grids()
            else:
                with tempfile.TemporaryDirectory() as td:
                    inpath = os.path.join(td, "col10.in")
                    solver_line = "" if solver == "unset" else f"algo.poisson_solver = {solver}\n"
                    with open(inpath, "w") as fh:
                        fh.write(
                            f"algo.space_charge = {sc}\n"
                            "algo.particle_shape = 2\n"
                            "algo.strang_split = false\n"
                            "amr.n_cell = 64 64 64\n"
                            "amr.blocking_factor = 16\n"
                            "amr.max_level = 0\n"
                            "geometry.dynamic_size = true\n"
                            "geometry.prob_relative = 3.0\n"
                            f"{solver_line}"
                        )
                    sim.load_inputs_file(inpath)
                    sim.tiny_profiler = False
                    sim.memory_profiler = False
                    sim.verbose = 0
                    sim.diagnostics = False
                    sim.slice_step_diagnostics = False
                    sim.init_grids()

            recorded = sim.poisson_solver
            ref = sim.beam.ref
            ref.set_species("proton").set_kin_energy_MeV(KIN_MEV)
            x, y, t = sample_uniform_spheroid(aspect, ref.gamma, ref.beta)
            zeros = np.zeros(NPART)
            sim.beam.add_n_particles(x, y, t, zeros, zeros, zeros, ref.qm_ratio_SI, bunch_charge=Q_C)
            sim.lattice.append(elements.Drift(ds=DS_M, nslice=1))

            err = None
            try:
                sim.track_particles()
            except (RuntimeError, ValueError) as exc:
                err = f"{type(exc).__name__}: {exc}"

            if err is not None:
                out = {
                    "impactx_file": impactx.__file__,
                    "version": impactx.__version__,
                    "config": config,
                    "recorded": recorded,
                    "err": err,
                }
                print("RESULT " + json.dumps(out), flush=True)
                return

            df = sim.beam.to_df()
            px = df["momentum_x"].to_numpy()
            py = df["momentum_y"].to_numpy()
            pt = df["momentum_t"].to_numpy()
            # With strang_split=False, the space-charge kick precedes the Drift; recover pre-drift positions.
            x0 = df["position_x"].to_numpy() - DS_M * px
            y0 = df["position_y"].to_numpy() - DS_M * py
            t0 = df["position_t"].to_numpy() - DS_M * pt / (ref.beta_gamma**2)

            kx_obs = float(np.dot(px, x0) / np.dot(x0, x0))
            ky_obs = float(np.dot(py, y0) / np.dot(y0, y0))
            kt_obs = float(np.dot(pt, t0) / np.dot(t0, t0))
            kx_exp, kt_exp = analytic_spheroid_slopes(
                aspect, ref.gamma, ref.beta, ref.beta_gamma, ref.mass_MeV
            )

            out = {
                "impactx_file": impactx.__file__,
                "version": impactx.__version__,
                "config": config,
                "recorded": recorded,
                "err": None,
                "kx_ratio": kx_obs / kx_exp,
                "ky_ratio": ky_obs / kx_exp,
                "kt_ratio": kt_obs / kt_exp,
                "sum_abs_px": float(np.sum(np.abs(px))),
                "sum_abs_pt": float(np.sum(np.abs(pt))),
            }
            print("RESULT " + json.dumps(out), flush=True)
        finally:
            sim.finalize()
            if own_amrex:
                amr.finalize()


    def run_case(mode, sc, solver, aspect):
        proc = subprocess.run(
            [
                sys.executable,
                os.path.abspath(__file__),
                "--child",
                mode,
                sc,
                solver,
                str(aspect),
            ],
            check=False,
            capture_output=True,
            text=True,
            timeout=180,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"Child failed ({mode}, {sc}, {solver}, {aspect}): rc={proc.returncode}\n"
                f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )
        lines = [ln for ln in proc.stdout.splitlines() if ln.startswith("RESULT ")]
        if len(lines) != 1:
            raise RuntimeError(
                f"Missing RESULT line ({mode}, {sc}, {solver}, {aspect}):\n"
                f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )
        return json.loads(lines[0][len("RESULT ") :])


    def main():
        cases = [
            ("python", "3D", "unset", 1.0),
            ("python", "3D", "multigrid", 1.0),
            ("python", "3D", "fft", 1.0),
            ("python", "3D", "unset", 20.0),
            ("python", "3D", "multigrid", 20.0),
            ("python", "3D", "fft", 20.0),
            ("python", "3D", "unset", 50.0),
            ("python", "3D", "multigrid", 50.0),
            ("python", "3D", "fft", 50.0),
            ("inputs", "3D", "unset", 20.0),
            ("inputs", "3D", "multigrid", 20.0),
            ("inputs", "3D", "fft", 20.0),
            ("python", "2D", "unset", 1.0),
            ("python", "2D", "fft", 1.0),
            ("python", "2p5D", "unset", 1.0),
            ("python", "2p5D", "fft", 1.0),
        ]

        results = {}
        env_printed = False
        for mode, sc, solver, aspect in cases:
            res = run_case(mode, sc, solver, aspect)
            if not env_printed:
                print(
                    f"Python {platform.python_version()} numpy={np.__version__} "
                    f"impactx={res['version']} module={res['impactx_file']} "
                    f"config={json.dumps(res['config'], sort_keys=True)}"
                )
                env_printed = True
            results[(mode, sc, solver, aspect)] = res
            tag = f"{mode} sc={sc} solver={solver} c/a={int(aspect)}"
            if res["err"] is not None:
                print(
                    f"{tag}: recorded={res['recorded']!r} error={res['err']!r}; "
                    f"expected=recorded='fft' and clean run under documented default fft"
                )
            elif sc == "3D":
                print(
                    f"{tag}: recorded={res['recorded']!r} "
                    f"kt/exact={res['kt_ratio']:.6f} kx/exact={res['kx_ratio']:.6f} "
                    f"ky/exact={res['ky_ratio']:.6f} sum|pt|={res['sum_abs_pt']:.16e}; "
                    f"expected=recorded='fft', kt/exact≈1 (exact open-boundary uniform spheroid)"
                )
            else:
                print(
                    f"{tag}: recorded={res['recorded']!r} error=None; "
                    f"expected=clean run with fft"
                )

        # Controls: explicit fft tracks the open-boundary spheroid within 5%, and 2D/2p5D run with fft
        for asp in (1.0, 20.0, 50.0):
            r_fft = results[("python", "3D", "fft", asp)]
            assert r_fft["err"] is None and r_fft["recorded"] == "fft"
            assert abs(r_fft["kt_ratio"] - 1.0) < 0.05
            assert abs(r_fft["kx_ratio"] - 1.0) < 0.05
        assert results[("python", "2D", "fft", 1.0)]["err"] is None
        assert results[("python", "2p5D", "fft", 1.0)]["err"] is None

        # Defect checks: unset matches multigrid bit for bit, suppresses long-bunch Ez, and rejects 2D/2p5D
        u20 = results[("python", "3D", "unset", 20.0)]
        m20 = results[("python", "3D", "multigrid", 20.0)]
        u50 = results[("python", "3D", "unset", 50.0)]
        m50 = results[("python", "3D", "multigrid", 50.0)]
        iu20 = results[("inputs", "3D", "unset", 20.0)]
        im20 = results[("inputs", "3D", "multigrid", 20.0)]
        u2d = results[("python", "2D", "unset", 1.0)]
        u25d = results[("python", "2p5D", "unset", 1.0)]

        reproduced = (
            u20["recorded"] == "multigrid"
            and u20["sum_abs_pt"] == m20["sum_abs_pt"]
            and u20["sum_abs_px"] == m20["sum_abs_px"]
            and u20["kt_ratio"] < 0.60
            and u50["recorded"] == "multigrid"
            and u50["sum_abs_pt"] == m50["sum_abs_pt"]
            and u50["sum_abs_px"] == m50["sum_abs_px"]
            and u50["kt_ratio"] < 0.50
            and iu20["recorded"] == "multigrid"
            and iu20["sum_abs_pt"] == im20["sum_abs_pt"]
            and u2d["err"] is not None
            and "must be fft" in u2d["err"]
            and u25d["err"] is not None
            and "must be fft" in u25d["err"]
        )
        print("DEFECT REPRODUCED" if reproduced else "NOT REPRODUCED")


    if __name__ == "__main__":
        if len(sys.argv) == 6 and sys.argv[1] == "--child":
            child(sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5]))
        else:
            main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |

