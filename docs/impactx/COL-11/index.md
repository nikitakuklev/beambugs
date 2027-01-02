---
title: "COL-11: 2D space charge with CSR uses the beam current in amperes as the bunch charge in coulombs"
hide:
  - toc
---

# COL-11 — 2D space charge with CSR uses the beam current in amperes as the bunch charge in coulombs

| | |
|---|---|
| Code | [ImpactX](../index.md) · Collective effects |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`InitDistribution.cpp#L575-L580`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/initialization/InitDistribution.cpp#L575-L580)<br>[`parameters.rst#L67-L71`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/parameters.rst#L67-L71)<br>[`InitDistribution.cpp#L415-L422`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/initialization/InitDistribution.cpp#L415-L422)<br>[`GatherAndPush.cpp#L183-L185`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/GatherAndPush.cpp#L183-L185)<br>[`HandleWakefield.H#L121-L133`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/wakefields/HandleWakefield.H#L121-L133)<br>[`ChargeBinning.cpp#L34`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/wakefields/ChargeBinning.cpp#L34)<br>[`ChargeBinning.cpp#L77-L86`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/wakefields/ChargeBinning.cpp#L77-L86)<br>[`tracking/particles.cpp#L85-L103`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/tracking/particles.cpp#L85-L103)<br>[`python.rst#L104`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L104)<br>[`python.rst#L231-L250`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L231-L250)<br>[`HandleWakefield.H#L244-L275`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/wakefields/HandleWakefield.H#L244-L275)<br>[`defaults.py#L34-L38`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/dashboard/Input/defaults.py#L34-L38)<br>[`defaults.py#L50-L63`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/dashboard/Input/defaults.py#L50-L63)<br>[`simulation.py#L14-L22`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/dashboard/Run/simulation.py#L14-L22)<br>[`simulation.py#L125-L129`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/dashboard/Run/simulation.py#L125-L129)<br>[`simulation.py#L154-L161`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/dashboard/Run/simulation.py#L154-L161) |

Enabling `2D` space charge with coherent synchrotron radiation (CSR) treats beam current I in amperes as bunch charge in coulombs during CSR deposition, without error or warning. In `2D` mode weights satisfy Σq·w = I (species charge q, weight w); the 2D push divides by beam speed βc, while CSR deposits q·w as charge. For 5 GeV Gaussian electrons (rms length σt = 0.1 mm) in a 0.5 m, 10 m-radius bend, 1 nA with `2D` gives mean loss Δpt = 1.458×10⁻⁵ (`Ultrarelativistic`) and 1.462×10⁻⁵ (`SteadyState`), matching 1 nC CSR-only runs and the 1 nC analytic loss (1.454×10⁻⁵); 0.25 A gives 3645 and 3655. From the source, short-range wakefields share this deposit and the dashboard permits both.

Run `python COL-11.py`.

??? example "Reproducer: COL-11.py"

    [Download COL-11.py](COL-11.py)

    ```python
    """COL-11: 2D space charge with CSR uses the beam current in amperes as the bunch charge in coulombs

    Enabling `2D` space charge with coherent synchrotron radiation (CSR) treats beam current I in amperes as bunch charge in coulombs during CSR deposition, without error or warning. In `2D` mode weights satisfy Σq·w = I (species charge q, weight w); the 2D push divides by beam speed βc, while CSR deposits q·w as charge. For 5 GeV Gaussian electrons (rms length σt = 0.1 mm) in a 0.5 m, 10 m-radius bend, 1 nA with `2D` gives mean loss Δpt = 1.458×10⁻⁵ (`Ultrarelativistic`) and 1.462×10⁻⁵ (`SteadyState`), matching 1 nC CSR-only runs and the 1 nC analytic loss (1.454×10⁻⁵); 0.25 A gives 3645 and 3655. From the source, short-range wakefields share this deposit and the dashboard permits both.

    The script tracks the Gaussian electron beam through a 0.5 m dipole in fresh child processes for both `Ultrarelativistic` and `SteadyState` CSR models, comparing `2D` space charge against CSR-only controls via both Python and inputs-file (`beam.current` vs `beam.charge`) routes, and checking `2D` without CSR as a zero-loss control. Observed mean Δpt is compared against the closed-form steady-state Gaussian CSR energy loss evaluated both at the numerical charge and at the physical charge within the bunch span.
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

    NPART = 40_000
    SEED = 20270102
    KIN_MEV = 5000.0
    SIG_XY_M = 1.0e-4
    SIG_T_M = 1.0e-4
    R_BEND_M = 10.0
    L_BEND_M = 0.5
    CSR_BINS = 200
    EPS0 = 8.8541878188e-12
    QE = 1.602176634e-19
    C0 = 299792458.0


    def analytic_csr_mean_pt(charge_c, sig_z_m, beta_gamma, mass_MeV):
        """Analytic steady-state ultrarelativistic Gaussian CSR mean momentum loss.

        Saldin, Schneidmiller & Yurkov (NIMA 398, 1997, Eq. 19):
            <Delta E> = [Gamma(5/6) / (sqrt(pi) * 6^(1/3))] * (Q |q| / (4 pi eps0 R^(2/3) sig_z^(4/3))) * L
        Converted to ImpactX pt = -Delta E / (p0 c) > 0 for energy loss.
        """
        c_mean = math.gamma(5.0 / 6.0) / (math.sqrt(math.pi) * (6.0 ** (1.0 / 3.0)))
        p0c = beta_gamma * mass_MeV * 1.0e6 * QE
        return (
            c_mean
            * (charge_c * QE / (4.0 * math.pi * EPS0 * (R_BEND_M ** (2.0 / 3.0)) * (sig_z_m ** (4.0 / 3.0))))
            * (L_BEND_M / p0c)
        )


    def child(mode, sc, csr_mode, intensity):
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
                sim.n_cell = [32, 32, 32]
                sim.blocking_factor_x = [16]
                sim.blocking_factor_y = [16]
                sim.blocking_factor_z = [16]
                sim.max_level = 0
                sim.dynamic_size = True
                sim.prob_relative = [3.0]
                sim.poisson_solver = "fft"
                sim.space_charge = False if sc == "off" else sc
                sim.csr = False if csr_mode == "off" else csr_mode
                sim.csr_bins = CSR_BINS
                sim.strang_split = False
                sim.init_grids()

                ref = sim.beam.ref
                ref.set_species("electron").set_kin_energy_MeV(KIN_MEV)
                rng = np.random.default_rng(SEED)
                x = rng.normal(0.0, SIG_XY_M, NPART)
                y = rng.normal(0.0, SIG_XY_M, NPART)
                t = rng.normal(0.0, SIG_T_M, NPART)
                zeros = np.zeros(NPART)
                sim.beam.add_n_particles(
                    x, y, t, zeros, zeros, zeros, ref.qm_ratio_SI, bunch_charge=intensity
                )
                t_in = t
            else:
                key = "current" if sc == "2D" else "charge"
                sc_val = "false" if sc == "off" else sc
                csr_val = "false" if csr_mode == "off" else csr_mode
                with tempfile.TemporaryDirectory() as td:
                    inpath = os.path.join(td, "col11.in")
                    with open(inpath, "w") as fh:
                        fh.write(
                            f"algo.space_charge = {sc_val}\n"
                            "algo.poisson_solver = fft\n"
                            f"algo.csr = {csr_val}\n"
                            f"algo.csr_bins = {CSR_BINS}\n"
                            "algo.particle_shape = 2\n"
                            "algo.strang_split = false\n"
                            "amr.n_cell = 32 32 32\n"
                            "amr.blocking_factor = 16\n"
                            "amr.max_level = 0\n"
                            "geometry.dynamic_size = true\n"
                            "geometry.prob_relative = 3.0\n"
                            "beam.units = static\n"
                            "beam.particle = electron\n"
                            f"beam.kin_energy = {KIN_MEV}\n"
                            f"beam.{key} = {intensity:.16e}\n"
                            f"beam.npart = {NPART}\n"
                            "beam.distribution = gaussian\n"
                            f"beam.lambdaX = {SIG_XY_M}\n"
                            f"beam.lambdaY = {SIG_XY_M}\n"
                            f"beam.lambdaT = {SIG_T_M}\n"
                            "beam.lambdaPx = 0.0\n"
                            "beam.lambdaPy = 0.0\n"
                            "beam.lambdaPt = 0.0\n"
                        )
                    sim.load_inputs_file(inpath)
                    sim.tiny_profiler = False
                    sim.memory_profiler = False
                    sim.verbose = 0
                    sim.diagnostics = False
                    sim.slice_step_diagnostics = False
                    sim.init_grids()
                    sim.init_beam_distribution_from_inputs()
                ref = sim.beam.ref
                t_in = sim.beam.to_df()["position_t"].to_numpy()

            sim.lattice.append(elements.Sbend(ds=L_BEND_M, rc=R_BEND_M, nslice=1))
            sim.track_particles()

            df = sim.beam.to_df()
            pt = df["momentum_t"].to_numpy()
            w_sum_q = float(np.sum(df["weighting"].to_numpy()) * abs(ref.charge_qe) * QE)
            sig_z = ref.beta * float(np.std(t_in))
            t_span = float(np.max(t_in) - np.min(t_in))
            q_window = intensity * t_span / C0
            exp_as_q = analytic_csr_mean_pt(intensity, sig_z, ref.beta_gamma, ref.mass_MeV)
            exp_window = analytic_csr_mean_pt(q_window, sig_z, ref.beta_gamma, ref.mass_MeV)

            out = {
                "impactx_file": impactx.__file__,
                "version": impactx.__version__,
                "config": config,
                "mean_pt": float(np.mean(pt)),
                "std_pt": float(np.std(pt)),
                "w_sum_q": w_sum_q,
                "exp_as_q": exp_as_q,
                "exp_window": exp_window,
                "q_window": q_window,
                "t_span": t_span,
            }
            print("RESULT " + json.dumps(out), flush=True)
        finally:
            sim.finalize()
            if own_amrex:
                amr.finalize()


    def run_case(mode, sc, csr_mode, intensity):
        proc = subprocess.run(
            [
                sys.executable,
                os.path.abspath(__file__),
                "--child",
                mode,
                sc,
                csr_mode,
                f"{intensity:.16e}",
            ],
            check=False,
            capture_output=True,
            text=True,
            timeout=180,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"Child failed ({mode}, {sc}, {csr_mode}, {intensity}): rc={proc.returncode}\n"
                f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )
        lines = [ln for ln in proc.stdout.splitlines() if ln.startswith("RESULT ")]
        if len(lines) != 1:
            raise RuntimeError(
                f"Missing RESULT line ({mode}, {sc}, {csr_mode}, {intensity}):\n"
                f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )
        return json.loads(lines[0][len("RESULT ") :])


    def main():
        cases = [
            ("python", "off", "Ultrarelativistic", 1.0e-9),
            ("python", "2D", "Ultrarelativistic", 1.0e-9),
            ("python", "off", "SteadyState", 1.0e-9),
            ("python", "2D", "SteadyState", 1.0e-9),
            ("python", "2D", "Ultrarelativistic", 0.25),
            ("python", "2D", "SteadyState", 0.25),
            ("python", "2D", "off", 0.25),
            ("inputs", "off", "Ultrarelativistic", 1.0e-9),
            ("inputs", "2D", "Ultrarelativistic", 1.0e-9),
            ("inputs", "off", "SteadyState", 1.0e-9),
            ("inputs", "2D", "SteadyState", 1.0e-9),
        ]

        results = {}
        env_printed = False
        for mode, sc, csr_mode, intensity in cases:
            res = run_case(mode, sc, csr_mode, intensity)
            if not env_printed:
                print(
                    f"Python {platform.python_version()} numpy={np.__version__} "
                    f"impactx={res['version']} module={res['impactx_file']} "
                    f"config={json.dumps(res['config'], sort_keys=True)}"
                )
                env_printed = True
            results[(mode, sc, csr_mode, intensity)] = res
            unit = "A" if sc == "2D" else "C"
            tag = f"{mode} sc={sc} csr={csr_mode} intensity={intensity:g} {unit}"
            if csr_mode == "off":
                print(
                    f"{tag}: mean_pt={res['mean_pt']:.6e} std_pt={res['std_pt']:.6e}; "
                    f"expected=0 (CSR off control)"
                )
            elif sc == "off":
                ratio = res["mean_pt"] / res["exp_as_q"]
                print(
                    f"{tag}: mean_pt={res['mean_pt']:.10e} std_pt={res['std_pt']:.10e} "
                    f"analytic_Q={res['exp_as_q']:.10e} ratio={ratio:.6f}; "
                    f"expected=analytic steady-state Gaussian CSR loss for Q={intensity:g} C"
                )
            else:
                over = res["mean_pt"] / res["exp_window"]
                print(
                    f"{tag}: mean_pt={res['mean_pt']:.10e} std_pt={res['std_pt']:.10e} "
                    f"sum(q*w)={res['w_sum_q']:g} analytic_as_C={res['exp_as_q']:.10e} "
                    f"analytic_window_Q={res['exp_window']:.6e} ratio_to_window={over:.4e}; "
                    f"expected=0 for unbunched DC beam or <= analytic_window_Q (or rejected combination)"
                )

        # Controls: 1 nC CSR without space charge matches Saldin-Schneidmiller-Yurkov within 1%; 2D without CSR has 0 pt
        py_off_u = results[("python", "off", "Ultrarelativistic", 1.0e-9)]
        py_2d_u = results[("python", "2D", "Ultrarelativistic", 1.0e-9)]
        py_off_s = results[("python", "off", "SteadyState", 1.0e-9)]
        py_2d_s = results[("python", "2D", "SteadyState", 1.0e-9)]
        py_2d_u25 = results[("python", "2D", "Ultrarelativistic", 0.25)]
        py_2d_s25 = results[("python", "2D", "SteadyState", 0.25)]
        py_2d_off = results[("python", "2D", "off", 0.25)]

        in_off_u = results[("inputs", "off", "Ultrarelativistic", 1.0e-9)]
        in_2d_u = results[("inputs", "2D", "Ultrarelativistic", 1.0e-9)]
        in_off_s = results[("inputs", "off", "SteadyState", 1.0e-9)]
        in_2d_s = results[("inputs", "2D", "SteadyState", 1.0e-9)]

        assert abs(py_off_u["mean_pt"] / py_off_u["exp_as_q"] - 1.0) < 0.01
        assert abs(py_off_s["mean_pt"] / py_off_s["exp_as_q"] - 1.0) < 0.01
        assert py_2d_off["mean_pt"] == 0.0 and py_2d_off["std_pt"] == 0.0

        reproduced = (
            py_2d_u["mean_pt"] == py_off_u["mean_pt"]
            and py_2d_u["std_pt"] == py_off_u["std_pt"]
            and py_2d_s["mean_pt"] == py_off_s["mean_pt"]
            and py_2d_s["std_pt"] == py_off_s["std_pt"]
            and in_2d_u["mean_pt"] == in_off_u["mean_pt"]
            and in_2d_s["mean_pt"] == in_off_s["mean_pt"]
            and py_2d_u["mean_pt"] / py_2d_u["exp_window"] > 1.0e11
            and py_2d_u25["mean_pt"] > 1000.0
            and py_2d_s25["mean_pt"] > 1000.0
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

