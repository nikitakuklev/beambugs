---
title: "COL-12: Gauss2p5D returns NaN for zero or negative space_charge_gauss_long_scale and for a beam flat in t"
hide:
  - toc
---

# COL-12 — `Gauss2p5D` returns NaN for zero or negative `space_charge_gauss_long_scale` and for a beam flat in `t`

| | |
|---|---|
| Code | [ImpactX](../index.md) · Collective effects |
| Priority | P5 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Tags | <span class="bb-tag">extreme-regime</span> [?](../../methodology.md#tags) |
| Source | [`ImpactX.cpp#L533-L545`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/ImpactX.cpp#L533-L545)<br>[`Gauss2p5dPush.cpp#L201-L207`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/Gauss2p5dPush.cpp#L201-L207)<br>[`Gauss2p5dPush.cpp#L241-L246`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/Gauss2p5dPush.cpp#L241-L246)<br>[`Gauss2p5dPush.cpp#L302-L310`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/Gauss2p5dPush.cpp#L302-L310)<br>[`Gauss2p5dPush.cpp#L221-L238`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/Gauss2p5dPush.cpp#L221-L238)<br>[`GatherAndPush.cpp#L84-L88`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/spacecharge/GatherAndPush.cpp#L84-L88)<br>[`InitMeshRefinement.cpp#L103-L106`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/initialization/InitMeshRefinement.cpp#L103-L106)<br>[`python.rst#L133-L143`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L133-L143)<br>[`parameters.rst#L2622-L2634`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/parameters.rst#L2622-L2634) |

With `Gauss2p5D` space charge, tracking returns nonfinite coordinates without error when `space_charge_gauss_long_scale` (L) is zero or negative, or when the beam is flat in longitudinal coordinate t at the kick. The Python setter rejects only L < 0 despite requiring a strictly positive scale; `Gauss2p5dPush` evaluates ln((σx + σy)/(2 L)) (transverse rms sizes σx, σy) without checking L > 0 even with the longitudinal kick disabled, and divides by zero bin width for a flat beam. `2p5D` raises `RuntimeError` for both triggers. For 2000 protons at 100 MeV (1 nC, 0.1 m drift), `Gauss2p5D` corrupts all 2000 t and pt values at L = 0 and inputs-file L = −1 m, and returns 12,000/12,000 NaNs for a cold flat-t beam.

Run `python COL-12.py`.

??? example "Reproducer: COL-12.py"

    [Download COL-12.py](COL-12.py)

    ```python
    """COL-12: `Gauss2p5D` returns NaN for zero or negative `space_charge_gauss_long_scale` and for a beam flat in `t`

    With `Gauss2p5D` space charge, tracking returns nonfinite coordinates without error when `space_charge_gauss_long_scale` (L) is zero or negative, or when the beam is flat in longitudinal coordinate t at the kick. The Python setter rejects only L < 0 despite requiring a strictly positive scale; `Gauss2p5dPush` evaluates ln((σx + σy)/(2 L)) (transverse rms sizes σx, σy) without checking L > 0 even with the longitudinal kick disabled, and divides by zero bin width for a flat beam. `2p5D` raises `RuntimeError` for both triggers. For 2000 protons at 100 MeV (1 nC, 0.1 m drift), `Gauss2p5D` corrupts all 2000 t and pt values at L = 0 and inputs-file L = −1 m, and returns 12,000/12,000 NaNs for a cold flat-t beam.

    The script tracks 2000 deterministic-seed 100 MeV protons through a 0.1 m drift in fresh child processes for both `Gauss2p5D` and `2p5D`. It compares zero scale (with longitudinal kick enabled and disabled), negative scale via Python setter and inputs file, and cold versus warm flat-`t` beams (with Strang and first-order splitting) against finite default-scale controls and `2p5D`'s exception contract.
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
    import platform
    import subprocess
    import sys
    import tempfile

    import numpy as np

    NPART = 2000
    SEED = 20270102
    KIN_MEV = 100.0
    Q_C = 1.0e-9
    DS_M = 0.1
    COLS = (
        "position_x",
        "position_y",
        "position_t",
        "momentum_x",
        "momentum_y",
        "momentum_t",
    )


    def child(sc, case):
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

        own_amrex = case == "neg_scale_inputs"
        if own_amrex:
            amr.initialize([])

        sim = ImpactX()
        try:
            if case == "neg_scale_inputs":
                with tempfile.TemporaryDirectory() as td:
                    inpath = os.path.join(td, "col12.in")
                    with open(inpath, "w") as fh:
                        fh.write("algo.space_charge.gauss_long_scale = -1.0\n")
                    sim.load_inputs_file(inpath)

            sim.tiny_profiler = False
            sim.memory_profiler = False
            sim.verbose = 0
            sim.diagnostics = False
            sim.slice_step_diagnostics = False
            sim.particle_shape = 2
            sim.space_charge = sc
            sim.poisson_solver = "fft"
            sim.n_cell = [16, 16, 16]
            sim.blocking_factor_x = [16]
            sim.blocking_factor_y = [16]
            sim.blocking_factor_z = [16]
            sim.max_level = 0
            sim.dynamic_size = True
            sim.prob_relative = [3.0]
            sim.strang_split = case != "flat_warm_first_order"

            if case == "zero_scale":
                sim.space_charge_gauss_long_scale = 0.0
            elif case == "zero_scale_nolong":
                sim.space_charge_gauss_long_scale = 0.0
                sim.space_charge_apply_longitudinal_kick = False
            elif case == "default_nolong":
                sim.space_charge_apply_longitudinal_kick = False
            elif case == "neg_scale_py":
                try:
                    sim.space_charge_gauss_long_scale = -1.0
                except (RuntimeError, ValueError) as exc:
                    out = {
                        "impactx_file": impactx.__file__,
                        "version": impactx.__version__,
                        "config": config,
                        "err": f"{type(exc).__name__}: {exc}",
                    }
                    print("RESULT " + json.dumps(out), flush=True)
                    return

            sim.init_grids()
            ref = sim.beam.ref
            ref.set_species("proton").set_kin_energy_MeV(KIN_MEV)

            rng = np.random.default_rng(SEED)
            x = rng.normal(0.0, 1.0e-3, NPART)
            y = rng.normal(0.0, 1.0e-3, NPART)
            is_flat = case in ("flat_cold", "flat_warm", "flat_warm_first_order")
            t = np.zeros(NPART) if is_flat else rng.normal(0.0, 1.0e-2, NPART)
            px = np.zeros(NPART)
            py = np.zeros(NPART)
            pt = (
                rng.normal(0.0, 1.0e-3, NPART)
                if case in ("flat_warm", "flat_warm_first_order")
                else np.zeros(NPART)
            )

            err = None
            try:
                sim.beam.add_n_particles(x, y, t, px, py, pt, ref.qm_ratio_SI, bunch_charge=Q_C)
                sim.lattice.append(elements.Drift(ds=DS_M, nslice=1))
                sim.track_particles()
            except (RuntimeError, ValueError) as exc:
                err = f"{type(exc).__name__}: {exc}"

            if err is not None:
                out = {
                    "impactx_file": impactx.__file__,
                    "version": impactx.__version__,
                    "config": config,
                    "err": err,
                }
                print("RESULT " + json.dumps(out), flush=True)
                return

            df = sim.beam.to_df()
            arr = df[list(COLS)].to_numpy()
            nan_by_col = {c: int(np.sum(np.isnan(arr[:, i]))) for i, c in enumerate(COLS)}
            inf_by_col = {c: int(np.sum(np.isinf(arr[:, i]))) for i, c in enumerate(COLS)}
            trans_finite = bool(np.all(np.isfinite(arr[:, [0, 1, 3, 4]])))
            out = {
                "impactx_file": impactx.__file__,
                "version": impactx.__version__,
                "config": config,
                "err": None,
                "nonfin_total": int(np.sum(~np.isfinite(arr))),
                "nan_total": int(np.sum(np.isnan(arr))),
                "inf_total": int(np.sum(np.isinf(arr))),
                "nan_by_col": nan_by_col,
                "inf_by_col": inf_by_col,
                "sum_abs_x": float(np.sum(np.abs(arr[:, 0]))) if trans_finite else None,
                "sum_abs_y": float(np.sum(np.abs(arr[:, 1]))) if trans_finite else None,
                "sum_abs_px": float(np.sum(np.abs(arr[:, 3]))) if trans_finite else None,
                "sum_abs_py": float(np.sum(np.abs(arr[:, 4]))) if trans_finite else None,
                "rms_pt": float(np.std(arr[:, 5])) if np.all(np.isfinite(arr[:, 5])) else None,
            }
            print("RESULT " + json.dumps(out), flush=True)
        finally:
            sim.finalize()
            if own_amrex:
                amr.finalize()


    def run_case(sc, case):
        proc = subprocess.run(
            [sys.executable, os.path.abspath(__file__), "--child", sc, case],
            check=False,
            capture_output=True,
            text=True,
            timeout=120,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"Child failed ({sc}, {case}): rc={proc.returncode}\n"
                f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )
        lines = [ln for ln in proc.stdout.splitlines() if ln.startswith("RESULT ")]
        if len(lines) != 1:
            raise RuntimeError(
                f"Missing RESULT line ({sc}, {case}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )
        return json.loads(lines[0][len("RESULT ") :])


    def main():
        cases = [
            ("Gauss2p5D", "default"),
            ("Gauss2p5D", "default_nolong"),
            ("Gauss2p5D", "zero_scale"),
            ("Gauss2p5D", "zero_scale_nolong"),
            ("Gauss2p5D", "neg_scale_py"),
            ("Gauss2p5D", "neg_scale_inputs"),
            ("Gauss2p5D", "flat_cold"),
            ("Gauss2p5D", "flat_warm"),
            ("Gauss2p5D", "flat_warm_first_order"),
            ("2p5D", "default"),
            ("2p5D", "zero_scale"),
            ("2p5D", "neg_scale_inputs"),
            ("2p5D", "flat_cold"),
        ]

        results = {}
        env_printed = False
        for sc, case in cases:
            res = run_case(sc, case)
            if not env_printed:
                print(
                    f"Python {platform.python_version()} numpy={np.__version__} "
                    f"impactx={res['version']} module={res['impactx_file']} "
                    f"config={json.dumps(res['config'], sort_keys=True)}"
                )
                env_printed = True
            results[(sc, case)] = res
            tag = f"{sc} {case}"
            if res["err"] is not None:
                print(
                    f"{tag}: error={res['err']!r}; "
                    f"expected=RuntimeError on degenerate input (2p5D contract)"
                )
            else:
                print(
                    f"{tag}: nonfinite={res['nonfin_total']}/{6 * NPART} "
                    f"(nan={res['nan_total']}, inf={res['inf_total']}) "
                    f"t_nan={res['nan_by_col']['position_t']} t_inf={res['inf_by_col']['position_t']} "
                    f"pt_nan={res['nan_by_col']['momentum_t']} pt_inf={res['inf_by_col']['momentum_t']} "
                    f"sum|px|={res['sum_abs_px']}; "
                    f"expected=RuntimeError on degenerate input or finite control"
                )

        g_def = results[("Gauss2p5D", "default")]
        g_nol = results[("Gauss2p5D", "default_nolong")]
        g_z = results[("Gauss2p5D", "zero_scale")]
        g_znl = results[("Gauss2p5D", "zero_scale_nolong")]
        g_npy = results[("Gauss2p5D", "neg_scale_py")]
        g_nin = results[("Gauss2p5D", "neg_scale_inputs")]
        g_fc = results[("Gauss2p5D", "flat_cold")]
        g_fw = results[("Gauss2p5D", "flat_warm")]
        g_fw1 = results[("Gauss2p5D", "flat_warm_first_order")]

        p_def = results[("2p5D", "default")]
        p_z = results[("2p5D", "zero_scale")]
        p_nin = results[("2p5D", "neg_scale_inputs")]
        p_fc = results[("2p5D", "flat_cold")]

        # Finite controls and 2p5D exception contract
        assert g_def["err"] is None and g_def["nonfin_total"] == 0
        assert g_nol["err"] is None and g_nol["nonfin_total"] == 0 and g_nol["rms_pt"] == 0.0
        assert g_fw["err"] is None and g_fw["nonfin_total"] == 0
        assert p_def["err"] is None and p_def["nonfin_total"] == 0
        assert g_npy["err"] is not None and "strictly positive" in g_npy["err"]
        assert p_z["err"] is not None and "strictly positive" in p_z["err"]
        assert p_nin["err"] is not None and "strictly positive" in p_nin["err"]
        assert p_fc["err"] is not None and "Flat beam detected" in p_fc["err"]

        # Transverse invariance oracle: long_scale affects only longitudinal coordinates
        assert g_z["sum_abs_px"] == g_def["sum_abs_px"] and g_z["sum_abs_py"] == g_def["sum_abs_py"]
        assert g_znl["sum_abs_px"] == g_def["sum_abs_px"] and g_znl["sum_abs_py"] == g_def["sum_abs_py"]
        assert g_nin["sum_abs_px"] == g_def["sum_abs_px"] and g_nin["sum_abs_py"] == g_def["sum_abs_py"]

        reproduced = (
            g_z["err"] is None
            and g_z["nonfin_total"] == 2 * NPART
            and g_znl["err"] is None
            and g_znl["nan_total"] == 2 * NPART
            and g_nin["err"] is None
            and g_nin["nan_total"] == 2 * NPART
            and g_fc["err"] is None
            and g_fc["nan_total"] == 6 * NPART
            and g_fw1["err"] is None
            and g_fw1["nan_total"] == 6 * NPART
        )
        print("DEFECT REPRODUCED" if reproduced else "NOT REPRODUCED")


    if __name__ == "__main__":
        if len(sys.argv) == 4 and sys.argv[1] == "--child":
            child(sys.argv[2], sys.argv[3])
        else:
            main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |

