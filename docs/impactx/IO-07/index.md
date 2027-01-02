---
title: "IO-07: Particles marked lost in an after_element or final after_period hook are written by the next BeamMonitor or stay in the final beam moments"
hide:
  - toc
---

# IO-07 — Particles marked lost in an `after_element` or final `after_period` hook are written by the next `BeamMonitor` or stay in the final beam moments

| | |
|---|---|
| Code | [ImpactX](../index.md) · Particles and I/O |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Source | [`tracking/particles.cpp#L229-L233`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/tracking/particles.cpp#L229-L233)<br>[`tracking/particles.cpp#L141`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/tracking/particles.cpp#L141)<br>[`tracking/particles.cpp#L184`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/tracking/particles.cpp#L184)<br>[`tracking/common.H#L267-L271`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/tracking/common.H#L267-L271)<br>[`tracking/common.H#L312-L314`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/tracking/common.H#L312-L314)<br>[`tracking/particles.cpp#L239-L262`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/tracking/particles.cpp#L239-L262)<br>[`test_lost_particle_collection.py#L10-L16`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/tests/python/test_lost_particle_collection.py#L10-L16)<br>[`test_lost_particle_collection.py#L145-L152`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/tests/python/test_lost_particle_collection.py#L145-L152) |

Particles marked lost in an `after_element` hook are uncollected when the next `BeamMonitor` runs, and particles marked lost in a final-element `after_element` or final `after_period` hook remain uncollected when tracking ends. Collection runs only before collective kicks and at slice ends, missing hooks invoked after the last slice. Under ImpactX's contract, particles marked lost must leave the beam for every marking path. For 90 protons (1 nC) with 30 marked lost (horizontal position x > 0), `after_element` before a `BeamMonitor` writes all 90 particles (mean x = −7.583×10⁻⁴ m instead of −1.525×10⁻³ m), while final `after_element` and `after_period` hooks leave 60 valid of 90 stored particles, report 1.000 nC instead of 0.6667 nC in final moments, and omit `particles_lost`.

Run `python IO-07.py`.

??? example "Reproducer: IO-07.py"

    [Download IO-07.py](IO-07.py)

    ```python
    """IO-07: Particles marked lost in an `after_element` or final `after_period` hook are written by the next `BeamMonitor` or stay in the final beam moments

    Particles marked lost in an `after_element` hook are uncollected when the next `BeamMonitor` runs, and particles marked lost in a final-element `after_element` or final `after_period` hook remain uncollected when tracking ends. Collection runs only before collective kicks and at slice ends, missing hooks invoked after the last slice. Under ImpactX's contract, particles marked lost must leave the beam for every marking path. For 90 protons (1 nC) with 30 marked lost (horizontal position x > 0), `after_element` before a `BeamMonitor` writes all 90 particles (mean x = −7.583×10⁻⁴ m instead of −1.525×10⁻³ m), while final `after_element` and `after_period` hooks leave 60 valid of 90 stored particles, report 1.000 nC instead of 0.6667 nC in final moments, and omit `particles_lost`.

    The script tracks 90 deterministic 250 MeV protons through `[d1, d2, BeamMonitor, d3]` in fresh child processes, marking the 30 particles with `x > 0` lost in `before_element` (control), `after_element` on `d2`, `after_element` on `d3`, and final `after_period`. It compares the `BeamMonitor` HDF5 population, final valid and total particle counts, `beam_moments()`, `reduced_beam_characteristics_final`, and `particles_lost` HDF5 output against direct moments of the `x ≤ 0` survivor subset.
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

    import h5py
    import numpy as np

    KIN_MEV = 250.0
    Q_C = 1.0e-9
    N_SURV = 60
    N_LOST = 30
    N_TOTAL = N_SURV + N_LOST
    VALID_BIT = np.uint64(1) << np.uint64(63)


    def initial_x():
        """90 deterministic x positions: 60 negative survivors, 30 positive marked lost."""
        return np.concatenate(
            [np.linspace(-3.0e-3, -0.05e-3, N_SURV), np.linspace(0.05e-3, 1.5e-3, N_LOST)]
        )


    def mark_x_positive_lost(pc):
        from impactx import ImpactXParIter

        for lvl in range(pc.finest_level + 1):
            for pti in ImpactXParIter(pc, level=lvl):
                soa = pti.soa().to_xp()
                x = soa.real["position_x"]
                soa.idcpu[x > 0.0] &= ~VALID_BIT


    def child(hook_case):
        import impactx
        from impactx import Config, ImpactX, elements

        config = Config.to_dict()
        if any(config[k] for k in ("have_mpi", "have_gpu", "have_omp")):
            raise RuntimeError("This reproducer requires a serial CPU build")
        if config["precision"] != "DOUBLE" or config["precision_particles"] != "DOUBLE":
            raise RuntimeError("This reproducer requires double precision")
        if not config["have_openpmd"] or not config["openpmd_backends"]["hdf5"]:
            raise RuntimeError("This reproducer requires openPMD with HDF5 support")

        with tempfile.TemporaryDirectory() as td:
            diags_dir = os.path.join(td, "diags")
            sim = ImpactX()
            try:
                sim.tiny_profiler = False
                sim.memory_profiler = False
                sim.verbose = 0
                sim.particle_shape = 2
                sim.space_charge = False
                sim.csr = False
                sim.isr = False
                sim.spin = False
                sim.diagnostics = True
                sim.slice_step_diagnostics = False
                sim.diag_file_prefix = diags_dir
                sim.init_grids()

                ref = sim.beam.ref
                ref.set_species("proton").set_kin_energy_MeV(KIN_MEV)
                x = initial_x()
                zeros = np.zeros(N_TOTAL)
                sim.beam.add_n_particles(
                    x, zeros, zeros, zeros, zeros, zeros, ref.qm_ratio_SI, bunch_charge=Q_C
                )

                sim.lattice.extend(
                    [
                        elements.Drift(name="d1", ds=0.5),
                        elements.Drift(name="d2", ds=0.5),
                        elements.BeamMonitor(name="mon1", backend="h5", encoding="g"),
                        elements.Drift(name="d3", ds=0.5),
                    ]
                )

                if hook_case == "before_d2":

                    def _hook(s):
                        if s.tracking_element.name == "d2":
                            mark_x_positive_lost(s.beam)

                    sim.hook["before_element"] = _hook
                elif hook_case == "after_d2":

                    def _hook(s):
                        if s.tracking_element.name == "d2":
                            mark_x_positive_lost(s.beam)

                    sim.hook["after_element"] = _hook
                elif hook_case == "after_d3":

                    def _hook(s):
                        if s.tracking_element.name == "d3":
                            mark_x_positive_lost(s.beam)

                    sim.hook["after_element"] = _hook
                elif hook_case == "after_period":
                    sim.hook["after_period"] = lambda s: mark_x_positive_lost(s.beam)
                else:
                    raise ValueError(f"Unknown hook_case: {hook_case}")

                sim.track_particles()

                n_valid = int(sim.beam.total_number_of_particles(only_valid=True))
                n_all = int(sim.beam.total_number_of_particles(only_valid=False))
                bm = sim.beam.beam_moments()
                bm_mean_x = float(bm["mean_x"])
                bm_sig_x = float(bm["sig_x"])
                bm_charge = float(bm["charge_C"])
            finally:
                sim.finalize()

            # Read openPMD HDF5 files after sim.finalize() releases file locks
            openpmd_dir = os.path.join(diags_dir, "openPMD")
            mon_path = os.path.join(openpmd_dir, "mon1.h5")
            with h5py.File(mon_path, "r") as hf:
                it = min(hf["data"].keys())
                mx = hf["data"][it]["particles"]["beam"]["position"]["x"][:]
                mon_n = len(mx)
                mon_mean_x = float(np.mean(mx))

            rbc_path = os.path.join(diags_dir, "reduced_beam_characteristics_final.0")
            with open(rbc_path) as fh:
                lines = [ln.strip() for ln in fh if ln.strip()]
            row = dict(zip(lines[0].split(), lines[-1].split()))
            rbc_mean_x = float(row["mean_x"])
            rbc_sig_x = float(row["sigma_x"])
            rbc_charge = float(row["charge_C"])

            lost_files = sorted(f for f in os.listdir(openpmd_dir) if "particles_lost" in f)
            lost_n = 0
            if lost_files:
                with h5py.File(os.path.join(openpmd_dir, lost_files[0]), "r") as hf:
                    it = min(hf["data"].keys())
                    lost_n = len(hf["data"][it]["particles"]["beam"]["position"]["x"][:])

            out = {
                "impactx_file": impactx.__file__,
                "version": impactx.__version__,
                "config": config,
                "mon_n": mon_n,
                "mon_mean_x": mon_mean_x,
                "n_valid": n_valid,
                "n_all": n_all,
                "bm_mean_x": bm_mean_x,
                "bm_sig_x": bm_sig_x,
                "bm_charge": bm_charge,
                "rbc_mean_x": rbc_mean_x,
                "rbc_sig_x": rbc_sig_x,
                "rbc_charge": rbc_charge,
                "lost_present": bool(lost_files),
                "lost_n": lost_n,
            }
            print("RESULT " + json.dumps(out), flush=True)


    def run_case(hook_case):
        proc = subprocess.run(
            [sys.executable, os.path.abspath(__file__), "--child", hook_case],
            check=False,
            capture_output=True,
            text=True,
            timeout=120,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"Child failed ({hook_case}): rc={proc.returncode}\n"
                f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )
        lines = [ln for ln in proc.stdout.splitlines() if ln.startswith("RESULT ")]
        if len(lines) != 1:
            raise RuntimeError(
                f"Missing RESULT line ({hook_case}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )
        return json.loads(lines[0][len("RESULT ") :])


    def main():
        x = initial_x()
        x_surv = x[x <= 0.0]
        exp_surv_mean = float(np.mean(x_surv))
        exp_surv_sig = float(np.std(x_surv))
        exp_surv_q = Q_C * (N_SURV / N_TOTAL)
        exp_full_mean = float(np.mean(x))
        exp_full_sig = float(np.std(x))

        results = {}
        env_printed = False
        for hook_case in ("before_d2", "after_d2", "after_d3", "after_period"):
            res = run_case(hook_case)
            if not env_printed:
                print(
                    f"Python {platform.python_version()} numpy={np.__version__} h5py={h5py.__version__} "
                    f"impactx={res['version']} module={res['impactx_file']} "
                    f"config={json.dumps(res['config'], sort_keys=True)}"
                )
                env_printed = True
            results[hook_case] = res
            exp_mon_n = N_SURV if hook_case in ("before_d2", "after_d2") else N_TOTAL
            print(
                f"{hook_case}: mon1_n={res['mon_n']} (expected={exp_mon_n}) "
                f"mon1_mean_x={res['mon_mean_x']:.6e} "
                f"final_valid/all={res['n_valid']}/{res['n_all']} (expected={N_SURV}/{N_SURV}) "
                f"final_mean_x={res['rbc_mean_x']:.6e} (expected={exp_surv_mean:.6e}) "
                f"final_charge={res['rbc_charge']:.6e} C (expected={exp_surv_q:.6e} C) "
                f"particles_lost={res['lost_n']} (expected={N_LOST}); "
                f"oracle=direct moments of x<=0 survivors (n={N_SURV}, full_mean_x={exp_full_mean:.6e}, "
                f"surv_sig_x={exp_surv_sig:.6e}, full_sig_x={exp_full_sig:.6e})"
            )

        # Control: before_element on d2 collects all 30 lost particles before mon1 and final diagnostics
        ctrl = results["before_d2"]
        assert ctrl["mon_n"] == N_SURV
        assert abs(ctrl["mon_mean_x"] - exp_surv_mean) < 1.0e-15
        assert ctrl["n_valid"] == N_SURV and ctrl["n_all"] == N_SURV
        assert abs(ctrl["bm_mean_x"] - exp_surv_mean) < 1.0e-14
        assert abs(ctrl["rbc_mean_x"] - exp_surv_mean) < 1.0e-14
        assert abs(ctrl["rbc_charge"] - exp_surv_q) / exp_surv_q < 1.0e-12
        assert ctrl["lost_present"] and ctrl["lost_n"] == N_LOST

        # Defect cases
        a2 = results["after_d2"]
        a3 = results["after_d3"]
        ap = results["after_period"]

        reproduced = (
            a2["mon_n"] == N_TOTAL
            and abs(a2["mon_mean_x"] - exp_full_mean) < 1.0e-15
            and a3["n_valid"] == N_SURV
            and a3["n_all"] == N_TOTAL
            and abs(a3["bm_mean_x"] - exp_full_mean) < 1.0e-14
            and abs(a3["rbc_mean_x"] - exp_full_mean) < 1.0e-14
            and abs(a3["rbc_charge"] - Q_C) / Q_C < 1.0e-12
            and not a3["lost_present"]
            and ap["n_valid"] == N_SURV
            and ap["n_all"] == N_TOTAL
            and abs(ap["bm_mean_x"] - exp_full_mean) < 1.0e-14
            and abs(ap["rbc_mean_x"] - exp_full_mean) < 1.0e-14
            and abs(ap["rbc_charge"] - Q_C) / Q_C < 1.0e-12
            and not ap["lost_present"]
        )
        print("DEFECT REPRODUCED" if reproduced else "NOT REPRODUCED")


    if __name__ == "__main__":
        if len(sys.argv) == 3 and sys.argv[1] == "--child":
            child(sys.argv[2])
        else:
            main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |

