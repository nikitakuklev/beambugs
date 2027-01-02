---
title: "API-36: Simulations sharing an AMReX session inherit the previous simulation's inputs"
hide:
  - toc
---

# API-36 — Simulations sharing an AMReX session inherit the previous simulation's inputs

| | |
|---|---|
| Code | [ImpactX](../index.md) · Python API |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Tags | <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Discussed in | [[gh:https://github.com/BLAST-ImpactX/impactx/pull/1625]] |
| Source | [`src/ImpactX.cpp#L122-L135`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/ImpactX.cpp#L122-L135)<br>[`src/ImpactX.cpp#L250-L256`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/ImpactX.cpp#L250-L256)<br>[`src/initialization/InitAMReX.cpp#L60-L67`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/initialization/InitAMReX.cpp#L60-L67)<br>[`docs/source/usage/python.rst#L394-L401`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L394-L401)<br>[`docs/source/install/upgrade.rst#L61-L88`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/install/upgrade.rst#L61-L88)<br>[`tests/python/test_amrex_ownership.py#L53-L66`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/tests/python/test_amrex_ownership.py#L53-L66) |

When two ImpactX simulations share one AMReX session, the second silently inherits `ParmParse` settings left by the first, including `space_charge` and `periods`. This happens when the caller initializes AMReX directly, when an earlier ImpactX-owned simulation remains unfinalized, or when a failed `init_grids()` leaves AMReX running after `finalize()`. Under default settings, a 1.000 m free drift keeps a 10.00 MeV electron beam at its ballistic horizontal RMS width σₓ = 96.40 μm and path length s = 1.000 m. After a 3D space-charge run, an unset second simulation activates 3D space charge and expands σₓ to 4.272 mm (44.31×); after `periods = 3`, s reaches 3.000 m. Setting every option explicitly or restarting AMReX avoids the leak.

Run `python API-36.py`.

??? example "Reproducer: API-36.py"

    [Download API-36.py](API-36.py)

    ```python
    """API-36: Simulations sharing an AMReX session inherit the previous simulation's inputs

    When two ImpactX simulations share one AMReX session, the second silently inherits `ParmParse`
    settings left by the first, including `space_charge` and `periods`. This happens when the caller
    initializes AMReX directly, when an earlier ImpactX-owned simulation remains unfinalized, or when
    a failed `init_grids()` leaves AMReX running after `finalize()`. Under default settings, a 1.000 m
    free drift keeps a 10.00 MeV electron beam at its ballistic horizontal RMS width σₓ = 96.40 μm and
    path length s = 1.000 m. After a 3D space-charge run, an unset second simulation activates 3D space
    charge and expands σₓ to 4.272 mm (44.31×); after `periods = 3`, s reaches 3.000 m. Setting every
    option explicitly or restarting AMReX avoids the leak.

    The script runs seven cases in separate child processes, each tracking deterministic 10 MeV
    electrons through a 1.0 m drift: caller-owned AMReX leaking `space_charge = "3D"` and
    `periods = 3`, ImpactX-owned AMReX with an unfinalized earlier simulation, and an ImpactX-owned
    simulation whose `init_grids()` raises before `finalize()`. It compares final σₓ, momentum change
    and path length against exact free-drift transport, with controls that explicitly set
    `space_charge = False`, restart AMReX between simulations, or finalize the sole ImpactX-owned
    simulation first.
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

    import json
    import subprocess
    import sys
    import tempfile

    import numpy as np

    DRIFT_L = 1.0  # m
    KIN_ENERGY_MEV = 10.0  # MeV
    BUNCH_CHARGE_C = 1.0e-9  # C
    NSLICE = 4
    AMREX_ARGS = ["amrex.throw_exception=1", "tiny_profiler.enabled=0"]


    def deterministic_beam():
        """Fixed 160-particle spherical grid with small linear momentum spread; no RNG."""
        grid = np.linspace(-1.0, 1.0, 8)
        gx, gy, gz = np.meshgrid(grid, grid, grid, indexing="ij")
        mask = gx**2 + gy**2 + gz**2 <= 1.0
        sig_x, sig_t = 1.0e-4, 1.0e-3
        x0 = (gx[mask] * sig_x * np.sqrt(5.0)).astype(np.float64)
        y0 = (gy[mask] * sig_x * np.sqrt(5.0)).astype(np.float64)
        t0 = (gz[mask] * sig_t * np.sqrt(5.0)).astype(np.float64)
        n = len(x0)
        px0 = np.linspace(-1.0e-6, 1.0e-6, n, dtype=np.float64)
        py0 = np.linspace(1.0e-6, -1.0e-6, n, dtype=np.float64)
        pt0 = np.zeros(n, dtype=np.float64)
        return x0, y0, t0, px0, py0, pt0


    def silence(sim):
        sim.verbose = 0
        sim.tiny_profiler = False
        sim.memory_profiler = False
        sim.diagnostics = False
        sim.slice_step_diagnostics = False


    def track_beam(sim, x0, y0, t0, px0, py0, pt0):
        from impactx import elements

        ref = sim.beam.ref
        ref.set_species("electron").set_kin_energy_MeV(KIN_ENERGY_MEV)
        sim.beam.add_n_particles(
            x=x0,
            y=y0,
            t=t0,
            px=px0,
            py=py0,
            pt=pt0,
            qm=ref.qm_ratio_SI,
            bunch_charge=BUNCH_CHARGE_C,
        )
        sim.lattice.append(elements.Drift(ds=DRIFT_L, nslice=NSLICE))
        sim.track_particles()
        df = sim.beam.to_df(local=True).reset_index(drop=True).sort_values("idcpu")
        xf = df["position_x"].to_numpy()
        pxf = df["momentum_x"].to_numpy()
        # Exact free-drift oracle from initial coordinates: x_f = x_0 + L * px_0, px_f = px_0
        sig_x_obs = float(np.std(xf))
        sig_x_free = float(np.std(x0 + DRIFT_L * px0))
        max_dpx = float(np.max(np.abs(pxf - px0)))
        return sig_x_obs, sig_x_free, max_dpx, float(sim.beam.ref.s)


    def track_ref(sim):
        from impactx import elements

        ref = sim.beam.ref
        ref.set_species("electron").set_kin_energy_MeV(KIN_ENERGY_MEV)
        sim.lattice.append(elements.Drift(ds=DRIFT_L))
        sim.track_reference(ref)
        return float(ref.s)


    def read_space_charge(sim):
        try:
            return repr(sim.space_charge)
        except RuntimeError:
            return "<unset>"


    def run_case(case):
        import amrex.space3d as amr
        from impactx import ImpactX

        x0, y0, t0, px0, py0, pt0 = deterministic_beam()
        result = {"case": case}

        if case in (
            "caller-owned-space-charge",
            "control-explicit-space-charge-false",
            "control-restart-amrex",
        ):
            amr.initialize(AMREX_ARGS)
            try:
                s1 = ImpactX()
                silence(s1)
                s1.space_charge = "3D"
                s1.poisson_solver = "fft"
                s1.particle_shape = 2
                s1.n_cell = [16, 16, 16]
                s1.prob_relative = [1.1]
                s1.init_grids()
                track_beam(s1, x0, y0, t0, px0, py0, pt0)
                s1.finalize()
                result["amrex_alive_after_s1"] = amr.initialized()

                if case == "control-restart-amrex":
                    amr.finalize()
                    amr.initialize(AMREX_ARGS)

                s2 = ImpactX()
                result["s2_sc_before_init"] = read_space_charge(s2)
                silence(s2)
                if case == "control-explicit-space-charge-false":
                    s2.space_charge = False
                s2.init_grids()
                sig_x, sig_x_free, max_dpx, s_val = track_beam(s2, x0, y0, t0, px0, py0, pt0)
                s2.finalize()
                result.update(
                    sig_x_obs=sig_x,
                    sig_x_free=sig_x_free,
                    ratio=sig_x / sig_x_free,
                    max_dpx=max_dpx,
                    s=s_val,
                )
            finally:
                if amr.initialized():
                    amr.finalize()

        elif case == "caller-owned-periods":
            amr.initialize(AMREX_ARGS)
            try:
                s1 = ImpactX()
                silence(s1)
                s1.space_charge = False
                s1.periods = 3
                s1.init_grids()
                track_ref(s1)
                s1.finalize()
                result["amrex_alive_after_s1"] = amr.initialized()

                s2 = ImpactX()
                silence(s2)
                s2.space_charge = False
                s2.init_grids()
                result["s2_periods"] = int(s2.periods)
                result["s"] = track_ref(s2)
                s2.finalize()
            finally:
                if amr.initialized():
                    amr.finalize()

        elif case == "impactx-owned-unfinalized":
            s0 = ImpactX()
            silence(s0)
            s0.space_charge = False
            s0.init_grids()
            try:
                s1 = ImpactX()
                silence(s1)
                s1.space_charge = False
                s1.periods = 3
                s1.init_grids()
                track_ref(s1)
                s1.finalize()
                result["amrex_alive_after_s1"] = amr.initialized()

                s2 = ImpactX()
                silence(s2)
                s2.space_charge = False
                s2.init_grids()
                result["s2_periods"] = int(s2.periods)
                result["s"] = track_ref(s2)
                s2.finalize()
            finally:
                s0.finalize()
                result["amrex_alive_at_end"] = amr.initialized()

        elif case == "failed-init-grids":
            s1 = ImpactX()
            silence(s1)
            s1.periods = 3
            s1.space_charge = "3D"
            s1.n_cell = [8, 8, 8]
            # Omit particle_shape so init_grids() initializes AMReX and then raises.
            init_err = None
            try:
                s1.init_grids()
            except RuntimeError as exc:
                init_err = str(exc)
            if init_err is None:
                raise RuntimeError("expected s1.init_grids() to raise without particle_shape")
            s1.finalize()
            result["init_error"] = init_err
            result["amrex_alive_after_s1"] = amr.initialized()

            s2 = ImpactX()
            silence(s2)
            s2.space_charge = False
            s2.init_grids()
            result["s2_periods"] = int(s2.periods)
            result["s"] = track_ref(s2)
            s2.finalize()
            result["amrex_alive_at_end"] = amr.initialized()

        elif case == "control-impactx-owned-finalized":
            s1 = ImpactX()
            silence(s1)
            s1.space_charge = False
            s1.periods = 3
            s1.init_grids()
            track_ref(s1)
            s1.finalize()
            result["amrex_alive_after_s1"] = amr.initialized()

            s2 = ImpactX()
            silence(s2)
            s2.space_charge = False
            s2.init_grids()
            result["s"] = track_ref(s2)
            s2.finalize()
            result["amrex_alive_at_end"] = amr.initialized()

        else:
            raise ValueError(f"unknown case {case!r}")

        print("\nRESULT " + json.dumps(result), flush=True)


    def run_child(case, tmpdir):
        proc = subprocess.run(
            [sys.executable, os.path.abspath(__file__), "--child", case],
            cwd=tmpdir,
            capture_output=True,
            text=True,
            timeout=120,
            check=False,
        )
        records = [
            ln.removeprefix("RESULT ")
            for ln in proc.stdout.splitlines()
            if ln.startswith("RESULT ")
        ]
        if proc.returncode != 0 or len(records) != 1:
            raise RuntimeError(
                f"{case} failed (exit {proc.returncode})\n{proc.stdout[-2000:]}\n{proc.stderr[-2000:]}"
            )
        return json.loads(records[0])


    def main():
        import amrex.space3d as amr
        import impactx

        print(
            f"Python {sys.version.split()[0]} ImpactX={impactx.__version__} "
            f"pyAMReX={amr.__version__} NumPy={np.__version__}"
        )
        print(
            f"Oracle: free drift L = {DRIFT_L:.3f} m, 1 period -> s = {DRIFT_L:.3f} m, "
            "sigma_x = std(x_0 + L*px_0), max|px_f - px_0| = 0"
        )

        defect_cases = (
            "caller-owned-space-charge",
            "caller-owned-periods",
            "impactx-owned-unfinalized",
            "failed-init-grids",
        )
        controls = (
            "control-explicit-space-charge-false",
            "control-restart-amrex",
            "control-impactx-owned-finalized",
        )

        leaks = 0
        with tempfile.TemporaryDirectory() as tmp:
            for case in (*defect_cases, *controls):
                r = run_child(case, tmp)
                if "sig_x_obs" in r:
                    is_ctrl = case in controls
                    label = f"{case} (control)" if is_ctrl else case
                    print(
                        f"{label}: amrex_alive_after_s1={r['amrex_alive_after_s1']} "
                        f"s2_sc_before_init={r['s2_sc_before_init']} "
                        f"observed sigma_x={r['sig_x_obs']:.6e} m (ratio={r['ratio']:.4f}, "
                        f"max|dpx|={r['max_dpx']:.3e}); "
                        f"expected sigma_x={r['sig_x_free']:.6e} m (ratio=1.0000, max|dpx|=0)"
                    )
                    if is_ctrl:
                        if abs(r["ratio"] - 1.0) > 1e-12 or r["max_dpx"] > 1e-15:
                            raise RuntimeError(f"control {case} deviated from free drift: {r}")
                    elif abs(r["ratio"] - 1.0) > 1e-3 or r["max_dpx"] > 1e-6:
                        leaks += 1
                else:
                    is_ctrl = case in controls
                    label = f"{case} (control)" if is_ctrl else case
                    extra = f" init_error={r['init_error']!r}" if "init_error" in r else ""
                    print(
                        f"{label}: amrex_alive_after_s1={r['amrex_alive_after_s1']}{extra} "
                        f"observed s={r['s']:.6f} m; expected s={DRIFT_L:.6f} m (default periods=1)"
                    )
                    if is_ctrl:
                        if abs(r["s"] - DRIFT_L) > 1e-14 or r["amrex_alive_after_s1"]:
                            raise RuntimeError(f"control {case} failed: {r}")
                    elif abs(r["s"] - DRIFT_L) > 1e-6:
                        leaks += 1

        print(f"cases inheriting previous simulation inputs: {leaks} of {len(defect_cases)}; expected 0")
        print("DEFECT REPRODUCED" if leaks else "NOT REPRODUCED")


    if __name__ == "__main__":
        if sys.argv[1:2] == ["--child"]:
            run_case(sys.argv[2])
        else:
            main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |

