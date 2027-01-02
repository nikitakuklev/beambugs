---
title: "API-38: Dashboard import silently switches 2p5D, Gauss3D and Gauss2p5D space charge off"
hide:
  - toc
---

# API-38 — Dashboard import silently switches `2p5D`, `Gauss3D` and `Gauss2p5D` space charge off

| | |
|---|---|
| Code | [ImpactX](../index.md) · Python API |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`ui_populator.py#L110-L116`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/dashboard/Toolbar/file_imports/ui_populator.py#L110-L116)<br>[`Input/simulation_parameters/ui.py#L35-L49`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/dashboard/Input/simulation_parameters/ui.py#L35-L49)<br>[`Input/defaults.py#L20-L39`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/dashboard/Input/defaults.py#L20-L39)<br>[`docs/source/usage/dashboard.rst#L73-L76`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/dashboard.rst#L73-L76)<br>[`parser.py#L24-L29`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/dashboard/Toolbar/file_imports/python/parser.py#L24-L29) |

Importing a script with `2p5D`, `Gauss3D` or `Gauss2p5D` space charge into the ImpactX dashboard resets `space_charge` to `"false"` with no error and Run enabled, because the tracking-mode listener replaces any model outside `["false", "2D", "3D"]`. Exports then omit `sim.space_charge` and track without space charge. In the shipped 100.0 MeV electron FODO examples, final horizontal RMS width σₓ falls to 74.76 μm from 90.64 μm (`2p5D`), 91.22 μm (`Gauss3D`) and 91.28 μm (`Gauss2p5D`), matching a 3D Gaussian RMS envelope ODE at zero charge (74.75 μm; 90.27 μm with charge). In the 100.0 MeV proton `Gauss2p5D` kick example, final RMS momentum spread σ(pₓ) falls from 0.3648 (analytic 0.3660) to 0; listed models such as `3D` import intact.

Run `python API-38.py`.

??? example "Reproducer: API-38.py"

    [Download API-38.py](API-38.py)

    ```python
    """API-38: Dashboard import silently switches `2p5D`, `Gauss3D` and `Gauss2p5D` space charge off

    Importing a script with `2p5D`, `Gauss3D` or `Gauss2p5D` space charge into the ImpactX dashboard
    resets `space_charge` to `"false"` with no error and Run enabled, because the tracking-mode
    listener replaces any model outside `["false", "2D", "3D"]`. Exports then omit `sim.space_charge`
    and track without space charge. In the shipped 100.0 MeV electron FODO examples, final horizontal
    RMS width σₓ falls to 74.76 μm from 90.64 μm (`2p5D`), 91.22 μm (`Gauss3D`) and 91.28 μm
    (`Gauss2p5D`), matching a 3D Gaussian RMS envelope ODE at zero charge (74.75 μm; 90.27 μm with
    charge). In the 100.0 MeV proton `Gauss2p5D` kick example, final RMS momentum spread σ(pₓ) falls
    from 0.3648 (analytic 0.3660) to 0; listed models such as `3D` import intact.

    The script loads the installed dashboard modules behind a minimal state, controller and widget
    stand-in, imports all nine shipped `2p5D`, `Gauss3D` and `Gauss2p5D` examples plus the bundled
    `3D` expanding-beam menu control, and runs four affected scripts and the `3D` control alongside
    their dashboard exports in fresh child processes. Independent oracles — a SciPy DOP853 3D Gaussian
    RMS envelope ODE for the FODO lattice, a closed-form integral for the round-Gaussian `Gauss2p5D`
    transverse kick, and a uniform-sphere Coulomb-explosion ODE for the `3D` control — verify both the
    original space-charge physics and the space-charge-free exports.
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

    import copy
    import importlib
    import json
    import math
    import subprocess
    import sys
    import tempfile
    import types
    from collections import defaultdict
    from pathlib import Path

    import amrex.space3d as amr
    import impactx
    import numpy as np
    from scipy.integrate import solve_ivp
    from scipy.special import elliprd

    AFFECTED_EXAMPLES = (
        ("fodo_space_charge/run_fodo_2p5D_sc.py", "2p5D"),
        ("fodo_space_charge/run_fodo_2p5D_KV_sc.py", "2p5D"),
        ("fodo_space_charge/run_fodo_Gauss3D_sc.py", "Gauss3D"),
        ("fodo_space_charge/run_fodo_Gauss2p5D_sc.py", "Gauss2p5D"),
        ("space_charge_gaussian_kick/run_sc_kick_Gauss2p5D.py", "Gauss2p5D"),
        ("space_charge_gaussian_kick/run_sc_kick_Gauss2p5D_long_kick_off.py", "Gauss2p5D"),
        ("space_charge_gaussian_kick/run_sc_kick_Gauss2p5D_protons.py", "Gauss2p5D"),
        ("space_charge_gaussian_kick/run_sc_kick_PIC2p5D.py", "2p5D"),
        ("space_charge_gaussian_kick/run_sc_kick_PIC2p5D_protons.py", "2p5D"),
    )
    CONTROL_3D = ("expanding_beam/run_expanding_fft.py", "3D")

    Q_E = 1.602176634e-19
    EPS0 = 8.8541878128e-12
    C_LIGHT = 299792458.0
    M_E_MEV = 0.51099895000
    M_P_MEV = 938.27208816


    class State:
        def __init__(self):
            object.__setattr__(self, "_data", {})
            object.__setattr__(self, "_pending", set())
            object.__setattr__(self, "_handlers", defaultdict(list))
            object.__setattr__(self, "modified_keys", set())

        def has(self, key):
            return key in self._data

        def __getitem__(self, key):
            return self._data[key]

        def __setitem__(self, key, value):
            setattr(self, key, value)

        def __getattr__(self, key):
            try:
                return self._data[key]
            except KeyError as exc:
                raise AttributeError(key) from exc

        def __setattr__(self, key, value):
            if key == "modified_keys":
                object.__setattr__(self, key, value)
                return
            if key not in self._data or self._data[key] != value:
                self._pending.add(key)
            self._data[key] = value

        def update(self, values):
            for key, value in copy.deepcopy(values).items():
                setattr(self, key, value)

        def dirty(self, *keys):
            for key in keys:
                self._pending.add(key)

        def change(self, *keys):
            def register(func):
                for key in keys:
                    self._handlers[key].append(func)
                return func

            return register

        def flush(self):
            for _ in range(50):
                if not self._pending:
                    return
                batch = set(self._pending)
                self._pending.clear()
                self.modified_keys = batch
                seen = set()
                for key in sorted(batch):
                    for func in self._handlers[key]:
                        if id(func) in seen:
                            continue
                        seen.add(id(func))
                        func(**self._data)
            raise RuntimeError("dashboard state flush did not converge")


    class Controller:
        def add(self, key):
            def register(func):
                setattr(self, key, func)
                return func

            return register

        def trigger(self, key):
            return self.add(key)


    class WidgetFactory:
        def __init__(self, state):
            self._state = state

        def _register_bindings(self, kwargs):
            for val in kwargs.values():
                if isinstance(val, tuple) and len(val) == 2 and isinstance(val[0], str):
                    name, default = val
                    if name.isidentifier() and not self._state.has(name):
                        self._state._data[name] = copy.deepcopy(default)

        def __getattr__(self, _name):
            def make(*_args, **kwargs):
                self._register_bindings(kwargs)
                return self

            return make

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False


    def boot_dashboard():
        state = State()
        ctrl = Controller()
        widgets = WidgetFactory(state)

        dash_dir = Path(impactx.__file__).parent / "dashboard"
        pkg = types.ModuleType("impactx.dashboard")
        pkg.__path__ = [str(dash_dir)]
        pkg.__dict__.update(state=state, ctrl=ctrl, html=widgets, vuetify=widgets)
        sys.modules["impactx.dashboard"] = pkg

        # Load Toolbar before Input to match dashboard/__init__.py without importing Analyze/plotly.
        importlib.import_module("impactx.dashboard.Toolbar.file_imports.ui_populator")
        defaults = importlib.import_module("impactx.dashboard.Input.defaults")
        state.update(defaults.DashboardDefaults.DEFAULT_VALUES)

        importlib.import_module("impactx.dashboard.Input.shared")
        sim_ui = importlib.import_module("impactx.dashboard.Input.simulation_parameters.ui")
        csr_ui = importlib.import_module("impactx.dashboard.Input.csr.ui")
        isr_ui = importlib.import_module("impactx.dashboard.Input.isr.ui")
        dist_ui = importlib.import_module("impactx.dashboard.Input.distribution.ui")
        sc_ui = importlib.import_module("impactx.dashboard.Input.space_charge.ui")
        lat_ui = importlib.import_module("impactx.dashboard.Input.lattice.ui")
        toolbar_in = importlib.import_module("impactx.dashboard.Toolbar.input")
        loader = importlib.import_module(
            "impactx.dashboard.Toolbar.examples_loader.loader"
        ).DashboardExamplesLoader
        run_sim = importlib.import_module("impactx.dashboard.Run.simulation")

        for card_cls in (
            sim_ui.SimulationParameters,
            csr_ui.CSRConfiguration,
            isr_ui.ISRConfiguration,
            dist_ui.DistributionConfiguration,
            sc_ui.SpaceChargeConfiguration,
            lat_ui.LatticeConfiguration,
        ):
            card_cls().card_content()
        toolbar_in.InputToolbar.select_impactx_example()
        toolbar_in.InputToolbar.import_button()
        state.flush()
        return state, ctrl, loader, run_sim


    def run_script_child():
        """Execute an ImpactX Python script read from stdin and report initial/final beam moments."""
        source = sys.stdin.read()
        lines = source.splitlines()
        init_line = next(i for i, ln in enumerate(lines, 1) if "sim.init_grids()" in ln)
        track_line = next(i for i, ln in enumerate(lines, 1) if "sim.track_particles()" in ln)
        fin_line = next(i for i, ln in enumerate(lines, 1) if "sim.finalize()" in ln)

        result: dict[str, object] = {}

        def trace(frame, event, _arg):
            if frame.f_code.co_filename == "<impactx-script>" and event == "line":
                sim = frame.f_locals.get("sim")
                if sim is not None:
                    if frame.f_lineno == init_line:
                        sim.verbose = 0
                        sim.tiny_profiler = False
                        sim.memory_profiler = False
                        sim.diagnostics = False
                        sim.slice_step_diagnostics = False
                    elif frame.f_lineno == track_line:
                        df0 = sim.beam.to_df(local=True)
                        x0 = df0["position_x"].to_numpy()
                        px0 = df0["momentum_x"].to_numpy()
                        y0 = df0["position_y"].to_numpy()
                        py0 = df0["momentum_y"].to_numpy()
                        t0 = df0["position_t"].to_numpy()
                        pt0 = df0["momentum_t"].to_numpy()
                        result["init"] = {
                            "sx": float(np.std(x0)),
                            "spx": float(np.std(px0)),
                            "xpx": float(np.mean((x0 - np.mean(x0)) * (px0 - np.mean(px0)))),
                            "sy": float(np.std(y0)),
                            "spy": float(np.std(py0)),
                            "ypy": float(np.mean((y0 - np.mean(y0)) * (py0 - np.mean(py0)))),
                            "st": float(np.std(t0)),
                            "spt": float(np.std(pt0)),
                        }
                    elif frame.f_lineno == fin_line:
                        df = sim.beam.to_df(local=True)
                        result["final"] = {
                            "sx": float(np.std(df["position_x"].to_numpy())),
                            "sy": float(np.std(df["position_y"].to_numpy())),
                            "spx": float(np.std(df["momentum_x"].to_numpy())),
                            "s": float(sim.beam.ref.s),
                            "npart": len(df),
                        }
            return trace

        namespace: dict[str, object] = {"__name__": "__main__"}
        sys.settrace(trace)
        try:
            exec(compile(source, "<impactx-script>", "exec"), namespace)  # noqa: S102 -- upstream script/export
        finally:
            sys.settrace(None)
        print("\nRESULT " + json.dumps(result), flush=True)


    def execute_script(source: str, workdir: str) -> dict:
        proc = subprocess.run(
            [sys.executable, os.path.abspath(__file__), "--run-script"],
            input=source,
            cwd=workdir,
            capture_output=True,
            text=True,
            timeout=240,
            check=False,
        )
        records = [
            ln.removeprefix("RESULT ")
            for ln in proc.stdout.splitlines()
            if ln.startswith("RESULT ")
        ]
        if proc.returncode != 0 or len(records) != 1:
            raise RuntimeError(
                f"child failed (exit {proc.returncode})\n{proc.stdout[-2000:]}\n{proc.stderr[-2000:]}"
            )
        return json.loads(records[0])


    def fodo_gaussian_rms_ode(init_moments: dict, charge_c: float) -> float:
        """3D Gaussian RMS envelope ODE through the 100 MeV electron FODO lattice.

        For a 3D Gaussian bunch with rest-frame semi-axes (sx, sy, sz_r = gamma*beta*st),
        the exact virial integral <x E_x_rest> = (Q / (4*pi*eps0)) * (sx^2 / (6*sqrt(pi)))
        * R_D(sy^2, sz_r^2, sx^2), where R_D is Carlson's elliptic integral.
        """
        gamma = 1.0 + 100.0 / M_E_MEV
        beta = math.sqrt(1.0 - 1.0 / gamma**2)
        m_kg = M_E_MEV * 1e6 * Q_E / C_LIGHT**2
        r_e = Q_E**2 / (4.0 * math.pi * EPS0 * m_kg * C_LIGHT**2)
        n_elec = charge_c / Q_E

        sx0, spx0, xpx0 = init_moments["sx"], init_moments["spx"], init_moments["xpx"]
        sy0, spy0, ypy0 = init_moments["sy"], init_moments["spy"], init_moments["ypy"]
        st0, spt0 = init_moments["st"], init_moments["spt"]
        ex = math.sqrt(max(sx0**2 * spx0**2 - xpx0**2, 0.0))
        ey = math.sqrt(max(sy0**2 * spy0**2 - ypy0**2, 0.0))
        et = st0 * spt0
        y = np.array([sx0, xpx0 / sx0, sy0, ypy0 / sy0, st0, 0.0], dtype=float)
        pref = (r_e * n_elec) / (beta**2 * gamma**2 * 6.0 * math.sqrt(math.pi))
        segments = ((0.25, 0.0), (1.0, 1.0), (0.5, 0.0), (1.0, -1.0), (0.25, 0.0))

        for ds, k_val in segments:
            def rhs(_s, v, k=k_val):
                sx, sxp, sy, syp, st, stp = v
                sz_r = gamma * beta * st
                if charge_c > 0.0:
                    fx = pref * sx * elliprd(sy**2, sz_r**2, sx**2)
                    fy = pref * sy * elliprd(sx**2, sz_r**2, sy**2)
                    ft = pref * (st / (beta**2 * gamma)) * elliprd(sx**2, sy**2, sz_r**2)
                else:
                    fx = fy = ft = 0.0
                return [
                    sxp,
                    -k * sx + ex**2 / sx**3 + fx,
                    syp,
                    k * sy + ey**2 / sy**3 + fy,
                    stp,
                    (et / (beta**2 * gamma**2)) ** 2 / st**3 + ft,
                ]

            sol = solve_ivp(rhs, (0.0, ds), y, method="DOP853", rtol=1e-12, atol=1e-15)
            if not sol.success:
                raise RuntimeError(sol.message)
            y = sol.y[:, -1]
        return float(y[0])


    def gauss2p5d_kick_analytic_spx() -> float:
        """Closed-form RMS transverse momentum kick of a cold round 3D Gaussian bunch.

        For E_r(r, z) = (lambda(z)/(2*pi*eps0*r)) * (1 - exp(-r^2/(2*sig_r^2))) with
        lambda(z) = Q/(sqrt(2*pi)*sig_z) * exp(-z^2/(2*sig_z^2)) and sig_z = beta*sig_t,
        Frullani's integral yields <x^2/r^4 * (1 - exp(-u))^2> = ln(4/3) / (4*sig_r^2)
        and <lambda^2> = Q^2 / (2*pi*sqrt(3)*sig_z^2), so
        sigma_px = (r_p * N * L / (beta^2 * gamma^3 * sig_r * sig_z)) * sqrt(ln(4/3)/(2*pi*sqrt(3))).
        """
        gamma = 1.0 + 100.0 / M_P_MEV
        beta = math.sqrt(1.0 - 1.0 / gamma**2)
        m_kg = M_P_MEV * 1e6 * Q_E / C_LIGHT**2
        r_p = Q_E**2 / (4.0 * math.pi * EPS0 * m_kg * C_LIGHT**2)
        n_prot = 1.0e-9 / Q_E
        sig_r = 4.0e-5
        sig_z = beta * 1.0e-3
        length = 1.0
        return (r_p * n_prot * length / (beta**2 * gamma**3 * sig_r * sig_z)) * math.sqrt(
            math.log(4.0 / 3.0) / (2.0 * math.pi * math.sqrt(3.0))
        )


    def expanding_sphere_ode(sx0: float) -> float:
        """Uniform-sphere Coulomb-explosion ODE R'' = r_e*N / (beta^2*gamma^2*R^2) for 250 MeV e-.

        In the rest frame of a uniform sphere of radius R = sqrt(5)*sx, E_rest = Q/(4*pi*eps0*R^2).
        Lorentz transformation to the lab frame gives F_perp = q*E_rest/gamma, so
        d^2R/ds^2 = F_perp/(beta^2*gamma*m*c^2) = r_e*N/(beta^2*gamma^2*R^2).
        """
        gamma = 1.0 + 250.0 / M_E_MEV
        beta = math.sqrt(1.0 - 1.0 / gamma**2)
        m_kg = M_E_MEV * 1e6 * Q_E / C_LIGHT**2
        r_e = Q_E**2 / (4.0 * math.pi * EPS0 * m_kg * C_LIGHT**2)
        n_elec = 1.0e-9 / Q_E
        r0 = math.sqrt(5.0) * sx0
        coeff = r_e * n_elec / (beta**2 * gamma**2)
        sol = solve_ivp(
            lambda _s, v: [v[1], coeff / v[0] ** 2],
            (0.0, 6.0),
            [r0, 0.0],
            method="DOP853",
            rtol=1e-12,
            atol=1e-15,
        )
        if not sol.success:
            raise RuntimeError(sol.message)
        return float(sol.y[0, -1] / math.sqrt(5.0))


    def main():
        print(
            f"Python {sys.version.split()[0]} ImpactX={impactx.__version__} "
            f"pyAMReX={amr.__version__} NumPy={np.__version__}"
        )

        state, ctrl, loader, run_sim = boot_dashboard()
        ex_dir = loader.get_examples_directory()

        exports: dict[str, str] = {}
        silently_dropped = 0
        for rel, expected_sc in (*AFFECTED_EXAMPLES, CONTROL_3D):
            ctrl.reset_all()
            state.flush()
            raw = (ex_dir / rel).read_bytes()
            state.import_file = {"name": Path(rel).name, "size": len(raw), "content": raw}
            state.flush()
            exported = run_sim.dashboard_sim_inputs(is_exporting=True)
            exports[rel] = exported
            has_sc_line = "sim.space_charge =" in exported
            is_ctrl = (rel, expected_sc) == CONTROL_3D
            label = f"{rel} (control)" if is_ctrl else rel
            print(
                f"import {label}: requested={expected_sc!r} observed_state={state.space_charge!r} "
                f"import_error={bool(state.import_file_error)} "
                f"run_enabled={not state.disableRunSimulationButton} export_has_sc={has_sc_line}"
            )
            if is_ctrl:
                if (
                    state.space_charge != expected_sc
                    or state.import_file_error
                    or state.disableRunSimulationButton
                    or not has_sc_line
                ):
                    raise RuntimeError(f"3D menu control failed import: {state.space_charge!r}")
            elif (
                state.space_charge == "false"
                and not state.import_file_error
                and not state.disableRunSimulationButton
                and not has_sc_line
            ):
                silently_dropped += 1

        physics_failures = 0
        with tempfile.TemporaryDirectory() as tmp:
            # FODO examples for 2p5D, Gauss3D and Gauss2p5D
            for rel in (
                "fodo_space_charge/run_fodo_2p5D_sc.py",
                "fodo_space_charge/run_fodo_Gauss3D_sc.py",
                "fodo_space_charge/run_fodo_Gauss2p5D_sc.py",
            ):
                d_orig = tempfile.mkdtemp(dir=tmp)
                d_exp = tempfile.mkdtemp(dir=tmp)
                orig_res = execute_script((ex_dir / rel).read_text(), d_orig)
                exp_res = execute_script(exports[rel], d_exp)
                ode_on = fodo_gaussian_rms_ode(orig_res["init"], 1.0e-9)
                ode_off = fodo_gaussian_rms_ode(orig_res["init"], 0.0)
                sx_orig = orig_res["final"]["sx"]
                sx_exp = exp_res["final"]["sx"]
                print(
                    f"track {rel}: original sigma_x={sx_orig:.6e} m, "
                    f"export sigma_x={sx_exp:.6e} m; "
                    f"3D Gaussian RMS ODE: SC-on={ode_on:.6e} m, SC-off={ode_off:.6e} m"
                )
                if abs(sx_orig - ode_on) / ode_on > 0.02:
                    raise RuntimeError(f"original {rel} disagreed with SC-on ODE")
                if abs(sx_exp - ode_off) / ode_off < 0.01 and abs(sx_exp - sx_orig) / sx_orig > 0.15:
                    physics_failures += 1

            # Gauss2p5D transverse kick example
            kick_rel = "space_charge_gaussian_kick/run_sc_kick_Gauss2p5D_protons.py"
            orig_kick = execute_script((ex_dir / kick_rel).read_text(), tempfile.mkdtemp(dir=tmp))
            exp_kick = execute_script(exports[kick_rel], tempfile.mkdtemp(dir=tmp))
            spx_analytic = gauss2p5d_kick_analytic_spx()
            spx_orig = orig_kick["final"]["spx"]
            spx_exp = exp_kick["final"]["spx"]
            print(
                f"track {kick_rel}: original sigma_px={spx_orig:.6f}, "
                f"export sigma_px={spx_exp:.6f}; "
                f"analytic closed-form sigma_px={spx_analytic:.6f} (SC-off expected 0)"
            )
            if abs(spx_orig - spx_analytic) / spx_analytic > 0.01:
                raise RuntimeError("original Gauss2p5D kick disagreed with analytic formula")
            if spx_exp < 1e-12:
                physics_failures += 1

            # 3D menu control
            ctrl_rel = CONTROL_3D[0]
            orig_3d = execute_script((ex_dir / ctrl_rel).read_text(), tempfile.mkdtemp(dir=tmp))
            exp_3d = execute_script(exports[ctrl_rel], tempfile.mkdtemp(dir=tmp))
            ode_3d = expanding_sphere_ode(orig_3d["init"]["sx"])
            sx_3d_orig = orig_3d["final"]["sx"]
            sx_3d_exp = exp_3d["final"]["sx"]
            print(
                f"track {ctrl_rel} (control): original sigma_x={sx_3d_orig:.6e} m, "
                f"export sigma_x={sx_3d_exp:.6e} m; "
                f"uniform-sphere Coulomb ODE={ode_3d:.6e} m"
            )
            if abs(sx_3d_exp - sx_3d_orig) / sx_3d_orig > 1e-12 or abs(sx_3d_orig - ode_3d) / ode_3d > 0.02:
                raise RuntimeError(f"3D control disagreed: orig={sx_3d_orig} exp={sx_3d_exp} ode={ode_3d}")

        print(
            f"shipped 2p5D/Gauss3D/Gauss2p5D examples silently switched off: "
            f"{silently_dropped} of {len(AFFECTED_EXAMPLES)} "
            f"(tracked physics failures: {physics_failures} of 4); expected 0"
        )
        print("DEFECT REPRODUCED" if silently_dropped and physics_failures else "NOT REPRODUCED")


    if __name__ == "__main__":
        if sys.argv[1:2] == ["--run-script"]:
            run_script_child()
        else:
            main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |

