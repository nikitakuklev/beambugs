---
title: "API-39: Dashboard import binds lattice variables to a previous import's value or the file's last reassignment"
hide:
  - toc
---

# API-39 — Dashboard import binds lattice variables to a previous import's value or the file's last reassignment

| | |
|---|---|
| Code | [ImpactX](../index.md) · Python API |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`ui_populator.py#L177-L188`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/dashboard/Toolbar/file_imports/ui_populator.py#L177-L188)<br>[`loader.py#L35-L58`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/dashboard/Toolbar/examples_loader/loader.py#L35-L58)<br>[`helper.py#L928-L942`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/dashboard/Toolbar/file_imports/python/helper.py#L928-L942)<br>[`docs/source/usage/dashboard.rst#L71-L76`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/dashboard.rst#L71-L76)<br>[`parser.py#L24-L29`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/dashboard/Toolbar/file_imports/python/parser.py#L24-L29) |

Switching between ImpactX dashboard menu examples or importing a second script leaves repeated lattice variables at the prior value without error. Across the nine menu examples, 36 of 72 ordered pairs keep a stale slice count `ns`: cyclotron (`ns = 1`) before the FODO envelope (`ns = 50`) shifts vertical RMS width σᵧ from 0.8581 mm (2D KV ODE) to 0.8666 mm, and before the CSR chicane (`ns = 6`) lowers mean energy loss ⟨pₜ⟩ by 12.71%. Within one script, only a variable's final assignment survives: reassigning `k1` from +2.0 to −2.0 m⁻² between two quadrupoles moves horizontal RMS width σₓ from 2.452 mm (analytic transfer matrix) to 6.061 mm. Resetting between imports or using distinct names avoids the error.

Run `python API-39.py`.

??? example "Reproducer: API-39.py"

    [Download API-39.py](API-39.py)

    ```python
    """API-39: Dashboard import binds lattice variables to a previous import's value or the file's last reassignment

    Switching between ImpactX dashboard menu examples or importing a second script leaves repeated
    lattice variables at the prior value without error. Across the nine menu examples, 36 of 72
    ordered pairs keep a stale slice count `ns`: cyclotron (`ns = 1`) before the FODO envelope
    (`ns = 50`) shifts vertical RMS width σᵧ from 0.8581 mm (2D KV ODE) to 0.8666 mm, and before the
    CSR chicane (`ns = 6`) lowers mean energy loss ⟨pₜ⟩ by 12.71%. Within one script, only a
    variable's final assignment survives: reassigning `k1` from +2.0 to −2.0 m⁻² between two
    quadrupoles moves horizontal RMS width σₓ from 2.452 mm (analytic transfer matrix) to 6.061 mm.
    Resetting between imports or using distinct names avoids the error.

    The script loads the installed dashboard modules behind a minimal state, controller and widget
    stand-in, sweeps all 72 ordered pairs of the nine built-in menu examples, and executes five
    native tracking comparisons in fresh child processes: cyclotron followed by the FODO envelope
    space-charge example against a SciPy DOP853 2D KV envelope ODE, cyclotron followed by the CSR
    chicane example, two consecutive uploaded scripts reusing `k1`, a single script reassigning
    `k1` between two quadrupoles against the exact thick-quadrupole transfer matrix, and Reset and
    distinct-name controls.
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

    Q_E = 1.602176634e-19
    EPS0 = 8.8541878128e-12
    C_LIGHT = 299792458.0
    M_P_MEV = 938.27208816

    UPLOAD_SCRIPT_TEMPLATE = """\
    from impactx import ImpactX, distribution, elements, twiss

    sim = ImpactX()
    sim.space_charge = False
    sim.slice_step_diagnostics = False
    sim.init_grids()

    ref = sim.beam.ref
    ref.set_species("electron").set_kin_energy_MeV(100.0)
    distr = distribution.Waterbag(
        **twiss(
            beta_x=1.0, beta_y=1.0, beta_t=1.0,
            emitt_x=1.0e-6, emitt_y=1.0e-6, emitt_t=1.0e-6,
            alpha_x=0.0, alpha_y=0.0, alpha_t=0.0,
        )
    )
    sim.init_envelope(ref, distr, 0.0)

    k1 = {k1}
    sim.lattice.extend([
        elements.Quad(name="q1", ds=0.5, k=k1),
        elements.Drift(name="d1", ds=1.0),
    ])
    sim.track_envelope()
    sim.finalize()
    """

    REASSIGN_SCRIPT = """\
    from impactx import ImpactX, distribution, elements, twiss

    sim = ImpactX()
    sim.space_charge = False
    sim.slice_step_diagnostics = False
    sim.init_grids()

    ref = sim.beam.ref
    ref.set_species("electron").set_kin_energy_MeV(100.0)
    distr = distribution.Waterbag(
        **twiss(
            beta_x=1.0, beta_y=1.0, beta_t=1.0,
            emitt_x=1.0e-6, emitt_y=1.0e-6, emitt_t=1.0e-6,
            alpha_x=0.0, alpha_y=0.0, alpha_t=0.0,
        )
    )
    sim.init_envelope(ref, distr, 0.0)

    k1 = 2.0
    q1 = elements.Quad(name="q1", ds=0.5, k=k1)
    k1 = -2.0
    q2 = elements.Quad(name="q2", ds=0.5, k=k1)
    d1 = elements.Drift(name="d1", ds=1.0)
    sim.lattice.extend([q1, q2, d1])
    sim.track_envelope()
    sim.finalize()
    """

    DISTINCT_VARS_SCRIPT = """\
    from impactx import ImpactX, distribution, elements, twiss

    sim = ImpactX()
    sim.space_charge = False
    sim.slice_step_diagnostics = False
    sim.init_grids()

    ref = sim.beam.ref
    ref.set_species("electron").set_kin_energy_MeV(100.0)
    distr = distribution.Waterbag(
        **twiss(
            beta_x=1.0, beta_y=1.0, beta_t=1.0,
            emitt_x=1.0e-6, emitt_y=1.0e-6, emitt_t=1.0e-6,
            alpha_x=0.0, alpha_y=0.0, alpha_t=0.0,
        )
    )
    sim.init_envelope(ref, distr, 0.0)

    k1 = 2.0
    q1 = elements.Quad(name="q1", ds=0.5, k=k1)
    k2 = -2.0
    q2 = elements.Quad(name="q2", ds=0.5, k=k2)
    d1 = elements.Drift(name="d1", ds=1.0)
    sim.lattice.extend([q1, q2, d1])
    sim.track_envelope()
    sim.finalize()
    """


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
        importlib.import_module("impactx.dashboard.Toolbar.examples_loader.loader")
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
        return state, ctrl, run_sim


    def run_script_child(mode: str):
        source = sys.stdin.read()
        lines = source.splitlines()
        init_line = next(i for i, ln in enumerate(lines, 1) if "sim.init_grids()" in ln)
        fin_line = next(i for i, ln in enumerate(lines, 1) if "sim.finalize()" in ln)
        result: dict[str, float] = {}

        def trace(frame, event, _arg):
            if frame.f_code.co_filename == "<dashboard-export>" and event == "line":
                sim = frame.f_locals.get("sim")
                if sim is not None:
                    if frame.f_lineno == init_line:
                        sim.verbose = 0
                        sim.tiny_profiler = False
                        sim.memory_profiler = False
                        sim.diagnostics = False
                        sim.slice_step_diagnostics = False
                    elif frame.f_lineno == fin_line:
                        if mode == "envelope":
                            cov = sim.envelope.envelope.to_numpy()
                            result["sx"] = float(math.sqrt(cov[0, 0]))
                            result["sy"] = float(math.sqrt(cov[2, 2]))
                            result["xpx"] = float(cov[0, 1])
                            result["spx"] = float(math.sqrt(cov[1, 1]))
                        else:
                            df = sim.beam.to_df(local=True)
                            x = df["position_x"].to_numpy()
                            px = df["momentum_x"].to_numpy()
                            pt = df["momentum_t"].to_numpy()
                            xc = x - np.mean(x)
                            pxc = px - np.mean(px)
                            result["sx"] = float(np.std(x))
                            result["mean_pt"] = float(np.mean(pt))
                            result["emitt_x"] = float(
                                math.sqrt(np.mean(xc**2) * np.mean(pxc**2) - np.mean(xc * pxc) ** 2)
                            )
            return trace

        namespace: dict[str, object] = {"__name__": "__main__"}
        sys.settrace(trace)
        try:
            exec(compile(source, "<dashboard-export>", "exec"), namespace)  # noqa: S102 -- upstream export
        finally:
            sys.settrace(None)
        print("\nRESULT " + json.dumps(result), flush=True)


    def execute_export(source: str, mode: str, workdir: str) -> dict:
        proc = subprocess.run(
            [sys.executable, os.path.abspath(__file__), "--run-export", mode],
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


    def kv_envelope_ode() -> tuple[float, float]:
        """Independent 2D KV RMS envelope ODE for run_fodo_envelope_sc.py (6.7 MeV p+, 0.5 A)."""
        gamma = 1.0 + 6.7 / M_P_MEV
        beta = math.sqrt(1.0 - 1.0 / gamma**2)
        m_kg = M_P_MEV * 1e6 * Q_E / C_LIGHT**2
        perveance = 2.0 * Q_E * 0.5 / (4.0 * math.pi * EPS0 * m_kg * C_LIGHT**3 * beta**3 * gamma**3)
        ex, ey = 1.0e-6, 1.0e-6
        bx0, by0 = 0.737881, 0.737881
        ax0, ay0 = 2.4685083, -2.4685083
        y = np.array(
            [
                math.sqrt(bx0 * ex),
                -ax0 * math.sqrt(ex / bx0),
                math.sqrt(by0 * ey),
                -ay0 * math.sqrt(ey / by0),
            ],
            dtype=float,
        )
        segments = (
            (7.44e-2, 0.0),
            (6.10e-2, -103.12574100336),
            (14.88e-2, 0.0),
            (6.10e-2, 103.12574100336),
            (7.44e-2, 0.0),
        )
        for ds, k_val in segments:
            def rhs(_s, v, k=k_val):
                sx, sxp, sy, syp = v
                sc = perveance / (2.0 * (sx + sy))
                return [
                    sxp,
                    -k * sx + ex**2 / sx**3 + sc,
                    syp,
                    k * sy + ey**2 / sy**3 + sc,
                ]

            sol = solve_ivp(rhs, (0.0, ds), y, method="DOP853", rtol=1e-13, atol=1e-15)
            if not sol.success:
                raise RuntimeError(sol.message)
            y = sol.y[:, -1]
        return float(y[0]), float(y[2])


    def quad_matrix_x(ds: float, k: float) -> np.ndarray:
        """Exact horizontal 2x2 transfer matrix of a thick quadrupole (k > 0 focusing)."""
        if k == 0.0:
            return np.array([[1.0, ds], [0.0, 1.0]])
        om = math.sqrt(abs(k))
        if k > 0.0:
            c, s = math.cos(om * ds), math.sin(om * ds)
            return np.array([[c, s / om], [-om * s, c]])
        ch, sh = math.cosh(om * ds), math.sinh(om * ds)
        return np.array([[ch, sh / om], [om * sh, ch]])


    def analytic_sigma_x(elements_spec: list[tuple[float, float]]) -> tuple[float, float]:
        """Exact exit sigma_x and R_21 for beta_x=1 m, alpha_x=0, emitt_x=1e-6 m."""
        mat = np.eye(2)
        for ds, k in elements_spec:
            mat = quad_matrix_x(ds, k) @ mat
        # Sigma_f = M @ diag(emitt, emitt) @ M^T -> sigma_x = sqrt(emitt * (R11^2 + R12^2))
        sx = math.sqrt(1.0e-6 * (mat[0, 0] ** 2 + mat[0, 1] ** 2))
        return float(sx), float(mat[1, 0])


    def upload_script(state, name: str, source: str):
        raw = source.encode("utf-8")
        state.import_file = {"name": name, "size": len(raw), "content": raw}
        state.flush()


    def main():
        print(
            f"Python {sys.version.split()[0]} ImpactX={impactx.__version__} "
            f"pyAMReX={amr.__version__} NumPy={np.__version__}"
        )

        state, ctrl, run_sim = boot_dashboard()
        ex_list = sorted(state.impactx_example_list)

        # 1. Sweep all 72 ordered pairs of built-in menu examples
        fresh_vars: dict[str, dict[str, float]] = {}
        for ex in ex_list:
            ctrl.reset_all()
            state.flush()
            state.impactx_example = ex
            state.flush()
            fresh_vars[ex] = {v["name"]: v["value"] for v in state.variables if v["name"]}

        stale_pairs = 0
        for first in ex_list:
            for second in ex_list:
                if first == second:
                    continue
                ctrl.reset_all()
                state.flush()
                state.impactx_example = first
                state.flush()
                state.impactx_example = second
                state.flush()
                got = {v["name"]: v["value"] for v in state.variables if v["name"]}
                if any(got.get(k) != v for k, v in fresh_vars[second].items()):
                    stale_pairs += 1
        total_pairs = len(ex_list) * (len(ex_list) - 1)
        print(
            f"menu-example ordered pairs with stale variables: "
            f"{stale_pairs} of {total_pairs}; expected 0"
        )

        failures = 0
        with tempfile.TemporaryDirectory() as tmp:
            # 2. Cause A (menu): cyclotron -> fodo_envelope_sc vs Reset control & 2D KV ODE
            ctrl.reset_all()
            state.flush()
            state.impactx_example = "cyclotron/run_cyclotron.py"
            state.flush()
            state.impactx_example = "fodo_space_charge/run_fodo_envelope_sc.py"
            state.flush()
            stale_env_ns = {v["name"]: v["value"] for v in state.variables if v["name"]}["ns"]
            exp_env_stale = run_sim.dashboard_sim_inputs(is_exporting=True)

            ctrl.reset_all()
            state.flush()
            state.impactx_example = "fodo_space_charge/run_fodo_envelope_sc.py"
            state.flush()
            fresh_env_ns = {v["name"]: v["value"] for v in state.variables if v["name"]}["ns"]
            exp_env_fresh = run_sim.dashboard_sim_inputs(is_exporting=True)

            r_env_stale = execute_export(exp_env_stale, "envelope", tempfile.mkdtemp(dir=tmp))
            r_env_fresh = execute_export(exp_env_fresh, "envelope", tempfile.mkdtemp(dir=tmp))
            ode_sx, ode_sy = kv_envelope_ode()
            print(
                f"Cause A menu (cyclotron -> fodo_envelope_sc): observed ns={stale_env_ns}, "
                f"sigma_x={r_env_stale['sx']:.6e} m, sigma_y={r_env_stale['sy']:.6e} m; "
                f"Reset control ns={fresh_env_ns}, sigma_x={r_env_fresh['sx']:.6e} m, "
                f"sigma_y={r_env_fresh['sy']:.6e} m; 2D KV ODE sigma_x={ode_sx:.6e} m, "
                f"sigma_y={ode_sy:.6e} m"
            )
            if abs(r_env_fresh["sx"] - ode_sx) / ode_sx > 1e-4 or abs(r_env_fresh["sy"] - ode_sy) / ode_sy > 1e-4:
                raise RuntimeError("fodo_envelope_sc Reset control disagreed with 2D KV ODE")
            if stale_env_ns != 50 and abs(r_env_stale["sy"] - ode_sy) / ode_sy > 5e-3:
                failures += 1

            # 3. Cause A (menu): cyclotron -> chicane_csr vs Reset control
            ctrl.reset_all()
            state.flush()
            state.impactx_example = "cyclotron/run_cyclotron.py"
            state.flush()
            state.impactx_example = "chicane/run_chicane_csr.py"
            state.flush()
            stale_csr_ns = {v["name"]: v["value"] for v in state.variables if v["name"]}["ns"]
            exp_csr_stale = run_sim.dashboard_sim_inputs(is_exporting=True)

            ctrl.reset_all()
            state.flush()
            state.impactx_example = "chicane/run_chicane_csr.py"
            state.flush()
            fresh_csr_ns = {v["name"]: v["value"] for v in state.variables if v["name"]}["ns"]
            exp_csr_fresh = run_sim.dashboard_sim_inputs(is_exporting=True)

            r_csr_stale = execute_export(exp_csr_stale, "particles", tempfile.mkdtemp(dir=tmp))
            r_csr_fresh = execute_export(exp_csr_fresh, "particles", tempfile.mkdtemp(dir=tmp))
            rel_pt = (r_csr_stale["mean_pt"] - r_csr_fresh["mean_pt"]) / r_csr_fresh["mean_pt"]
            print(
                f"Cause A menu (cyclotron -> chicane_csr): observed ns={stale_csr_ns}, "
                f"mean_pt={r_csr_stale['mean_pt']:.6e} ({rel_pt:+.2%}), "
                f"emitt_x={r_csr_stale['emitt_x']:.6e} m; "
                f"Reset control ns={fresh_csr_ns}, mean_pt={r_csr_fresh['mean_pt']:.6e}, "
                f"emitt_x={r_csr_fresh['emitt_x']:.6e} m"
            )
            if stale_csr_ns != 6 and abs(rel_pt) > 0.05:
                failures += 1

            # 4. Cause A (two uploaded scripts reusing k1) vs analytic transfer matrix
            ctrl.reset_all()
            state.flush()
            upload_script(state, "first.py", UPLOAD_SCRIPT_TEMPLATE.format(k1="2.0"))
            upload_script(state, "second.py", UPLOAD_SCRIPT_TEMPLATE.format(k1="-3.0"))
            k1_stale = {v["name"]: v["value"] for v in state.variables if v["name"]}["k1"]
            exp_up_stale = run_sim.dashboard_sim_inputs(is_exporting=True)

            ctrl.reset_all()
            state.flush()
            upload_script(state, "second.py", UPLOAD_SCRIPT_TEMPLATE.format(k1="-3.0"))
            k1_fresh = {v["name"]: v["value"] for v in state.variables if v["name"]}["k1"]
            exp_up_fresh = run_sim.dashboard_sim_inputs(is_exporting=True)

            r_up_stale = execute_export(exp_up_stale, "envelope", tempfile.mkdtemp(dir=tmp))
            r_up_fresh = execute_export(exp_up_fresh, "envelope", tempfile.mkdtemp(dir=tmp))
            sx_exp_m3, _ = analytic_sigma_x([(0.5, -3.0), (1.0, 0.0)])
            sx_exp_p2, _ = analytic_sigma_x([(0.5, 2.0), (1.0, 0.0)])
            print(
                f"Cause A upload (k1=2.0 -> k1=-3.0): observed k1={k1_stale}, "
                f"sigma_x={r_up_stale['sx']:.6e} m (analytic k1=+2: {sx_exp_p2:.6e} m); "
                f"Reset control k1={k1_fresh}, sigma_x={r_up_fresh['sx']:.6e} m; "
                f"analytic k1=-3: {sx_exp_m3:.6e} m"
            )
            if abs(r_up_fresh["sx"] - sx_exp_m3) > 1e-12:
                raise RuntimeError("upload Reset control disagreed with analytic transfer matrix")
            if abs(r_up_stale["sx"] - sx_exp_m3) / sx_exp_m3 > 0.1:
                failures += 1

            # 5. Cause B (single script reassigning k1 from +2.0 to -2.0) vs distinct-name control
            ctrl.reset_all()
            state.flush()
            upload_script(state, "reassign.py", REASSIGN_SCRIPT)
            reassign_err = bool(state.import_file_error)
            exp_reassign = run_sim.dashboard_sim_inputs(is_exporting=True)

            ctrl.reset_all()
            state.flush()
            upload_script(state, "distinct.py", DISTINCT_VARS_SCRIPT)
            exp_distinct = run_sim.dashboard_sim_inputs(is_exporting=True)

            r_distinct = execute_export(exp_distinct, "envelope", tempfile.mkdtemp(dir=tmp))
            sx_true, r21_true = analytic_sigma_x([(0.5, 2.0), (0.5, -2.0), (1.0, 0.0)])
            sx_both_neg, r21_both_neg = analytic_sigma_x([(0.5, -2.0), (0.5, -2.0), (1.0, 0.0)])
            if abs(r_distinct["sx"] - sx_true) > 1e-12:
                raise RuntimeError("distinct-variable control disagreed with analytic transfer matrix")

            if reassign_err:
                print(
                    f"Cause B reassign (k1=2.0 then k1=-2.0): import raised error "
                    f"({state.import_file_error_message!r})"
                )
            else:
                r_reassign = execute_export(exp_reassign, "envelope", tempfile.mkdtemp(dir=tmp))
                print(
                    f"Cause B reassign (k1=2.0 then k1=-2.0): observed sigma_x={r_reassign['sx']:.6e} m "
                    f"(analytic both k=-2: sigma_x={sx_both_neg:.6e} m, R21={r21_both_neg:+.4f}); "
                    f"distinct-name control sigma_x={r_distinct['sx']:.6e} m; "
                    f"analytic (+2,-2): sigma_x={sx_true:.6e} m, R21={r21_true:+.4f}"
                )
                if abs(r_reassign["sx"] - sx_true) / sx_true > 0.1:
                    failures += 1

        print(f"silent variable-binding physics failures: {failures} of 4; expected 0")
        print("DEFECT REPRODUCED" if stale_pairs and failures else "NOT REPRODUCED")


    if __name__ == "__main__":
        if sys.argv[1:2] == ["--run-export"]:
            run_script_child(sys.argv[2])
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

