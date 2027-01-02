---
title: "API-35: abort_on_unused_inputs segfaults before startup, fails to change enforcement after startup, and cannot read the default"
hide:
  - toc
---

# API-35 — `abort_on_unused_inputs` segfaults before startup, fails to change enforcement after startup, and cannot read the default

| | |
|---|---|
| Code | [ImpactX](../index.md) · Python API |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Discussed in | [[gh:https://github.com/BLAST-ImpactX/impactx/pull/1699]]<br>[[gh:https://github.com/BLAST-ImpactX/impactx/pull/1625]]<br>[[gh:https://github.com/BLAST-ImpactX/impactx/issues/120]] |
| Source | [`src/python/ImpactX.cpp#L736-L748`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/ImpactX.cpp#L736-L748)<br>[`src/python/ImpactX.cpp#L711-L724`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/ImpactX.cpp#L711-L724)<br>[`init_warning_logger()`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/initialization/Warnings.cpp#L25-L58)<br>[warning manager](https://github.com/BLAST-WarpX/warpx/blob/93aa1ad4e58f1d2a6e0d3685aa51ca127a394962/Source/ablastr/warn_manager/WarnManager.cpp#L47-L55)<br>[startup](https://github.com/AMReX-Codes/amrex/blob/72d668eb80d1737e4550a5abf2fca5fcbc8ba637/Src/Base/AMReX.cpp#L582-L594)<br>[`init_grids()`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/ImpactX.cpp#L152-L161)<br>[`InitAmrCore`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/initialization/InitAmrCore.cpp#L67-L74)<br>[`ParmParse::Finalize`](https://github.com/AMReX-Codes/amrex/blob/72d668eb80d1737e4550a5abf2fca5fcbc8ba637/Src/Base/AMReX_ParmParse.cpp#L1810-L1824)<br>[`get_or_throw<int>`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/ImpactX.cpp#L50-L66)<br>[integer query](https://github.com/AMReX-Codes/amrex/blob/72d668eb80d1737e4550a5abf2fca5fcbc8ba637/Src/Base/AMReX_ParmParse.cpp#L2929-L2934)<br>[initializes as `false`](https://github.com/AMReX-Codes/amrex/blob/72d668eb80d1737e4550a5abf2fca5fcbc8ba637/Src/Base/AMReX.cpp#L123-L125)<br>[stores as Boolean text](https://github.com/AMReX-Codes/amrex/blob/72d668eb80d1737e4550a5abf2fca5fcbc8ba637/Src/Base/AMReX_ParmParse.cpp#L1417-L1433)<br>[`python.rst#L502-L510`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L502-L510) |

Setting `abort_on_unused_inputs` to 1 on an `ImpactX` simulation should fail a run at completion when an input parameter is unused. Set before `init_grids()`, both `abort_on_unused_inputs` and `abort_on_warning_threshold` terminate Python with a segmentation fault (signal 11). Set after `init_grids()`, `abort_on_unused_inputs` reads back as 1 yet finalization succeeds with an unused key, because AMReX reads the flag only at startup; setting 0 likewise leaves a startup-enabled abort in force, while `abort_on_warning_threshold` works after startup. Reading `abort_on_unused_inputs` after a default startup raises `RuntimeError` when parsing `false` as an integer. Passing `amrex.abort_on_unused_inputs=1` to `amrex.initialize()` and finalizing AMReX enforces the check.

Run `python API-35.py`.

??? example "Reproducer: API-35.py"

    [Download API-35.py](API-35.py)

    ```python
    """API-35: `abort_on_unused_inputs` segfaults before startup, fails to change enforcement after startup, and cannot read the default

    Setting `abort_on_unused_inputs` to 1 on an `ImpactX` simulation should fail a run at completion
    when an input parameter is unused. Set before `init_grids()`, both `abort_on_unused_inputs` and
    `abort_on_warning_threshold` terminate Python with a segmentation fault (signal 11). Set after
    `init_grids()`, `abort_on_unused_inputs` reads back as 1 yet finalization succeeds with an unused
    key, because AMReX reads the flag only at startup; setting 0 likewise leaves a startup-enabled
    abort in force, while `abort_on_warning_threshold` works after startup. Reading
    `abort_on_unused_inputs` after a default startup raises `RuntimeError` when parsing `false` as an
    integer. Passing `amrex.abort_on_unused_inputs=1` to `amrex.initialize()` and finalizing AMReX
    enforces the check.

    The script runs nine cases, each in its own child process with a new `ImpactX` object and an
    inputs file whose lattice is one 0.375 m drift; five of the files add a key that nothing reads.
    It sets `abort_on_unused_inputs` to 1 before and after `init_grids()`, reads it after a default
    startup, sets it to 0 after a startup that passed `amrex.abort_on_unused_inputs=1` to
    `amrex.initialize()`, and sets `abort_on_warning_threshold` to `"high"` before and after
    `init_grids()` with an undefined hook name that triggers a high-priority warning. The controls are
    a default unused-key run, two startup-argument runs (finalizing AMReX when caller-owned), and the
    post-startup `abort_on_warning_threshold` run, which aborts on the warning. The pre-startup setter
    children end with signal 11 while the script exits normally and prints the verdict.
    """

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

    import resource
    import signal
    import subprocess
    import sys
    import tempfile

    import impactx

    DS = 0.375  # drift length in m; the reference particle's path length s through it equals DS
    LATTICE = f"lattice.elements = d1\nd1.type = drift\nd1.ds = {DS!r}\n"
    UNUSED = "probe.deliberately_unused"
    UNUSED_LINE = f"{UNUSED} = 731"  # read by nothing, so AMReX lists it as unused
    UNUSED_ERROR = "ERROR: unused ParmParse variables."  # AMReX's message when it enforces the check
    FINALIZE_RAISED = 40  # child exit status after finalize() raised RuntimeError(UNUSED_ERROR)
    WARNING_RAISED = 41  # child exit status after track_particles() raised on a high-priority warning
    # The startup argument that enables the check; throw_exception=1 is what ImpactX's own startup
    # sets, so AMReX's abort reaches Python as a RuntimeError.
    AMREX_ARGS = ["amrex.abort_on_unused_inputs=1", "amrex.throw_exception=1"]
    STARTUP = "amrex.initialize() with amrex.abort_on_unused_inputs=1"
    RAISES = f"status={FINALIZE_RAISED}, finalize() raises RuntimeError: {UNUSED_ERROR}"
    WARNING_EXPECTED = f"status={WARNING_RAISED}, track_particles() raises RuntimeError on priority 'high' warning"

    # case: (what the child does, inputs file carries the unused key, control)
    CASES = {
        "setter-before-init": ("abort_on_unused_inputs = 1, init_grids(), unused key", True, False),
        "default-getter": ("read the property before and after init_grids()", False, False),
        "default-unused": ("init_grids(), unused key", True, True),
        "setter-after-init": ("init_grids(), abort_on_unused_inputs = 1, unused key", True, False),
        "amrex-startup-flag-clean": (f"{STARTUP}, init_grids(), no unused key", False, True),
        "amrex-startup-flag-unused": (f"{STARTUP}, init_grids(), unused key", True, True),
        "amrex-startup-flag-late-disable": (
            f"{STARTUP}, init_grids(), abort_on_unused_inputs = 0, unused key",
            True,
            False,
        ),
        "warning-setter-before-init": (
            "abort_on_warning_threshold = 'high', init_grids(), unknown hook warning",
            False,
            False,
        ),
        "warning-setter-after-init": (
            "init_grids(), abort_on_warning_threshold = 'high', unknown hook warning",
            False,
            True,
        ),
    }


    def check(text):
        print(f"CHECK {text}", flush=True)


    def read_flag(sim, stage):
        try:
            value = sim.abort_on_unused_inputs
        except RuntimeError as err:
            check(f"abort_on_unused_inputs {stage} -> RuntimeError: {err}")
        else:
            check(f"abort_on_unused_inputs {stage} -> {value!r} ({type(value).__name__})")


    def set_flag(sim, value, stage):
        check(f"setting abort_on_unused_inputs = {value} {stage}")
        try:
            sim.abort_on_unused_inputs = value
        except Exception as err:  # noqa: BLE001 -- reported; the case's outcome decides
            check(f"setter raised {type(err).__name__}: {err}")
            return
        check("setter returned")
        read_flag(sim, "after the setter")


    def set_warning_threshold(sim, value, stage):
        check(f"setting abort_on_warning_threshold = {value!r} {stage}")
        try:
            sim.abort_on_warning_threshold = value
        except Exception as err:  # noqa: BLE001 -- reported; the case's outcome decides
            check(f"setter raised {type(err).__name__}: {err}")
            return
        check("setter returned")
        read = sim.abort_on_warning_threshold
        check(f"abort_on_warning_threshold after the setter -> {read!r} ({type(read).__name__})")


    def child(case, unused):
        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))  # no core file from a crashing case
        import amrex.space3d as amr
        import numpy as np
        from impactx import ImpactX, RefPart

        sim = ImpactX()
        check(f"new ImpactX object, amrex.initialized()={amr.initialized()}")
        if case == "setter-before-init":
            set_flag(sim, 1, "before init_grids()")
        if case == "warning-setter-before-init":
            set_warning_threshold(sim, "high", "before init_grids()")
        if case == "default-getter":
            read_flag(sim, "before startup")
        if case.startswith("amrex-startup-flag"):
            amr.initialize(AMREX_ARGS)
            check(f"{STARTUP} returned")
            read_flag(sim, "after amrex.initialize()")
        sim.diagnostics = False
        sim.tiny_profiler = False
        if case.startswith("warning-"):
            sim.space_charge = False
            sim.slice_step_diagnostics = False
        sim.init_grids()
        check("init_grids() returned")
        if case == "default-getter":
            read_flag(sim, "after init_grids()")
        if case == "setter-after-init":
            set_flag(sim, 1, "after init_grids()")
        if case == "amrex-startup-flag-late-disable":
            set_flag(sim, 0, "after init_grids()")
        if case == "warning-setter-after-init":
            set_warning_threshold(sim, "high", "after init_grids()")
        sim.load_inputs_file("inputs.in")
        sim.init_lattice_elements_from_inputs()
        check("inputs file loaded" + (f" with the unused key {UNUSED_LINE}" if unused else ""))
        if case.startswith("warning-"):
            # An undefined hook name records a WarnPriority::high warning in early_param_check()
            sim.hook["probe_unknown_hook"] = lambda _: None
            ref = sim.beam.ref.set_species("electron").set_kin_energy_MeV(25.0)
            one = np.ones(1)
            qm_eev = ref.charge_qe / (ref.mass_MeV * 1.0e6)
            sim.beam.add_n_particles(0 * one, 0 * one, 0 * one, 0 * one, 0 * one, 0 * one, qm_eev, w=one)
            check("calling track_particles() with undefined hook name")
            try:
                sim.track_particles()
            except RuntimeError as err:
                if "priority 'high'" not in str(err):
                    raise
                check("track_particles() raised RuntimeError on priority 'high' warning")
                sim.finalize()
                if amr.initialized():
                    amr.finalize()
                sys.stdout.flush()
                os._exit(WARNING_RAISED)
            check("track_particles() returned")
        else:
            ref = RefPart().set_species("electron").set_kin_energy_MeV(25.0)
            sim.track_reference(ref)
            check(f"track_reference() returned, s = {ref.s:.6g} m")
        check("calling finalize()")
        try:
            sim.finalize()
            if amr.initialized():
                # sim.finalize() shuts down only an AMReX that ImpactX itself started
                amr.finalize()
        except RuntimeError as err:
            if str(err) != UNUSED_ERROR:
                raise
            check(f"finalize() raised RuntimeError: {err}")
            # Leave without the simulation object's destructor, which would finalize a second time
            # after AMReX's throwing finalization.
            sys.stdout.flush()
            os._exit(FINALIZE_RAISED)
        check("finalize() returned")


    def status(code):
        if code < 0:
            return f"status={code} (signal {-code}, {signal.Signals(-code).name})"
        if code == FINALIZE_RAISED:
            return f"status={code} (finalize() raised RuntimeError: {UNUSED_ERROR})"
        if code == WARNING_RAISED:
            return f"status={code} (track_particles() raised RuntimeError on priority 'high' warning)"
        return f"status={code}"


    def run(tmp, case, unused):
        """Child process for case in its own directory: (exit status, CHECK lines, unused key listed)."""
        work = os.path.join(tmp, case)
        os.mkdir(work)
        with open(os.path.join(work, "inputs.in"), "w") as f:
            f.write(LATTICE + (UNUSED_LINE + "\n" if unused else ""))
        proc = subprocess.run(
            [sys.executable, os.path.abspath(__file__), "--child", case, str(int(unused))],
            cwd=work,
            check=False,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=120,
        )
        lines = proc.stdout.splitlines()
        # only the child's own CHECK lines; AMReX banners and profiler tables are left out
        checks = [ln for ln in lines if ln.startswith("CHECK ")]
        # AMReX lists keys that nothing read under "Unused ParmParse Variables:" as [TOP]::<key>
        listed = any(ln.strip().startswith(f"[TOP]::{UNUSED}(") for ln in lines)
        if case.startswith("warning-"):
            valid = (
                proc.returncode == WARNING_RAISED
                and "CHECK track_particles() raised RuntimeError on priority 'high' warning" in checks
            ) or (proc.returncode == 0 and "CHECK track_particles() returned" in checks)
            if proc.returncode >= 0 and not valid:
                raise RuntimeError(f"{case} failed: {status(proc.returncode)}\n{proc.stdout[-3000:]}")
            return proc.returncode, checks, listed
        # A child that is not killed by a signal tracks through the drift and either finalizes or
        # exits after finalize() raised; anything else is a failed run, not an outcome.
        tracked = f"CHECK track_reference() returned, s = {DS:g} m" in checks
        if proc.returncode >= 0 and not (tracked and proc.returncode in (0, FINALIZE_RAISED)):
            raise RuntimeError(f"{case} failed: {status(proc.returncode)}\n{proc.stdout[-3000:]}")
        return proc.returncode, checks, listed


    def flag_read(checks, stage, prop="abort_on_unused_inputs"):
        """The child's reading of the property at stage, as 'read <stage> -> <value or error>'."""
        prefix = f"CHECK {prop} {stage} -> "
        value = next((ln.removeprefix(prefix) for ln in checks if ln.startswith(prefix)), "no value")
        return f"read {stage} -> {value}"


    def evaluate(case, code, checks, listed):
        """(observed, expected, whether the observation is the expected one) for one case."""
        yes = "yes" if listed else "no"
        if case == "setter-before-init":
            # documented: 1 makes the run fail at completion when an input was never read
            crashed_in_setter = code < 0 and checks[-1].startswith("CHECK setting")
            stop = ", the setter did not return" if crashed_in_setter else ""
            return f"{status(code)}{stop}", RAISES, code == FINALIZE_RAISED
        if case == "warning-setter-before-init":
            crashed_in_setter = code < 0 and checks[-1].startswith("CHECK setting")
            stop = ", the setter did not return" if crashed_in_setter else ""
            return f"{status(code)}{stop}", WARNING_EXPECTED, code == WARNING_RAISED
        if case == "warning-setter-after-init":
            read = flag_read(checks, "after the setter", prop="abort_on_warning_threshold")
            expected = f"read after the setter -> 'high' (str), {WARNING_EXPECTED}"
            return f"{read}, {status(code)}", expected, read.endswith("-> 'high' (str)") and code == WARNING_RAISED
        if case == "default-getter":
            read = flag_read(checks, "after init_grids()")
            expected = "read after init_grids() -> 0 (int), the documented default"
            return read, expected, read.endswith("-> 0 (int)")
        if case == "default-unused":
            observed = f"unused key listed {yes}, {status(code)}"
            expected = "unused key listed yes, status=0 (the default 0 does not enforce the check)"
            return observed, expected, listed and code == 0
        if case == "setter-after-init":
            read = flag_read(checks, "after the setter")
            return f"{read}, unused key listed {yes}, {status(code)}", RAISES, code == FINALIZE_RAISED
        if case == "amrex-startup-flag-clean":
            read = flag_read(checks, "after amrex.initialize()")
            expected = "read after amrex.initialize() -> 1 (int), status=0 (every key read)"
            return f"{read}, {status(code)}", expected, read.endswith("-> 1 (int)") and code == 0
        if case == "amrex-startup-flag-unused":
            observed = f"unused key listed {yes}, {status(code)}"
            return observed, f"unused key listed yes, {RAISES}", listed and code == FINALIZE_RAISED
        # amrex-startup-flag-late-disable
        read = flag_read(checks, "after the setter")
        expected = "status=0, finalize() returns as with 0 at startup"
        return f"{read}, {status(code)}", expected, code == 0


    if __name__ == "__main__" and sys.argv[1:2] == ["--child"]:
        child(sys.argv[2], sys.argv[3] == "1")
        sys.exit(0)

    print(f"impactx {impactx.__version__}")
    print("inputs file: " + "; ".join(LATTICE.splitlines()) + f"; unused key: {UNUSED_LINE}")
    print(f"reference particle: electron, kinetic energy 25 MeV; expected path length s = {DS:g} m")
    defects = []
    with tempfile.TemporaryDirectory() as tmp:
        for case, (text, unused, control) in CASES.items():
            code, checks, listed = run(tmp, case, unused)
            print(f"=== {case}: new ImpactX object, {text}, track, finalize()")
            for ln in checks:
                print(f"  {ln}")
            observed, expected, ok = evaluate(case, code, checks, listed)
            label = f"{case} (control)" if control else case
            print(f"{label}: observed={observed}; expected={expected}")
            if control and not ok:
                raise RuntimeError(f"control {case} failed")
            if not ok:
                defects.append(case)
    tested = sum(not control for _text, _unused, control in CASES.values())
    print(
        f"cases that differ from the documented behavior: {len(defects)} of {tested} "
        f"({', '.join(defects) or 'none'}); expected 0"
    )
    print("DEFECT REPRODUCED" if defects else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-fable-5-2`</span> | high | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-sol`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |

