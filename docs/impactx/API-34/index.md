---
title: "API-34: load_inputs_file() segfaults before AMReX initialization"
hide:
  - toc
---

# API-34 — `load_inputs_file()` segfaults before AMReX initialization

| | |
|---|---|
| Code | [ImpactX](../index.md) · Python API |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Discussed in | [[gh:https://github.com/BLAST-ImpactX/impactx/pull/1699]] |
| Source | [`src/python/ImpactX.cpp#L77-L83`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/ImpactX.cpp#L77-L83)<br>[type stub](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/impactx_pybind/__init__.pyi#L662-L669)<br>[`test_impactx_fodo_file`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/tests/python/test_impactx.py#L70-L88)<br>[fixture](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/tests/python/conftest.py#L27-L59)<br>[`ParmParse::addfile`](https://github.com/AMReX-Codes/amrex/blob/72d668eb80d1737e4550a5abf2fca5fcbc8ba637/Src/Base/AMReX_ParmParse.cpp#L1680-L1707)<br>[`IOProcessor()`](https://github.com/AMReX-Codes/amrex/blob/72d668eb80d1737e4550a5abf2fca5fcbc8ba637/Src/Base/AMReX_ParallelDescriptor.H#L278-L292)<br>[`MyProc()`](https://github.com/AMReX-Codes/amrex/blob/72d668eb80d1737e4550a5abf2fca5fcbc8ba637/Src/Base/AMReX_ParallelDescriptor.H#L125-L131)<br>[parallel context](https://github.com/AMReX-Codes/amrex/blob/72d668eb80d1737e4550a5abf2fca5fcbc8ba637/Src/Base/AMReX_ParallelContext.H#L52-L65)<br>[`StartParallel`](https://github.com/AMReX-Codes/amrex/blob/72d668eb80d1737e4550a5abf2fca5fcbc8ba637/Src/Base/AMReX_ParallelDescriptor.cpp#L1166-L1174) |

Calling `load_inputs_file()` on a new `ImpactX` simulation object before AMReX is initialized terminates the Python process with a segmentation fault (signal 11) instead of loading the inputs file or raising an exception. The binding passes the file directly to AMReX's parameter parser, whose serial path looks up the process rank in a parallel context that exists only after initialization. Called after `init_grids()` or `amrex.initialize()`, the same file loads, and its 0.375 m drift lattice carries the reference particle through 0.375 m.

Run `python API-34.py`.

??? example "Reproducer: API-34.py"

    [Download API-34.py](API-34.py)

    ```python
    """API-34: `load_inputs_file()` segfaults before AMReX initialization

    Calling `load_inputs_file()` on a new `ImpactX` simulation object before AMReX is initialized
    terminates the Python process with a segmentation fault (signal 11) instead of loading the inputs
    file or raising an exception. The binding passes the file directly to AMReX's parameter parser,
    whose serial path looks up the process rank in a parallel context that exists only after
    initialization. Called after `init_grids()` or `amrex.initialize()`, the same file loads, and its
    0.375 m drift lattice carries the reference particle through 0.375 m.

    The script writes an inputs file whose lattice is one 0.375 m drift and runs three cases, each in
    its own child process with a new `ImpactX` object: `load_inputs_file()` before any initialization,
    after `init_grids()`, and after `amrex.initialize()` with `init_grids()` following. A child that
    gets past the call builds the lattice from the file, tracks a 25 MeV electron reference particle
    and finalizes; the expected path length is the drift length, and the two later orders are the
    controls. The first case's child ends with signal 11 while the script itself exits normally and
    prints the verdict.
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
    INPUTS = f"lattice.elements = d1\nd1.type = drift\nd1.ds = {DS!r}\n"
    # throw_exception=1 is what ImpactX's own startup sets, so AMReX errors reach Python as exceptions
    AMREX_ARGS = ["amrex.throw_exception=1"]
    CASES = {
        "load-before-init": "new ImpactX object, load_inputs_file(), init_grids(), track, finalize()",
        "load-after-init": "new ImpactX object, init_grids(), load_inputs_file(), track, finalize()",
        "load-with-external-init": (
            "new ImpactX object, amrex.initialize(), load_inputs_file(), init_grids(), track, finalize()"
        ),
    }
    CONTROLS = ("load-after-init", "load-with-external-init")


    def check(text):
        print(f"CHECK {text}", flush=True)


    def init_grids(sim):
        sim.diagnostics = False
        sim.tiny_profiler = False
        sim.init_grids()
        check("init_grids() returned")


    def child(case):
        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))  # no core file from a crashing case
        import amrex.space3d as amr
        from impactx import ImpactX, RefPart

        sim = ImpactX()
        check(f"new ImpactX object, amrex.initialized()={amr.initialized()}")
        if case == "load-after-init":
            init_grids(sim)
        elif case == "load-with-external-init":
            amr.initialize(AMREX_ARGS)
            check("amrex.initialize() returned")
        check(f"calling load_inputs_file(), amrex.initialized()={amr.initialized()}")
        try:
            sim.load_inputs_file("inputs.in")
        except Exception as err:  # noqa: BLE001 -- an exception is an accepted outcome
            check(f"load_inputs_file() raised {type(err).__name__}: {err}")
            return
        check("load_inputs_file() returned")
        if case != "load-after-init":
            init_grids(sim)
        sim.init_lattice_elements_from_inputs()
        ref = RefPart().set_species("electron").set_kin_energy_MeV(25.0)
        sim.track_reference(ref)
        check(f"track_reference() returned, s = {ref.s:.6g} m")
        sim.finalize()
        check(f"finalize() returned, amrex.initialized()={amr.initialized()}")
        if amr.initialized():
            # sim.finalize() leaves a caller-initialized AMReX active
            amr.finalize()


    def status(code):
        if code < 0:
            return f"status={code} (signal {-code}, {signal.Signals(-code).name})"
        return f"status={code}"


    def run(tmp, case):
        """Child process for case in its own directory: (exit status, CHECK lines, output)."""
        work = os.path.join(tmp, case)
        os.mkdir(work)
        with open(os.path.join(work, "inputs.in"), "w") as f:
            f.write(INPUTS)
        proc = subprocess.run(
            [sys.executable, os.path.abspath(__file__), "--child", case],
            cwd=work,
            check=False,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=120,
        )
        # only the child's own CHECK lines; AMReX banners and profiler tables are left out
        checks = [ln for ln in proc.stdout.splitlines() if ln.startswith("CHECK ")]
        return proc.returncode, checks, proc.stdout


    def path_length(checks):
        for ln in checks:
            if ln.startswith("CHECK track_reference() returned, s = "):
                return ln.removeprefix("CHECK track_reference() returned, s = ")
        return None


    if __name__ == "__main__" and sys.argv[1:2] == ["--child"]:
        child(sys.argv[2])
        sys.exit(0)

    print(f"impactx {impactx.__version__}")
    print("inputs file: " + "; ".join(INPUTS.splitlines()))
    print(f"reference particle: electron, kinetic energy 25 MeV; expected path length s = {DS:g} m")
    crashes = 0
    with tempfile.TemporaryDirectory() as tmp:
        for case, text in CASES.items():
            code, checks, out = run(tmp, case)
            print(f"=== {case}: {text}")
            for ln in checks:
                print(f"  {ln}")
            s = path_length(checks)
            loaded = code == 0 and s == f"{DS:g} m" and "CHECK finalize() returned" in checks[-1]
            if case in CONTROLS:
                if not loaded:
                    raise RuntimeError(f"control {case} failed: {status(code)}\n{out[-3000:]}")
                print(
                    f"{case} (control): observed={status(code)}, s = {s}; expected=status=0, s = {DS:g} m"
                )
                continue
            raised = [
                ln.removeprefix("CHECK ")
                for ln in checks
                if ln.startswith("CHECK load_inputs_file() raised")
            ]
            if code < 0:
                crashes += 1
                in_load = checks[-1].startswith("CHECK calling load_inputs_file()")
                observed = status(code) + (", load_inputs_file() did not return" if in_load else "")
            elif code == 0 and raised:
                observed = f"{status(code)}, {raised[0]}"
            elif loaded:
                observed = f"{status(code)}, s = {s}"
            else:
                raise RuntimeError(f"{case} failed: {status(code)}\n{out[-3000:]}")
            print(
                f"{case}: observed={observed}; expected=status=0, the file loaded (s = {DS:g} m) or a "
                "Python exception from load_inputs_file()"
            )
    print(f"loads before initialization that kill the process: {crashes} of 1; expected 0")
    print("DEFECT REPRODUCED" if crashes else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-fable-5-2`</span> | high | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-sol`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |

