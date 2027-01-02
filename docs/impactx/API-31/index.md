---
title: "API-31: Bundled Python Thermal benchmark fails on a nonexistent w_halo keyword and elements.Constf class"
hide:
  - toc
---

# API-31 — Bundled Python Thermal benchmark fails on a nonexistent `w_halo` keyword and `elements.Constf` class

| | |
|---|---|
| Code | [ImpactX](../index.md) · Python API |
| Priority | P4 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Source | [`examples/epac2004_benchmarks/run_thermal.py#L37-L53`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/examples/epac2004_benchmarks/run_thermal.py#L37-L53)<br>[distribution binding](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/distribution.cpp#L144-L155)<br>[element binding](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/elements.cpp#L1061)<br>[`Thermal(*, k, kT, kT_halo, normalize, normalize_halo, halo=0.0)`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L1117)<br>[`ConstF`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L2009)<br>[README](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/examples/epac2004_benchmarks/README.rst#L99-L108)<br>[`examples/CMakeLists.txt`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/examples/CMakeLists.txt#L1008-L1032) |

Running the bundled Python Thermal benchmark, `examples/epac2004_benchmarks/run_thermal.py`, stops with a `TypeError` before any particle is generated: it passes `w_halo=0.0` to `distribution.Thermal`, whose documented keyword is `halo`. With that keyword corrected, it stops with an `AttributeError` at `elements.Constf`, a class named `ConstF`. With both names corrected, the script runs to completion, and its initial and final beam moments agree with the reference values of the benchmark's analysis script within its tolerances.

Run `python API-31.py`.

??? example "Reproducer: API-31.py"

    [Download API-31.py](API-31.py)

    ```python
    """API-31: Bundled Python Thermal benchmark fails on a nonexistent `w_halo` keyword and `elements.Constf` class

    Running the bundled Python Thermal benchmark, `examples/epac2004_benchmarks/run_thermal.py`, stops with a `TypeError` before any particle is generated: it passes `w_halo=0.0` to `distribution.Thermal`, whose documented keyword is `halo`. With that keyword corrected, it stops with an `AttributeError` at `elements.Constf`, a class named `ConstF`. With both names corrected, the script runs to completion, and its initial and final beam moments agree with the reference values of the benchmark's analysis script within its tolerances.

    Setup: `IMPACTX_SOURCE` set to a clone of BLAST-ImpactX/impactx; the script runs the
    benchmark from it and reads the reference values of its analysis script.

    The script calls the `distribution.Thermal` constructor with each keyword and looks up both class
    names. It runs the unmodified benchmark, the benchmark with `w_halo` corrected, and the benchmark
    with both names corrected, each in its own process and directory, and reports where each run stops.
    For the completed run it computes the initial and final beam moments from the openPMD HDF5 output as
    `analysis_thermal.py` does and compares them with that script's reference values and tolerances.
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

    import ast
    import re
    import subprocess
    import sys
    import tempfile
    from pathlib import Path

    import h5py
    import impactx
    import numpy as np
    from impactx import distribution, elements

    BENCHMARK = "examples/epac2004_benchmarks"
    MOMENTS = ("sigx", "sigy", "sigt", "emittance_x", "emittance_y", "emittance_t")
    # The benchmark's Thermal arguments (run_thermal.py, distribution.Thermal call)
    THERMAL = dict(
        k=6.283185307179586, kT=36.0e-6, kT_halo=36.0e-6, normalize=0.41604661, normalize_halo=0.0
    )


    def construct(**kwargs):
        try:
            distribution.Thermal(**kwargs)
        except TypeError as err:
            first = (
                str(err).splitlines()[0].removesuffix(" The following argument types are supported:")
            )
            return f"TypeError: {first}"
        return "constructs Thermal"


    def tolerances(text):
        """(reference values, rtol) of each np.allclose check of analysis_thermal.py, in file order."""
        names, checks = {}, []
        for stmt in ast.parse(text).body:
            if (
                isinstance(stmt, ast.Assign)
                and len(stmt.targets) == 1
                and isinstance(stmt.targets[0], ast.Name)
            ):
                target = stmt.targets[0].id
                if target == "num_particles":
                    names[target] = ast.literal_eval(stmt.value)
                elif target == "rtol":
                    # rtol = <c> * num_particles**-0.5; keep the expression text for the printout
                    expr = ast.get_source_segment(text, stmt.value)
                    value = eval(
                        compile(ast.Expression(stmt.value), "analysis_thermal.py", "eval"),
                        {"__builtins__": {}},
                        names,
                    )
                    names[target] = (value, expr)
            elif (
                isinstance(stmt, ast.Assert)
                and isinstance(stmt.test, ast.Call)
                and getattr(stmt.test.func, "attr", "") == "allclose"
            ):
                checks.append((ast.literal_eval(stmt.test.args[1]), *names["rtol"]))
        return names["num_particles"], checks


    def run(folder, text):
        """Run one version of the benchmark in its own process and directory."""
        folder.mkdir()
        (folder / "run_thermal.py").write_text(text)
        proc = subprocess.run(
            [sys.executable, "run_thermal.py"],
            cwd=folder,
            capture_output=True,
            text=True,
            timeout=600,
            check=False,
        )
        if proc.returncode == 0:
            return proc.returncode, "completes"
        lines = proc.stderr.splitlines()
        frames = re.findall(r'File "[^"]*run_thermal\.py", line (\d+)', proc.stderr)
        errors = [ln for ln in lines if re.match(r"[A-Za-z]+Error: ", ln)]
        if not frames or not errors:
            raise RuntimeError(
                f"run stopped without a Python exception: exit {proc.returncode}\n{proc.stderr[-2000:]}"
            )
        error = errors[-1].removesuffix(" The following argument types are supported:")
        invoked = [ln.strip() for ln in lines if ln.startswith("Invoked with:")]
        return (
            proc.returncode,
            f"{error} (raised at line {frames[-1]}){' ' + invoked[0] if invoked else ''}",
        )


    def moments(beam):
        """sigx, sigy, sigt, emittance_x, emittance_y, emittance_t as get_moments() of analysis_thermal.py.

        sig = sqrt(<(u - <u>)^2>) with population (ddof=0) moments, as scipy.stats.moment(u, 2), and the
        rms emittance eps = sqrt(sig_u^2 sig_p^2 - <(u - <u>)(p - <p>)>^2), as DataFrame.cov(ddof=0).
        openPMD records are multiplied by their unitSI, as openpmd_api's to_df() does.
        """
        sig, eps = [], []
        for axis in "xyt":
            u = beam["position"][axis][()] * beam["position"][axis].attrs["unitSI"]
            p = beam["momentum"][axis][()] * beam["momentum"][axis].attrs["unitSI"]
            cov = np.mean((u - u.mean()) * (p - p.mean()))
            sig.append(np.var(u) ** 0.5)
            eps.append((np.var(u) * np.var(p) - cov**2) ** 0.5)
        return sig + eps


    def fmt(values):
        return " ".join(f"{n}={v:.6e}" for n, v in zip(MOMENTS, values))


    root = os.environ.get("IMPACTX_SOURCE")
    if not root:
        sys.exit("Set IMPACTX_SOURCE to a clone of BLAST-ImpactX/impactx")
    shipped = (Path(root) / BENCHMARK / "run_thermal.py").read_text()
    analysis = (Path(root) / BENCHMARK / "analysis_thermal.py").read_text()
    installed = Path(impactx.__file__).parent / BENCHMARK / "run_thermal.py"

    print(f"impactx {impactx.__version__}, h5py {h5py.__version__}, numpy {np.__version__}")
    names_at = {
        pattern: [i for i, line in enumerate(shipped.splitlines(), 1) if pattern in line]
        for pattern in ("w_halo=", "elements.Constf(", "sim.add_particles(")
    }
    print(
        f"{BENCHMARK}/run_thermal.py: w_halo= at lines {names_at['w_halo=']}, elements.Constf( at lines "
        f"{names_at['elements.Constf(']}, first sim.add_particles( at line {names_at['sim.add_particles('][0]}; "
        f"copy shipped in the installed package identical: {installed.is_file() and installed.read_text() == shipped}"
    )

    # Constructor and class lookups, no simulation. The binding names the halo weight `halo`
    # (distribution.cpp, py::arg("halo")=0.0; python.rst documents Thermal(..., halo=0.0)) and binds
    # the constant-focusing element as "ConstF".
    doc = distribution.Thermal.__init__.__doc__
    if doc is None:
        raise RuntimeError("distribution.Thermal.__init__ has no signature docstring")
    signature = doc.splitlines()[0]
    keywords = re.findall(r"(\w+): typing", signature)
    observed = construct(**THERMAL, w_halo=0.0)
    control = construct(**THERMAL, halo=0.0)
    if control != "constructs Thermal" or not hasattr(elements, "ConstF"):
        raise RuntimeError(
            f"control failed: halo=0.0 -> {control}; hasattr ConstF {hasattr(elements, 'ConstF')}"
        )
    print(
        f"distribution.Thermal(..., w_halo=0.0): observed={observed}; expected=TypeError, the keywords are {keywords}"
    )
    print(
        f"distribution.Thermal(..., halo=0.0) (control): observed={control}; expected=constructs Thermal"
    )
    print(
        f"elements lookup: observed hasattr(elements, 'Constf')={hasattr(elements, 'Constf')}, "
        f"hasattr(elements, 'ConstF')={hasattr(elements, 'ConstF')}; expected False, True (class bound as ConstF)"
    )

    # The two corrections; every other line of the benchmark is unchanged.
    halo_fixed = shipped.replace("w_halo=0.0", "halo=0.0")
    both_fixed = halo_fixed.replace("elements.Constf(", "elements.ConstF(")

    num_particles, checks = tolerances(analysis)
    if len(checks) != 2:
        raise RuntimeError(
            f"expected the initial and final checks of analysis_thermal.py, found {len(checks)}"
        )

    with tempfile.TemporaryDirectory() as tmp:
        status, observed = run(Path(tmp, "shipped"), shipped)
        print(f"unmodified benchmark: observed=exit {status}, {observed}; expected=exit 0, completes")
        reproduced = status != 0
        status, observed = run(Path(tmp, "halo"), halo_fixed)
        print(
            f"benchmark with w_halo= corrected to halo=: observed=exit {status}, {observed}; expected=exit 0, completes"
        )
        status, observed = run(Path(tmp, "both"), both_fixed)
        print(
            f"benchmark with both names corrected (control): observed=exit {status}, {observed}; expected=exit 0, completes"
        )
        if status != 0:
            raise RuntimeError("the benchmark with both names corrected does not complete")

        # Initial beam: iteration 1; final beam: the last iteration (analysis_thermal.py)
        with h5py.File(Path(tmp, "both", "diags/openPMD/monitor.h5"), "r") as f:
            iterations = sorted(int(i) for i in f["data"])
            beams = [
                (1, f["data/1/particles/beam"]),
                (iterations[-1], f[f"data/{iterations[-1]}/particles/beam"]),
            ]
            for label, (reference, rtol, rtol_expr), (iteration, beam) in zip(
                ("initial", "final"), checks, beams
            ):
                count = beam["position"]["x"].shape[0]
                values = moments(beam)
                # np.allclose(values, reference, rtol=rtol, atol=0.0): |v - r| <= rtol |r| for every moment
                rel = [abs(v - r) / abs(r) for v, r in zip(values, reference)]
                worst = int(np.argmax(rel))
                within = count == num_particles and max(rel) <= rtol
                print(
                    f"both corrected, {label} beam (iteration {iteration}, {count} particles): observed {fmt(values)}"
                )
                print(f"  expected (analysis_thermal.py reference values) {fmt(reference)}")
                print(
                    "  |relative deviation| "
                    + " ".join(f"{n}={d:.4f}" for n, d in zip(MOMENTS, rel))
                    + f"; largest {rel[worst]:.4f} ({MOMENTS[worst]}) vs rtol = {rtol_expr} = {rtol:.4f} "
                    + f"with num_particles = {num_particles}: "
                    + ("within tolerance" if within else "OUT OF TOLERANCE")
                )
                if not within:
                    raise RuntimeError(
                        f"the corrected benchmark fails the {label} check of analysis_thermal.py"
                    )

    print("DEFECT REPRODUCED" if reproduced else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">w_halo keyword</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-29</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |
| Confirmed<br><small class="bb-scope">w_halo keyword and elements.Constf</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |

