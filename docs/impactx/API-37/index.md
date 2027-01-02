---
title: "API-37: Programmable.push is documented as (pc, step) but called with (pc, step, period)"
hide:
  - toc
---

# API-37 — `Programmable.push` is documented as `(pc, step)` but called with `(pc, step, period)`

| | |
|---|---|
| Code | [ImpactX](../index.md) · Python API |
| Priority | P5 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Source | [`docs/source/usage/python.rst#L2460-L2469`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L2460-L2469)<br>[`src/elements/Programmable.H#L154`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/Programmable.H#L154)<br>[`src/elements/Programmable.cpp#L20-L34`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/Programmable.cpp#L20-L34)<br>[`src/python/elements.cpp#L2302-L2308`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/elements.cpp#L2302-L2308)<br>[`beam_particles` and `ref_particle`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L2471-L2489) |

The Python manual documents `Programmable.push` as a two-argument callback `user_defined_function(pc, step)`, omitting the third `period` argument. The C++ implementation, the pybind11 property docstring and the installed type stub all specify a three-argument callback `(pc, step, period)`. Passing a two-argument callback to `Programmable.push` raises `TypeError` ("takes 2 positional arguments but 3 were given") during `track_particles()`, while a three-argument callback runs across every slice and period. The documented signatures of `Programmable.beam_particles` and `Programmable.ref_particle` match runtime.

Run `python API-37.py`.

??? example "Reproducer: API-37.py"

    [Download API-37.py](API-37.py)

    ```python
    """API-37: `Programmable.push` is documented as `(pc, step)` but called with `(pc, step, period)`

    The Python manual documents `Programmable.push` as a two-argument callback
    `user_defined_function(pc, step)`, omitting the third `period` argument. The C++ implementation,
    the pybind11 property docstring and the installed type stub all specify a three-argument callback
    `(pc, step, period)`. Passing a two-argument callback to `Programmable.push` raises `TypeError`
    ("takes 2 positional arguments but 3 were given") during `track_particles()`, while a
    three-argument callback runs across every slice and period. The documented signatures of
    `Programmable.beam_particles` and `Programmable.ref_particle` match runtime.

    Setup: `IMPACTX_SOURCE` set to a clone of BLAST-ImpactX/impactx matching the installed build;
    the script reads the Python manual, the C++ element header and source, and the Python binding
    from it.

    The script parses the `push`, `beam_particles` and `ref_particle` method signatures from
    `docs/source/usage/python.rst`, checks them against the C++ signature, binding docstring,
    runtime `help()` text and installed type stub, and runs four tracking cases in child processes:
    the documented two-argument `push` hook, a three-argument `push` control across two slices and
    two periods, and a control exercising the documented `beam_particles` and `ref_particle` hooks.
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

    import ast
    import json
    import pydoc
    import re
    import subprocess
    import sys
    import tempfile
    from pathlib import Path
    from typing import Any, cast

    import impactx
    import numpy as np


    def run_child(case):
        from impactx import ImpactX, elements

        sim = ImpactX()
        try:
            sim.verbose = 0
            sim.tiny_profiler = False
            sim.memory_profiler = False
            sim.diagnostics = False
            sim.slice_step_diagnostics = False
            sim.space_charge = False
            sim.init_grids()
            ref = sim.beam.ref
            ref.set_species("electron").set_kin_energy_MeV(100.0)
            sim.beam.add_n_particles(
                x=np.array([1.0e-4]),
                y=np.array([0.0]),
                t=np.array([0.0]),
                px=np.array([0.0]),
                py=np.array([0.0]),
                pt=np.array([0.0]),
                qm=ref.qm_ratio_SI,
                bunch_charge=1.0e-12,
            )

            prog = elements.Programmable(ds=0.5, nslice=2)
            calls = []

            if case == "push-2arg":
                def hook_2(pc, step):
                    calls.append((type(pc).__name__, step))

                prog.push = cast(Any, hook_2)
            elif case == "push-3arg":
                def hook_3(pc, step, period):
                    calls.append((type(pc).__name__, step, period))
                    pc.ref.s += 0.25

                prog.push = hook_3
            elif case == "beam-and-ref":
                def ref_hook(refpart):
                    calls.append(("ref", round(refpart.s, 6)))
                    refpart.s += 0.25

                def beam_hook(pti, refpart):
                    calls.append(("beam", type(pti).__name__, round(refpart.s, 6)))

                prog.ref_particle = ref_hook
                prog.beam_particles = beam_hook
            else:
                raise ValueError(f"unknown case {case!r}")

            sim.lattice.append(prog)
            sim.periods = 2
            err_type = None
            err_msg = None
            try:
                sim.track_particles()
            except Exception as exc:  # noqa: BLE001 -- recording raised exception is the check
                err_type = type(exc).__name__
                err_msg = str(exc)

            print(
                "\nRESULT "
                + json.dumps(
                    {
                        "case": case,
                        "error_type": err_type,
                        "error": err_msg,
                        "calls": calls,
                        "s": float(sim.beam.ref.s),
                    }
                ),
                flush=True,
            )
        finally:
            sim.finalize()


    def exec_child(case, tmpdir):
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


    def manual_hook_signatures(rst_path: Path):
        """Extract (line_number, signature, arg_count) for Programmable's three hook properties."""
        lines = rst_path.read_text().splitlines()
        start = next(
            i for i, ln in enumerate(lines) if ln.startswith(".. py:class:: impactx.elements.Programmable")
        )
        end = next(
            (i for i in range(start + 1, len(lines)) if ln_is_class(lines[i])),
            len(lines),
        )
        out = {}
        for prop in ("push", "beam_particles", "ref_particle"):
            p_idx = next(i for i in range(start, end) if lines[i].strip() == f".. py:property:: {prop}")
            m_idx = next(
                i for i in range(p_idx + 1, end) if lines[i].strip().startswith(".. py:method::")
            )
            sig = lines[m_idx].strip().removeprefix(".. py:method::").strip()
            m = re.search(r"\((.*)\)", sig)
            if not m:
                raise RuntimeError(f"cannot parse signature {sig!r}")
            params = [p.strip() for p in m.group(1).split(",") if p.strip()]
            out[prop] = (m_idx + 1, sig, len(params))
        return out


    def ln_is_class(line: str) -> bool:
        return line.startswith(".. py:class::")


    def stub_push_arity(stub_path: Path) -> int:
        tree = ast.parse(stub_path.read_text())
        cls = next(n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == "Programmable")
        for node in cls.body:
            if isinstance(node, ast.FunctionDef) and node.name == "push":
                # Setter has 2 args: (self, arg1: Callable[[...], None])
                if len(node.args.args) == 2 and node.args.args[1].annotation is not None:
                    ann = node.args.args[1].annotation
                    if isinstance(ann, ast.Subscript) and isinstance(ann.slice, ast.Tuple):
                        arg_list = ann.slice.elts[0]
                        if isinstance(arg_list, ast.List):
                            return len(arg_list.elts)
        raise RuntimeError(f"could not determine Programmable.push setter arity in {stub_path}")


    def main():
        root_env = os.environ.get("IMPACTX_SOURCE")
        if not root_env:
            sys.exit("Set IMPACTX_SOURCE to a clone of BLAST-ImpactX/impactx matching the installed build")
        root = Path(root_env)

        print(f"Python {sys.version.split()[0]} ImpactX={impactx.__version__}")

        # Contract from C++ header, C++ invocation, pybind11 binding docstring, help(), and stub
        header_lines = (root / "src/elements/Programmable.H").read_text().splitlines()
        h_idx = next(i for i, ln in enumerate(header_lines) if "m_push;" in ln)
        cpp_lines = (root / "src/elements/Programmable.cpp").read_text().splitlines()
        c_idx = next(i for i, ln in enumerate(cpp_lines) if "m_push(&pc" in ln)
        bind_lines = (root / "src/python/elements.cpp").read_text().splitlines()
        b_idx = next(
            i for i, ln in enumerate(bind_lines) if "hook for push of whole container" in ln
        )

        help_text = " ".join(
            ln.strip()
            for ln in pydoc.plain(pydoc.render_doc(impactx.elements.Programmable.push)).splitlines()
            if "hook for push" in ln
        )
        stub_path = Path(impactx.__file__).parent / "impactx_pybind/elements/__init__.pyi"
        stub_arity = stub_push_arity(stub_path)

        print(f"contract src/elements/Programmable.H line {h_idx + 1}: {header_lines[h_idx].strip()}")
        print(f"contract src/elements/Programmable.cpp line {c_idx + 1}: {cpp_lines[c_idx].strip()}")
        print(f"contract src/python/elements.cpp line {b_idx + 1}: {bind_lines[b_idx].strip()}")
        print(f"contract help(elements.Programmable.push): {help_text!r}")
        print(f"contract installed stub Programmable.push setter arity: {stub_arity}")

        expected_arity = {"push": 3, "beam_particles": 2, "ref_particle": 1}
        sigs = manual_hook_signatures(root / "docs/source/usage/python.rst")
        doc_mismatches = 0
        for prop in ("push", "beam_particles", "ref_particle"):
            lineno, sig, arity = sigs[prop]
            is_ctrl = prop != "push"
            label = f"docs/source/usage/python.rst line {lineno} Programmable.{prop}"
            if is_ctrl:
                print(
                    f"{label} (control): observed={sig!r} (arity={arity}); "
                    f"expected arity={expected_arity[prop]}"
                )
                if arity != expected_arity[prop]:
                    raise RuntimeError(f"control {prop} signature changed: {sig!r}")
            else:
                print(
                    f"{label}: observed={sig!r} (arity={arity}); "
                    f"expected 3 arguments (pc, step, period)"
                )
                if arity != expected_arity[prop]:
                    doc_mismatches += 1

        with tempfile.TemporaryDirectory() as tmp:
            r2 = exec_child("push-2arg", tmp)
            r3 = exec_child("push-3arg", tmp)
            rbr = exec_child("beam-and-ref", tmp)

        print(
            f"live push (pc, step): observed={r2['error_type']}: {r2['error']}; "
            "expected=documented signature runs without TypeError"
        )
        print(
            f"live push (pc, step, period) (control): observed error={r3['error_type']}, "
            f"calls={r3['calls']}, s={r3['s']:.3f} m; expected 4 calls across 2 slices x 2 periods, s=1.000 m"
        )
        print(
            f"live beam_particles (pti, ref) + ref_particle (ref) (control): "
            f"observed error={rbr['error_type']}, call_count={len(rbr['calls'])}, s={rbr['s']:.3f} m; "
            "expected error=None, s=1.000 m"
        )

        if r3["error_type"] is not None or len(r3["calls"]) != 4 or abs(r3["s"] - 1.0) > 1e-12:
            raise RuntimeError(f"3-arg push control failed: {r3}")
        if rbr["error_type"] is not None or abs(rbr["s"] - 1.0) > 1e-12:
            raise RuntimeError(f"beam_particles/ref_particle control failed: {rbr}")

        reproduced = doc_mismatches > 0 and r2["error_type"] == "TypeError"
        print(
            f"documented push signature mismatches runtime: {int(reproduced)} of 1; expected 0"
        )
        print("DEFECT REPRODUCED" if reproduced else "NOT REPRODUCED")


    if __name__ == "__main__":
        if sys.argv[1:2] == ["--child"]:
            run_child(sys.argv[2])
        else:
            main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |

