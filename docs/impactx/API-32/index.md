---
title: "API-32: RefPart.z documentation identifies longitudinal y"
hide:
  - toc
---

# API-32 — `RefPart.z` documentation identifies longitudinal y

| | |
|---|---|
| Code | [ImpactX](../index.md) · Python API |
| Priority | P5 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Source | [`ReferenceParticle.cpp#L25`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/ReferenceParticle.cpp#L25)<br>[`RefPart.z`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L905-L907)<br>[`ReferenceParticle.H#L37`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/ReferenceParticle.H#L37)<br>[`z_ref`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/dataanalysis/dataanalysis.rst#L38)<br>[`Drift`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/Drift.H#L184)<br>[`Sbend`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/Sbend.H#L276) |

The help text of the reference-particle attribute `RefPart.z`, shown by `help()`, the installed type stubs and the Python manual, reads "longitudinal position y". The attribute holds the longitudinal position z, as the C++ header and the data-analysis manual state: tracking the reference through a 1.250 m drift increases `RefPart.z` by 1.250 m and leaves `y` at zero, and a 30° sector bend of radius 4 m advances it by ρ sin θ = 2.000 m. Tracking is unaffected.

Run `python API-32.py`.

??? example "Reproducer: API-32.py"

    [Download API-32.py](API-32.py)

    ```python
    """API-32: `RefPart.z` documentation identifies longitudinal y

    The help text of the reference-particle attribute `RefPart.z`, shown by `help()`, the installed type stubs and the Python manual, reads "longitudinal position y". The attribute holds the longitudinal position z, as the C++ header and the data-analysis manual state: tracking the reference through a 1.250 m drift increases `RefPart.z` by 1.250 m and leaves `y` at zero, and a 30° sector bend of radius 4 m advances it by ρ sin θ = 2.000 m. Tracking is unaffected.

    Setup: `IMPACTX_SOURCE` set to a clone of BLAST-ImpactX/impactx; the script reads the
    Python and data-analysis manuals and the reference-particle header from it.

    The script prints the entry for `z` in the `help(RefPart)` text, in the installed type stubs and in
    the Python manual, with the entries for `x` and `y` as controls, and the header comment and
    data-analysis manual line that define the attribute. It then tracks the reference particle through a
    1.25 m drift and through a 30° sector bend of radius 4 m, each in its own process, and compares the
    changes of `RefPart.z`, `x`, `y` and `s` with the closed-form geometry of each element.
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
    import json
    import math
    import pydoc
    import re
    import subprocess
    import sys
    import tempfile
    from pathlib import Path

    import impactx

    DRIFT_L = 1.25  # m
    RHO, THETA = 4.0, math.pi / 6  # sector bend radius in m and bending angle (30 degrees)
    AXES = ("x", "y", "z")
    KEYS = (("dz", "z"), ("|dx|", "x"), ("dy", "y"), ("ds", "s"))  # printed name, coordinate


    def child(case):
        """One simulation: track the reference particle through one element; print s, x, y, z before and after."""
        from impactx import ImpactX, elements

        sim = ImpactX()
        try:
            sim.space_charge = False
            sim.diagnostics = False
            sim.slice_step_diagnostics = False
            sim.init_grids()
            ref = sim.beam.ref
            ref.set_species("electron").set_kin_energy_MeV(230.0)
            if case == "drift":
                sim.lattice.append(elements.Drift(ds=DRIFT_L))
            else:
                sim.lattice.append(elements.Sbend(ds=RHO * THETA, rc=RHO))
            before = [ref.s, ref.x, ref.y, ref.z]
            sim.track_reference(ref)
            after = [ref.s, ref.x, ref.y, ref.z]
            print("RESULT " + json.dumps({"before": before, "after": after}), flush=True)
        finally:
            sim.finalize()


    def track(case, tmp):
        proc = subprocess.run(
            [sys.executable, os.path.abspath(__file__), "--child", case],
            cwd=tmp,
            capture_output=True,
            text=True,
            timeout=300,
            check=False,
        )
        result = [ln for ln in proc.stdout.splitlines() if ln.startswith("RESULT ")]
        if proc.returncode != 0 or len(result) != 1:
            raise RuntimeError(
                f"{case}: exit {proc.returncode}\n{proc.stdout[-2000:]}\n{proc.stderr[-2000:]}"
            )
        r = json.loads(result[0][len("RESULT ") :])
        return {k: b - a for k, a, b in zip(("s", "x", "y", "z"), r["before"], r["after"])}


    def help_entries(cls):
        """Help text of each data attribute, as help(cls) lists it under the data descriptors."""
        lines = [ln.lstrip(" |").rstrip() for ln in pydoc.plain(pydoc.render_doc(cls)).splitlines()]
        start = lines.index("Data descriptors defined here:")
        return {n: lines[lines.index(n, start) + 1].strip() for n in AXES}


    def stub_entries(path):
        """Docstrings of the RefPart properties in the installed type stub."""
        tree = ast.parse(path.read_text())
        cls = next(n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == "RefPart")
        getters = {
            f.name: ast.get_docstring(f)
            for f in cls.body
            if isinstance(f, ast.FunctionDef)
            and any(isinstance(d, ast.Name) and d.id == "property" for d in f.decorator_list)
        }
        return {n: getters[n] for n in AXES}


    def manual_entries(lines):
        """(line number, text) of each RefPart property in python.rst: the first nonblank line after its directive."""
        start = lines.index(".. py:class:: impactx.RefPart")
        out = {}
        for n in AXES:
            i = lines.index(f"   .. py:property:: {n}", start)
            j = next(k for k in range(i + 1, len(lines)) if lines[k].strip())
            out[n] = (j + 1, lines[j].strip())
        return out


    def names_z(text):
        return re.search(r"\bposition z\b", text) is not None


    if __name__ == "__main__" and sys.argv[1:2] == ["--child"]:
        child(sys.argv[2])
        sys.exit(0)

    root = os.environ.get("IMPACTX_SOURCE")
    if not root:
        sys.exit("Set IMPACTX_SOURCE to a clone of BLAST-ImpactX/impactx")
    root = Path(root)

    print(f"impactx {impactx.__version__}")

    # Contract: the C++ member comment and the data-analysis manual's list of reference attributes
    header = (root / "src/particles/ReferenceParticle.H").read_text().splitlines()
    h = next(i for i, ln in enumerate(header) if re.search(r"ParticleReal z = 0\.0;", ln))
    analysis = (root / "docs/source/dataanalysis/dataanalysis.rst").read_text().splitlines()
    a = next(i for i, ln in enumerate(analysis) if ln.startswith("* ``z_ref``"))
    contract = [header[h].split("///<")[1].strip(), analysis[a].removeprefix("* ``z_ref`` ").strip()]
    if not all(names_z(text) for text in contract):
        raise RuntimeError(f"the header and data-analysis manual no longer name z: {contract}")
    print(f"contract src/particles/ReferenceParticle.H line {h + 1}: RefPart::z {contract[0]!r}")
    print(f"contract docs/source/dataanalysis/dataanalysis.rst line {a + 1}: z_ref {contract[1]!r}")

    stub = Path(impactx.__file__).parent / "impactx_pybind" / "__init__.pyi"
    manual = manual_entries((root / "docs/source/usage/python.rst").read_text().splitlines())
    texts = {
        "help(RefPart)": {n: (None, t) for n, t in help_entries(impactx.RefPart).items()},
        "installed stub impactx_pybind/__init__.pyi": {
            n: (None, t) for n, t in stub_entries(stub).items()
        },
        "docs/source/usage/python.rst": manual,
    }
    failures = 0
    for source, entries in texts.items():
        for n in AXES:
            line, text = entries[n]
            where = f"{source}{f' line {line}' if line else ''} RefPart.{n}"
            if n == "z":
                # the same text with the axis letter of the attribute, as the contract lines above name it
                expected = re.sub(r"\bposition \w\b", "position z", text)
                failures += not names_z(text)
                print(
                    f"{where}: observed={text!r}; expected={expected!r} (the attribute holds the longitudinal position z)"
                )
            else:
                print(f"{where} (control): observed={text!r}; expected names axis {n}")

    # Tracking: RefPart.z is the longitudinal coordinate. Drift of length L along z: dz = L, dx = dy = 0,
    # ds = L. Sector bend of radius rho through angle theta in the horizontal plane: the reference moves
    # on a circular arc, dz = rho sin(theta), |dx| = rho (1 - cos(theta)), dy = 0, ds = rho theta.
    expected = {
        "drift": dict(s=DRIFT_L, x=0.0, y=0.0, z=DRIFT_L),
        "bend": dict(s=RHO * THETA, x=RHO * (1 - math.cos(THETA)), y=0.0, z=RHO * math.sin(THETA)),
    }
    labels = {
        "drift": f"Drift L = {DRIFT_L} m (dz = L, dx = dy = 0, ds = L)",
        "bend": f"Sbend rho = {RHO} m, theta = 30 deg (dz = rho sin(theta), |dx| = rho (1 - cos(theta)), dy = 0, ds = rho theta)",
    }
    with tempfile.TemporaryDirectory() as tmp:
        for case in ("drift", "bend"):
            d = track(case, tmp)
            d["x"] = abs(d["x"])
            residual = max(abs(d[k] - expected[case][k]) for k in d)
            print(
                f"{labels[case]}: observed "
                + " ".join(f"{k}={d[key]:.12f}" for k, key in KEYS)
                + "; expected "
                + " ".join(f"{k}={expected[case][key]:.12f}" for k, key in KEYS)
                + f"; max |residual| {residual:.1e} m"
            )
            if residual > 1e-12:
                raise RuntimeError(f"{case}: the reference does not follow the closed-form geometry")

    print(
        f"user-facing help texts of RefPart.z that do not name z: {failures} of {len(texts)}; expected 0"
    )
    print("DEFECT REPRODUCED" if failures else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-29</span> | 26.10 (`615921c6867c`), ImpactX source: ReferenceParticle.cpp and ReferenceParticle.H, read |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |

