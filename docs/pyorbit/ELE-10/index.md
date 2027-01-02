---
title: "ELE-10: Shipped orbit.fieldtracker.TeapotFieldTrackerNode cannot be imported"
hide:
  - toc
---

# ELE-10 — Shipped `orbit.fieldtracker.TeapotFieldTrackerNode` cannot be imported

| | |
|---|---|
| Code | [PyORBIT](../index.md) · Elements and apertures |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on PyORBIT commit [`db37736`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/db377365e58e), committed 2026-12-29 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Issue | [[gh:https://github.com/PyORBIT-Collaboration/PyORBIT3/issues/103]] |
| Source | [`TeapotFieldTrackerNode.py#L18`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/fieldtracker/TeapotFieldTrackerNode.py#L18)<br>[`TeapotFieldTrackerNode.py#L26-L35`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/fieldtracker/TeapotFieldTrackerNode.py#L26-L35)<br>[`TeapotFieldTrackerNode.py#L37-L40`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/fieldtracker/TeapotFieldTrackerNode.py#L37-L40)<br>[`wrap_fieldtracker.cc#L53-L69`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/src/orbit/FieldTracker/wrap_fieldtracker.cc#L53-L69)<br>[`wrap_fieldtracker.cc#L114-L119`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/src/orbit/FieldTracker/wrap_fieldtracker.cc#L114-L119)<br>[`meson.build#L4-L14`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/fieldtracker/meson.build#L4-L14)<br>[`__init__.py#L6-L9`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/fieldtracker/__init__.py#L6-L9)<br>[`TeapotFieldLatticeModifications.py#L11`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/fieldtracker/TeapotFieldLatticeModifications.py#L11) |

`orbit.fieldtracker.TeapotFieldTrackerNode`, the installed module that wraps the 3D field-map tracker `FieldTracker` as a TEAPOT lattice node, imports the native class with `from fieldtracker import FieldTracker`, but no top-level module `fieldtracker` exists; the class lives in `orbit.core.fieldtracker`. Every import of the module therefore raises `ModuleNotFoundError`, and the node cannot be used. With that import corrected, its constructor raises `NameError` for the undefined `name`, and it also passes the undefined `order` and `apflag` to `FieldTracker`. The parent package `orbit.fieldtracker` imports correctly, and the native tracker moves a particle through a 0.2 m zero-field map along a straight line.

Run `python ELE-10.py`.

??? example "Reproducer: ELE-10.py"

    [Download ELE-10.py](ELE-10.py)

    ```python
    """ELE-10: Shipped `orbit.fieldtracker.TeapotFieldTrackerNode` cannot be imported

    `orbit.fieldtracker.TeapotFieldTrackerNode`, the installed module that wraps the 3D field-map tracker `FieldTracker` as a TEAPOT lattice node, imports the native class with `from fieldtracker import FieldTracker`, but no top-level module `fieldtracker` exists; the class lives in `orbit.core.fieldtracker`. Every import of the module therefore raises `ModuleNotFoundError`, and the node cannot be used. With that import corrected, its constructor raises `NameError` for the undefined `name`, and it also passes the undefined `order` and `apflag` to `FieldTracker`. The parent package `orbit.fieldtracker` imports correctly, and the native tracker moves a particle through a 0.2 m zero-field map along a straight line.

    The script imports the module, then loads its installed source with only the import line changed to `orbit.core.fieldtracker` and builds the node. As a control it imports the parent package and tracks one particle with the native `FieldTracker` through a 0.2 m field map of zero field on a 5 × 5 × 5 grid, where the expected result is a straight line: slopes unchanged and each position moved by the length times its slope.
    """

    import importlib.util
    import itertools
    import os
    import sys

    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(_v, "1")
    import tempfile

    import orbit.fieldtracker
    from orbit.core.bunch import Bunch
    from orbit.core.fieldtracker import FieldTracker

    sys.stdout.reconfigure(line_buffering=True)  # keep order with the native tracker's own output
    MODULE = "orbit.fieldtracker.TeapotFieldTrackerNode"
    broken = []
    try:
        importlib.import_module(MODULE)
        print(f"[import {MODULE}] imported; expected import")
    except ModuleNotFoundError as exc:
        installed = importlib.util.find_spec(MODULE) is not None
        print(
            f"[import {MODULE}] ModuleNotFoundError: {exc}; expected import (module file installed: {installed})"
        )
        broken.append(exc.name == "fieldtracker")

    # The installed source with only the import corrected, loaded as a module from a temporary file; then the constructor.
    with open(importlib.util.find_spec(MODULE).origin) as f:
        source = f.read()
    assert source.count("from fieldtracker import FieldTracker") == 1
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "corrected_node.py")
        with open(path, "w") as f:
            f.write(
                source.replace(
                    "from fieldtracker import FieldTracker",
                    "from orbit.core.fieldtracker import FieldTracker",
                )
            )
        spec = importlib.util.spec_from_file_location("corrected_node", path)
        corrected = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(corrected)
    try:
        corrected.TeapotFieldTrackerNode(
            1.0,
            1.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.2,
            0.0,
            0.2,
            0.01,
            4,
            1e-12,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            Bunch(),
            "map.txt",
        )
        print("[corrected import, TeapotFieldTrackerNode(...)] node built; expected a node")
    except NameError as exc:
        print(f"[corrected import, TeapotFieldTrackerNode(...)] NameError: {exc}; expected a node")
        broken.append(exc.name == "name")

    # Control: the native tracker through a zero field. The map lists nx ny nz, six column descriptions and a
    # terminator, then x, y, z in cm and Bx, By, Bz in gauss; the tracker takes x, x' in mm and mrad and writes its
    # trajectory files into the working directory.
    here = os.getcwd()
    with tempfile.TemporaryDirectory() as d:
        os.chdir(d)
        path = os.path.join(d, "zero-field.txt")
        lines = ["5 5 5 0", "1 x cm", "2 y cm", "3 z cm", "4 Bx gauss", "5 By gauss", "6 Bz gauss", "0"]
        lines += [
            f"{x} {y} {z} 0 0 0"
            for x, y, z in itertools.product(
                (-10, -5, 0, 5, 10), (-10, -5, 0, 5, 10), (-1, 4.5, 10, 15.5, 21)
            )
        ]
        with open(path, "w") as f:
            f.write("\n".join(lines) + "\n")
        b = Bunch()
        b.charge(-1.0)
        b.getSyncParticle().kinEnergy(1.0)
        b.addParticle(1.0, 0.4, -2.0, -0.3, 0.0, 0.0)
        FieldTracker(
            1.0,
            1.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.2,
            0.0,
            0.2,
            0.01,
            4,
            1e-12,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            b,
            path,
        ).trackBunch(b)
        os.chdir(here)
    got = (b.x(0), b.xp(0), b.y(0), b.yp(0))
    want = (1.0 + 0.2 * 0.4, 0.4, -2.0 + 0.2 * -0.3, -0.3)
    control_ok = orbit.fieldtracker.FieldTracker is FieldTracker and all(
        abs(g - w) < 1e-12 for g, w in zip(got, want)
    )
    print(
        f"[control, orbit.fieldtracker imported; native FieldTracker, 0.2 m of zero field] (x, x', y, y') observed "
        f"({got[0]:.6f}, {got[1]:.6f}, {got[2]:.6f}, {got[3]:.6f}) mm, mrad; expected ({want[0]:.6f}, {want[1]:.6f}, {want[2]:.6f}, {want[3]:.6f}) (straight line)"
    )
    print("DEFECT REPRODUCED" if broken == [True, True] and control_ok else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">import failure</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-07</span> | main (`28df66018aeb`), source, serial, CPU, double |
| Found<br><small class="bb-scope">undefined names</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-07</span> | main (`28df66018aeb`), source reading |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-sol`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | main (`1f7fce37f08f`), source, serial, CPU, double |

