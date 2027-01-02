---
title: "ELE-11: AddErrorSet reseeds the global RNG when seed_value=None is passed or omitted"
hide:
  - toc
---

# ELE-11 — `AddErrorSet` reseeds the global RNG when `seed_value=None` is passed or omitted

| | |
|---|---|
| Code | [PyORBIT](../index.md) · Elements and apertures |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on PyORBIT commit [`db37736`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/db377365e58e), committed 2026-12-29 |
| Source | [`ErrorNode.py#L1175-L1180`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/errors/ErrorNode.py#L1175-L1180)<br>[`ErrorNode.py#L1243-L1255`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/errors/ErrorNode.py#L1243-L1255)<br>[`ErrorNode.py#L9-L11`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/errors/ErrorNode.py#L9-L11)<br>[`ErrorNode.py#L854-L871`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/errors/ErrorNode.py#L854-L871)<br>[`test_sis18_error_correction.py#L48-L65`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/tests/examples/orbit_correction/test_sis18_error_correction.py#L48-L65) |

`AddErrorSet(lattice, positioni, positionf, setDict, paramsDict, seed_value=None)` adds alignment and field errors to the selected elements, drawing random errors from Python's global `random` generator. It skips reseeding only when `seed_value` is the string `"None"`; its own default, `None`, makes it call `random.seed(None)`, which reseeds the shared generator from operating-system entropy. A study that seeds `random` once and calls `AddErrorSet` without a seed therefore gets different errors on every run, and every later draw from the global generator changes too, even after fixed errors that draw nothing. `AddErrorNode`, an integer `seed_value` and the string `"None"` keep the caller's sequence.

Run `python ELE-11.py`.

??? example "Reproducer: ELE-11.py"

    [Download ELE-11.py](ELE-11.py)

    ```python
    """ELE-11: `AddErrorSet` reseeds the global RNG when `seed_value=None` is passed or omitted

    `AddErrorSet(lattice, positioni, positionf, setDict, paramsDict, seed_value=None)` adds alignment and field errors to the selected elements, drawing random errors from Python's global `random` generator. It skips reseeding only when `seed_value` is the string `"None"`; its own default, `None`, makes it call `random.seed(None)`, which reseeds the shared generator from operating-system entropy. A study that seeds `random` once and calls `AddErrorSet` without a seed therefore gets different errors on every run, and every later draw from the global generator changes too, even after fixed errors that draw nothing. `AddErrorNode`, an integer `seed_value` and the string `"None"` keep the caller's sequence.

    The script seeds the global generator with 12345, adds a uniformly sampled transverse displacement (scales 1 and 2 mm) to a single TEAPOT quadrupole with `AddErrorSet`, reads the installed offsets, and draws three further numbers; it does this twice for an omitted seed and twice for `seed_value=None`. The expected offsets and draws come from a separate `random.Random(12345)`, the caller's stream. The string `"None"`, the integer 42 (expected from `random.Random(42)`) and a direct `AddErrorNode` call are the controls, and a fixed displacement shows that the reseed happens even when no error is drawn.
    """

    import os

    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(_v, "1")
    import random

    from orbit.errors import AddErrorNode, AddErrorSet, coorddisplacement
    from orbit.teapot import QuadTEAPOT, TEAPOT_Lattice

    SEED, DX, DY = 12345, 1e-3, 2e-3


    def apply(kwargs, sample="Uniform", direct=False):
        quad = QuadTEAPOT("q")
        quad.setLength(0.4)
        quad.setParam("kq", 0.5)
        lat = TEAPOT_Lattice("line")
        lat.addNode(quad)
        lat.initialize()
        params = {
            "errtype": "StraightError",
            "subtype": "TransDisp",
            "sample": sample,
            "minimum": 0.0,
            "maximum": 1.0,
            "dx": DX,
            "dy": DY,
        }
        random.seed(SEED)
        if direct:
            AddErrorNode(lat, 0.1, 0.3, params)
        else:
            AddErrorSet(
                lat, 0.0, lat.getLength(), {"elementtype": "quad", "ringline": "line"}, params, **kwargs
            )
        draws = [random.random() for _ in range(3)]
        (entrance,) = [c for c in quad.getChildNodes(quad.ENTRANCE) if isinstance(c, coorddisplacement)]
        return [entrance.dx, entrance.dy], draws


    def expected(seed, sample="Uniform"):
        # A uniform displacement multiplies dx and dy by one U[0, 1) draw each; a fixed one draws nothing.
        ref = random.Random(seed)
        offsets = [DX * ref.random(), DY * ref.random()] if sample == "Uniform" else [DX, DY]
        return offsets, [ref.random() for _ in range(3)]


    def fmt(values):
        return "[" + ", ".join(f"{v:.6g}" for v in values) + "]"


    results = {}
    for label, kwargs, sample, direct, seed in (
        ("seed omitted, run 1", {}, "Uniform", False, SEED),
        ("seed omitted, run 2", {}, "Uniform", False, SEED),
        ("seed_value=None, run 1", {"seed_value": None}, "Uniform", False, SEED),
        ("seed_value=None, run 2", {"seed_value": None}, "Uniform", False, SEED),
        ("seed omitted, fixed displacement", {}, "Fixed", False, SEED),
        ("control, seed_value='None'", {"seed_value": "None"}, "Uniform", False, SEED),
        ("control, seed_value=42", {"seed_value": 42}, "Uniform", False, 42),
        ("control, AddErrorNode", {}, "Uniform", True, SEED),
    ):
        (got_off, got_draws), (want_off, want_draws) = (
            apply(kwargs, sample, direct),
            expected(seed, sample),
        )
        results[label] = got_off == want_off and got_draws == want_draws
        print(
            f"[{label}] offsets observed {fmt(got_off)} m, later draws {fmt(got_draws)}; expected {fmt(want_off)} m, {fmt(want_draws)} "
            f"(random.Random({seed}))"
        )
    reproduced = not any(v for k, v in results.items() if not k.startswith("control"))
    print(
        "DEFECT REPRODUCED"
        if reproduced and all(v for k, v in results.items() if k.startswith("control"))
        else "NOT REPRODUCED"
    )

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-07</span> | main (`28df66018aeb`), source reading |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-sol`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | main (`1f7fce37f08f`), source, serial, CPU, double |

