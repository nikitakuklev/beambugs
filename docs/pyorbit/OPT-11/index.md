---
title: "OPT-11: EnvelopeSolver raises ZeroDivisionError when the beamline starts with a zero-length node"
hide:
  - toc
---

# OPT-11 — `EnvelopeSolver` raises `ZeroDivisionError` when the beamline starts with a zero-length node

| | |
|---|---|
| Code | [PyORBIT](../index.md) · Optics |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on PyORBIT commit [`db37736`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/db377365e58e), committed 2026-12-29 |
| Source | [`matching.py#L60-L74`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/matching/matching.py#L60-L74)<br>[`matching.py#L148-L168`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/matching/matching.py#L148-L168)<br>[`matching.py#L170-L208`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/matching/matching.py#L170-L208)<br>[`matching.py#L210-L223`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/matching/matching.py#L210-L223)<br>[`matching.py#L105-L129`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/matching/matching.py#L105-L129)<br>[`teapot.py#L353-L360`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/teapot/teapot.py#L353-L360)<br>[`madx_parser.py#L480-L482`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/parsers/madx_parser.py#L480-L482)<br>[`madx_parser.py#L644-L653`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/parsers/madx_parser.py#L644-L653) |

`orbit.matching.EnvelopeSolver` integrates the envelope equations node by node and divides each node's integrated focusing strength and bend angle by its length. When the beamline starts with a zero-length node, such as an entrance marker or the zero-length drift that the MAD-X reader inserts before an element placed at s = 0, the node lookup returns that node at s = 0 and the first derivative evaluation raises `ZeroDivisionError`; both SNS ring lattice files in the PyORBIT repository start this way. A zero-length node is the identity map: for a FODO cell with βx = 7.699 m at its start and an emittance of 1 mm·mrad, the matched envelope is √(βx·ε) = 2.775 mm with or without it. Zero-length nodes later in the beamline do not change the result.

Run `python OPT-11.py`.

??? example "Reproducer: OPT-11.py"

    [Download OPT-11.py](OPT-11.py)

    ```python
    """OPT-11: `EnvelopeSolver` raises `ZeroDivisionError` when the beamline starts with a zero-length node

    `orbit.matching.EnvelopeSolver` integrates the envelope equations node by node and divides each node's integrated focusing strength and bend angle by its length. When the beamline starts with a zero-length node, such as an entrance marker or the zero-length drift that the MAD-X reader inserts before an element placed at s = 0, the node lookup returns that node at s = 0 and the first derivative evaluation raises `ZeroDivisionError`; both SNS ring lattice files in the PyORBIT repository start this way. A zero-length node is the identity map: for a FODO cell with βx = 7.699 m at its start and an emittance of 1 mm·mrad, the matched envelope is √(βx·ε) = 2.775 mm with or without it. Zero-length nodes later in the beamline do not change the result.

    Setup: reads the two SNS ring lattice files of the upstream repository from the checkout named by `PYORBIT_SOURCE`.

    The script binds `odeint` and `root` in `orbit.matching.matching` to the SciPy functions, which the module calls without importing them, so that the integration reaches the derivative. It then calls `match_root` without space charge or momentum spread for a FODO cell of 0.5 m quadrupoles (kq = ±1 m⁻²) and 2 m drifts at 1 GeV, with a zero-length marker or drift at its entrance, the same cell imported from a MAD-X sequence whose first quadrupole starts at s = 0, and the SNS ring files. The expected matched envelope comes from the periodic Twiss parameters of exact thick-lens matrices in NumPy; the cell without the zero-length node and the cells with a zero-length node in the middle or at the end are the controls.
    """

    import contextlib
    import io
    import math
    import os

    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(_v, "1")
    import tempfile

    import numpy as np
    import orbit.matching.matching as mm
    import scipy.integrate
    import scipy.optimize
    from orbit.core.bunch import Bunch
    from orbit.matching import EnvelopeSolver, Optics
    from orbit.teapot import DriftTEAPOT, NodeTEAPOT, QuadTEAPOT, TEAPOT_Lattice

    SOURCE = os.environ["PYORBIT_SOURCE"]
    mm.odeint, mm.root = scipy.integrate.odeint, scipy.optimize.root
    EMIT, LQ, KQ, LD = 1e-6, 0.5, 1.0, 2.0


    def thick(k, length):
        if k == 0.0:
            return np.array([[1.0, length], [0.0, 1.0]])
        w = math.sqrt(abs(k))
        if k > 0:
            return np.array(
                [
                    [math.cos(w * length), math.sin(w * length) / w],
                    [-w * math.sin(w * length), math.cos(w * length)],
                ]
            )
        return np.array(
            [
                [math.cosh(w * length), math.sinh(w * length) / w],
                [w * math.sinh(w * length), math.cosh(w * length)],
            ]
        )


    def periodic_beta(seq):
        # beta = M12/sin(mu) of the one-turn matrix M, cos(mu) = Tr(M)/2
        m = np.eye(2)
        for k, length in seq:
            m = thick(k, length) @ m
        return m[0, 1] / math.copysign(math.sqrt(1.0 - (0.5 * (m[0, 0] + m[1, 1])) ** 2), m[0, 1])


    # Without space charge and momentum spread the matched envelope at the cell start is sqrt(beta * emittance).
    BX0 = periodic_beta([(KQ, LQ), (0.0, LD), (-KQ, LQ), (0.0, LD)])
    BY0 = periodic_beta([(-KQ, LQ), (0.0, LD), (KQ, LQ), (0.0, LD)])
    EXPECTED = (math.sqrt(BX0 * EMIT), math.sqrt(BY0 * EMIT))


    def fodo(extra=None, at=0):
        nodes = []
        for kind, name, length, kq in (
            ("Q", "QF", LQ, KQ),
            ("D", "D1", LD, 0.0),
            ("Q", "QD", LQ, -KQ),
            ("D", "D2", LD, 0.0),
        ):
            node = QuadTEAPOT(name) if kind == "Q" else DriftTEAPOT(name)
            node.setLength(length)
            if kind == "Q":
                node.addParam("kq", kq)
            nodes.append(node)
        if extra is not None:
            nodes.insert(at, extra)
        lat = TEAPOT_Lattice("fodo")
        for node in nodes:
            lat.addNode(node)
        lat.initialize()
        return lat


    def madx_fodo():
        # refer=centre with the first quadrupole at L/2: it starts at s = 0
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "fodo.seq")
            with open(path, "w") as f:
                f.write(
                    f"qf: quadrupole, l={LQ}, k1={KQ};\nqd: quadrupole, l={LQ}, k1={-KQ};\n"
                    f"fodo: sequence, l={2 * LQ + 2 * LD}, refer=centre;\nqf, at={LQ / 2};\nqd, at={LQ + LD + LQ / 2};\nendsequence;\n"
                )
            lat = TEAPOT_Lattice("fodo")
            with contextlib.redirect_stdout(io.StringIO()):
                lat.readMADX(path, "fodo")
        return lat


    def zero(kind, name):
        node = (
            NodeTEAPOT(name) if kind == "marker" else DriftTEAPOT(name)
        )  # NodeTEAPOT is what the readers build for MARKER
        node.setLength(0.0)
        return node


    def beamline(lat):
        bunch = Bunch()
        bunch.getSyncParticle().kinEnergy(1.0)
        with contextlib.redirect_stdout(io.StringIO()):
            return Optics().readtwiss_teapot(lat, bunch)


    def first(line):
        d = line[0].data
        return f"first node {d['keyword']} (L = {d['L']:g} m, s = {d['s']:g} m)"


    def match(label, lat):
        line = beamline(lat)
        try:
            out = EnvelopeSolver(line).match_root(EMIT, EMIT, 0.0, 0.0)
        except ZeroDivisionError as exc:
            print(
                f"[{label}] {first(line)}: match_root raised ZeroDivisionError ({exc}); expected start envelope x {EXPECTED[0]:.6e} m, y {EXPECTED[1]:.6e} m"
            )
            return None
        got = (float(out[0][0]), float(out[2][0]))
        print(
            f"[{label}] {first(line)}: match_root start envelope x {got[0]:.6e} m, y {got[1]:.6e} m; expected {EXPECTED[0]:.6e}, {EXPECTED[1]:.6e} (sqrt(beta eps), thick-lens beta_x {BX0:.4f} m)"
        )
        return out


    control = match("control, FODO cell", fodo())
    raised = [
        match("zero-length marker at the entrance", fodo(zero("marker", "M0"), 0)) is None,
        match("zero-length drift at the entrance", fodo(zero("drift", "D0"), 0)) is None,
        match("MAD-X sequence, first quadrupole at s = 0", madx_fodo()) is None,
    ]
    same = []
    for label, lat in (
        ("zero-length marker after QF", fodo(zero("marker", "M1"), 1)),
        ("zero-length drift after D1", fodo(zero("drift", "D0"), 2)),
        ("zero-length marker at the end", fodo(zero("marker", "MEND"), 4)),
    ):
        out = match(f"control, {label}", lat)
        same.append(out is not None and all(np.array_equal(a, b) for a, b in zip(out, control)))
        print(f"[control, {label}] all seven output arrays equal to the cell without it: {same[-1]}")

    for label, rel, kind, seq in (
        ("SNS ring, MAD", "tests/examples/Diagnostics/SNSring_pyOrbitBenchmark.LAT", "MAD", "RING"),
        ("SNS ring, MAD-X", "tests/py/orbit/inputs/sns_ring.lat", "MADX", "rnginjsol"),
    ):
        lat = TEAPOT_Lattice("ring")
        with contextlib.redirect_stdout(io.StringIO()):
            (lat.readMADX if kind == "MADX" else lat.readMAD)(os.path.join(SOURCE, rel), seq)
        line = beamline(lat)
        d = line[len(line) - 1].data  # start values from the last row, as match_root takes them
        start = (math.sqrt(d["betx"] * EMIT), 0.0, math.sqrt(d["bety"] * EMIT), 0.0, d["Dx"], d["Dpx"])
        try:
            EnvelopeSolver(line).envelope_odeint(EMIT, EMIT, 0.0, 0.0, *start)
            print(
                f"[{label}] {first(line)}: envelope_odeint completed; expected completion (a zero-length node is the identity map)"
            )
            raised.append(False)
        except ZeroDivisionError as exc:
            print(
                f"[{label}] {first(line)}: envelope_odeint raised ZeroDivisionError ({exc}); expected completion (a zero-length node is the identity map)"
            )
            raised.append(True)

    control_ok = (
        control is not None
        and all(abs(control[i][0] - e) < 1e-6 * e for i, e in ((0, EXPECTED[0]), (2, EXPECTED[1])))
        and all(same)
    )
    print("DEFECT REPRODUCED" if all(raised) and control_ok else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.2-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | main (`1f7fce37f08f`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | main (`1f7fce37f08f`), source, serial, CPU, double |

