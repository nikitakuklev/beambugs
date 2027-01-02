---
title: "OPT-10: Optics.readtwiss_teapot gives a node the previous node's optics, or raises UnboundLocalError at the first node, on a 4-decimal rounding tie"
hide:
  - toc
---

# OPT-10 — `Optics.readtwiss_teapot` gives a node the previous node's optics, or raises `UnboundLocalError` at the first node, on a 4-decimal rounding tie

| | |
|---|---|
| Code | [PyORBIT](../index.md) · Optics |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on PyORBIT commit [`db37736`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/db377365e58e), committed 2026-12-29 |
| Source | [`matching.py#L80-L130`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/matching/matching.py#L80-L130)<br>[`AccLattice.py#L67-L82`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/lattice/AccLattice.py#L67-L82)<br>[`MATRIX_Lattice.py#L276-L288`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/matrix_lattice/MATRIX_Lattice.py#L276-L288)<br>[`teapot.py#L959-L979`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/teapot/teapot.py#L959-L979) |

`Optics.readtwiss_teapot`, which builds the optics table that `EnvelopeSolver` and `print_line` read, finds each node's Twiss values by comparing the node's exit position with the Twiss sample positions, both rounded to four decimals. The two positions are different floating-point sums, of node lengths and of part lengths, and when an exit lies on a rounding tie such as 4.30045 m they can round apart. That node then silently gets the previous node's optics; at the first node the call raises `UnboundLocalError`. In a FODO cell read from MAD with 0.2003 m quadrupoles and default slicing, the second drift's row gives β = 18.63 m and μ/2π = 0.01789 instead of 22.79 m and 0.03336. Lengths given to four decimals are not affected.

Run `python OPT-10.py`.

??? example "Reproducer: OPT-10.py"

    [Download OPT-10.py](OPT-10.py)

    ```python
    """OPT-10: `Optics.readtwiss_teapot` gives a node the previous node's optics, or raises `UnboundLocalError` at the first node, on a 4-decimal rounding tie

    `Optics.readtwiss_teapot`, which builds the optics table that `EnvelopeSolver` and `print_line` read, finds each node's Twiss values by comparing the node's exit position with the Twiss sample positions, both rounded to four decimals. The two positions are different floating-point sums, of node lengths and of part lengths, and when an exit lies on a rounding tie such as 4.30045 m they can round apart. That node then silently gets the previous node's optics; at the first node the call raises `UnboundLocalError`. In a FODO cell read from MAD with 0.2003 m quadrupoles and default slicing, the second drift's row gives β = 18.63 m and μ/2π = 0.01789 instead of 22.79 m and 0.03336. Lengths given to four decimals are not affected.

    The script reads FODO cells that start in the middle of the focusing quadrupole (half quadrupole, 2 m drift, quadrupole, 2 m drift, half quadrupole, K1 = ±0.5 m⁻², 1 GeV protons) from MAD files and compares every row of the table with periodic Twiss parameters from exact thick-quadrupole and drift matrices in NumPy. With 0.2003 m quadrupoles the second drift's exit, 4.30045 m, misses its sample and gets the stale row; with 0.2023 m quadrupoles split into ten parts the first exit, 0.10115 m, misses and the call raises, and behind a zero-length start marker the same cell gives stale rows instead. The same 0.2023 m cell with default slicing is the control: every exit finds its sample.
    """

    import math
    import os

    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(_v, "1")
    import tempfile

    import numpy as np
    from orbit.core.bunch import Bunch
    from orbit.matching import Optics
    from orbit.teapot import QuadTEAPOT, TEAPOT_Lattice

    DECK = """LQ = {lq};
    HQF: quadrupole, L = LQ/2, K1 = 0.5;
    QD: quadrupole, L = LQ, K1 = -0.5;
    D: drift, L = 2.0;
    START: marker;
    CELL: line = (HQF, D, QD, D, HQF);
    CELLM: line = (START, HQF, D, QD, D, HQF);
    """


    def cell(lq, line="CELL", nparts=None):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "cell.lat")
            with open(path, "w") as f:
                f.write(DECK.format(lq=lq))
            lat = TEAPOT_Lattice(line)
            lat.readMAD(path, line)
        if nparts is not None:  # the MAD reader splits quadrupoles in 2 parts
            for node in lat.getNodes():
                if isinstance(node, QuadTEAPOT):
                    node.setnParts(nparts)
        lat.initialize()
        return lat


    def thick(length, k):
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


    def expected_x(lat):
        # Periodic beta, alpha and mu/2pi at every node exit from the one-turn matrix M: cos mu = Tr(M)/2,
        # beta = M12/sin mu, alpha = (M11 - M22)/(2 sin mu); each node then transports (beta, alpha, gamma)
        # and adds its phase atan2(m12, m11 beta - m12 alpha).
        mats = [
            thick(n.getLength(), n.getParam("kq") if isinstance(n, QuadTEAPOT) else 0.0)
            for n in lat.getNodes()
        ]
        m = np.eye(2)
        for t in mats:
            m = t @ m
        smu = math.copysign(math.sqrt(1.0 - (0.5 * (m[0, 0] + m[1, 1])) ** 2), m[0, 1])
        beta, alpha = m[0, 1] / smu, (m[0, 0] - m[1, 1]) / (2.0 * smu)
        mu, rows = 0.0, []
        for (c, s), (cp, sp) in mats:
            gamma = (1.0 + alpha * alpha) / beta
            if s != 0.0:
                mu += math.atan2(s, c * beta - s * alpha) % (2.0 * math.pi)
            beta, alpha = (
                c * c * beta - 2 * c * s * alpha + s * s * gamma,
                -c * cp * beta + (c * sp + s * cp) * alpha - s * sp * gamma,
            )
            rows.append((beta, alpha, mu / (2.0 * math.pi)))
        return rows


    def check(label, lat):
        """Return 'raise', 'stale' or 'ok' and print one line per row that differs from the thick-lens optics."""
        bunch = Bunch()
        bunch.getSyncParticle().kinEnergy(1.0)
        try:
            table = Optics().readtwiss_teapot(lat, bunch)
        except UnboundLocalError as exc:
            print(f"[{label}] UnboundLocalError: {exc}; expected a table of {len(lat.getNodes())} rows")
            return "raise"
        worst, outcome = 0.0, "ok"
        for row, node, (b, a, mu) in zip(table, lat.getNodes(), expected_x(lat)):
            d = row.data
            dev = max(abs(d["betx"] - b) / b, abs(d["alfx"] - a), abs(d["mux"] - mu))
            worst = max(worst, dev)
            if dev > 1e-9:
                outcome = "stale"
                exit_s = lat.getNodePositionsDict()[node][1]
                print(
                    f"[{label}] {node.getName()} exit s = {exit_s:.5f} m: row beta_x {d['betx']:.6f} m, alpha_x {d['alfx']:+.6f}, mu_x/2pi {d['mux']:.6f}; "
                    f"expected {b:.6f} m, {a:+.6f}, {mu:.6f} (thick-lens periodic optics)"
                )
        print(f"[{label}] {len(table)} rows; largest deviation from the thick-lens optics {worst:.2e}")
        return outcome


    results = {
        "control": check("control, LQ = 0.2023 m, default slicing", cell("0.2023")),
        "stale": check("LQ = 0.2003 m, default slicing", cell("0.2003")),
        "raise": check("LQ = 0.2023 m, quadrupoles in 10 parts", cell("0.2023", nparts=10)),
        "marker": check(
            "LQ = 0.2023 m, quadrupoles in 10 parts, zero-length START marker first",
            cell("0.2023", "CELLM", 10),
        ),
    }
    reproduced = results == {"control": "ok", "stale": "stale", "raise": "raise", "marker": "stale"}
    print("DEFECT REPRODUCED" if reproduced else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">UnboundLocalError on a missed first node</small> | <span class="bb-nowrap">`gpt-6.2-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | main (`1f7fce37f08f`), source, serial, CPU, double |
| Confirmed<br><small class="bb-scope">4-decimal rounding-tie trigger on valid TEAPOT lattices, first-node crash and later-node stale rows</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | main (`1f7fce37f08f`), source, serial, CPU, double |

