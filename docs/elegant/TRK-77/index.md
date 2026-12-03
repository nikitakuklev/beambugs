---
title: "TRK-77: MATR silently zero-fills missing coefficients in partially written second- and third-order maps"
hide:
  - toc
---

# TRK-77 — MATR silently zero-fills missing coefficients in partially written second- and third-order maps

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-12-03 on Elegant commit [`5643c5b`](https://github.com/rtsoliday/elegant/commit/5643c5b1344e), committed 2026-11-16 |
| Source | [second-order block, src/matrix.c:511–525](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/matrix.c#L511-L525)<br>[third-order block, src/matrix.c:527–546](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/matrix.c#L527-L546)<br>[src/mad_parse.c:311–318](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/mad_parse.c#L311-L318)<br>[src/compute_matrices.c:1586–1596](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/compute_matrices.c#L1586-L1596)<br>[doc/matr.tex:1–26](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/doc/matr.tex#L1-L26)<br>[src/track_data.c:723–728](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/track_data.c#L723-L728) |

A `MATR` element with ORDER=2 or 3 accepts a matrix file that ends inside its second- or third-order block, even in the middle of a coefficient row, and runs with exit status 0 and no message. Elegant tracks with the coefficients read before the cut and zeros for the rest, while a file cut in its constant or first-order part is refused. The complete map, here a thin transverse kick written independently as polynomial equations, gives the expected slopes, and the tracked slopes follow the same equations without the unread terms. For four particles at 200.0 mₑc, a third-order file cut after two of the three values of a second-order row changes a slope by up to 14.40 mrad.

Run `python TRK-77.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-77.py"

    [Download TRK-77.py](TRK-77.py)

    ```python
    """TRK-77: MATR silently zero-fills missing coefficients in partially written second- and third-order maps

    A `MATR` element with ORDER=2 or 3 accepts a matrix file that ends inside its second- or third-order block, even in the middle of a coefficient row, and runs with exit status 0 and no message. Elegant tracks with the coefficients read before the cut and zeros for the rest, while a file cut in its constant or first-order part is refused. The complete map, here a thin transverse kick written independently as polynomial equations, gives the expected slopes, and the tracked slopes follow the same equations without the unread terms. For four particles at 200.0 mₑc, a third-order file cut after two of the three values of a second-order row changes a slope by up to 14.40 mrad.

    The script writes one thin transverse kick as a MATR file with constant, first-, second- and
    third-order terms and tracks four fixed particles through it, with the complete file and with
    the file cut inside a second-order row (ORDER=2 and 3) and inside a third-order row (ORDER=3).
    The expected slopes come from the kick polynomial written as equations, independently of the
    file writer; the same equations without the lost terms predict what Elegant tracks. The
    complete file and a file cut inside a first-order row, which Elegant refuses, are the controls.
    """

    import sys

    import numpy as np
    from _elegant import RunFailure, modes, particles, run, verdict

    P0 = 200.0  # reference momentum, units of m_e c
    # Fixed particles: x (m), xp, y (m), yp, p (m_e c); t = 0.
    BEAM = np.array(
        [
            (0.010, 0.001, -0.006, 0.002, 198.0),
            (-0.012, -0.003, 0.009, -0.004, 201.0),
            (0.005, 0.002, 0.012, -0.001, 202.0),
            (-0.008, -0.001, -0.010, 0.003, 200.0),
        ]
    )
    # Nonzero map coefficients, one-based Elegant indices: C_i, R_ij, T_ijk (k <= j), U_ijkl
    # (l <= k <= j); the file lists every row in this order and every coefficient of a row.
    C = {2: 0.00025}
    R = {(i, i): 1.0 for i in range(1, 7)} | {(2, 1): -0.3, (4, 3): -0.5}
    T = {(2, 1, 1): 20, (2, 3, 1): 30, (2, 3, 3): -15, (4, 1, 1): 15, (4, 3, 1): -30, (4, 3, 3): 10}
    U = {
        (2, 1, 1, 1): 1000, (2, 3, 1, 1): -1500, (2, 3, 3, 1): 2000, (2, 3, 3, 3): -1200,
        (4, 1, 1, 1): -500, (4, 3, 1, 1): 2000, (4, 3, 3, 1): -3600, (4, 3, 3, 3): 1700,
    }  # fmt: skip
    TOL = 1e-13  # absolute, rad; the map is a polynomial evaluated in double precision


    def rows():
        """(label, coefficients) of every row of a complete third-order file."""
        yield "C", [C.get(i, 0.0) for i in range(1, 7)]
        for i in range(1, 7):
            yield f"R{i}", [R.get((i, j), 0.0) for j in range(1, 7)]
        for i in range(1, 7):
            for j in range(1, 7):
                yield f"T{i}{j}", [T.get((i, j, k), 0) for k in range(1, j + 1)]
        for i in range(1, 7):
            for j in range(1, 7):
                for k in range(1, j + 1):
                    yield f"Q{i}{j}{k}", [U.get((i, j, k, m), 0) for m in range(1, k + 1)]


    def matrix_file(cut_row=None, keep=None):
        """The map file, ending after `keep` coefficients of row `cut_row` (complete when None)."""
        lines = ["Thin transverse kick"]
        for label, values in rows():
            if label == cut_row:
                lines.append(f"{label}: " + " ".join(map(str, values[:keep])))
                return "\n".join(lines)  # the file ends in the middle of this row
            lines.append(f"{label}: " + " ".join(map(str, values)))
        return "\n".join(lines) + "\n"


    def kick(beam, order, lost=()):
        """Slopes after the kick, from the map written as equations; `lost` names dropped terms.

        xp += 0.00025 - 0.3 x + [20 x^2 + 30 x y - 15 y^2] + [1000 x^3 - 1500 x^2 y + 2000 x y^2
              - 1200 y^3]
        yp += -0.5 y + [15 x^2 - 30 x y + 10 y^2] + [-500 x^3 + 2000 x^2 y - 3600 x y^2 + 1700 y^3]
        with the bracketed second- and third-order parts included up to `order`.
        """
        x, xp, y, yp = beam[:, 0], beam[:, 1].copy(), beam[:, 2], beam[:, 3].copy()
        terms_x = {"1": 0.00025 + 0 * x, "x": -0.3 * x}
        terms_y = {"y": -0.5 * y}
        if order >= 2:
            terms_x |= {"xx": 20 * x * x, "xy": 30 * x * y, "yy": -15 * y * y}
            terms_y |= {"xx": 15 * x * x, "xy": -30 * x * y, "yy": 10 * y * y}
        if order >= 3:
            terms_x |= {"xxx": 1000 * x**3, "xxy": -1500 * x * x * y,
                        "xyy": 2000 * x * y * y, "yyy": -1200 * y**3}  # fmt: skip
            terms_y |= {"xxx": -500 * x**3, "xxy": 2000 * x * x * y,
                        "xyy": -3600 * x * y * y, "yyy": 1700 * y**3}  # fmt: skip
        xp += sum(v for k, v in terms_x.items() if ("x", k) not in lost)
        yp += sum(v for k, v in terms_y.items() if ("y", k) not in lost)
        return np.column_stack([xp, yp])


    def track(mode, order, text):
        lattice = f'K: MATR,FILENAME="matrix.txt",L=0,FRACTION=1,ORDER={order}\nBL: LINE=(K)\n'
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},default_order=3,"
            "concat_order=0,output=out.sdds &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n&sdds_beam input=beam.sdds &end\n&track &end\n"
        )
        beam = {
            "x": BEAM[:, 0], "xp": BEAM[:, 1], "y": BEAM[:, 2], "yp": BEAM[:, 3],
            "p": BEAM[:, 4], "particleID": np.arange(1, len(BEAM) + 1),
        }  # fmt: skip
        result = run(
            {"lattice.lte": lattice, "run.ele": commands, "matrix.txt": text}, mode, {"beam.sdds": beam}
        )
        out = particles(result["out.sdds"])
        if len(out["xp"]) != len(BEAM):
            sys.exit(f"{mode}: particles lost")
        # Elegant prints "*** Warning: ..." (warnings.c) and the reader "error reading matrix ...".
        noise = [
            line
            for line in result["log"].splitlines()
            if "*** Warning" in line or "error reading" in line
        ]
        return np.column_stack([out["xp"], out["yp"]]), noise


    def show(label, observed, expected, follows):
        error = np.abs(observed - expected).max()
        print(
            f"{label}: exit 0, warnings={len(follows[1])}; particle 1 (xp, yp) observed="
            f"[{observed[0, 0]:.10g}, {observed[0, 1]:.10g}] expected=[{expected[0, 0]:.10g}, "
            f"{expected[0, 1]:.10g}] (complete map); max |error| over 4 particles={error * 1e3:#.4g} mrad; "
            f"max |observed - map without the unread terms|={np.abs(observed - follows[0]).max():.2g}"
        )
        return error


    # The cut row T23 holds T231 = 30 (xy) and T233 = -15 (yy); T4.. follow it, then every Q row.
    T_CUT = {("x", "yy"), ("y", "xx"), ("y", "xy"), ("y", "yy")}
    # The cut row Q233 holds U2331 = 2000 (xyy) and U2333 = -1200 (yyy); Q4.. follow it.
    Q_CUT = {("x", "yyy"), ("y", "xxx"), ("y", "xxy"), ("y", "xyy"), ("y", "yyy")}
    THIRD = {(plane, k) for plane in "xy" for k in ("xxx", "xxy", "xyy", "yyy")}

    defect = True
    for mode in modes():
        observed, noise = track(mode, 3, matrix_file())
        expected = kick(BEAM, 3)
        if np.abs(observed - expected).max() > TOL or noise:
            sys.exit(f"{mode}: the complete file misses the polynomial; invalid comparison")
        print(f"{mode} complete file, ORDER=3: max |error|={np.abs(observed - expected).max():.2g} rad")
        try:
            track(mode, 3, matrix_file("R4", 4))
            sys.exit(f"{mode}: a file cut inside a first-order row was accepted; control failed")
        except RunFailure as error:
            refused = "error reading matrix" in error.log
            print(f"{mode} file cut inside R4, ORDER=3: exit {error.status}, refused={refused}")
            if not refused:
                raise
        for label, order, row, lost in (
            ("file cut after 2 of 3 values of T23, ORDER=2", 2, "T23", T_CUT),
            ("file cut after 2 of 3 values of T23, ORDER=3", 3, "T23", T_CUT | THIRD),
            ("file cut after 2 of 3 values of Q233, ORDER=3", 3, "Q233", Q_CUT),
        ):
            observed, noise = track(mode, order, matrix_file(row, 2))
            expected = kick(BEAM, order)
            truncated = kick(BEAM, order, lost)
            error = show(f"{mode} {label}", observed, expected, (truncated, noise))
            if np.abs(observed - truncated).max() > TOL:
                sys.exit(f"{mode} {label}: slopes follow neither the complete nor the truncated map")
            defect &= error > 1e-6 and not noise
    print(f"comparison: tolerance {TOL:g} rad; expected: the complete map or a refusal of the file")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-sol`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial and 3-rank Pelegant |

