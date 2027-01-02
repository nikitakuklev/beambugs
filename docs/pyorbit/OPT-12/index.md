---
title: "OPT-12: EnvelopeSolver passes a 6-vector as the 6×6 Jacobian, so envelope integration raises RuntimeError once LSODA turns stiff"
hide:
  - toc
---

# OPT-12 — `EnvelopeSolver` passes a 6-vector as the 6×6 Jacobian, so envelope integration raises `RuntimeError` once LSODA turns stiff

| | |
|---|---|
| Code | [PyORBIT](../index.md) · Optics |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on PyORBIT commit [`db37736`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/db377365e58e), committed 2026-12-29 |
| Source | [`matching.py#L210-L223`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/matching/matching.py#L210-L223)<br>[`matching.py#L170-L208`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/matching/matching.py#L170-L208)<br>[`matching.py#L148-L168`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/matching/matching.py#L148-L168)<br>[`matching.py#L238-L288`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/matching/matching.py#L238-L288)<br>[`matching.py#L207` at 3.1](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/matching/matching.py#L220) |

`orbit.matching.EnvelopeSolver.envelope_odeint` hands `Dfunc_odeint` to SciPy's `odeint` as the Jacobian of the six envelope equations, which must be a 6×6 matrix, but `Dfunc_odeint` returns a six-component vector, the second derivative of the state along the solution. `odeint` calls it only after its LSODA method switches to the stiff solver, and then stops with `RuntimeError`, so `envelope_odeint` and `match_root` return nothing. A matched beam in a ring of uniform focusing triggers it: eight combined-function bends of radius 10 m and field index 0.5, an emittance of 10 mm·mrad, a momentum spread of 10⁻³ and space charge. Without the Jacobian argument the integration keeps the matched envelope, 23.54 mm, constant to 2×10⁻¹² relative. A FODO cell of quadrupoles never reaches the stiff solver.

Run `python OPT-12.py`.

??? example "Reproducer: OPT-12.py"

    [Download OPT-12.py](OPT-12.py)

    ```python
    """OPT-12: `EnvelopeSolver` passes a 6-vector as the 6×6 Jacobian, so envelope integration raises `RuntimeError` once LSODA turns stiff

    `orbit.matching.EnvelopeSolver.envelope_odeint` hands `Dfunc_odeint` to SciPy's `odeint` as the Jacobian of the six envelope equations, which must be a 6×6 matrix, but `Dfunc_odeint` returns a six-component vector, the second derivative of the state along the solution. `odeint` calls it only after its LSODA method switches to the stiff solver, and then stops with `RuntimeError`, so `envelope_odeint` and `match_root` return nothing. A matched beam in a ring of uniform focusing triggers it: eight combined-function bends of radius 10 m and field index 0.5, an emittance of 10 mm·mrad, a momentum spread of 10⁻³ and space charge. Without the Jacobian argument the integration keeps the matched envelope, 23.54 mm, constant to 2×10⁻¹² relative. A FODO cell of quadrupoles never reaches the stiff solver.

    The script binds `odeint` in `orbit.matching.matching` to the SciPy function, which the module calls without importing it. It compares `Dfunc_odeint` at a generic state with the central-difference Jacobian J of `func_odeint` and with J·f, then integrates the ring, given as the `Twiss` rows of eight combined-function bends (bending radius ρ = 10 m, K1 = −0.5/ρ², circumference 62.83 m), from its constant matched solution, the root of `func_odeint` with zero slopes, with perveance Ksc = 10⁻⁶. `odeint` without a Jacobian on the same equations and a FODO cell of TEAPOT quadrupoles, which stays non-stiff, are the controls.
    """

    import contextlib
    import io
    import math
    import os

    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(_v, "1")

    import numpy as np
    import orbit.matching.matching as mm
    import scipy.integrate
    import scipy.optimize
    from orbit.core.bunch import Bunch
    from orbit.matching import EnvelopeSolver, Optics
    from orbit.teapot import DriftTEAPOT, QuadTEAPOT, TEAPOT_Lattice

    mm.odeint = scipy.integrate.odeint
    RHO, NIDX, NEL = 10.0, 0.5, 8  # bending radius (m), field index, bends per turn
    H, LEL = 1.0 / RHO, 2.0 * math.pi * RHO / NEL
    EPS, SIGP, KSC = 1e-5, 1e-3, 1e-6


    def ring():
        # Rows as readtwiss_teapot writes them: s at the exit, L, integrated k1 = K1 L and angle = h L. func_odeint
        # focuses x with k1/L + (angle/L)^2 = (1 - n) h^2 and y with -k1/L = n h^2 for K1 = -n h^2.
        line = Optics()
        for j in range(NEL):
            row = mm.Twiss()
            row.data.update(
                keyword=f"B{j}", s=(j + 1) * LEL, L=LEL, angle=H * LEL, k1=-NIDX * H * H * LEL
            )
            line.add(row)
        return line


    solver = EnvelopeSolver(ring())
    args = (EPS, EPS, SIGP, KSC)

    # Contract: odeint's Dfun returns J[i][j] = d f_i / d y_j, a 6x6 array.
    y_generic, s_mid = np.array([3.1e-3, 2e-4, 2.4e-3, -1.5e-4, 17.0, 0.05]), 0.5 * LEL
    f = np.array(solver.func_odeint(y_generic, s_mid, *args))
    jac = np.zeros((6, 6))
    for j in range(6):
        dy = 1e-6 * abs(y_generic[j])
        up, down = y_generic.copy(), y_generic.copy()
        up[j] += dy
        down[j] -= dy
        jac[:, j] = (
            np.array(solver.func_odeint(up, s_mid, *args))
            - np.array(solver.func_odeint(down, s_mid, *args))
        ) / (2 * dy)
    dfun = np.array(solver.Dfunc_odeint(y_generic, s_mid, *args))
    jf_dev = float(np.max(np.abs(dfun - jac @ f)) / np.max(np.abs(jac @ f)))
    print(
        f"[contract] Dfunc_odeint returns shape {dfun.shape}, expected (6, 6) (d f_i / d y_j); it equals J f, the derivative of f along the flow, to {jf_dev:.1e}"
    )


    # Matched beam: x' = y' = D' = 0 and f = 0, a constant solution of the envelope equations.
    def residual(v):
        out = solver.func_odeint([v[0], 0.0, v[1], 0.0, v[2], 0.0], s_mid, *args)
        return [out[1], out[3], out[5]]


    kx, ky = (1.0 - NIDX) * H * H, NIDX * H * H
    root = scipy.optimize.root(
        residual, [(EPS**2 / kx) ** 0.25, (EPS**2 / ky) ** 0.25, H / kx], method="hybr"
    )
    x0, y0, d0 = root.x
    start = [x0, 0.0, y0, 0.0, d0, 0.0]
    expected = f"constant x = {x0 * 1e3:.4f} mm, y = {y0 * 1e3:.4f} mm, D = {d0:.4f} m (matched beam)"

    calls = []
    original = solver.Dfunc_odeint
    solver.Dfunc_odeint = lambda *a: (
        calls.append(1) or original(*a)
    )  # envelope_odeint passes self.Dfunc_odeint
    failures = 0
    try:
        solver.envelope_odeint(EPS, EPS, SIGP, KSC, *start)
        print(f"[ring, envelope_odeint] returned; expected {expected}")
    except RuntimeError as exc:
        failures += 1
        print(
            f"[ring, envelope_odeint] RuntimeError: {exc} (after {len(calls)} Dfunc_odeint call); expected {expected}"
        )
    line = ring()
    line[NEL - 1].data.update(
        betx=x0 * x0 / EPS, bety=y0 * y0 / EPS, Dx=d0
    )  # match_root starts from the last row
    try:
        EnvelopeSolver(line).match_root(EPS, EPS, SIGP, KSC)
        print(f"[ring, match_root from the matched optics] returned; expected {expected}")
    except RuntimeError as exc:
        failures += 1
        print(f"[ring, match_root from the matched optics] RuntimeError: {exc}; expected {expected}")

    # Control: the same equations, grid and tolerances as envelope_odeint, without a Jacobian.
    grid = np.linspace(0.0, NEL * LEL, 1000)
    sol, info = scipy.integrate.odeint(
        solver.func_odeint, start, grid, args=args, rtol=1e-12, atol=1e-12, full_output=True
    )
    dev = float(np.max(np.abs(sol[:, [0, 2, 4]] - [x0, y0, d0]) / [x0, y0, d0]))
    stiff_from = grid[int(np.argmax(info["mused"] == 2))]
    print(
        f"[control, odeint without Dfun] stiff solver from s = {stiff_from:.2f} m; largest relative deviation from the matched x, y, D {dev:.2e}, expected 0"
    )

    # Control: a FODO cell of TEAPOT quadrupoles never makes LSODA stiff, so Dfunc_odeint is never called.
    fodo = TEAPOT_Lattice("fodo")
    for name, kind, length, kq in (
        ("qf", QuadTEAPOT, 0.5, 0.5),
        ("d1", DriftTEAPOT, 2.0, None),
        ("qd", QuadTEAPOT, 0.5, -0.5),
        ("d2", DriftTEAPOT, 2.0, None),
    ):
        node = kind(name)
        node.setLength(length)
        if kq is not None:
            node.addParam("kq", kq)
        fodo.addNode(node)
    fodo.initialize()
    bunch = Bunch()
    bunch.getSyncParticle().kinEnergy(1.0)
    with contextlib.redirect_stdout(io.StringIO()):
        cell = EnvelopeSolver(Optics().readtwiss_teapot(fodo, bunch))
    fodo_calls = []
    cell_dfun = cell.Dfunc_odeint
    cell.Dfunc_odeint = lambda *a: fodo_calls.append(1) or cell_dfun(*a)
    env = cell.match_root(1e-6, 1e-6, 1e-3, 5e-6)
    print(
        f"[control, FODO cell, sigma_p = 1e-3, Ksc = 5e-6] match_root start envelope x {env[0][0]:.6e} m; Dfunc_odeint calls {len(fodo_calls)}"
    )

    reproduced = (
        failures == 2 and dfun.shape == (6,) and jf_dev < 1e-8 and dev < 1e-10 and not fodo_calls
    )
    print("DEFECT REPRODUCED" if reproduced else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.2-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | main (`1f7fce37f08f`), source reading |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | main (`1f7fce37f08f`), source, serial, CPU, double |

