---
title: "OPT-13: get_matrix_solenoid negates a solenoid invariant, corrupting odd-slice and space-charge envelope tracking"
hide:
  - toc
---

# OPT-13 — `get_matrix_solenoid` negates a solenoid invariant, corrupting odd-slice and space-charge envelope tracking

| | |
|---|---|
| Code | [PyORBIT](../index.md) · Optics |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on PyORBIT commit [`db37736`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/db377365e58e), committed 2026-12-29 |
| Source | [`matrix.py#L150-L180`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/matrix.py#L150-L180)<br>[`teapotbase.cc#L1419-L1433`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/src/teapot/teapotbase.cc#L1419-L1433)<br>[`node_matrices.py#L73-L82`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/node_matrices.py#L73-L82)<br>[`node_matrices.py#L236-L241`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/node_matrices.py#L236-L241)<br>[`AccLattice.py#L274-L307`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/lattice/AccLattice.py#L274-L307)<br>[`test_envelope.py#L335-L353`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/tests/py/orbit/test_envelope.py#L335-L353) |

`orbit.envelope.matrix.get_matrix_solenoid` evaluates the hard-edge solenoid map in its Larmor basis (two invariants and a rotating pair) but sets `M[1, 1]` to −1 instead of +1, giving each slice transverse determinant −1. For odd slice counts, including default `nparts=1`, `trackEnvelope` (`fit=False`) returns the wrong map for `SolenoidTEAPOT` and linac `Solenoid`: at strength B = 1 m⁻¹ and length L = 2 m, (x|x) is −0.7081 instead of +0.2919 and a 2.5 MeV proton beam exits at 1.370 mm rms instead of 1.768 mm. Even slice counts cancel without space charge, but under 2D space charge (`nparts=10`) intermediate flips give 1.928 mm rms instead of 2.200 mm. `fit=True` agrees with particle tracking.

Run `python OPT-13.py`.

??? example "Reproducer: OPT-13.py"

    [Download OPT-13.py](OPT-13.py)

    ```python
    """OPT-13: `get_matrix_solenoid` negates a solenoid invariant, corrupting odd-slice and space-charge envelope tracking

    `orbit.envelope.matrix.get_matrix_solenoid` evaluates the hard-edge solenoid map in its Larmor basis (two invariants and a rotating pair) but sets `M[1, 1]` to −1 instead of +1, giving each slice transverse determinant −1. For odd slice counts, including default `nparts=1`, `trackEnvelope` (`fit=False`) returns the wrong map for `SolenoidTEAPOT` and linac `Solenoid`: at strength B = 1 m⁻¹ and length L = 2 m, (x|x) is −0.7081 instead of +0.2919 and a 2.5 MeV proton beam exits at 1.370 mm rms instead of 1.768 mm. Even slice counts cancel without space charge, but under 2D space charge (`nparts=10`) intermediate flips give 1.928 mm rms instead of 2.200 mm. `fit=True` agrees with particle tracking.

    The script integrates Hamilton's equations for a hard-edge solenoid of strength B = 1 m⁻¹ and length L = 2 m with DOP853 (matching the closed-form solenoid matrix and particle tracking) and compares `trackEnvelope` (`fit=False` and `fit=True`) for both `SolenoidTEAPOT` and linac `Solenoid` at odd (`nparts=1, 3`) and even (`nparts=2, 10`) slice counts. It then tracks an asymmetric 2.5 MeV proton beam with 2D space charge (`sc="2d"`, `nparts=10`, intensity 10⁸) against `fit=True` and an independent step-by-step exact-slice space-charge oracle. Even slice counts without space charge and `fit=True` serve as controls.
    """

    import math
    import os

    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(_v, "1")

    import numpy as np
    from orbit.core.bunch import Bunch  # ty: ignore[unresolved-import]
    from orbit.envelope import Envelope
    from orbit.py_linac.lattice import LinacAccLattice, Sequence, Solenoid
    from orbit.teapot import SolenoidTEAPOT, TEAPOT_Lattice
    from orbit.utils.consts import mass_proton
    from scipy.integrate import solve_ivp

    B_STRENGTH = 1.0  # m^-1
    LENGTH = 2.0  # m
    KIN_ENERGY = 0.0025  # GeV


    def solenoid_ode_matrix(B_eff: float, length: float) -> np.ndarray:
        """4x4 hard-edge solenoid map by integrating the canonical Hamiltonian
        H = 0.5 * ((px + k*y)^2 + (py - k*x)^2) with k = B_eff / 2, where canonical
        coordinates (x, px, y, py) equal (x, x', y, y') outside the hard-edge fringes."""
        k = 0.5 * B_eff
        A = np.array(
            [
                [0.0, 1.0, k, 0.0],
                [-k * k, 0.0, 0.0, k],
                [-k, 0.0, 0.0, 1.0],
                [0.0, -k, -k * k, 0.0],
            ]
        )
        M = np.zeros((4, 4))
        for j in range(4):
            y0 = np.zeros(4)
            y0[j] = 1.0
            sol = solve_ivp(
                lambda _s, y: A @ y,
                (0.0, length),
                y0,
                method="DOP853",
                rtol=1e-13,
                atol=1e-15,
            )
            M[:, j] = sol.y[:, -1]
        return M


    def solenoid_closed_form(B_eff: float, length: float) -> np.ndarray:
        """Exact hard-edge solenoid 4x4 matrix R(-kL) F(kL) with k = B_eff / 2."""
        k = 0.5 * B_eff
        phi = k * length
        c, s = math.cos(phi), math.sin(phi)
        R = np.array(
            [
                [c, 0.0, s, 0.0],
                [0.0, c, 0.0, s],
                [-s, 0.0, c, 0.0],
                [0.0, -s, 0.0, c],
            ]
        )
        F = np.array(
            [
                [c, s / k, 0.0, 0.0],
                [-k * s, c, 0.0, 0.0],
                [0.0, 0.0, c, s / k],
                [0.0, 0.0, -k * s, c],
            ]
        )
        return R @ F


    def track_jacobian_4x4(lat) -> np.ndarray:
        M = np.zeros((4, 4))
        h = 1e-6
        for j in range(4):
            outs = []
            for sign in (1.0, -1.0):
                b = Bunch()
                b.mass(mass_proton)
                b.charge(1.0)
                b.getSyncParticle().kinEnergy(KIN_ENERGY)
                v = [0.0] * 6
                v[j] = sign * h
                b.addParticle(*v)
                lat.trackBunch(b)
                outs.append(np.array([b.x(0), b.xp(0), b.y(0), b.yp(0)]))
            M[:, j] = (outs[0] - outs[1]) / (2.0 * h)
        return M


    def make_solenoid_lattice(kind: str, nparts: int):
        if kind == "SolenoidTEAPOT":
            lat = TEAPOT_Lattice("sol_teapot")
            lat.addNode(SolenoidTEAPOT("sol", B=B_STRENGTH, length=LENGTH, nparts=nparts))
            lat.initialize()
            return lat
        lat = LinacAccLattice("sol_linac")
        seq = Sequence("seq")
        node = Solenoid("sol")
        node.setLength(LENGTH)
        node.setnParts(nparts)
        node.setParam("B", B_STRENGTH)
        seq.addNode(node)
        lat.addNode(node)
        lat.initialize()
        return lat


    M_ode = solenoid_ode_matrix(B_STRENGTH, LENGTH)
    M_exact = solenoid_closed_form(B_STRENGTH, LENGTH)
    ode_err = float(np.max(np.abs(M_ode - M_exact)))
    cov_round = np.diag([1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-10])
    expected_rms_x = math.sqrt((M_exact @ cov_round[:4, :4] @ M_exact.T)[0, 0]) * 1e3
    print(
        f"[oracle] ODE vs closed-form max |diff| {ode_err:.2e}; "
        f"expected (x|x) {M_exact[0, 0]:+.6f}, (x|y') {M_exact[0, 3]:+.6f}, "
        f"det +1.000000, round-beam rms_x {expected_rms_x:.4f} mm"
    )

    odd_bad = True
    even_ok = True
    fit_ok = True

    for kind in ("SolenoidTEAPOT", "Solenoid"):
        for nparts in (1, 3, 2, 10):
            lat = make_solenoid_lattice(kind, nparts)
            M_trk = track_jacobian_4x4(lat)
            env_an = Envelope(
                cov_matrix=cov_round.copy(),
                kin_energy=KIN_ENERGY,
                mass=mass_proton,
                charge=1.0,
            )
            M_an_full = lat.trackEnvelope(env_an, fit=False, return_matrix=True)
            assert M_an_full is not None
            M_an = M_an_full[:4, :4]
            env_fit = Envelope(
                cov_matrix=cov_round.copy(),
                kin_energy=KIN_ENERGY,
                mass=mass_proton,
                charge=1.0,
            )
            M_fit_full = lat.trackEnvelope(env_fit, fit=True, return_matrix=True)
            assert M_fit_full is not None
            M_fit = M_fit_full[:4, :4]

            det_an = float(np.linalg.det(M_an))
            err_an = float(np.max(np.abs(M_an - M_ode)))
            err_fit = float(np.max(np.abs(M_fit - M_ode)))
            err_trk = float(np.max(np.abs(M_trk - M_ode)))
            rms_an = math.sqrt(env_an.cov_matrix[0, 0]) * 1e3
            rms_fit = math.sqrt(env_fit.cov_matrix[0, 0]) * 1e3

            tag = "odd" if nparts % 2 == 1 else "even control"
            print(
                f"[{kind}, nparts={nparts}, {tag}] det={det_an:+.6f}, "
                f"(x|x)={M_an[0, 0]:+.6f} (expected {M_ode[0, 0]:+.6f}), "
                f"(x|y')={M_an[0, 3]:+.6f} (expected {M_ode[0, 3]:+.6f}), "
                f"rms_x={rms_an:.4f} mm (fit=True {rms_fit:.4f} mm, expected {expected_rms_x:.4f} mm); "
                f"max|an-ODE|={err_an:.2e}, max|fit-ODE|={err_fit:.2e}, max|trk-ODE|={err_trk:.2e}"
            )
            fit_ok &= err_fit < 1e-12 and err_trk < 1e-12
            if nparts % 2 == 1:
                odd_bad &= abs(det_an + 1.0) < 1e-12 and err_an > 1.5
            else:
                even_ok &= abs(det_an - 1.0) < 1e-12 and err_an < 1e-12

    # Even slice count (nparts=10) with 2D space charge: intermediate odd-slice flips distort the
    # beam cross-section where sc_matrix_2d is evaluated, so the error no longer cancels.
    cov_asym = np.diag([(2e-3) ** 2, (1e-3) ** 2, (1e-3) ** 2, (1e-3) ** 2, (1e-2) ** 2, (1e-5) ** 2])
    nparts_sc = 10
    intensity = 1e8
    sc_bad = True
    for kind in ("SolenoidTEAPOT", "Solenoid"):
        lat = make_solenoid_lattice(kind, nparts_sc)
        env_an = Envelope(
            cov_matrix=cov_asym.copy(),
            kin_energy=KIN_ENERGY,
            mass=mass_proton,
            charge=1.0,
            intensity=intensity,
        )
        env_fit = env_an.copy()
        env_ref = env_an.copy()
        lat.trackEnvelope(env_an, sc="2d", fit=False)
        lat.trackEnvelope(env_fit, sc="2d", fit=True)

        # Independent step-by-step oracle using the exact slice solenoid matrix and the same 2D SC kicks.
        ds = LENGTH / nparts_sc
        M_slice = np.eye(7)
        M_slice[:4, :4] = solenoid_closed_form(B_STRENGTH, ds)
        M_slice[4, 5] = ds / (env_ref.gamma**3 * env_ref.beta**2 * env_ref.mass)
        for _ in range(nparts_sc):
            env_ref.apply_matrix(env_ref.sc_matrix(ds, model="2d"))
            env_ref.apply_matrix(M_slice)

        rms_x_an = math.sqrt(env_an.cov_matrix[0, 0]) * 1e3
        rms_x_fit = math.sqrt(env_fit.cov_matrix[0, 0]) * 1e3
        rms_x_ref = math.sqrt(env_ref.cov_matrix[0, 0]) * 1e3
        fit_ref_diff = float(np.max(np.abs(env_fit.cov_matrix - env_ref.cov_matrix)))
        print(
            f"[{kind}, nparts={nparts_sc}, sc=2d, N={intensity:.0e}] "
            f"rms_x observed {rms_x_an:.4f} mm, fit=True {rms_x_fit:.4f} mm, "
            f"expected {rms_x_ref:.4f} mm (exact-slice 2D SC oracle; max|fit-oracle| {fit_ref_diff:.2e})"
        )
        sc_bad &= abs(rms_x_an - rms_x_ref) > 0.2 and fit_ref_diff < 1e-15

    print("DEFECT REPRODUCED" if (odd_bad and even_ok and fit_ok and sc_bad) else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |

