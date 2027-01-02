---
title: "OPT-18: Envelope solenoid handlers scale B by sign(charge) instead of charge, mis-focusing multiply charged ions"
hide:
  - toc
---

# OPT-18 — Envelope solenoid handlers scale `B` by `sign(charge)` instead of `charge`, mis-focusing multiply charged ions

| | |
|---|---|
| Code | [PyORBIT](../index.md) · Optics |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on PyORBIT commit [`db37736`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/db377365e58e), committed 2026-12-29 |
| Source | [`node_matrices.py#L73-L82`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/node_matrices.py#L73-L82)<br>[`node_matrices.py#L236-L241`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/node_matrices.py#L236-L241)<br>[`LinacAccNodes.py#L882-L894`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/py_linac/lattice/LinacAccNodes.py#L882-L894)<br>[`teapotbase.cc#L1387-L1396`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/src/teapot/teapotbase.cc#L1387-L1396)<br>[`envelope.py#L104-L106`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/envelope.py#L104-L106)<br>[`node_matrices.py#L215-L233`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/node_matrices.py#L215-L233)<br>[`test_envelope.py#L335-L353`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/tests/py/orbit/test_envelope.py#L335-L353) |

`orbit.envelope.node_matrices._matrix_solenoid_teapot` and `_matrix_solenoid_linac` scale the solenoid strength parameter `B` by `np.sign(envelope.charge)` instead of `envelope.charge`, whereas PyORBIT's solenoid tracking kernel multiplies `B` by the full charge number q. For any ion with |q| ≠ 1, `trackEnvelope` with analytic matrices (`fit=False`) applies the |q| = 1 focusing and rotation strength for both `SolenoidTEAPOT` and linac `Solenoid`. At B = 0.5 m⁻¹, length 1 m and two slices, (x′|x) is −0.05993 m⁻¹ for every charge instead of −0.2104 m⁻¹ for q = ±2 and −0.3741 m⁻¹ for q = +3; over 2 m a round q = +2 beam exits at 2.109 mm rms instead of 1.768 mm. Unit charges (q = ±1) and `fit=True` match tracking.

Run `python OPT-18.py`.

??? example "Reproducer: OPT-18.py"

    [Download OPT-18.py](OPT-18.py)

    ```python
    """OPT-18: Envelope solenoid handlers scale `B` by `sign(charge)` instead of `charge`, mis-focusing multiply charged ions

    `orbit.envelope.node_matrices._matrix_solenoid_teapot` and `_matrix_solenoid_linac` scale the solenoid strength parameter `B` by `np.sign(envelope.charge)` instead of `envelope.charge`, whereas PyORBIT's solenoid tracking kernel multiplies `B` by the full charge number q. For any ion with |q| ≠ 1, `trackEnvelope` with analytic matrices (`fit=False`) applies the |q| = 1 focusing and rotation strength for both `SolenoidTEAPOT` and linac `Solenoid`. At B = 0.5 m⁻¹, length 1 m and two slices, (x′|x) is −0.05993 m⁻¹ for every charge instead of −0.2104 m⁻¹ for q = ±2 and −0.3741 m⁻¹ for q = +3; over 2 m a round q = +2 beam exits at 2.109 mm rms instead of 1.768 mm. Unit charges (q = ±1) and `fit=True` match tracking.

    The script tracks 1 GeV ions with charges q = +1, −1, +2, −2, and +3 through `SolenoidTEAPOT` and linac `Solenoid` (B = 0.5 m⁻¹, L = 1 m, `nparts=2` so the even slice count cancels the odd-slice matrix sign flip) and compares `trackEnvelope` (`fit=False` and `fit=True`) against particle tracking and the exact hard-edge solenoid matrix of strength q·B. It also compares the exit rms beam size of a 1 mm round q = +2 beam over L = 2 m. Charges q = ±1 and `fit=True` serve as controls.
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

    B_PARAM = 0.5  # m^-1
    LENGTH = 1.0  # m
    KIN_ENERGY = 1.0  # GeV
    NPARTS = 2  # Even slice count cancels the separate odd-slice solenoid matrix sign fault.
    COV_ROUND = np.diag([1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-10])


    def solenoid_exact_4x4(B_eff: float, length: float) -> np.ndarray:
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


    def make_solenoid_lattice(kind: str, length: float):
        if kind == "SolenoidTEAPOT":
            lat = TEAPOT_Lattice("sol_tp")
            lat.addNode(SolenoidTEAPOT("sol", B=B_PARAM, length=length, nparts=NPARTS))
            lat.initialize()
            return lat
        lat = LinacAccLattice("sol_lin")
        seq = Sequence("seq")
        node = Solenoid("sol")
        node.setLength(length)
        node.setnParts(NPARTS)
        node.setParam("B", B_PARAM)
        seq.addNode(node)
        lat.addNode(node)
        lat.initialize()
        return lat


    def track_jacobian_4x4(lat, charge: float, h: float = 1e-6) -> np.ndarray:
        M = np.zeros((4, 4))
        for j in range(4):
            outs = []
            for s in (1.0, -1.0):
                b = Bunch()
                b.mass(mass_proton)
                b.charge(charge)
                b.getSyncParticle().kinEnergy(KIN_ENERGY)
                v = [0.0] * 6
                v[j] = s * h
                b.addParticle(*v)
                lat.trackBunch(b)
                outs.append(np.array([b.x(0), b.xp(0), b.y(0), b.yp(0)]))
            M[:, j] = (outs[0] - outs[1]) / (2.0 * h)
        return M


    bad = True
    controls_ok = True

    for kind in ("SolenoidTEAPOT", "Solenoid"):
        lat = make_solenoid_lattice(kind, LENGTH)
        for charge in (1.0, -1.0, 2.0, -2.0, 3.0):
            env_an = Envelope(
                cov_matrix=COV_ROUND.copy(),
                kin_energy=KIN_ENERGY,
                mass=mass_proton,
                charge=charge,
            )
            env_fit = env_an.copy()
            M_an_full = lat.trackEnvelope(env_an, fit=False, return_matrix=True)
            M_fit_full = lat.trackEnvelope(env_fit, fit=True, return_matrix=True)
            assert M_an_full is not None and M_fit_full is not None
            M_an = M_an_full[:4, :4]
            M_fit = M_fit_full[:4, :4]
            M_trk = track_jacobian_4x4(lat, charge)
            M_exp = solenoid_exact_4x4(charge * B_PARAM, LENGTH)
            M_sgn = solenoid_exact_4x4(math.copysign(B_PARAM, charge), LENGTH)

            err_an_exp = float(np.max(np.abs(M_an - M_exp)))
            err_an_sgn = float(np.max(np.abs(M_an - M_sgn)))
            err_fit_exp = float(np.max(np.abs(M_fit - M_exp)))
            err_trk_exp = float(np.max(np.abs(M_trk - M_exp)))
            role = "control" if abs(charge) == 1.0 else "fault"
            print(
                f"[{kind}, q={charge:+.0f}, {role}] (x'|x): fit=False {M_an[1, 0]:+.6f}, "
                f"fit=True {M_fit[1, 0]:+.6f}, tracked {M_trk[1, 0]:+.6f}, "
                f"expected {M_exp[1, 0]:+.6f} (exact M(q*B)); "
                f"max|an-M(qB)|={err_an_exp:.4f}, max|an-M(sgn(q)B)|={err_an_sgn:.2e}, "
                f"max|fit-M(qB)|={err_fit_exp:.2e}"
            )
            controls_ok &= err_fit_exp < 1e-13 and err_trk_exp < 1e-13
            if abs(charge) == 1.0:
                controls_ok &= err_an_exp < 1e-13
            else:
                bad &= err_an_exp > 0.2 and err_an_sgn < 1e-13

    # Exit beam-size check over L = 2 m for a round 1 mm / 1 mrad q = +2 ion beam.
    M_exp_2m = solenoid_exact_4x4(2.0 * B_PARAM, 2.0)
    exp_rms_2m = math.sqrt((M_exp_2m @ COV_ROUND[:4, :4] @ M_exp_2m.T)[0, 0]) * 1e3
    for kind in ("SolenoidTEAPOT", "Solenoid"):
        lat2 = make_solenoid_lattice(kind, 2.0)
        env_an2 = Envelope(cov_matrix=COV_ROUND.copy(), kin_energy=KIN_ENERGY, mass=mass_proton, charge=2.0)
        env_fit2 = env_an2.copy()
        lat2.trackEnvelope(env_an2, fit=False)
        lat2.trackEnvelope(env_fit2, fit=True)
        rms_an2 = math.sqrt(env_an2.cov_matrix[0, 0]) * 1e3
        rms_fit2 = math.sqrt(env_fit2.cov_matrix[0, 0]) * 1e3
        print(
            f"[{kind}, L=2 m, q=+2, round beam] rms_x: fit=False {rms_an2:.4f} mm, "
            f"fit=True {rms_fit2:.4f} mm, expected {exp_rms_2m:.4f} mm (exact M(2*B))"
        )
        bad &= abs(rms_an2 - exp_rms_2m) > 0.3
        controls_ok &= abs(rms_fit2 - exp_rms_2m) < 1e-12

    print("DEFECT REPRODUCED" if (bad and controls_ok) else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |

