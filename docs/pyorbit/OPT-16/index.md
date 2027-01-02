---
title: "OPT-16: Envelope DCorrectorV handler applies the vertical dipole kick with the opposite sign"
hide:
  - toc
---

# OPT-16 — Envelope `DCorrectorV` handler applies the vertical dipole kick with the opposite sign

| | |
|---|---|
| Code | [PyORBIT](../index.md) · Optics |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on PyORBIT commit [`db37736`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/db377365e58e), committed 2026-12-29 |
| Source | [`node_matrices.py#L225-L233`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/node_matrices.py#L225-L233)<br>[`node_matrices.py#L215-L222`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/node_matrices.py#L215-L222)<br>[`LinacAccNodes.py#L783-L798`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/py_linac/lattice/LinacAccNodes.py#L783-L798)<br>[`LinacAccNodes.py#L859-L860`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/py_linac/lattice/LinacAccNodes.py#L859-L860)<br>[`LinacAccNodes.py#L739-L754`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/py_linac/lattice/LinacAccNodes.py#L739-L754) |

`orbit.envelope.node_matrices._matrix_corrector_v` computes the vertical kick of a linac `DCorrectorV` node with a leading minus sign (`-field`), opposite to `DCorrectorV.track` and the Lorentz force qv×B (q the charge, v the velocity, B the horizontal field along x). Under `trackEnvelope` with analytic matrices (`fit=False`), every vertical dipole corrector deflects the envelope centroid in the wrong vertical direction for both positive and negative charges. For a 100 MeV particle through a 0.2 m, 0.01 T corrector, `fit=False` gives Δy′ = −1.349 mrad for q = +1 and +1.349 mrad for q = −1, where particle tracking and Lorentz-force integration give +1.349 mrad and −1.349 mrad. `DCorrectorH` and `fit=True` give the correct sign.

Run `python OPT-16.py`.

??? example "Reproducer: OPT-16.py"

    [Download OPT-16.py](OPT-16.py)

    ```python
    """OPT-16: Envelope `DCorrectorV` handler applies the vertical dipole kick with the opposite sign

    `orbit.envelope.node_matrices._matrix_corrector_v` computes the vertical kick of a linac `DCorrectorV` node with a leading minus sign (`-field`), opposite to `DCorrectorV.track` and the Lorentz force qv×B (q the charge, v the velocity, B the horizontal field along x). Under `trackEnvelope` with analytic matrices (`fit=False`), every vertical dipole corrector deflects the envelope centroid in the wrong vertical direction for both positive and negative charges. For a 100 MeV particle through a 0.2 m, 0.01 T corrector, `fit=False` gives Δy′ = −1.349 mrad for q = +1 and +1.349 mrad for q = −1, where particle tracking and Lorentz-force integration give +1.349 mrad and −1.349 mrad. `DCorrectorH` and `fit=True` give the correct sign.

    The script tracks 100 MeV particles with charge q = +1 and q = −1 through a linac `DCorrectorV` (B = 0.01 T, effective length 0.2 m, at `nparts=1` and `nparts=4`) followed by a 1 m drift, comparing `trackEnvelope` (`fit=False` and `fit=True`) with `trackBunch` and a direct SI integration of the relativistic Lorentz equation dp/dt = q(v × B). `DCorrectorH` under `fit=False` and `DCorrectorV` under `fit=True` are the controls.
    """

    import math
    import os

    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(_v, "1")

    import numpy as np
    from orbit.core.bunch import Bunch  # ty: ignore[unresolved-import]
    from orbit.envelope import Envelope
    from orbit.py_linac.lattice import DCorrectorH, DCorrectorV, Drift, LinacAccLattice, Sequence
    from orbit.utils.consts import mass_proton, speed_of_light
    from scipy.integrate import solve_ivp

    B_FIELD = 0.01  # T
    EFF_LENGTH = 0.2  # m
    DRIFT_LENGTH = 1.0  # m
    KIN_ENERGY = 0.1  # GeV (100 MeV)
    E_CHARGE = 1.602176634e-19  # C


    def lorentz_kick_mrad(charge: float, b_vec: np.ndarray) -> tuple[float, float]:
        """Integrate relativistic dp/dt = q (v x B) in SI units across z in [0, EFF_LENGTH]."""
        m_si = mass_proton * 1e9 * E_CHARGE / (speed_of_light**2)
        p_gev = math.sqrt(KIN_ENERGY * (KIN_ENERGY + 2.0 * mass_proton))
        p_si = p_gev * 1e9 * E_CHARGE / speed_of_light

        def rhs(_t: float, state: np.ndarray) -> np.ndarray:
            p = state[3:]
            gam = math.sqrt(1.0 + float(np.dot(p, p)) / (m_si * speed_of_light) ** 2)
            v = p / (gam * m_si)
            dp = charge * E_CHARGE * np.cross(v, b_vec)
            return np.concatenate([v, dp])

        def stop_at_exit(_t: float, state: np.ndarray) -> float:
            return float(state[2] - EFF_LENGTH)

        stop_at_exit.terminal = True  # ty: ignore[unresolved-attribute]
        sol = solve_ivp(
            rhs,
            (0.0, 1e-6),
            np.array([0.0, 0.0, 0.0, 0.0, 0.0, p_si]),
            events=stop_at_exit,
            method="DOP853",
            rtol=1e-13,
            atol=1e-22,
        )
        p_out = sol.y_events[0][0][3:]
        return float(p_out[0] / p_si * 1e3), float(p_out[1] / p_si * 1e3)


    def make_corrector_lattice(cls, nparts: int) -> LinacAccLattice:
        lat = LinacAccLattice("corr")
        seq = Sequence("seq")
        corr = cls("c1")
        corr.setParam("B", B_FIELD)
        corr.setParam("effLength", EFF_LENGTH)
        corr.setnParts(nparts)
        dr = Drift("d1")
        dr.setLength(DRIFT_LENGTH)
        seq.addNode(corr)
        seq.addNode(dr)
        lat.addNode(corr)
        lat.addNode(dr)
        lat.initialize()
        return lat


    bad = True
    controls_ok = True

    for label, cls, axis_pos, axis_ang, b_vec in (
        ("DCorrectorV", DCorrectorV, 2, 3, np.array([B_FIELD, 0.0, 0.0])),
        ("DCorrectorH", DCorrectorH, 0, 1, np.array([0.0, B_FIELD, 0.0])),
    ):
        for charge in (1.0, -1.0):
            lor_dxp, lor_dyp = lorentz_kick_mrad(charge, b_vec)
            lor_ang = lor_dyp if label == "DCorrectorV" else lor_dxp
            for nparts in (1, 4):
                lat = make_corrector_lattice(cls, nparts)
                b = Bunch()
                b.mass(mass_proton)
                b.charge(charge)
                b.getSyncParticle().kinEnergy(KIN_ENERGY)
                b.addParticle(0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
                lat.trackBunch(b)
                trk_coords = [b.x(0), b.xp(0), b.y(0), b.yp(0)]
                trk_pos = trk_coords[axis_pos] * 1e3
                trk_ang = trk_coords[axis_ang] * 1e3

                env_an = Envelope(
                    cov_matrix=np.eye(6) * 1e-6,
                    kin_energy=KIN_ENERGY,
                    mass=mass_proton,
                    charge=charge,
                )
                env_fit = env_an.copy()
                lat.trackEnvelope(env_an, fit=False)
                lat.trackEnvelope(env_fit, fit=True)

                an_ang = env_an.centroid[axis_ang] * 1e3
                an_pos = env_an.centroid[axis_pos] * 1e3
                fit_ang = env_fit.centroid[axis_ang] * 1e3
                fit_pos = env_fit.centroid[axis_pos] * 1e3

                role = "control" if label == "DCorrectorH" else "fault"
                coord_name = "y" if label == "DCorrectorV" else "x"
                print(
                    f"[{label}, {role}, q={charge:+.0f}, nparts={nparts}] "
                    f"d{coord_name}' mrad: fit=False {an_ang:+.6f}, fit=True {fit_ang:+.6f}, "
                    f"tracked {trk_ang:+.6f}, Lorentz ODE {lor_ang:+.6f}; "
                    f"{coord_name}_exit mm: fit=False {an_pos:+.6f}, tracked {trk_pos:+.6f}"
                )
                controls_ok &= abs(fit_ang - trk_ang) < 1e-9 and abs(fit_pos - trk_pos) < 1e-9
                controls_ok &= abs(trk_ang - lor_ang) < 1e-4  # PyORBIT uses 0.299792 vs c/1e9
                if label == "DCorrectorV":
                    bad &= abs(an_ang + trk_ang) < 1e-9 and abs(an_ang - trk_ang) > 2.0
                else:
                    controls_ok &= abs(an_ang - trk_ang) < 1e-9

    print("DEFECT REPRODUCED" if (bad and controls_ok) else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |

