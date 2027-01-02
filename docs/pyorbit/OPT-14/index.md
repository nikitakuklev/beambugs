---
title: "OPT-14: Envelope tracking silently treats DriftTEAPOT subclasses as drifts or identity, defeating fallback=True"
hide:
  - toc
---

# OPT-14 — Envelope tracking silently treats `DriftTEAPOT` subclasses as drifts or identity, defeating `fallback=True`

| | |
|---|---|
| Code | [PyORBIT](../index.md) · Optics |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on PyORBIT commit [`db37736`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/db377365e58e), committed 2026-12-29 |
| Source | [`node_matrices.py#L64-L70`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/node_matrices.py#L64-L70)<br>[`tracking.py#L151-L176`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/tracking.py#L151-L176)<br>[`node_matrices.py#L57-L61`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/node_matrices.py#L57-L61)<br>[`sc1DNode.py#L20-L43`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/space_charge/sc1d/sc1DNode.py#L20-L43)<br>[`tracking.py#L159-L160`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/tracking.py#L159-L160)<br>[`AccLattice.py#L285-L307`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/lattice/AccLattice.py#L285-L307) |

`orbit.envelope.node_matrices._matrix_drift` is registered on `DriftTEAPOT` via `singledispatch` without an exact-type guard, unlike the `NodeTEAPOT` handler. All 55 importable `DriftTEAPOT` subclasses — including 42 active elements such as alignment errors, kickers, bumps, RF cavities, impedances and 1D space-charge nodes — silently get a drift matrix for positive length or the identity for zero length, defeating `fallback=True` because `NotImplementedError` is never raised. At 1 GeV before a 1 m drift, `dipolekicker` (1, −2 mrad) leaves the centroid at (0, 0) instead of (1.000, −2.000) mm, and a 1 MV `Harmonic_RFNode` gives zero energy-position slope ∂(dE)/∂z instead of −2.534×10⁻⁵ GeV·m⁻¹. Using `fit=True` reproduces particle tracking.

Run `python OPT-14.py`.

??? example "Reproducer: OPT-14.py"

    [Download OPT-14.py](OPT-14.py)

    ```python
    """OPT-14: Envelope tracking silently treats `DriftTEAPOT` subclasses as drifts or identity, defeating `fallback=True`

    `orbit.envelope.node_matrices._matrix_drift` is registered on `DriftTEAPOT` via `singledispatch` without an exact-type guard, unlike the `NodeTEAPOT` handler. All 55 importable `DriftTEAPOT` subclasses — including 42 active elements such as alignment errors, kickers, bumps, RF cavities, impedances and 1D space-charge nodes — silently get a drift matrix for positive length or the identity for zero length, defeating `fallback=True` because `NotImplementedError` is never raised. At 1 GeV before a 1 m drift, `dipolekicker` (1, −2 mrad) leaves the centroid at (0, 0) instead of (1.000, −2.000) mm, and a 1 MV `Harmonic_RFNode` gives zero energy-position slope ∂(dE)/∂z instead of −2.534×10⁻⁵ GeV·m⁻¹. Using `fit=True` reproduces particle tracking.

    The script places representative `DriftTEAPOT` subclasses (`dipolekicker`, `coorddisplacement`, `straightrotationxy`, `quadkicker`, `Harmonic_RFNode`, and `SC1D_AccNode`) in 1 GeV proton lattices and compares `trackEnvelope` under `fit=False`, `fit=False, fallback=True`, and `fit=True` against particle tracking and each element's closed-form linear map. `RingRFTEAPOT` (a `NodeTEAPOT` subclass, which raises `NotImplementedError` and falls back cleanly under `fallback=True`), `SC2p5D_AccNode` (an `SC_Base_AccNode` subclass that raises `NotImplementedError`), and plain `DriftTEAPOT` serve as controls.
    """

    import math
    import os

    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(_v, "1")

    import numpy as np
    from orbit.core.bunch import Bunch  # ty: ignore[unresolved-import]
    from orbit.core.spacecharge import SpaceChargeCalc2p5D  # ty: ignore[unresolved-import]
    from orbit.envelope import Envelope
    from orbit.errors import coorddisplacement, dipolekicker, quadkicker, straightrotationxy
    from orbit.rf_cavities import Harmonic_RFNode
    from orbit.space_charge.sc1d import SC1D_AccNode
    from orbit.space_charge.sc2p5d import SC2p5D_AccNode
    from orbit.teapot import DriftTEAPOT, RingRFTEAPOT, TEAPOT_Lattice
    from orbit.utils.consts import mass_proton

    KIN_ENERGY = 1.0  # GeV
    COV_ASYM = np.diag([(2e-3) ** 2, (1e-3) ** 2, (1e-3) ** 2, (1e-3) ** 2, (1e-2) ** 2, (1e-4) ** 2])


    def make_env() -> Envelope:
        return Envelope(
            cov_matrix=COV_ASYM.copy(),
            kin_energy=KIN_ENERGY,
            mass=mass_proton,
            charge=1.0,
        )


    def track_linear_map(lat, h: float = 1e-7) -> np.ndarray:
        """7x7 linearized map (6x6 Jacobian + 6x1 centroid shift) from particle tracking."""
        M = np.eye(7)
        b0 = Bunch()
        b0.mass(mass_proton)
        b0.charge(1.0)
        b0.getSyncParticle().kinEnergy(KIN_ENERGY)
        b0.addParticle(0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
        lat.trackBunch(b0)
        M[:6, 6] = [b0.x(0), b0.xp(0), b0.y(0), b0.yp(0), b0.z(0), b0.dE(0)]
        for j in range(6):
            outs = []
            for s in (1.0, -1.0):
                b = Bunch()
                b.mass(mass_proton)
                b.charge(1.0)
                b.getSyncParticle().kinEnergy(KIN_ENERGY)
                v = [0.0] * 6
                v[j] = s * h
                b.addParticle(*v)
                lat.trackBunch(b)
                outs.append(np.array([b.x(0), b.xp(0), b.y(0), b.yp(0), b.z(0), b.dE(0)]))
            M[:6, j] = (outs[0] - outs[1]) / (2.0 * h)
        return M


    def build_line(nodes) -> TEAPOT_Lattice:
        lat = TEAPOT_Lattice("line")
        for n in nodes:
            lat.addNode(n)
        lat.initialize()
        return lat


    def run_modes(lat):
        e_an = make_env()
        m_an = lat.trackEnvelope(e_an, fit=False, fallback=False, return_matrix=True)
        e_fb = make_env()
        m_fb = lat.trackEnvelope(e_fb, fit=False, fallback=True, return_matrix=True)
        e_fit = make_env()
        m_fit = lat.trackEnvelope(e_fit, fit=True, return_matrix=True)
        assert m_an is not None and m_fb is not None and m_fit is not None
        return (e_an, m_an), (e_fb, m_fb), (e_fit, m_fit)


    bad = True
    controls_ok = True

    # 1. dipolekicker(1 mrad, -2 mrad) before a 1 m drift: analytic exit centroid is (1, -2) mm.
    lat_dk = build_line([dipolekicker(1e-3, -2e-3, "dk"), DriftTEAPOT("d1", 1.0)])
    (e_an, _), (e_fb, _), (e_fit, _) = run_modes(lat_dk)
    m_trk = track_linear_map(lat_dk)
    exp_xy = (1.0, -2.0)  # mm: L * (dxp, dyp)
    print(
        f"[dipolekicker + 1 m drift] centroid (x, y) mm: "
        f"fit=False ({e_an.centroid[0] * 1e3:+.4f}, {e_an.centroid[2] * 1e3:+.4f}), "
        f"fallback=True ({e_fb.centroid[0] * 1e3:+.4f}, {e_fb.centroid[2] * 1e3:+.4f}), "
        f"fit=True ({e_fit.centroid[0] * 1e3:+.4f}, {e_fit.centroid[2] * 1e3:+.4f}), "
        f"tracked ({m_trk[0, 6] * 1e3:+.4f}, {m_trk[2, 6] * 1e3:+.4f}), "
        f"expected ({exp_xy[0]:+.4f}, {exp_xy[1]:+.4f}) (L*dx', L*dy')"
    )
    bad &= np.allclose(e_an.centroid, 0.0) and np.allclose(e_fb.centroid, 0.0)
    controls_ok &= abs(e_fit.centroid[0] * 1e3 - exp_xy[0]) < 1e-9 and abs(
        e_fit.centroid[2] * 1e3 - exp_xy[1]
    ) < 1e-9

    # 2. coorddisplacement(1 mm, 2 mm) before a 1 m drift: analytic exit centroid is (1, 2) mm.
    lat_cd = build_line([coorddisplacement(1e-3, 0.0, 2e-3, 0.0, 0.0, 0.0, "cd"), DriftTEAPOT("d1", 1.0)])
    (e_an, _), (e_fb, _), (e_fit, _) = run_modes(lat_cd)
    m_trk = track_linear_map(lat_cd)
    print(
        f"[coorddisplacement + 1 m drift] centroid (x, y) mm: "
        f"fit=False ({e_an.centroid[0] * 1e3:+.4f}, {e_an.centroid[2] * 1e3:+.4f}), "
        f"fallback=True ({e_fb.centroid[0] * 1e3:+.4f}, {e_fb.centroid[2] * 1e3:+.4f}), "
        f"fit=True ({e_fit.centroid[0] * 1e3:+.4f}, {e_fit.centroid[2] * 1e3:+.4f}), "
        f"tracked ({m_trk[0, 6] * 1e3:+.4f}, {m_trk[2, 6] * 1e3:+.4f}), "
        f"expected (+1.0000, +2.0000) (dx, dy)"
    )
    bad &= np.allclose(e_an.centroid, 0.0) and np.allclose(e_fb.centroid, 0.0)
    controls_ok &= abs(e_fit.centroid[0] * 1e3 - 1.0) < 1e-9 and abs(e_fit.centroid[2] * 1e3 - 2.0) < 1e-9

    # 3. straightrotationxy(30 deg): x_out = c*x + s*y, y_out = -s*x + c*y.
    #    For diagonal input cov (sigma_x = 2 mm, sigma_y = 1 mm):
    #    <x^2> = c^2*4 + s^2*1 = 3.25 mm^2 (rms 1.8028 mm), <xy> = -c*s*(4 - 1) = -1.2990 mm^2.
    theta = math.radians(30.0)
    lat_rot = build_line([straightrotationxy(theta, "rot")])
    (e_an, _), (e_fb, _), (e_fit, _) = run_modes(lat_rot)
    m_trk = track_linear_map(lat_rot)
    cov_trk = m_trk[:6, :6] @ COV_ASYM @ m_trk[:6, :6].T
    exp_rms_x = math.sqrt(math.cos(theta) ** 2 * 4.0 + math.sin(theta) ** 2 * 1.0)
    exp_xy_cov = -math.cos(theta) * math.sin(theta) * (4.0 - 1.0)
    print(
        f"[straightrotationxy(30 deg)] rms_x mm / <xy> mm^2: "
        f"fit=False {math.sqrt(e_an.cov_matrix[0, 0]) * 1e3:.4f} / {e_an.cov_matrix[0, 2] * 1e6:+.4f}, "
        f"fallback=True {math.sqrt(e_fb.cov_matrix[0, 0]) * 1e3:.4f} / {e_fb.cov_matrix[0, 2] * 1e6:+.4f}, "
        f"fit=True {math.sqrt(e_fit.cov_matrix[0, 0]) * 1e3:.4f} / {e_fit.cov_matrix[0, 2] * 1e6:+.4f}, "
        f"tracked {math.sqrt(cov_trk[0, 0]) * 1e3:.4f} / {cov_trk[0, 2] * 1e6:+.4f}, "
        f"expected {exp_rms_x:.4f} / {exp_xy_cov:+.4f} (exact 30 deg rotation)"
    )
    bad &= abs(e_an.cov_matrix[0, 2]) < 1e-18 and abs(e_fb.cov_matrix[0, 2]) < 1e-18
    controls_ok &= abs(e_fit.cov_matrix[0, 2] * 1e6 - exp_xy_cov) < 1e-9

    # 4. quadkicker(0.5): xp += +k*x, yp += -k*y, so (x'|x) = +0.5 m^-1.
    k_qk = 0.5
    lat_qk = build_line([quadkicker(k_qk, "qk")])
    (_, m_an), (_, m_fb), (_, m_fit) = run_modes(lat_qk)
    m_trk = track_linear_map(lat_qk)
    print(
        f"[quadkicker(0.5)] (x'|x) m^-1: "
        f"fit=False {m_an[1, 0]:+.6f}, fallback=True {m_fb[1, 0]:+.6f}, "
        f"fit=True {m_fit[1, 0]:+.6f}, tracked {m_trk[1, 0]:+.6f}, "
        f"expected {k_qk:+.6f} (QuadKicker xp += k*x)"
    )
    bad &= abs(m_an[1, 0]) < 1e-15 and abs(m_fb[1, 0]) < 1e-15
    controls_ok &= abs(m_fit[1, 0] - k_qk) < 1e-12

    # 5. Harmonic_RFNode (V = 1 MV = 1e-3 GeV, ring length 248 m, h = 1, phi_s = 0):
    #    dE += q * V * sin(-h * (2*pi/L_ring) * z), so d(dE)/dz = -q * V * h * 2*pi/L_ring.
    ring_L = 248.0
    z_to_phi = 2.0 * math.pi / ring_L
    V_rf = 1e-3  # GeV (1 MV)
    exp_slope = -1.0 * V_rf * z_to_phi
    lat_rf = build_line([Harmonic_RFNode(z_to_phi, 0.0, 1.0, V_rf, 0.0, 0.0, "rf")])
    (_, m_an), (_, m_fb), (_, m_fit) = run_modes(lat_rf)
    m_trk = track_linear_map(lat_rf)
    print(
        f"[Harmonic_RFNode, 1 MV, L=248 m] (dE|z) GeV/m: "
        f"fit=False {m_an[5, 4]:+.6e}, fallback=True {m_fb[5, 4]:+.6e}, "
        f"fit=True {m_fit[5, 4]:+.6e}, tracked {m_trk[5, 4]:+.6e}, "
        f"expected {exp_slope:+.6e} (-q*V*2pi/L_ring)"
    )
    bad &= abs(m_an[5, 4]) < 1e-18 and abs(m_fb[5, 4]) < 1e-18
    controls_ok &= abs(m_fit[5, 4] - exp_slope) < 1e-12

    # 6. SC1D_AccNode inherits from DriftTEAPOT (not SC_Base_AccNode), so it silently returns identity
    #    instead of raising NotImplementedError like SC2p5D_AccNode.
    lat_sc1d = build_line([SC1D_AccNode(2.0, 100.0, 1, 1, 32, "sc1d")])
    try:
        m_sc1d = lat_sc1d.trackEnvelope(make_env(), fit=False, fallback=False, return_matrix=True)
        assert m_sc1d is not None
        sc1d_silent = bool(np.allclose(m_sc1d, np.eye(7)))
        print(
            f"[SC1D_AccNode] fit=False returned identity ({sc1d_silent}); "
            "expected NotImplementedError (space-charge node)"
        )
        bad &= sc1d_silent
    except NotImplementedError:
        print("[SC1D_AccNode] raised NotImplementedError")
        bad = False

    # Control A: SC2p5D_AccNode (SC_Base_AccNode subclass) raises NotImplementedError.
    lat_sc25 = build_line([SC2p5D_AccNode(SpaceChargeCalc2p5D(16, 16, 4), "sc2p5d")])
    try:
        lat_sc25.trackEnvelope(make_env(), fit=False, fallback=False)
        print("[control, SC2p5D_AccNode] did not raise")
        controls_ok = False
    except NotImplementedError:
        print("[control, SC2p5D_AccNode] fit=False raised NotImplementedError as expected")

    # Control B: RingRFTEAPOT (NodeTEAPOT subclass) raises NotImplementedError and works with fallback=True.
    lat_rrf = build_line(
        [
            DriftTEAPOT("d0", ring_L),
            RingRFTEAPOT("rrf", harmonics=[1], voltages=[V_rf], phases=[0.0], ringlength=ring_L),
        ]
    )
    rrf_raised = False
    try:
        lat_rrf.trackEnvelope(make_env(), fit=False, fallback=False)
    except NotImplementedError:
        rrf_raised = True
    m_rrf_fb = lat_rrf.trackEnvelope(make_env(), fit=False, fallback=True, return_matrix=True)
    assert m_rrf_fb is not None
    m_rrf_trk = track_linear_map(lat_rrf)
    exp_rrf_slope = +1.0 * V_rf * z_to_phi  # RingRF uses +sin(h * 2*pi/L_ring * z)
    print(
        f"[control, RingRFTEAPOT] fit=False raised NotImplementedError: {rrf_raised}; "
        f"fallback=True (dE|z)={m_rrf_fb[5, 4]:+.6e}, tracked {m_rrf_trk[5, 4]:+.6e}, "
        f"expected {exp_rrf_slope:+.6e}"
    )
    controls_ok &= rrf_raised and abs(m_rrf_fb[5, 4] - exp_rrf_slope) < 1e-12

    # Control C: plain DriftTEAPOT with fit=False matches exact drift matrix.
    lat_dr = build_line([DriftTEAPOT("d", 2.0)])
    m_dr = lat_dr.trackEnvelope(make_env(), fit=False, return_matrix=True)
    assert m_dr is not None
    m_dr_trk = track_linear_map(lat_dr)
    dr_err = float(np.max(np.abs(m_dr - m_dr_trk)))
    print(f"[control, DriftTEAPOT(2 m)] max |fit=False - tracked| {dr_err:.2e}")
    controls_ok &= dr_err < 1e-14

    print("DEFECT REPRODUCED" if (bad and controls_ok) else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |

