---
title: "OPT-17: Envelope tracking silently drops zero-length multipoles and kls strengths on quadrupoles and continuous-focusing nodes"
hide:
  - toc
---

# OPT-17 — Envelope tracking silently drops zero-length multipoles and `kls` strengths on quadrupoles and continuous-focusing nodes

| | |
|---|---|
| Code | [PyORBIT](../index.md) · Optics |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on PyORBIT commit [`db37736`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/db377365e58e), committed 2026-12-29 |
| Source | [`node_matrices.py#L85-L92`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/node_matrices.py#L85-L92)<br>[`teapot.py#L823-L860`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/teapot/teapot.py#L823-L860)<br>[`node_matrices.py#L95-L103`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/node_matrices.py#L95-L103)<br>[`teapot.py#L981-L1020`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/teapot/teapot.py#L981-L1020)<br>[`node_matrices.py#L179-L189`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/node_matrices.py#L179-L189)<br>[`teapot.py#L1547-L1585`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/teapot/teapot.py#L1547-L1585)<br>[`node_matrices.py#L192-L198`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/node_matrices.py#L192-L198)<br>[`LinacAccNodes.py#L433-L477`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/py_linac/lattice/LinacAccNodes.py#L433-L477)<br>[`node_matrices.py#L106-L110`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/node_matrices.py#L106-L110)<br>[`node_matrices.py#L201-L204`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/node_matrices.py#L201-L204)<br>[`tracking.py#L168-L176`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/tracking.py#L168-L176) |

In `orbit.envelope.node_matrices`, `_matrix_multipole_teapot` returns identity for `length <= 0` before checking multipole strengths `kls`, and the `QuadTEAPOT`, `ContinuousLinearFocusingTEAPOT` and linac `Quad` handlers never check `kls`. Thin multipoles (including `readMAD` lattices) and `kls` on those nodes are silently dropped under `trackEnvelope` (`fit=False`), defeating `fallback=True` because no `NotImplementedError` is raised. A 2 m thin FODO cell with integrated strengths ±0.4 m⁻¹ gets the drift block [[1, 2], [0, 1]] instead of [[0.52, 1.96], [−0.16, 1.32]], and a 1 m `QuadTEAPOT` (strength 0.5 m⁻²) with normal `kls = [0.3]` m⁻¹ gets (x′|x) = −0.4594 m⁻¹ instead of −0.7001 m⁻¹. Thick `MultipoleTEAPOT` and `BendTEAPOT` with `kls` raise `NotImplementedError`, and `fit=True` matches tracking.

Run `python OPT-17.py`.

??? example "Reproducer: OPT-17.py"

    [Download OPT-17.py](OPT-17.py)

    ```python
    """OPT-17: Envelope tracking silently drops zero-length multipoles and `kls` strengths on quadrupoles and continuous-focusing nodes

    In `orbit.envelope.node_matrices`, `_matrix_multipole_teapot` returns identity for `length <= 0` before checking multipole strengths `kls`, and the `QuadTEAPOT`, `ContinuousLinearFocusingTEAPOT` and linac `Quad` handlers never check `kls`. Thin multipoles (including `readMAD` lattices) and `kls` on those nodes are silently dropped under `trackEnvelope` (`fit=False`), defeating `fallback=True` because no `NotImplementedError` is raised. A 2 m thin FODO cell with integrated strengths ±0.4 m⁻¹ gets the drift block [[1, 2], [0, 1]] instead of [[0.52, 1.96], [−0.16, 1.32]], and a 1 m `QuadTEAPOT` (strength 0.5 m⁻²) with normal `kls = [0.3]` m⁻¹ gets (x′|x) = −0.4594 m⁻¹ instead of −0.7001 m⁻¹. Thick `MultipoleTEAPOT` and `BendTEAPOT` with `kls` raise `NotImplementedError`, and `fit=True` matches tracking.

    The script tests a thin-lens FODO cell built directly and via `readMAD`, a zero-length dipole multipole (`poles=[0]`), thick and zero-length `QuadTEAPOT` with normal and skew `kls`, `ContinuousLinearFocusingTEAPOT` with `kls`, and thick and zero-length linac `Quad` with `kls`, comparing `fit=False`, `fit=False, fallback=True`, and `fit=True` against particle tracking and analytic matrices. Thick `MultipoleTEAPOT` and `BendTEAPOT` with `kls`, which raise `NotImplementedError` and recover under `fallback=True`, are the controls.
    """

    import math
    import os
    import tempfile

    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(_v, "1")

    import numpy as np
    from orbit.core.bunch import Bunch  # ty: ignore[unresolved-import]
    from orbit.envelope import Envelope
    from orbit.py_linac.lattice import LinacAccLattice, Quad, Sequence
    from orbit.teapot import (
        BendTEAPOT,
        ContinuousLinearFocusingTEAPOT,
        DriftTEAPOT,
        MultipoleTEAPOT,
        QuadTEAPOT,
        TEAPOT_Lattice,
    )
    from orbit.utils.consts import mass_proton

    KIN_ENERGY = 1.0  # GeV
    COV0 = np.diag([1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-10])


    def make_env() -> Envelope:
        return Envelope(cov_matrix=COV0.copy(), kin_energy=KIN_ENERGY, mass=mass_proton, charge=1.0)


    def track_map(lat, h: float = 1e-7) -> np.ndarray:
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


    def run_three(lat):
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

    # Exact thin-lens FODO x-block: D(0.5) @ K(-0.4) @ D(1.0) @ K(+0.4) @ D(0.5)
    # where K(k1l) = [[1, 0], [-k1l, 1]].
    D_half = np.array([[1.0, 0.5], [0.0, 1.0]])
    D_full = np.array([[1.0, 1.0], [0.0, 1.0]])
    K_f = np.array([[1.0, 0.0], [-0.4, 1.0]])
    K_d = np.array([[1.0, 0.0], [+0.4, 1.0]])
    Mx_fodo_exact = D_half @ K_d @ D_full @ K_f @ D_half
    Mx_drift = np.array([[1.0, 2.0], [0.0, 1.0]])

    # 1. Direct thin-lens FODO using zero-length MultipoleTEAPOT.
    lat_fodo = TEAPOT_Lattice("thin_fodo")
    lat_fodo.addNode(DriftTEAPOT("d0", 0.5))
    lat_fodo.addNode(MultipoleTEAPOT("qf", length=0.0, nparts=2, poles=[1], kls=[0.4], skews=[0]))
    lat_fodo.addNode(DriftTEAPOT("d1", 1.0))
    lat_fodo.addNode(MultipoleTEAPOT("qd", length=0.0, nparts=2, poles=[1], kls=[-0.4], skews=[0]))
    lat_fodo.addNode(DriftTEAPOT("d2", 0.5))
    lat_fodo.initialize()
    (_, m_an), (_, m_fb), (_, m_fit) = run_three(lat_fodo)
    m_trk = track_map(lat_fodo)
    print(
        f"[thin FODO, direct MultipoleTEAPOT] Mx: fit=False {m_an[:2, :2].ravel().round(4).tolist()}, "
        f"fallback=True {m_fb[:2, :2].ravel().round(4).tolist()}, "
        f"fit=True {m_fit[:2, :2].ravel().round(4).tolist()}, "
        f"expected {Mx_fodo_exact.ravel().round(4).tolist()} (exact thin-lens product)"
    )
    bad &= np.allclose(m_an[:2, :2], Mx_drift) and np.allclose(m_fb[:2, :2], Mx_drift)
    controls_ok &= np.allclose(m_fit[:2, :2], Mx_fodo_exact) and np.allclose(m_trk[:2, :2], Mx_fodo_exact)

    # 2. Same thin-lens FODO imported with TEAPOT_Lattice.readMAD.
    mad_src = (
        "d0: drift, l=0.5\n"
        "d1: drift, l=1.0\n"
        "qf: multipole, k1l=0.4\n"
        "qd: multipole, k1l=-0.4\n"
        "cell: line=(d0, qf, d1, qd, d0)\n"
    )
    with tempfile.TemporaryDirectory() as tmpdir:
        mad_path = os.path.join(tmpdir, "fodo.mad")
        with open(mad_path, "w") as fh:
            fh.write(mad_src)
        lat_mad = TEAPOT_Lattice("mad_fodo")
        lat_mad.readMAD(mad_path, "cell")
    (e_an, m_an), (e_fb, m_fb), (e_fit, m_fit) = run_three(lat_mad)
    exp_rms_x = math.sqrt((Mx_fodo_exact @ COV0[:2, :2] @ Mx_fodo_exact.T)[0, 0]) * 1e3
    print(
        f"[thin FODO, readMAD] Mx fit=False {m_an[:2, :2].ravel().round(4).tolist()}, "
        f"rms_x fit=False {math.sqrt(e_an.cov_matrix[0, 0]) * 1e3:.4f} mm, "
        f"fallback=True {math.sqrt(e_fb.cov_matrix[0, 0]) * 1e3:.4f} mm, "
        f"fit=True {math.sqrt(e_fit.cov_matrix[0, 0]) * 1e3:.4f} mm, "
        f"expected {exp_rms_x:.4f} mm"
    )
    bad &= np.allclose(m_an[:2, :2], Mx_drift) and np.allclose(m_fb[:2, :2], Mx_drift)
    controls_ok &= np.allclose(m_fit[:2, :2], Mx_fodo_exact)

    # 3. Zero-length dipole multipole (poles=[0], k0l=1 mrad) + 1 m drift: multp kicks xp -= k0l.
    lat_k0 = TEAPOT_Lattice("k0l")
    lat_k0.addNode(MultipoleTEAPOT("m0", length=0.0, nparts=2, poles=[0], kls=[1e-3], skews=[0]))
    lat_k0.addNode(DriftTEAPOT("d", 1.0))
    lat_k0.initialize()
    (e_an, _), (e_fb, _), (e_fit, _) = run_three(lat_k0)
    m_trk = track_map(lat_k0)
    print(
        f"[thin dipole MultipoleTEAPOT, k0l=1 mrad + 1 m drift] x_exit mm: "
        f"fit=False {e_an.centroid[0] * 1e3:+.4f}, fallback=True {e_fb.centroid[0] * 1e3:+.4f}, "
        f"fit=True {e_fit.centroid[0] * 1e3:+.4f}, tracked {m_trk[0, 6] * 1e3:+.4f}, "
        f"expected -1.0000 (-L*k0l)"
    )
    bad &= abs(e_an.centroid[0]) < 1e-15 and abs(e_fb.centroid[0]) < 1e-15
    controls_ok &= abs(e_fit.centroid[0] * 1e3 + 1.0) < 1e-9 and abs(m_trk[0, 6] * 1e3 + 1.0) < 1e-9

    # 4. Thick QuadTEAPOT (kq=0.5, L=1 m) with normal kls=[0.3] and with skew kls=[0.3].
    for skew, label, row, col in (
        (0, "normal kls=[0.3]", 1, 0),
        (1, "skew kls=[0.3]", 1, 2),
    ):
        lat_q = TEAPOT_Lattice("q_kls")
        q = QuadTEAPOT("q", length=1.0, nparts=4, kq=0.5, poles=[1], kls=[0.3], skews=[skew])
        q.setUsageFringeFieldIN(False)
        q.setUsageFringeFieldOUT(False)
        lat_q.addNode(q)
        lat_q.initialize()
        (_, m_an), (_, m_fb), (_, m_fit) = run_three(lat_q)
        m_trk = track_map(lat_q)
        entry_name = "(x'|x)" if skew == 0 else "(x'|y)"
        print(
            f"[QuadTEAPOT L=1, kq=0.5, {label}] {entry_name}: "
            f"fit=False {m_an[row, col]:+.6f}, fallback=True {m_fb[row, col]:+.6f}, "
            f"fit=True {m_fit[row, col]:+.6f}, tracked {m_trk[row, col]:+.6f}"
        )
        bad &= abs(m_an[row, col] - m_trk[row, col]) > 0.2 and abs(m_fb[row, col] - m_an[row, col]) < 1e-15
        controls_ok &= abs(m_fit[row, col] - m_trk[row, col]) < 1e-11

    # 5. Zero-length QuadTEAPOT with kls=[0.3].
    lat_q0 = TEAPOT_Lattice("q0_kls")
    q0 = QuadTEAPOT("q0", length=0.0, nparts=2, kq=0.0, poles=[1], kls=[0.3], skews=[0])
    q0.setUsageFringeFieldIN(False)
    q0.setUsageFringeFieldOUT(False)
    lat_q0.addNode(q0)
    lat_q0.initialize()
    (_, m_an), (_, m_fb), (_, m_fit) = run_three(lat_q0)
    m_trk = track_map(lat_q0)
    print(
        f"[QuadTEAPOT L=0, kls=[0.3]] (x'|x): fit=False {m_an[1, 0]:+.6f}, "
        f"fallback=True {m_fb[1, 0]:+.6f}, fit=True {m_fit[1, 0]:+.6f}, "
        f"tracked {m_trk[1, 0]:+.6f}, expected -0.300000"
    )
    bad &= abs(m_an[1, 0]) < 1e-15 and abs(m_fb[1, 0]) < 1e-15
    controls_ok &= abs(m_fit[1, 0] + 0.3) < 1e-12 and abs(m_trk[1, 0] + 0.3) < 1e-12

    # 6. ContinuousLinearFocusingTEAPOT (kq=0.5, L=1 m) with kls=[0.3].
    lat_cf = TEAPOT_Lattice("cf_kls")
    lat_cf.addNode(
        ContinuousLinearFocusingTEAPOT(
            "cf", length=1.0, nparts=4, kq=0.5, poles=[1], kls=[0.3], skews=[0]
        )
    )
    lat_cf.initialize()
    (_, m_an), (_, m_fb), (_, m_fit) = run_three(lat_cf)
    m_trk = track_map(lat_cf)
    print(
        f"[ContinuousLinearFocusingTEAPOT L=1, kq=0.5, kls=[0.3]] (x'|x): "
        f"fit=False {m_an[1, 0]:+.6f}, fallback=True {m_fb[1, 0]:+.6f}, "
        f"fit=True {m_fit[1, 0]:+.6f}, tracked {m_trk[1, 0]:+.6f}"
    )
    bad &= abs(m_an[1, 0] - m_trk[1, 0]) > 0.2 and abs(m_fb[1, 0] - m_an[1, 0]) < 1e-15
    controls_ok &= abs(m_fit[1, 0] - m_trk[1, 0]) < 1e-11

    # 7. Linac Quad with kls=[0.3] (both thick L=1 m and zero-length L=0).
    for L_lq, dBdr, desc in ((1.0, 2.0, "L=1, dB/dr=2 T/m"), (0.0, 0.0, "L=0")):
        lat_lq = LinacAccLattice("lq_kls")
        seq = Sequence("seq")
        lq = Quad("lq")
        lq.setLength(L_lq)
        lq.setnParts(4)
        lq.setParam("dB/dr", dBdr)
        lq.setParam("poles", [1])
        lq.setParam("kls", [0.3])
        lq.setParam("skews", [0])
        lq.setUsageFringeFieldIN(False)
        lq.setUsageFringeFieldOUT(False)
        seq.addNode(lq)
        lat_lq.addNode(lq)
        lat_lq.initialize()
        (_, m_an), (_, m_fb), (_, m_fit) = run_three(lat_lq)
        m_trk = track_map(lat_lq)
        print(
            f"[linac Quad {desc}, kls=[0.3]] (x'|x): "
            f"fit=False {m_an[1, 0]:+.6f}, fallback=True {m_fb[1, 0]:+.6f}, "
            f"fit=True {m_fit[1, 0]:+.6f}, tracked {m_trk[1, 0]:+.6f}"
        )
        bad &= abs(m_an[1, 0] - m_trk[1, 0]) > 0.2 and abs(m_fb[1, 0] - m_an[1, 0]) < 1e-15
        controls_ok &= abs(m_fit[1, 0] - m_trk[1, 0]) < 1e-11

    # Controls: thick MultipoleTEAPOT and BendTEAPOT with kls raise NotImplementedError and work with fallback=True.
    for label, node in (
        (
            "thick MultipoleTEAPOT L=0.5, kls=[0.3]",
            MultipoleTEAPOT("m_thick", length=0.5, nparts=2, poles=[1], kls=[0.3], skews=[0]),
        ),
        (
            "BendTEAPOT L=1.0, theta=0.1, kls=[0.3]",
            BendTEAPOT("b_kls", length=1.0, nparts=4, theta=0.1, poles=[1], kls=[0.3], skews=[0]),
        ),
    ):
        node.setUsageFringeFieldIN(False)
        node.setUsageFringeFieldOUT(False)
        lat_c = TEAPOT_Lattice("ctl")
        lat_c.addNode(node)
        lat_c.initialize()
        raised = False
        try:
            lat_c.trackEnvelope(make_env(), fit=False, fallback=False)
        except NotImplementedError:
            raised = True
        m_fb_c = lat_c.trackEnvelope(make_env(), fit=False, fallback=True, return_matrix=True)
        assert m_fb_c is not None
        m_trk_c = track_map(lat_c)
        err_fb = float(np.max(np.abs(m_fb_c[:6, :6] - m_trk_c[:6, :6])))
        print(
            f"[control, {label}] fit=False raised NotImplementedError: {raised}; "
            f"fallback=True max |diff from tracked| {err_fb:.2e}"
        )
        controls_ok &= raised and err_fb < 1e-10

    print("DEFECT REPRODUCED" if (bad and controls_ok) else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |

