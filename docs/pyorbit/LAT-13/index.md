---
title: "LAT-13: AccLattice.initialize does not clear the cached static envelope tracker"
hide:
  - toc
---

# LAT-13 — `AccLattice.initialize` does not clear the cached static envelope tracker

| | |
|---|---|
| Code | [PyORBIT](../index.md) · Lattice API |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on PyORBIT commit [`db37736`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/db377365e58e), committed 2026-12-29 |
| Source | [`AccLattice.py#L42`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/lattice/AccLattice.py#L42)<br>[`AccLattice.py#L299-L302`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/lattice/AccLattice.py#L299-L302)<br>[`AccLattice.py#L319-L331`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/lattice/AccLattice.py#L319-L331)<br>[`AccLattice.py#L44-L88`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/lattice/AccLattice.py#L44-L88)<br>[`teapot.py#L110-L116`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/teapot/teapot.py#L110-L116)<br>[`LinacAccLatticeLib.py#L36-L42`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/py_linac/lattice/LinacAccLatticeLib.py#L36-L42)<br>[`MATRIX_Lattice.py#L45-L51`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/matrix_lattice/MATRIX_Lattice.py#L45-L51)<br>[`tracking.py#L111-L126`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/tracking.py#L111-L126) |

`AccLattice.trackEnvelope(..., static=True)` caches per-part transfer matrices and flight times in `_envelope_tracker`; its docstring states that `initialize()` or one `static=False` pass clears them after lattice or reference-beam changes. `AccLattice.initialize()` never resets `_envelope_tracker`, so later `static=True` passes reuse stale maps when the index range, `fit` and `fallback` stay unchanged. In a 1 m quadrupole and 1 m drift, raising strength kq from 0.5 to 2.0 m⁻² leaves transfer-matrix entry (x′|x) at −0.4594 m⁻¹ (expected −1.397 m⁻¹), lowering proton kinetic energy from 1.0 to 0.1 GeV leaves (z|dE) at 0.3158 m·GeV⁻¹ (expected 8.580 m·GeV⁻¹) and flight time at 7.624 ns (expected 15.58 ns), and replacing a node or adding slices raises `KeyError`. One `static=False` pass refreshes the cache.

Run `python LAT-13.py`.

??? example "Reproducer: LAT-13.py"

    [Download LAT-13.py](LAT-13.py)

    ```python
    """LAT-13: `AccLattice.initialize` does not clear the cached static envelope tracker

    `AccLattice.trackEnvelope(..., static=True)` caches per-part transfer matrices and flight times in
    `_envelope_tracker`; its docstring states that `initialize()` or one `static=False` pass clears
    them after lattice or reference-beam changes. `AccLattice.initialize()` never resets
    `_envelope_tracker`, so later `static=True` passes reuse stale maps when the index range, `fit` and
    `fallback` stay unchanged. In a 1 m quadrupole and 1 m drift, raising strength kq from 0.5 to
    2.0 m⁻² leaves transfer-matrix entry (x′|x) at −0.4594 m⁻¹ (expected −1.397 m⁻¹), lowering proton
    kinetic energy from 1.0 to 0.1 GeV leaves (z|dE) at 0.3158 m·GeV⁻¹ (expected 8.580 m·GeV⁻¹) and
    flight time at 7.624 ns (expected 15.58 ns), and replacing a node or adding slices raises `KeyError`.
    One `static=False` pass refreshes the cache.

    The script tracks a proton envelope with `static=True` through a 1 m quadrupole and 1 m drift, then
    calls `initialize()` after changing quadrupole strength, changing beam energy, increasing part
    count and replacing the quadrupole node, comparing each result with closed-form thick-quadrupole
    and drift transfer matrices and flight times. Tracking once with `static=False` before resuming
    `static=True` serves as the control.
    """

    import math
    import os

    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(_v, "1")

    import numpy as np
    from orbit.envelope import Envelope
    from orbit.teapot import DriftTEAPOT, QuadTEAPOT, TEAPOT_Lattice
    from orbit.utils.consts import mass_proton, speed_of_light

    LQ = 1.0
    LD = 1.0
    KQ_INIT = 0.5
    KQ_NEW = 2.0
    KE_INIT = 1.0  # GeV
    KE_LOW = 0.1  # GeV


    def analytic_quad_drift(kq: float, kin_energy: float) -> tuple[np.ndarray, float]:
        """Closed-form 6x6 transfer matrix and flight time for thick focusing quad + drift."""
        gamma = 1.0 + kin_energy / mass_proton
        momentum = math.sqrt(kin_energy * (kin_energy + 2.0 * mass_proton))
        beta = momentum / (kin_energy + mass_proton)
        # Linear longitudinal slip dz/d(dE) = (L / gamma^2) / (beta^2 * gamma * m).
        kappa = 1.0 / (beta**2 * gamma * mass_proton)

        sk = math.sqrt(kq)
        cx, sx = math.cos(sk * LQ), math.sin(sk * LQ)
        cy, sy = math.cosh(sk * LQ), math.sinh(sk * LQ)

        m_quad = np.eye(6)
        m_quad[0, 0] = m_quad[1, 1] = cx
        m_quad[0, 1] = sx / sk
        m_quad[1, 0] = -sk * sx
        m_quad[2, 2] = m_quad[3, 3] = cy
        m_quad[2, 3] = sy / sk
        m_quad[3, 2] = sk * sy
        m_quad[4, 5] = (LQ / gamma**2) * kappa

        m_drift = np.eye(6)
        m_drift[0, 1] = m_drift[2, 3] = LD
        m_drift[4, 5] = (LD / gamma**2) * kappa

        flight_time = (LQ + LD) / (beta * speed_of_light)
        return m_drift @ m_quad, flight_time


    def make_env(kin_energy: float) -> Envelope:
        return Envelope(cov_matrix=np.eye(6) * 1.0e-6, kin_energy=kin_energy, mass=mass_proton)


    def make_quad(name: str, kq: float, nparts: int) -> QuadTEAPOT:
        quad = QuadTEAPOT(name)
        quad.setLength(LQ)
        quad.setParam("kq", kq)
        quad.setnParts(nparts)
        quad.setUsageFringeFieldIN(False)
        quad.setUsageFringeFieldOUT(False)
        return quad


    lat = TEAPOT_Lattice("quad_drift")
    quad = make_quad("q", KQ_INIT, nparts=4)
    drift = DriftTEAPOT("d")
    drift.setLength(LD)
    lat.addNode(quad)
    lat.addNode(drift)
    lat.initialize()

    m_ref_init, t_ref_init = analytic_quad_drift(KQ_INIT, KE_INIT)
    m_ref_kq, _ = analytic_quad_drift(KQ_NEW, KE_INIT)
    m_ref_low, t_ref_low = analytic_quad_drift(KQ_NEW, KE_LOW)

    # Populate static cache at kq = 0.5 m^-2, K = 1.0 GeV.
    env_init = make_env(KE_INIT)
    m_init = lat.trackEnvelope(env_init, static=True, return_matrix=True)
    assert m_init is not None
    init_err = float(np.max(np.abs(m_init[:6, :6] - m_ref_init)))
    print(
        f"baseline (kq=0.5, K=1.0 GeV): max|M - M_analytic| {init_err:.2e}, "
        f"time {env_init.time:.6e} s (expected {t_ref_init:.6e} s)"
    )
    reproduced = init_err < 1.0e-13 and abs(env_init.time - t_ref_init) < 1.0e-20

    # Case (a): change quadrupole strength and call initialize().
    quad.setParam("kq", KQ_NEW)
    lat.initialize()
    env_kq = make_env(KE_INIT)
    m_kq = lat.trackEnvelope(env_kq, static=True, return_matrix=True)
    assert m_kq is not None
    print(
        f"after kq=2.0 + initialize() + static=True: M(x'|x) observed {m_kq[1, 0]:.6f} m^-1, "
        f"expected {m_ref_kq[1, 0]:.6f} m^-1 (stale kq=0.5 value {m_ref_init[1, 0]:.6f} m^-1)"
    )
    reproduced &= abs(m_kq[1, 0] - m_ref_init[1, 0]) < 1.0e-12 and abs(m_kq[1, 0] - m_ref_kq[1, 0]) > 0.5

    # Case (b): change reference kinetic energy and call initialize().
    lat.initialize()
    env_low = make_env(KE_LOW)
    m_low = lat.trackEnvelope(env_low, static=True, return_matrix=True)
    assert m_low is not None
    print(
        f"after K=0.1 GeV + initialize() + static=True: M(z|dE) observed {m_low[4, 5]:.6f} m/GeV, "
        f"expected {m_ref_low[4, 5]:.6f} m/GeV (stale 1.0 GeV value {m_ref_init[4, 5]:.6f} m/GeV); "
        f"time observed {env_low.time:.6e} s, expected {t_ref_low:.6e} s (stale {t_ref_init:.6e} s)"
    )
    reproduced &= (
        abs(m_low[4, 5] - m_ref_init[4, 5]) < 1.0e-12
        and abs(env_low.time - t_ref_init) < 1.0e-20
        and abs(m_low[4, 5] - m_ref_low[4, 5]) > 5.0
    )

    # Case (c1): increase part count and call initialize().
    quad.setnParts(8)
    lat.initialize()
    try:
        lat.trackEnvelope(make_env(KE_INIT), static=True, return_matrix=True)
        parts_err = "no exception"
        parts_keyerror = False
    except KeyError as exc:
        node_key, part_idx = exc.args[0]
        parts_err = f"KeyError on ({type(node_key).__name__} '{node_key.getName()}', part {part_idx})"
        parts_keyerror = True
    print(
        f"after setnParts(8) + initialize() + static=True: observed {parts_err}; "
        f"expected refreshed tracking with no exception"
    )
    reproduced &= parts_keyerror

    # Case (c2): replace node (same lattice length in nodes) and call initialize().
    quad.setnParts(4)
    quad_new = make_quad("q_new", KQ_NEW, nparts=4)
    lat.setNodes([quad_new, drift])
    lat.initialize()
    try:
        lat.trackEnvelope(make_env(KE_INIT), static=True, return_matrix=True)
        replace_err = "no exception"
        replace_keyerror = False
    except KeyError as exc:
        node_key, part_idx = exc.args[0]
        replace_err = f"KeyError on ({type(node_key).__name__} '{node_key.getName()}', part {part_idx})"
        replace_keyerror = True
    print(
        f"after node replacement + initialize() + static=True: observed {replace_err}; "
        f"expected refreshed tracking with no exception"
    )
    reproduced &= replace_keyerror

    # Control (d): one pass with static=False clears the cache; subsequent static=True is accurate.
    lat.setNodes([quad, drift])
    lat.initialize()
    env_ctl1 = make_env(KE_LOW)
    m_ctl1 = lat.trackEnvelope(env_ctl1, static=False, return_matrix=True)
    assert m_ctl1 is not None
    env_ctl2 = make_env(KE_LOW)
    m_ctl2 = lat.trackEnvelope(env_ctl2, static=True, return_matrix=True)
    assert m_ctl2 is not None
    ctl1_err = float(np.max(np.abs(m_ctl1[:6, :6] - m_ref_low)))
    ctl2_err = float(np.max(np.abs(m_ctl2[:6, :6] - m_ref_low)))
    print(
        f"control (static=False then static=True at kq=2.0, K=0.1 GeV): "
        f"M(x'|x) {m_ctl2[1, 0]:.6f} m^-1 (expected {m_ref_low[1, 0]:.6f}), "
        f"M(z|dE) {m_ctl2[4, 5]:.6f} m/GeV (expected {m_ref_low[4, 5]:.6f}), "
        f"time {env_ctl2.time:.6e} s (expected {t_ref_low:.6e} s); "
        f"max matrix error static=False {ctl1_err:.2e}, static=True {ctl2_err:.2e}"
    )
    reproduced &= (
        ctl1_err < 1.0e-13
        and ctl2_err < 1.0e-13
        and abs(env_ctl1.time - t_ref_low) < 1.0e-20
        and abs(env_ctl2.time - t_ref_low) < 1.0e-20
    )

    print("DEFECT REPRODUCED" if reproduced else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |

