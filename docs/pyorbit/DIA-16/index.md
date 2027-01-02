---
title: "DIA-16: EnvelopeAnalysis.eigenemittances uses a unit symplectic form on (z, dE), so eigenemittances are not conserved under dispersion"
hide:
  - toc
---

# DIA-16 — `EnvelopeAnalysis.eigenemittances` uses a unit symplectic form on `(z, dE)`, so eigenemittances are not conserved under dispersion

| | |
|---|---|
| Code | [PyORBIT](../index.md) · Diagnostics |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on PyORBIT commit [`db37736`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/db377365e58e), committed 2026-12-29 |
| Source | [`analysis.py#L30-L36`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/analysis.py#L30-L36)<br>[`analysis.py#L38-L61`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/analysis.py#L38-L61)<br>[`sns_linac.py#L147-L149`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/examples/Envelope/sns_linac.py#L147-L149)<br>[`sns_linac.py#L178-L180`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/examples/Envelope/sns_linac.py#L178-L180)<br>[`sns_linac.py#L196-L199`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/examples/Envelope/sns_linac.py#L196-L199)<br>[`matrix.py#L14-L18`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/matrix.py#L14-L18)<br>[`matrix.py#L28-L38`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/matrix.py#L28-L38)<br>[`matrix.py#L128-L147`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/matrix.py#L128-L147) |

`EnvelopeAnalysis.eigenemittances()` (and `to_dict()` keys `eps_1`–`eps_3`) computes eigenvalues of ΣJ from the covariance Σ in `(x, x′, y, y′, z, dE)` using a unit symplectic matrix J on `(z, dE)` instead of canonical `(z, δ)`, where δ = κ·dE and κ = (β₀²γ₀m)⁻¹ for reference velocity β₀, Lorentz factor γ₀ and mass m. Linear transport preserves the symplectic form ω = dx∧dx′ + dy∧dy′ + κ dz∧d(dE), not the unit form, so reported eigenemittances vary under dispersion unless κ = 1 GeV⁻¹. For 2.5 MeV protons through a 20°, 1 m sector bend and 1 m drift, they drift by −20.54% and +25.85% (−49.58% and +98.32% for a wider beam), while κ-scaled invariants hold to 10⁻¹⁵. Uncoupled drifts are unaffected.

Run `python DIA-16.py`.

??? example "Reproducer: DIA-16.py"

    [Download DIA-16.py](DIA-16.py)

    ```python
    """DIA-16: `EnvelopeAnalysis.eigenemittances` uses a unit symplectic form on `(z, dE)`, so eigenemittances are not conserved under dispersion

    `EnvelopeAnalysis.eigenemittances()` (and `to_dict()` keys `eps_1`–`eps_3`) computes eigenvalues of
    ΣJ from the covariance Σ in `(x, x′, y, y′, z, dE)` using a unit symplectic matrix J on `(z, dE)`
    instead of canonical `(z, δ)`, where δ = κ·dE and κ = (β₀²γ₀m)⁻¹ for reference velocity β₀, Lorentz
    factor γ₀ and mass m. Linear transport preserves the symplectic form ω = dx∧dx′ + dy∧dy′ +
    κ dz∧d(dE), not the unit form, so reported eigenemittances vary under dispersion unless
    κ = 1 GeV⁻¹. For 2.5 MeV protons through a 20°, 1 m sector bend and 1 m drift, they drift by
    −20.54% and +25.85% (−49.58% and +98.32% for a wider beam), while κ-scaled invariants hold to
    10⁻¹⁵. Uncoupled drifts are unaffected.

    The script computes the transfer matrix of a 20°, 1 m sector bend at 2.5 MeV by fourth-order
    Runge–Kutta integration of the Lorentz-force equations and verifies that the ODE Jacobian,
    `get_matrix_bend` and a fitted TEAPOT bend satisfy MᵀΩM = Ω for the κ-scaled form Ω but not for the
    unit form J. It tracks two envelopes and a deterministic 64-particle sign-factorial bunch through
    the bend plus a 1 m drift and compares `EnvelopeAnalysis.eigenemittances()` against the κ-scaled
    invariants; a drift-only lattice serves as the control.
    """

    import itertools
    import math
    import os

    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(_v, "1")

    import numpy as np
    from orbit.core.bunch import Bunch  # ty: ignore[unresolved-import]
    from orbit.envelope import Envelope, EnvelopeAnalysis
    from orbit.envelope.matrix import get_matrix_bend
    from orbit.teapot import BendTEAPOT, DriftTEAPOT, TEAPOT_Lattice
    from orbit.utils.consts import mass_proton

    KIN_ENERGY = 0.0025  # 2.5 MeV protons [GeV]
    L_BEND = 1.0  # m
    THETA = math.radians(20.0)
    RHO = L_BEND / THETA
    L_DRIFT = 1.0  # m

    E0 = mass_proton + KIN_ENERGY
    GAMMA0 = E0 / mass_proton
    P0 = math.sqrt(KIN_ENERGY * (KIN_ENERGY + 2.0 * mass_proton))
    BETA0 = P0 / E0
    # Canonical longitudinal momentum conjugate to z = -beta0*c*dt is delta = dE / (beta0^2 * gamma0 * m).
    KAPPA = 1.0 / (BETA0**2 * GAMMA0 * mass_proton)  # GeV^-1

    J_UNIT = np.kron(np.eye(3), np.array([[0.0, 1.0], [-1.0, 0.0]]))
    T_CANON = np.diag([1.0, 1.0, 1.0, 1.0, 1.0, KAPPA])
    OMEGA_KAPPA = T_CANON @ J_UNIT @ T_CANON


    def trace_lorentz_bend_rk4(coords: np.ndarray, steps: int = 64) -> np.ndarray:
        """Integrate exact Lorentz-force equations in curvilinear angle phi in [0, theta].

        In uniform vertical field B_y = p0 / (q * rho) with r = rho + x and p_phi = sqrt(p^2 - p_r^2 - p_y^2):
          dx/dphi  = r * p_r / p_phi
          dp_r/dphi = p_phi - (p0 / rho) * r
          dy/dphi  = r * p_y / p_phi
          dz/dphi  = rho - beta0 * r * E / p_phi   (since z = -beta0 * c * (t - rho*phi / (beta0*c)))
        """
        x0, xp0, y0, yp0, z0, dE0 = (float(c) for c in coords)
        kin = KIN_ENERGY + dE0
        energy = mass_proton + kin
        p_sq = kin * (kin + 2.0 * mass_proton)
        py = yp0 * P0

        def rhs(state: np.ndarray) -> np.ndarray:
            x, pr, _y, _z = state
            r = RHO + x
            p_phi = math.sqrt(p_sq - pr * pr - py * py)
            return np.array(
                [
                    r * pr / p_phi,
                    p_phi - P0 * r / RHO,
                    r * py / p_phi,
                    RHO - BETA0 * r * energy / p_phi,
                ]
            )

        state = np.array([x0, xp0 * P0, y0, z0], dtype=float)
        h = THETA / steps
        for _ in range(steps):
            k1 = rhs(state)
            k2 = rhs(state + 0.5 * h * k1)
            k3 = rhs(state + 0.5 * h * k2)
            k4 = rhs(state + h * k3)
            state = state + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        return np.array([state[0], state[1] / P0, state[2], yp0, state[3], dE0])


    def lorentz_bend_jacobian() -> np.ndarray:
        step = np.array([1.0e-7, 1.0e-7, 1.0e-7, 1.0e-7, 1.0e-7, 1.0e-8])
        jac = np.zeros((6, 6))
        for col in range(6):
            dp = np.zeros(6)
            dp[col] = step[col]
            jac[:, col] = (trace_lorentz_bend_rk4(dp) - trace_lorentz_bend_rk4(-dp)) / (
                2.0 * step[col]
            )
        return jac


    def canonical_eigenemittances(cov: np.ndarray) -> np.ndarray:
        """Symplectic invariants of cov under the canonical form Omega = T J T."""
        vals = np.linalg.eigvals(cov @ OMEGA_KAPPA)
        return np.sort(np.abs(vals.imag))[::2]


    def make_bend_lattice(with_drift: bool) -> TEAPOT_Lattice:
        lat = TEAPOT_Lattice("bend_drift" if with_drift else "bend")
        bend = BendTEAPOT("b")
        bend.setLength(L_BEND)
        bend.setParam("theta", THETA)
        bend.setnParts(5)
        bend.setUsageFringeFieldIN(False)
        bend.setUsageFringeFieldOUT(False)
        lat.addNode(bend)
        if with_drift:
            drift = DriftTEAPOT("d")
            drift.setLength(L_DRIFT)
            lat.addNode(drift)
        lat.initialize()
        return lat


    def rel_change(before: np.ndarray, after: np.ndarray) -> np.ndarray:
        return (after - before) / before


    reproduced = True

    # 1. Symplecticity check: independent Lorentz ODE Jacobian vs analytic & fitted bend matrices.
    m_ode = lorentz_bend_jacobian()
    env_probe = Envelope(cov_matrix=np.eye(6) * 1.0e-6, kin_energy=KIN_ENERGY, mass=mass_proton)
    m_analytic = get_matrix_bend(env_probe.copy(), L_BEND, THETA)[:6, :6]
    lat_bend = make_bend_lattice(with_drift=False)
    m_fit_full = lat_bend.trackEnvelope(env_probe.copy(), fit=True, return_matrix=True)
    assert m_fit_full is not None
    m_fit = m_fit_full[:6, :6]

    print(
        f"2.5 MeV proton bend parameters: kappa = 1/(beta^2*gamma*m) = {KAPPA:.4f} GeV^-1; "
        f"max|M_analytic - M_ode| {np.max(np.abs(m_analytic - m_ode)):.2e}, "
        f"max|M_fit - M_ode| {np.max(np.abs(m_fit - m_ode)):.2e}"
    )
    for name, mat in (
        ("Lorentz ODE Jacobian", m_ode),
        ("get_matrix_bend (fit=False)", m_analytic),
        ("TEAPOT BendTEAPOT (fit=True)", m_fit),
    ):
        res_unit = float(np.max(np.abs(mat.T @ J_UNIT @ mat - J_UNIT)))
        res_kappa = float(np.max(np.abs(mat.T @ OMEGA_KAPPA @ mat - OMEGA_KAPPA)))
        print(
            f"symplecticity [{name}]: max|M^T J M - J| (unit) {res_unit:.4f}, "
            f"max|M^T Omega_k M - Omega_k| (canonical) {res_kappa:.2e} (expected 0)"
        )
        reproduced &= res_unit > 60.0 and res_kappa < 1.0e-7

    # 2. Envelope tracking through bend + 1 m drift for two 2.5 MeV beams.
    lat_bd = make_bend_lattice(with_drift=True)
    beams = [
        ("beam A (2 mm, 2 mrad, 10 mm, 20 keV)", [2.0e-3, 2.0e-3, 1.5e-3, 1.5e-3, 10.0e-3, 20.0e-6]),
        ("beam B (5 mm, 1 mrad, 5 mm, 25 keV)", [5.0e-3, 1.0e-3, 1.5e-3, 1.5e-3, 5.0e-3, 25.0e-6]),
    ]

    for label, sigmas in beams:
        cov0 = np.diag(np.square(sigmas))
        env_in = Envelope(cov_matrix=cov0.copy(), kin_energy=KIN_ENERGY, mass=mass_proton)
        env_out = env_in.copy()
        lat_bd.trackEnvelope(env_out)

        # Verify to_dict() reports the exact same values as eigenemittances().
        dict_out = EnvelopeAnalysis(env_out).to_dict()
        unit_in = EnvelopeAnalysis(env_in).eigenemittances()
        unit_out = EnvelopeAnalysis(env_out).eigenemittances()
        unit_rel = rel_change(unit_in, unit_out)
        assert np.array_equal(unit_out, np.array([dict_out["eps_1"], dict_out["eps_2"], dict_out["eps_3"]]))

        canon_in = canonical_eigenemittances(env_in.cov_matrix)
        canon_out = canonical_eigenemittances(env_out.cov_matrix)
        canon_rel = rel_change(canon_in, canon_out)

        print(
            f"envelope bend+drift [{label}]: eigenemittances() rel change "
            f"[{unit_rel[0]:+.4%}, {unit_rel[1]:+.4%}, {unit_rel[2]:+.4%}] "
            f"(expected 0%); canonical kappa-form max rel change {np.max(np.abs(canon_rel)):.2e}"
        )
        reproduced &= float(np.max(np.abs(unit_rel))) > 0.20 and float(np.max(np.abs(canon_rel))) < 1.0e-14

    # 3. Deterministic 64-particle sign-factorial bunch cross-check through TEAPOT particle tracking.
    for label, scale in (("full amplitude", 1.0), ("linear regime (1e-2 scale)", 1.0e-2)):
        sigmas = [s * scale for s in beams[0][1]]
        bunch = Bunch()
        bunch.mass(mass_proton)
        bunch.charge(1.0)
        bunch.getSyncParticle().kinEnergy(KIN_ENERGY)
        for signs in itertools.product((1.0, -1.0), repeat=6):
            bunch.addParticle(*(s * a for s, a in zip(signs, sigmas)))

        eb_in = Envelope.from_bunch(bunch)
        lat_bd.trackBunch(bunch)
        eb_out = Envelope.from_bunch(bunch)

        u_rel = rel_change(
            EnvelopeAnalysis(eb_in).eigenemittances(),
            EnvelopeAnalysis(eb_out).eigenemittances(),
        )
        k_rel = rel_change(
            canonical_eigenemittances(eb_in.cov_matrix),
            canonical_eigenemittances(eb_out.cov_matrix),
        )
        print(
            f"64-particle bunch bend+drift [beam A, {label}]: eigenemittances() rel change "
            f"[{u_rel[0]:+.4%}, {u_rel[1]:+.4%}, {u_rel[2]:+.4%}]; "
            f"canonical kappa-form max rel change {np.max(np.abs(k_rel)):.2e}"
        )
        reproduced &= float(np.max(np.abs(u_rel))) > 0.20 and float(np.max(np.abs(k_rel))) < 1.0e-4

    # 4. Control: 1 m drift only (no transverse-longitudinal coupling).
    lat_drift = TEAPOT_Lattice("drift_only")
    drift_only = DriftTEAPOT("d")
    drift_only.setLength(L_DRIFT)
    lat_drift.addNode(drift_only)
    lat_drift.initialize()

    env_d_in = Envelope(
        cov_matrix=np.diag(np.square(beams[0][1])),
        kin_energy=KIN_ENERGY,
        mass=mass_proton,
    )
    env_d_out = env_d_in.copy()
    lat_drift.trackEnvelope(env_d_out)
    d_unit_rel = float(
        np.max(
            np.abs(
                rel_change(
                    EnvelopeAnalysis(env_d_in).eigenemittances(),
                    EnvelopeAnalysis(env_d_out).eigenemittances(),
                )
            )
        )
    )
    d_canon_rel = float(
        np.max(
            np.abs(
                rel_change(
                    canonical_eigenemittances(env_d_in.cov_matrix),
                    canonical_eigenemittances(env_d_out.cov_matrix),
                )
            )
        )
    )
    print(
        f"drift-only (control) [beam A]: eigenemittances() max rel change {d_unit_rel:.2e}, "
        f"canonical kappa-form max rel change {d_canon_rel:.2e} (expected 0)"
    )
    reproduced &= d_unit_rel < 1.0e-14 and d_canon_rel < 1.0e-14

    print("DEFECT REPRODUCED" if reproduced else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |

