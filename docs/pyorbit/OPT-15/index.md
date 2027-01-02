---
title: "OPT-15: Envelope RF-gap handler ignores cppGapModel and always applies MatrixRfGap with E0TL"
hide:
  - toc
---

# OPT-15 — Envelope RF-gap handler ignores `cppGapModel` and always applies `MatrixRfGap` with `E0TL`

| | |
|---|---|
| Code | [PyORBIT](../index.md) · Optics |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on PyORBIT commit [`db37736`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/db377365e58e), committed 2026-12-29 |
| Source | [`node_matrices.py#L244-L281`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/node_matrices.py#L244-L281)<br>[`matrix.py#L204-L245`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/matrix.py#L204-L245)<br>[`MatrixRfGap.cc#L35-L78`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/src/linac/rfgap/MatrixRfGap.cc#L35-L78)<br>[`LinacRfGapNodes.py#L83-L87`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/py_linac/lattice/LinacRfGapNodes.py#L83-L87)<br>[`LinacRfGapNodes.py#L244-L251`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/py_linac/lattice/LinacRfGapNodes.py#L244-L251)<br>[`LinacRfGapNodes.py#L287-L294`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/py_linac/lattice/LinacRfGapNodes.py#L287-L294)<br>[`RfGapTTF.cc#L42-L121`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/src/linac/rfgap/RfGapTTF.cc#L42-L121)<br>[`examples/Envelope/sns_linac.py#L93-L95`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/examples/Envelope/sns_linac.py#L93-L95) |

`orbit.envelope.node_matrices._matrix_rf_gap` handles every `BaseRF_Gap` by reading `E0TL` and applying the `MatrixRfGap` map without checking `node.cppGapModel`. `BaseRF_Gap` defaults to `RfGapTTF`, the transit-time-factor model that accelerates with `E0L`, velocity-dependent factors T(κ) and S(κ) (κ = 2πf/(βc), with f the RF frequency and βc the speed), and a synchronous phase shift. Under `trackEnvelope` (`fit=False`, with or without `fallback=True`), a 2.5 MeV proton gap with `E0L` = 1 MeV, `E0TL` = 0, T = 0.85 and phase φ = −30° gains 0 instead of 0.7361 MeV; with nominal `E0TL` = 0.85 MeV and velocity-dependent TTFs, exit energy is 3.236 MeV instead of 3.111 MeV. Gaps set to `MatrixRfGap`, or tracked with `fit=True`, match particle tracking.

Run `python OPT-15.py`.

??? example "Reproducer: OPT-15.py"

    [Download OPT-15.py](OPT-15.py)

    ```python
    """OPT-15: Envelope RF-gap handler ignores `cppGapModel` and always applies `MatrixRfGap` with `E0TL`

    `orbit.envelope.node_matrices._matrix_rf_gap` handles every `BaseRF_Gap` by reading `E0TL` and applying the `MatrixRfGap` map without checking `node.cppGapModel`. `BaseRF_Gap` defaults to `RfGapTTF`, the transit-time-factor model that accelerates with `E0L`, velocity-dependent factors T(κ) and S(κ) (κ = 2πf/(βc), with f the RF frequency and βc the speed), and a synchronous phase shift. Under `trackEnvelope` (`fit=False`, with or without `fallback=True`), a 2.5 MeV proton gap with `E0L` = 1 MeV, `E0TL` = 0, T = 0.85 and phase φ = −30° gains 0 instead of 0.7361 MeV; with nominal `E0TL` = 0.85 MeV and velocity-dependent TTFs, exit energy is 3.236 MeV instead of 3.111 MeV. Gaps set to `MatrixRfGap`, or tracked with `fit=True`, match particle tracking.

    The script constructs self-contained 402.5 MHz linac lattices with `BaseRF_Gap` at 2.5 MeV: a default `RfGapTTF` gap with only `E0L` set (`E0TL = 0`), a default `RfGapTTF` gap with nominal `E0TL` and velocity-dependent T(κ), S(κ), T′(κ) polynomials, and a five-gap `RfGapTTF` cavity showing cumulative phase slip after `trackDesignBunch`. It compares `trackEnvelope` (`fit=False`, `fit=False, fallback=True`, and `fit=True`) with `trackBunch` and the analytic `RfGapTTF` formulas. Setting `MatrixRfGap()` explicitly on the gap is the control.
    """

    import math
    import os

    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(_v, "1")

    import numpy as np
    from orbit.core.bunch import Bunch  # ty: ignore[unresolved-import]
    from orbit.core.linac import MatrixRfGap  # ty: ignore[unresolved-import]
    from orbit.envelope import Envelope
    from orbit.py_linac.lattice import BaseRF_Gap, Drift, LinacAccLattice, RF_Cavity, Sequence
    from orbit.utils.consts import mass_proton, speed_of_light

    FREQ = 402.5e6  # Hz
    KIN_ENERGY = 0.0025  # GeV (2.5 MeV)
    PHASE = -math.pi / 6.0  # -30 deg
    COV0 = np.diag([1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-10])


    def poly_eval(coeffs: list[float], x: float) -> float:
        return sum(c * (x**i) for i, c in enumerate(coeffs))


    def beta_gamma(ekin: float, mass: float) -> tuple[float, float]:
        gamma = 1.0 + ekin / mass
        beta = math.sqrt(1.0 - 1.0 / (gamma * gamma))
        return beta, gamma


    def analytic_rf_gap_ttf(
        ekin_in: float,
        charge: float,
        mass: float,
        freq: float,
        E0L: float,
        phase: float,
        polyT: list[float],
        polyS: list[float],
        polyTp: list[float],
        polySp: list[float],
    ) -> tuple[float, float, float, float]:
        """Analytic RfGapTTF exit energy, synchronous dt, (dE|z), and (x'|x) from RfGapTTF.cc."""
        beta_in, _gamma_in = beta_gamma(ekin_in, mass)
        k0 = 2.0 * math.pi * freq / speed_of_light
        kappa_in = k0 / beta_in
        dE_in = charge * E0L * (poly_eval(polyT, kappa_in) * math.cos(phase) - poly_eval(polyS, kappa_in) * math.sin(phase))
        beta_gap, gamma_gap = beta_gamma(ekin_in + 0.5 * dE_in, mass)
        kappa_gap = k0 / beta_gap

        T = poly_eval(polyT, kappa_gap)
        S = poly_eval(polyS, kappa_gap)
        Tp = poly_eval(polyTp, kappa_gap)
        Sp = poly_eval(polySp, kappa_gap)

        dphi = charge * E0L * kappa_gap * (Tp * math.sin(phase) + Sp * math.cos(phase)) / (mass * beta_gap**2 * gamma_gap**3)
        dt = dphi / (2.0 * math.pi * freq)
        dE_out = charge * E0L * (T * math.cos(phase) - S * math.sin(phase))
        ekin_out = ekin_in + dE_out

        # Linearization at r -> 0, z -> 0: I0(0) = 1, I1(Kr*r)/r -> Kr/2 = kappa_gap/(2*gamma_gap).
        # d(dE)/dz = d/dz [q*E0L*(T*cos(phi - kappa_in*z) - S*sin(phi - kappa_in*z))]
        #          = q*E0L*kappa_in*(T*sin(phi) + S*cos(phi)).
        dE_dz = charge * E0L * kappa_in * (T * math.sin(phase) + S * math.cos(phase))
        dxp_dx = -charge * E0L * kappa_gap * (T * math.sin(phase) + S * math.cos(phase)) / (
            2.0 * mass * beta_gap**2 * gamma_gap**3
        )
        return ekin_out, dt, dE_dz, dxp_dx


    def make_single_gap_lattice(
        E0L: float,
        E0TL: float,
        polyT: list[float],
        polyS: list[float],
        polyTp: list[float],
        polySp: list[float],
        use_matrix_model: bool = False,
    ) -> LinacAccLattice:
        lat = LinacAccLattice("single_gap")
        seq = Sequence("seq")
        seq.setLinacAccLattice(lat)
        cav = RF_Cavity("cav")
        cav.setFrequency(FREQ)
        cav.setPhase(PHASE)
        cav.setAmp(1.0)
        seq.addRF_Cavity(cav)

        gap = BaseRF_Gap("gap")
        gap.setParam("E0L", E0L)
        gap.setParam("E0TL", E0TL)
        gap.setParam("mode", 0.0)
        gap.setBetaMinMax(0.01, 0.99)
        pT, pS, pTp, pSp = gap.getTTF_Polynimials()
        for poly, coeffs in ((pT, polyT), (pS, polyS), (pTp, polyTp), (pSp, polySp)):
            poly.order(len(coeffs) - 1)
            for i, c in enumerate(coeffs):
                poly.coefficient(i, c)
        if use_matrix_model:
            gap.setCppGapModel(MatrixRfGap())
        cav.addRF_GapNode(gap)
        seq.addNode(gap)
        lat.addNode(gap)
        lat.initialize()

        b_des = Bunch()
        b_des.mass(mass_proton)
        b_des.charge(1.0)
        b_des.getSyncParticle().kinEnergy(KIN_ENERGY)
        lat.trackDesignBunch(b_des)
        return lat


    def track_bunch_map(lat: LinacAccLattice, h: float = 1e-7) -> tuple[float, float, np.ndarray]:
        b0 = Bunch()
        b0.mass(mass_proton)
        b0.charge(1.0)
        b0.getSyncParticle().kinEnergy(KIN_ENERGY)
        b0.addParticle(0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
        lat.trackBunch(b0)
        ekin_out = b0.getSyncParticle().kinEnergy()
        t_out = b0.getSyncParticle().time()
        M = np.eye(6)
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
            M[:, j] = (outs[0] - outs[1]) / (2.0 * h)
        return ekin_out, t_out, M


    def run_envelope(lat: LinacAccLattice, fit: bool, fallback: bool = False) -> tuple[Envelope, np.ndarray]:
        env = Envelope(cov_matrix=COV0.copy(), kin_energy=KIN_ENERGY, mass=mass_proton, charge=1.0)
        M = lat.trackEnvelope(env, fit=fit, fallback=fallback, return_matrix=True)
        assert M is not None
        return env, M


    bad = True
    controls_ok = True

    # Case 1: default RfGapTTF with only E0L configured (E0TL = 0).
    pT1, pS1, pTp1, pSp1 = [0.85], [0.0], [0.0], [0.0]
    lat1 = make_single_gap_lattice(1e-3, 0.0, pT1, pS1, pTp1, pSp1, use_matrix_model=False)
    exp_E1, exp_t1, exp_dEdz1, exp_dxpdx1 = analytic_rf_gap_ttf(
        KIN_ENERGY, 1.0, mass_proton, FREQ, 1e-3, PHASE, pT1, pS1, pTp1, pSp1
    )
    trk_E1, trk_t1, trk_M1 = track_bunch_map(lat1)
    env_an1, M_an1 = run_envelope(lat1, fit=False, fallback=False)
    env_fb1, M_fb1 = run_envelope(lat1, fit=False, fallback=True)
    env_fit1, M_fit1 = run_envelope(lat1, fit=True)
    print(
        f"[RfGapTTF, E0L=1 MeV, E0TL=0] E_out MeV: fit=False {env_an1.kin_energy * 1e3:.6f}, "
        f"fallback=True {env_fb1.kin_energy * 1e3:.6f}, fit=True {env_fit1.kin_energy * 1e3:.6f}, "
        f"tracked {trk_E1 * 1e3:.6f}, expected {exp_E1 * 1e3:.6f} (analytic RfGapTTF); "
        f"(dE|z) fit=False {M_an1[5, 4]:+.4e} vs expected {exp_dEdz1:+.4e}, "
        f"(x'|x) fit=False {M_an1[1, 0]:+.4f} vs expected {exp_dxpdx1:+.4f}"
    )
    bad &= (
        abs(env_an1.kin_energy - KIN_ENERGY) < 1e-15
        and abs(env_fb1.kin_energy - KIN_ENERGY) < 1e-15
        and abs(trk_E1 - exp_E1) < 1e-12
        and abs(env_fit1.kin_energy - exp_E1) < 1e-12
    )

    # Case 2: default RfGapTTF with nominal E0TL = 0.85 MeV and velocity-dependent T(kappa), S, T'.
    pT2, pS2, pTp2, pSp2 = [0.95, -0.0025], [0.05], [-0.0025], [0.0]
    lat2 = make_single_gap_lattice(1e-3, 0.85e-3, pT2, pS2, pTp2, pSp2, use_matrix_model=False)
    exp_E2, exp_t2, exp_dEdz2, exp_dxpdx2 = analytic_rf_gap_ttf(
        KIN_ENERGY, 1.0, mass_proton, FREQ, 1e-3, PHASE, pT2, pS2, pTp2, pSp2
    )
    trk_E2, trk_t2, trk_M2 = track_bunch_map(lat2)
    env_an2, M_an2 = run_envelope(lat2, fit=False, fallback=False)
    env_fb2, M_fb2 = run_envelope(lat2, fit=False, fallback=True)
    env_fit2, M_fit2 = run_envelope(lat2, fit=True)
    print(
        f"[RfGapTTF, velocity-dep TTF, E0TL=0.85 MeV] E_out MeV: fit=False {env_an2.kin_energy * 1e3:.6f}, "
        f"fallback=True {env_fb2.kin_energy * 1e3:.6f}, fit=True {env_fit2.kin_energy * 1e3:.6f}, "
        f"tracked {trk_E2 * 1e3:.6f}, expected {exp_E2 * 1e3:.6f} (analytic RfGapTTF); "
        f"dt={env_an2.time * 1e12:.3f} ps vs expected {exp_t2 * 1e12:.3f} ps; "
        f"(dE|z)={M_an2[5, 4]:+.4e} vs {exp_dEdz2:+.4e}, (x'|x)={M_an2[1, 0]:+.4f} vs {exp_dxpdx2:+.4f}"
    )
    bad &= (
        abs(env_an2.kin_energy - exp_E2) > 1e-4
        and abs(env_fb2.kin_energy - env_an2.kin_energy) < 1e-15
        and abs(trk_E2 - exp_E2) < 1e-12
        and abs(env_fit2.kin_energy - exp_E2) < 1e-12
        and abs(trk_M2[5, 4] - exp_dEdz2) < 1e-9
        and abs(trk_M2[1, 0] - exp_dxpdx2) < 1e-7
    )

    # Case 3: five-gap RfGapTTF cavity separated by drifts: mismatch with trackDesignBunch causes
    # phase slip across downstream gaps.
    lat5 = LinacAccLattice("five_gap")
    seq5 = Sequence("seq5")
    seq5.setLinacAccLattice(lat5)
    cav5 = RF_Cavity("cav5")
    cav5.setFrequency(FREQ)
    cav5.setPhase(PHASE)
    cav5.setAmp(1.0)
    seq5.addRF_Cavity(cav5)
    for g_idx in range(5):
        if g_idx > 0:
            dr = Drift(f"d{g_idx}")
            dr.setLength(0.10)
            seq5.addNode(dr)
            lat5.addNode(dr)
        g = BaseRF_Gap(f"g{g_idx}")
        g.setParam("E0L", 1e-3)
        g.setParam("E0TL", 0.85e-3)
        g.setParam("mode", float(g_idx % 2))
        g.setBetaMinMax(0.01, 0.99)
        pT, pS, pTp, pSp = g.getTTF_Polynimials()
        for poly, coeffs in ((pT, pT2), (pS, pS2), (pTp, pTp2), (pSp, pSp2)):
            poly.order(len(coeffs) - 1)
            for i, c in enumerate(coeffs):
                poly.coefficient(i, c)
        cav5.addRF_GapNode(g)
        seq5.addNode(g)
        lat5.addNode(g)
    lat5.initialize()
    b_des5 = Bunch()
    b_des5.mass(mass_proton)
    b_des5.charge(1.0)
    b_des5.getSyncParticle().kinEnergy(KIN_ENERGY)
    lat5.trackDesignBunch(b_des5)
    b_trk5 = Bunch()
    b_des5.copyEmptyBunchTo(b_trk5)
    lat5.trackBunch(b_trk5)
    env_an5, _ = run_envelope(lat5, fit=False, fallback=True)
    env_fit5, _ = run_envelope(lat5, fit=True)
    E_trk5 = b_trk5.getSyncParticle().kinEnergy()
    print(
        f"[5-gap RfGapTTF cavity] E_out MeV: fit=False {env_an5.kin_energy * 1e3:.6f}, "
        f"fit=True {env_fit5.kin_energy * 1e3:.6f}, tracked {E_trk5 * 1e3:.6f} "
        f"(phase slip {((env_an5.kin_energy - E_trk5) * 1e3):+.4f} MeV)"
    )
    bad &= abs(env_an5.kin_energy - E_trk5) > 1e-4 and abs(env_fit5.kin_energy - E_trk5) < 1e-12

    # Control: explicit MatrixRfGap on Case 2 agrees across fit=False, fit=True, and trackBunch.
    lat_ctl = make_single_gap_lattice(1e-3, 0.85e-3, pT2, pS2, pTp2, pSp2, use_matrix_model=True)
    trk_Ec, _, trk_Mc = track_bunch_map(lat_ctl)
    env_anc, M_anc = run_envelope(lat_ctl, fit=False, fallback=False)
    env_fitc, M_fitc = run_envelope(lat_ctl, fit=True)
    mat_err_ctl = float(np.max(np.abs(M_anc[:6, :6] - trk_Mc)))
    print(
        f"[control, MatrixRfGap selected] E_out MeV: fit=False {env_anc.kin_energy * 1e3:.6f}, "
        f"fit=True {env_fitc.kin_energy * 1e3:.6f}, tracked {trk_Ec * 1e3:.6f}; "
        f"max |M_an - M_trk| {mat_err_ctl:.2e}"
    )
    controls_ok &= abs(env_anc.kin_energy - trk_Ec) < 1e-12 and mat_err_ctl < 1e-10

    print("DEFECT REPRODUCED" if (bad and controls_ok) else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |

