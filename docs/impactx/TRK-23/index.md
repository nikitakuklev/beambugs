---
title: "TRK-23: SoftSolenoid spin-orbit coupling converges at first order in the map step"
hide:
  - toc
---

# TRK-23 — `SoftSolenoid` spin-orbit coupling converges at first order in the map step

| | |
|---|---|
| Code | [ImpactX](../index.md) · Tracking |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Tags | <span class="bb-tag">experimental</span> [?](../../methodology.md#tags) |
| Source | [`SoftSol.H#L401-L464`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/SoftSol.H#L401-L464)<br>[`map3()`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/SoftSol.H#L475-L533)<br>[`symp2_integrate_split3`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/particles/integrators/Integrators.H#L82-L110)<br>[slice push](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/SoftSol.H#L641-L661)<br>[`DEFAULT_mapsteps = 10`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/SoftSol.H#L131)<br>[manual](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/parameters.rst#L3023-L3027)<br>[analytic spin test](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/tests/python/test_solenoid_softedge_solvable_spin.py#L150-L153) |

With spin tracking enabled (experimental in ImpactX), `SoftSolenoid` computes the linear spin response to the transverse orbit with error proportional to the map step, although its orbit integration is second order. Each kick substep multiplies the post-kick coupling increment by the pre-kick orbit map, reversing the sign of its second-order terms. Direct integration of the Lorentz and Thomas–BMT equations for the same longitudinal-field spin model gives the correct response: each fourfold increase in map steps reduces the spin error by about 4 instead of 16, while the orbit error falls by 16. At the default 10 map steps the response is off by 3.426% of its largest coefficient.

Run `python TRK-23.py`.

??? example "Reproducer: TRK-23.py"

    [Download TRK-23.py](TRK-23.py)

    ```python
    """TRK-23: `SoftSolenoid` spin-orbit coupling converges at first order in the map step

    With spin tracking enabled (experimental in ImpactX), `SoftSolenoid` computes the linear spin response to the transverse orbit with error proportional to the map step, although its orbit integration is second order. Each kick substep multiplies the post-kick coupling increment by the pre-kick orbit map, reversing the sign of its second-order terms. Direct integration of the Lorentz and Thomas–BMT equations for the same longitudinal-field spin model gives the correct response: each fourfold increase in map steps reduces the spin error by about 4 instead of 16, while the orbit error falls by 16. At the default 10 map steps the response is off by 3.426% of its largest coefficient.

    The script tracks probe protons with spin through an asymmetric 0.6 m `SoftSolenoid` profile at γ = 2 with 16, 64, 256 and 1024 map steps, each run in a fresh child process, and compares the exit response of spin and orbit to entrance offsets with a DOP853 integration of the linearized Lorentz and Thomas–BMT equations for the same model, checked against the nonlinear equations. A reversed, weaker field at γ = 3.3 repeats the ladder, and the on-axis spin rotation and its energy dependence are controls that must agree. The error at the default 10 steps is measured for this profile and a symmetric one. A line-by-line Python replica of the element's integrator reproduces ImpactX's matrices and, with the coupling increment applied to the post-kick orbit map, converges at second order; both variants are also evaluated on upstream's analytic spin test at its 800 map steps.
    """

    import os

    for name in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "NPROC",
        "PJRT_NPROC",
    ):
        os.environ[name] = "1"
    os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})

    import importlib.metadata
    import json
    import math
    import subprocess
    import sys
    import tempfile
    from pathlib import Path

    import numpy as np
    from scipy.integrate import solve_ivp

    # ImpactX evaluates the on-axis profile as (SoftSol.H, Sol_Bfield)
    #   bz(z) = c0/2 + sum_j [c_j cos(2 pi j zc/L) + s_j sin(2 pi j zc/L)],  zc = z - L/2, 0 <= z <= L,
    # and with unit=0 uses b = bscale*bz = Bz/(B rho). Both profiles vanish at their ends, so canonical
    # and kinetic transverse momenta coincide at entrance and exit.
    PROFILES = {
        # Asymmetric: b(ends) = bscale*(0.5 - 0.6 + 0.1) = 0.
        "asym": (0.6, [1.0, 0.6, 0.1], [0.0, 0.25, 0.15]),
        # Symmetric: bz = 0.5 + 0.5 cos(2 pi zc) = sin^2(pi z) over 1 m.
        "sin2": (1.0, [1.0, 0.5], [0.0, 0.0]),
    }
    # Upstream tests/python/test_solenoid_softedge_solvable_spin.py: proton at 250 MeV with anomaly
    # G = 2, field 1/(1 + z^2) sampled at 801 points on [-1, 1] m, 50 Fourier coefficients,
    # bscale = 5/6, 800 map steps; the test asserts max|A - A_analytic| < 1e-4.
    UPSTREAM = dict(length=2.0, bscale=5.0 / 6.0, kin_MeV=250.0, anomaly=2.0, steps=800)

    EPS = 1e-6  # transverse probe offset; the symmetric difference leaves O(EPS^2) relative error
    EPS_PT = 1e-4  # pt only rotates the spin about z (exactly linear in pt)
    ORBIT_LABELS = ("x", "px", "y", "py")
    SPIN_LABELS = ("Sx", "Sy")


    def probes():
        """Phase-space rows (x, px, y, py, t, pt) and spins of the 12 probe particles.

        0: on axis, S = z.  1-8: +-EPS in x, px, y, py, S = z.  9: on axis, S = x.
        10, 11: pt = +-EPS_PT, S = x.  Distinct arrival times t tag the particles: t is passive in
        the solenoid map (R(5,5) = 1, A(:,5) = 0) and moves by R(5,6) pt <= 4e-4.
        """
        phase = np.zeros((12, 6))
        spin = np.zeros((12, 3))
        for k in range(4):
            phase[1 + 2 * k, k] = EPS
            phase[2 + 2 * k, k] = -EPS
        spin[:9, 2] = 1.0
        phase[10, 5] = EPS_PT
        phase[11, 5] = -EPS_PT
        spin[9:, 0] = 1.0
        phase[:, 4] = 0.01 * np.arange(12)
        return phase, spin


    # ---------------------------------------------------------------- child: one ImpactX simulation
    def child(spec):
        from impactx import Config, ImpactX, elements
        from impactx.fourier import fourier_coefficients

        config = Config.to_dict()
        assert not any(config[key] for key in ("have_mpi", "have_gpu", "have_omp"))
        assert config["precision"] == config["precision_particles"] == "DOUBLE"
        sim = ImpactX()
        try:
            sim.tiny_profiler = False
            sim.memory_profiler = False
            sim.particle_shape = 1
            sim.space_charge = "off"
            sim.csr = False
            sim.isr = False
            sim.diagnostics = False
            sim.slice_step_diagnostics = False
            sim.verbose = 0
            sim.init_grids()
            ref = sim.beam.ref
            ref.set_species("proton")
            if "kin_MeV" in spec:
                ref.set_kin_energy_MeV(spec["kin_MeV"])
            else:
                ref.set_kin_energy_MeV((spec["gamma"] - 1) * ref.mass_MeV)
            if spec.get("anomaly") is not None:
                ref.set_gyromagnetic_anomaly(spec["anomaly"])
            sim.spin = True  # experimental upstream; off by default
            phase, spin = probes()
            args = dict(zip(("x", "px", "y", "py", "t", "pt"), phase.T.copy()))
            args.update(dict(zip(("sx", "sy", "sz"), spin.T.copy())))
            sim.beam.add_n_particles(**args, qm=ref.qm_ratio_SI, w=np.ones(len(phase)))
            common = dict(
                ds=spec["length"], bscale=spec["bscale"], unit=0, mapsteps=spec["steps"], nslice=1
            )
            if spec["profile"] == "upstream":
                z = np.linspace(-1.0, 1.0, 801)
                field = 1.0 / (1.0 + z**2)
                element = elements.SoftSolenoid(**common, z=z, field_on_axis=field, ncoef=50)
                # The constructor converts the samples with this function; the replica needs them.
                cosines, sines = (c.tolist() for c in fourier_coefficients(z, field, 50))
            else:
                _, cosines, sines = PROFILES[spec["profile"]]
                element = elements.SoftSolenoid(
                    **common, cos_coefficients=cosines, sin_coefficients=sines
                )
            sim.lattice.append(element)
            sim.track_particles()
            frame = sim.beam.to_df(local=True).sort_values("position_t")
            assert len(frame) == len(phase)
            cols = ["position_x", "momentum_x", "position_y", "momentum_y", "position_t", "momentum_t"]
            tracked = sim.lattice[0]
            record = dict(
                gamma=ref.gamma,
                beta=ref.beta,
                G=ref.gyromagnetic_anomaly,
                cosines=list(cosines),
                sines=list(sines),
                phase=frame[cols].to_numpy().tolist(),
                spin=frame[["spin_x", "spin_y", "spin_z"]].to_numpy().tolist(),
                R=[[tracked.map[i, j] for j in range(1, 7)] for i in range(1, 7)],
                A=[[tracked.spin_coupling[i, j] for j in range(1, 7)] for i in range(1, 4)],
                v=[tracked.spin_rotation_vector[i] for i in range(1, 4)],
                config=config,
            )
        finally:
            sim.finalize()
        print("RESULT " + json.dumps(record), flush=True)


    def run_child(workdir, **spec):
        process = subprocess.run(
            [sys.executable, str(Path(__file__).resolve()), "--child", json.dumps(spec)],
            cwd=workdir,
            capture_output=True,
            text=True,
            timeout=200,
            check=False,
        )
        if process.returncode:
            raise RuntimeError(process.stdout + process.stderr)
        lines = [ln[7:] for ln in process.stdout.splitlines() if ln.startswith("RESULT ")]
        assert len(lines) == 1, process.stdout + process.stderr
        rec = json.loads(lines[0])
        for key in ("phase", "spin", "R", "A", "v"):
            rec[key] = np.array(rec[key])
        return rec


    def measured(rec):
        """Exit responses of the tracked probes, by symmetric differences.

        Returns (orbit 4x4, spin 2x4, v3, A(3,6), max |S| - 1): orbit rows (x, px, y, py) and spin
        rows (Sx, Sy) for S0 = z, columns entrance (x, px, y, py); v3 is the exit azimuth of the
        on-axis S0 = x probe and A(3,6) the derivative of that azimuth with respect to pt.
        """
        phase, spin = rec["phase"], rec["spin"]
        orbit = (phase[1:9:2, :4] - phase[2:9:2, :4]).T / (2 * EPS)
        spin_resp = (spin[1:9:2, :2] - spin[2:9:2, :2]).T / (2 * EPS)
        azimuth = np.arctan2(spin[9:, 1], spin[9:, 0])
        a36 = math.remainder(azimuth[1] - azimuth[2], 2 * math.pi) / (2 * EPS_PT)
        norm = float(np.max(np.abs(np.linalg.norm(spin, axis=1) - 1)))
        return orbit, spin_resp, float(azimuth[0]), a36, norm


    def spin_from_coupling(A, v3):
        """Exit (Sx, Sy) response to (x, px, y, py) for S0 = z from the element's A and v.

        ImpactX rotates the spin by the axis-angle vector lambda = A w (w the entrance phase vector),
        then by v3 about z (SoftSol.H spin_and_phasespace_push). To first order
        R(lambda) z = z + lambda x z = (lambda_y, -lambda_x, 1).
        """
        c, s = math.cos(v3), math.sin(v3)
        return np.array([[c, -s], [s, c]]) @ np.array([A[1, :4], -A[0, :4]])


    # ---------------------------------------------------------------- field and oracle
    def fourier(z, length, cosines, sines):
        """Unscaled bz(z) and dbz/dz, as SoftSol.H Sol_Bfield (zero outside the element)."""
        zc = z - 0.5 * length
        if abs(zc) > 0.5 * length:
            return 0.0, 0.0
        b, db = 0.5 * cosines[0], 0.0
        for j in range(1, len(cosines)):
            k = 2 * math.pi * j / length
            b += cosines[j] * math.cos(k * zc) + sines[j] * math.sin(k * zc)
            db += k * (sines[j] * math.cos(k * zc) - cosines[j] * math.sin(k * zc))
        return b, db


    def bmt_response(profile, bscale, gamma, G):
        """Exit response of orbit and spin to entrance offsets, by DOP853 in z.

        Linearized about the axis, with unit momentum n = (nx, ny, ~1) and b = B/(B rho) for a positive
        charge. Lorentz: dn/ds = n x b with the Maxwell off-axis field b = (-x b'/2, -y b'/2, b), so
            x' = nx,  nx' = b ny + y b'/2,  y' = ny,  ny' = -b nx - x b'/2.
        Thomas-BMT in path length: dS/ds = Omega x S, Omega = -[(1 + G gamma) b_perp + (1 + G) b_par]
        with b_par along n. The implemented spin model sees only (0, 0, b): to first order
        b_par = b n and b_perp = -b (nx, ny, 0), so
            Omega = (G (gamma - 1) b nx, G (gamma - 1) b ny, -(1 + G) b),
        and S = z + (sx, sy) obeys sx' = Omega_y - Omega_z sy, sy' = Omega_z sx - Omega_x.
        At pt = 0, (nx, ny) are ImpactX's kinetic (px, py), equal to the canonical ones where b = 0.
        Returns (orbit 4x4, spin 2x4) as in measured().
        """
        length, cosines, sines = PROFILES[profile]

        def rhs(z, flat):
            x, px, y, py, sx, sy = flat.reshape(6, 4)
            bz, dbz = fourier(z, length, cosines, sines)
            b, db = bscale * bz, bscale * dbz
            ox, oy, oz = G * (gamma - 1) * b * px, G * (gamma - 1) * b * py, -(1 + G) * b
            return np.concatenate(
                [px, b * py + 0.5 * y * db, py, -b * px - 0.5 * x * db, oy - oz * sy, oz * sx - ox]
            )

        start = np.zeros((6, 4))
        start[:4, :4] = np.eye(4)
        sol = solve_ivp(rhs, (0.0, length), start.ravel(), method="DOP853", rtol=1e-13, atol=1e-15)
        assert sol.success
        end = sol.y[:, -1].reshape(6, 4)
        return end[:4], end[4:]


    def bmt_response_nonlinear(profile, bscale, gamma, G):
        """The same responses from the nonlinear Lorentz and Thomas-BMT equations in z, +-EPS."""
        length, cosines, sines = PROFILES[profile]

        def rhs(z, u):
            x, y = u[0], u[1]
            n, S = u[2:5], u[5:8]
            bz, dbz = fourier(z, length, cosines, sines)
            b, db = bscale * bz, bscale * dbz
            dn = np.cross(n, [-0.5 * x * db, -0.5 * y * db, b]) / n[2]
            b_par = b * n[2] * n
            omega = -((1 + G * gamma) * ([0.0, 0.0, b] - b_par) + (1 + G) * b_par)
            return [n[0] / n[2], n[1] / n[2], *dn, *(np.cross(omega, S) / n[2])]

        orbit, spin = np.zeros((4, 4)), np.zeros((2, 4))
        for k in range(4):
            ends = []
            for sign in (1, -1):
                w = np.zeros(4)
                w[k] = sign * EPS  # (x, nx, y, ny) at pt = 0
                u0 = [w[0], w[2], w[1], w[3], math.sqrt(1 - w[1] ** 2 - w[3] ** 2), 0.0, 0.0, 1.0]
                sol = solve_ivp(rhs, (0.0, length), u0, method="DOP853", rtol=1e-13, atol=1e-16)
                assert sol.success
                u = sol.y[:, -1]
                ends.append(np.array([u[0], u[2], u[1], u[3], u[5], u[6]]))
            diff = (ends[0] - ends[1]) / (2 * EPS)
            orbit[:, k], spin[:, k] = diff[:4], diff[4:]
        return orbit, spin


    def onaxis_expected(profile, bscale, G, beta):
        """On axis the spin turns about z by -(1 + G) int b dz (p_ref/p).

        Over the full period of a Fourier profile int b dz = bscale c0 L/2. b scales as 1/p and
        d ln p/d pt = -1/beta at first order (ImpactX pt = -dE/(p_ref c)), so A(3,6) = v3/beta.
        ImpactX samples b at the step midpoints, a sum that is exact for a trigonometric polynomial
        with fewer harmonics than steps, so these agree to rounding at every step count.
        """
        length, cosines, _ = PROFILES[profile]
        v3 = -(1 + G) * bscale * cosines[0] * length / 2
        return v3, v3 / beta


    # ---------------------------------------------------------------- replica of the shipped integrator
    def replica(length, cosines, sines, bscale, gamma, beta, G, steps, post_kick=False):
        """SoftSol.H map1, map2, map3 composed by Integrators.H symp2_integrate_split3.

        Indices are 0-based: R rows/columns (x, px, y, py, t, pt), A rows (lambda_x, lambda_y,
        lambda_z). post_kick=False is the source: map2 adds dA R with R captured before the kick.
        post_kick=True adds dA R with R after the kick. Since the kick K sets px -= tau alpha^2 x,
        dA K equals dA with the sign of its tau^2 terms flipped, so this is also the pre-kick map with
        the coupling increment of the pre-kick orbit: int_0^tau px dt = tau px_pre - tau^2 alpha^2 x/2
        = tau px_post + tau^2 alpha^2 x/2.
        """
        R = np.eye(6)
        A = np.zeros((3, 6))
        v = np.zeros(3)
        z = 0.0
        bg2 = (beta * gamma) ** 2
        gf = (gamma - 1) * G

        def map1(tau):  # H1: drift
            nonlocal z
            R[0, :4] += tau * R[1, :4]
            R[2, :4] += tau * R[3, :4]
            R[4, 4:] += tau * R[5, 4:] / bg2
            z += tau

        def map2(tau):  # H2: kick px -= tau alpha^2 x, py -= tau alpha^2 y, and the spin coupling
            nonlocal A
            alpha = bscale * fourier(z, length, cosines, sines)[0] * 0.5
            a2 = alpha * alpha
            before = R.copy()
            R[1, :4] -= tau * a2 * before[0, :4]
            R[3, :4] -= tau * a2 * before[2, :4]
            cs, sn = math.cos(v[2]), math.sin(v[2])
            dA = np.zeros((3, 6))
            dA[0, 0] = gf * tau * a2 * (-2 * sn + tau * cs * alpha)
            dA[0, 1] = 2 * gf * tau * alpha * cs
            dA[0, 2] = gf * tau * a2 * (2 * cs + tau * sn * alpha)
            dA[0, 3] = 2 * gf * tau * alpha * sn
            dA[1, 0] = -gf * tau * a2 * (2 * cs + tau * sn * alpha)
            dA[1, 1] = -2 * gf * tau * alpha * sn
            dA[1, 2] = gf * tau * a2 * (-2 * sn + tau * cs * alpha)
            dA[1, 3] = 2 * gf * tau * cs * alpha
            dA[2, 5] = -2 * (1 + G) * tau * alpha / beta
            A = A + dA @ (R if post_kick else before)

        def map3(tau):  # H3: Larmor rotation by tau alpha, and the on-axis spin rotation
            bz = fourier(z, length, cosines, sines)[0]
            theta = tau * bscale * bz * 0.5
            c, s = math.cos(theta), math.sin(theta)
            r = R[:4, :4].copy()
            R[0, :4] = r[0] * c + r[2] * s
            R[1, :4] = r[1] * c + r[3] * s
            R[2, :4] = r[2] * c - r[0] * s
            R[3, :4] = r[3] * c - r[1] * s
            v[2] += -(1 + G) * tau * bscale * bz

        h = length / steps
        for _ in range(steps):
            map1(h / 2)
            map2(h / 2)
            map3(h)
            map2(h / 2)
            map1(h / 2)
        return R, A, v


    def upstream_analytic(gamma, beta):
        """Analytic A of the upstream test (copied from it, gap parameter g = 1 m)."""
        s2, s6, pi = math.sqrt(2.0), math.sqrt(6.0), math.pi
        A = np.zeros((3, 6))
        A[0, 0] = (56354 + 8125 * pi - 5876 * s2 - 6676 * s6) * (gamma - 1) / 81120
        A[0, 1] = (2146 + 325 * pi + 52 * s2 - 500 * s6) * (gamma - 1) / 3380
        A[0, 2] = (6850 + 325 * pi - 6676 * s2 + 5876 * s6) * (gamma - 1) / 81120
        A[0, 3] = -(4146 + 325 * pi + 500 * s2 + 52 * s6) * (gamma - 1) / 3380
        A[1, 0], A[1, 1], A[1, 2], A[1, 3] = -A[0, 2], -A[0, 3], A[0, 0], A[0, 1]
        A[2, 5] = -5 * pi / (4 * beta)
        return A


    # ---------------------------------------------------------------- studies
    def worst(observed, expected):
        i, k = np.unravel_index(np.argmax(np.abs(observed - expected)), observed.shape)
        return f"d{SPIN_LABELS[i]}/d{ORBIT_LABELS[k]}", observed[i, k], expected[i, k]


    def ratio(previous, current):
        return f"{previous / current:6.2f}" if previous is not None else "     -"


    def ladder(workdir, profile, bscale, gamma, steps_list, checks, nonlinear_check=False):
        length = PROFILES[profile][0]
        records = [
            run_child(workdir, profile=profile, length=length, bscale=bscale, gamma=gamma, steps=n)
            for n in steps_list
        ]
        if "config" not in checks:
            checks["config"] = records[0]["config"]
            print("build", records[0]["config"], flush=True)
        g, beta, G = records[0]["gamma"], records[0]["beta"], records[0]["G"]
        orbit_ref, spin_ref = bmt_response(profile, bscale, g, G)
        v3_ref, a36_ref = onaxis_expected(profile, bscale, G, beta)
        print(
            f"\n=== {profile}: L = {length} m, bscale = {bscale} 1/m, gamma = {g:.15g}, "
            f"G = {G:.11g} (proton) ===",
            flush=True,
        )
        print(
            "expected exit spin response d(Sx, Sy)/d(x, px, y, py) for S0 = z: DOP853 (rtol 1e-13) of "
            "the linearized Lorentz and Thomas-BMT equations, spin field (0, 0, b(z))"
        )
        for label, row in zip(SPIN_LABELS, spin_ref):
            print(f"  {label}: " + " ".join(f"{c:12.8f}" for c in row))
        if nonlinear_check:
            orbit_nl, spin_nl = bmt_response_nonlinear(profile, bscale, g, G)
            check = (np.max(np.abs(spin_nl - spin_ref)), np.max(np.abs(orbit_nl - orbit_ref)))
            print(
                f"oracle check: nonlinear Lorentz and Thomas-BMT, +-{EPS:g} offsets, against the "
                f"linearized equations: spin {check[0]:.1e}, orbit {check[1]:.1e}"
            )
            assert max(check) < 1e-9
        print(
            f"on axis: v3 expected -(1+G) int b dz = {math.remainder(v3_ref, 2 * math.pi):.12f}, "
            f"A(3,6) expected v3/beta = {a36_ref:.12f}"
        )
        print(
            "ImpactX against the expected response (max abs error over the 2x4 spin and 4x4 orbit "
            "responses); replica: shipped against ImpactX's R, A, v and post-kick against expected"
        )
        print(
            f"{'steps':>6} | {'spin err':>10} {'ratio':>6} | {'orbit err':>10} {'ratio':>6} | "
            f"{'worst coefficient: ImpactX, expected':>36} | {'v3 err':>8} {'A36 err':>8} | "
            f"{'replica-IX':>10} | {'post-kick err':>13} {'ratio':>6}"
        )
        spin_ratios, orbit_ratios, post_ratios = [], [], []
        prev = (None, None, None)
        for n, rec in zip(steps_list, records):
            orbit, spin, v3, a36, norm = measured(rec)
            e_spin = float(np.max(np.abs(spin - spin_ref)))
            e_orbit = float(np.max(np.abs(orbit - orbit_ref)))
            e_v3 = abs(math.remainder(v3 - v3_ref, 2 * math.pi))
            e_a36 = abs(a36 - a36_ref)
            args = (length, rec["cosines"], rec["sines"], bscale, g, beta, G, n)
            R_s, A_s, v_s = replica(*args)
            _, A_p, v_p = replica(*args, post_kick=True)
            e_rep = max(
                np.max(np.abs(rec["R"] - R_s)),
                np.max(np.abs(rec["A"] - A_s)),
                np.max(np.abs(rec["v"] - v_s)),
            )
            e_post = float(np.max(np.abs(spin_from_coupling(A_p, v_p[2]) - spin_ref)))
            # The tracked spins follow the element's A and v (the particle path is affected).
            e_track = float(np.max(np.abs(spin - spin_from_coupling(rec["A"], rec["v"][2]))))
            checks["track"] = max(checks.get("track", 0.0), e_track)
            checks["norm"] = max(checks.get("norm", 0.0), norm)
            checks["onaxis"] = max(checks.get("onaxis", 0.0), e_v3, e_a36)
            checks["replica"] = max(checks.get("replica", 0.0), e_rep)
            name, got, want = worst(spin, spin_ref)
            print(
                f"{n:6d} | {e_spin:10.4e} {ratio(prev[0], e_spin)} | {e_orbit:10.4e} "
                f"{ratio(prev[1], e_orbit)} | {name:>8} {got:13.8f} {want:13.8f} | "
                f"{e_v3:8.1e} {e_a36:8.1e} | {e_rep:10.1e} | {e_post:13.4e} {ratio(prev[2], e_post)}",
                flush=True,
            )
            if prev[0] is not None:
                spin_ratios.append(prev[0] / e_spin)
                orbit_ratios.append(prev[1] / e_orbit)
                post_ratios.append(prev[2] / e_post)
            prev = (e_spin, e_orbit, e_post)
        return spin_ratios, orbit_ratios, post_ratios


    def default_steps(workdir, profile, bscale, gamma):
        length, cosines, sines = PROFILES[profile]
        rec = run_child(workdir, profile=profile, length=length, bscale=bscale, gamma=gamma, steps=10)
        g, beta, G = rec["gamma"], rec["beta"], rec["G"]
        _, spin_ref = bmt_response(profile, bscale, g, G)
        _, spin, _, _, _ = measured(rec)
        _, A_p, v_p = replica(length, cosines, sines, bscale, g, beta, G, 10, post_kick=True)
        largest = float(np.max(np.abs(spin_ref)))
        e_spin = float(np.max(np.abs(spin - spin_ref)))
        e_post = float(np.max(np.abs(spin_from_coupling(A_p, v_p[2]) - spin_ref)))
        name, got, want = worst(spin, spin_ref)
        print(
            f"default mapsteps=10, {profile} (L = {length} m, bscale = {bscale} 1/m, gamma = {g:g}): "
            f"largest expected coefficient {largest:.5f}; ImpactX error {e_spin:.4e} = "
            f"{100 * e_spin / largest:.3f}% of it ({name}: ImpactX {got:.6f}, expected {want:.6f}); "
            f"post-kick replica error {e_post:.4e} = {100 * e_post / largest:.3f}%",
            flush=True,
        )
        return 100 * e_spin / largest


    def upstream_case(workdir):
        u = UPSTREAM
        rec = run_child(
            workdir,
            profile="upstream",
            length=u["length"],
            bscale=u["bscale"],
            kin_MeV=u["kin_MeV"],
            anomaly=u["anomaly"],
            steps=u["steps"],
        )
        g, beta, G = rec["gamma"], rec["beta"], rec["G"]
        analytic = upstream_analytic(g, beta)
        args = (u["length"], rec["cosines"], rec["sines"], u["bscale"], g, beta, G, u["steps"])
        _, A_s, _ = replica(*args)
        _, A_p, _ = replica(*args, post_kick=True)
        block = (slice(0, 2), slice(0, 4))  # transverse coupling A(1:2, 1:4)
        e_ix = float(np.max(np.abs(rec["A"] - analytic)[block]))
        e_post = float(np.max(np.abs(A_p - analytic)[block]))
        print(
            f"upstream test_solenoid_softedge_solvable_spin (proton {u['kin_MeV']:g} MeV, G = {G:g}, "
            f"1/(1+z^2) with 50 coefficients, {u['steps']} map steps): max |A(1:2,1:4) - analytic| "
            f"ImpactX {e_ix:.4e} (shipped replica differs from ImpactX by "
            f"{np.max(np.abs(rec['A'] - A_s)):.1e}), post-kick replica {e_post:.4e}; "
            "the test asserts 1e-4",
            flush=True,
        )
        return e_ix, e_post


    def main():
        if len(sys.argv) == 3 and sys.argv[1] == "--child":
            child(json.loads(sys.argv[2]))
            return
        import impactx

        print(
            f"Python {sys.version.split()[0]} numpy={np.__version__} "
            f"scipy={importlib.metadata.version('scipy')} "
            f"impactx={impactx.__version__}",
            flush=True,
        )
        steps = [16, 64, 256, 1024]
        checks = {}
        with tempfile.TemporaryDirectory() as workdir:
            main_ratios = ladder(workdir, "asym", 2.5, 2.0, steps, checks, nonlinear_check=True)
            reversed_ratios = ladder(workdir, "asym", -1.7, 3.3, steps, checks)
            print()
            percent = [default_steps(workdir, p, s, 2.0) for p, s in (("asym", 2.5), ("sin2", 2.0))]
            upstream_case(workdir)
        print(
            f"\ncontrols: on-axis v3 and A(3,6) max error {checks['onaxis']:.1e}; |S| - 1 max "
            f"{checks['norm']:.1e}; tracked spins against the element's A and v max "
            f"{checks['track']:.1e}; shipped replica against ImpactX's R, A, v max {checks['replica']:.1e}"
        )
        assert checks["onaxis"] < 1e-10
        assert checks["norm"] < 1e-13
        assert checks["track"] < 1e-10

        spin_ratios = main_ratios[0] + reversed_ratios[0]
        orbit_ratios = main_ratios[1] + reversed_ratios[1]
        post_ratios = main_ratios[2] + reversed_ratios[2]
        for label, values in (
            ("spin error ratios per 4x steps", spin_ratios),
            ("orbit error ratios per 4x steps", orbit_ratios),
            ("post-kick replica spin error ratios", post_ratios),
        ):
            print(f"{label} (asym, reversed): " + " ".join(f"{x:.2f}" for x in values))
        print(
            f"default 10 map steps: spin coupling error {percent[0]:.3f}% (asym), "
            f"{percent[1]:.3f}% (sin2) of the largest coefficient"
        )
        first_order = all(3 < r < 6 for r in spin_ratios)
        second_order = all(12 < r < 20 for r in orbit_ratios)
        print("DEFECT REPRODUCED" if first_order and second_order else "NOT REPRODUCED", flush=True)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | 26.10 (`615921c6867c`), impactx-noacc wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |

