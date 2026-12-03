---
title: "ENV-04: ExactCFbend and CFbend linear maps lose dispersion at cancelled horizontal focusing"
hide:
  - toc
---

# ENV-04 — `ExactCFbend` and `CFbend` linear maps lose dispersion at cancelled horizontal focusing

| | |
|---|---|
| Code | [ImpactX](../index.md) · Envelope |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-28 on ImpactX release [26.11](https://github.com/BLAST-ImpactX/impactx/tree/26.11) (`f2d3bf8`) |
| Issue | [[gh:https://github.com/BLAST-ImpactX/impactx/issues/1771]] |
| Pull request | [[gh:https://github.com/BLAST-ImpactX/impactx/pull/1776]], fix |
| Discussed in | [[gh:https://github.com/BLAST-ImpactX/impactx/pull/1664#issuecomment-5706911843]] |
| Source | [`ExactCFbend.H#L805-L859`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/elements/ExactCFbend.H#L805-L859)<br>[`CFbend.H#L373-L409`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/elements/CFbend.H#L373-L409)<br>[`lineartransport.H#L75-L76`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/elements/mixin/lineartransport.H#L75-L76) |

The linear maps of `ExactCFbend` and `CFbend`, used by `transfer_map()` and envelope tracking, have zero dispersion and a wrong path-length term when the gradient k₁ cancels the curvature focusing h² (h the curvature) up to rounding, as for k₁ = −h². The correct map is the finite zero-focusing limit, which the `ExactCFbend` particle push reproduces. For a 2 GeV kinetic-energy proton in a 1 m bend with h = 0.3 m⁻¹ and k₁ = −0.09 m⁻², the dispersion R₁₆ = ∂x/∂pₜ (pₜ the energy deviation) is 0 instead of −0.1583 m and the path-length term R₅₆ is 0.1135 m instead of 0.09685 m. The maps also return NaN: `ExactCFbend` at zero curvature, `CFbend` at exact cancellation and, in R₃₄ = ∂y/∂p_y, at zero gradient.

Run `python ENV-04.py`.

??? example "Reproducer: ENV-04.py"

    [Download ENV-04.py](ENV-04.py)

    ```python
    """ENV-04: `ExactCFbend` and `CFbend` linear maps lose dispersion at cancelled horizontal focusing

    The linear maps of `ExactCFbend` and `CFbend`, used by `transfer_map()` and envelope tracking, have
    zero dispersion and a wrong path-length term when the gradient k₁ cancels the curvature focusing h²
    (h the curvature) up to rounding, as for k₁ = −h². The correct map is the finite zero-focusing
    limit, which the `ExactCFbend` particle push reproduces. For a 2 GeV kinetic-energy proton in a 1 m
    bend with h = 0.3 m⁻¹ and k₁ = −0.09 m⁻², the dispersion R₁₆ = ∂x/∂pₜ (pₜ the energy deviation) is
    0 instead of −0.1583 m and the path-length term R₅₆ is 0.1135 m instead of 0.09685 m. The maps also
    return NaN: `ExactCFbend` at zero curvature, `CFbend` at exact cancellation and, in R₃₄ = ∂y/∂p_y,
    at zero gradient.

    The script builds a 1 m `ExactCFbend` with h = 0.3 m⁻¹ and k₁ = −0.09 m⁻² for a 2 GeV proton and
    compares its `transfer_map()` with the exact solution of the linearized equations of motion, a
    matrix exponential that never divides by h² + k₁, and with a finite-difference Jacobian of the
    element's particle push; it then tracks a covariance matrix through the element with
    `track_envelope()`. It repeats the map comparison for `CFbend` at the same h and k₁, at exactly
    cancelled focusing (h = 0.5 m⁻¹, k₁ = −0.25 m⁻²) and at zero gradient against `Sbend`, the same
    magnet, tracking an envelope through the zero-gradient bend, and for zero-curvature `ExactCFbend`s
    against the straight quadrupole and drift. Gradients raised by 10⁻⁹ m⁻², the smallest subnormal
    `CFbend` gradient and the exactly cancelled `ExactCFbend` are controls.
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

    from importlib.metadata import version

    import numpy as np
    from impactx import ImpactX, RefPart, distribution, elements, push

    COLS = ["position_x", "momentum_x", "position_y", "momentum_y", "position_t", "momentum_t"]
    KE_MEV = 2000.0
    # A gradient dipole with no net horizontal focusing, written as a user would: k1 = -h**2.
    H, K1, DS = 0.3, -0.09, 1.0


    def generator(h, k1, beta, bg):
        """Linearized equations of motion u' = A u for u = (x, px, y, py, t, pt)."""
        # ImpactX coordinates: t = c * (arrival-time delay), pt = -dE/(P0 c), momenta over P0.
        # Expanding the sector-bend Hamiltonian (curvature h, normalized gradient k1) to second order:
        #   H2 = (px^2 + py^2)/2 + pt^2/(2 beta^2 gamma^2) + (h/beta) x pt
        #        + (h^2 + k1) x^2/2 - k1 y^2/2
        # so x' = px, px' = -(h^2 + k1) x - (h/beta) pt, y' = py, py' = k1 y,
        #    t' = (h/beta) x + pt/(beta gamma)^2, pt' = 0.
        a = np.zeros((6, 6))
        a[0, 1] = 1.0
        a[1, 0] = -(h * h + k1)
        a[1, 5] = -h / beta
        a[2, 3] = 1.0
        a[3, 2] = k1
        a[4, 0] = h / beta
        a[4, 5] = 1.0 / bg**2
        return a


    def exact_map(a):
        """exp(a) from its Taylor series; no term divides by the focusing strength."""
        # Every case here has max|a| < 1, so 40 terms are far below rounding. At h^2 + k1 = 0 the
        # (x, px, t, pt) block of a is nilpotent and the series ends after the cubic term:
        #   R16 = -h ds^2/(2 beta), R52 = h ds^2/(2 beta), R56 = ds/(beta gamma)^2 - h^2 ds^3/(6 beta^2)
        m = np.eye(6)
        term = np.eye(6)
        for n in range(1, 41):
            term = term @ a / n
            m = m + term
        return m


    def symplectic_error(m):
        j = np.zeros((6, 6))
        for i in range(3):
            j[2 * i, 2 * i + 1] = 1.0
            j[2 * i + 1, 2 * i] = -1.0
        return np.abs(m.T @ j @ m - j).max()


    def nonfinite(m):
        return [(int(i) + 1, int(k) + 1) for i, k in np.argwhere(~np.isfinite(m))]


    def g(value):
        """Format with 10 significant digits; -0.0 prints as 0."""
        return f"{value + 0.0:.10g}"


    print(f"impactx-noacc {version('impactx-noacc')}, numpy {np.__version__}")
    sim = ImpactX()
    sim.particle_shape = 1
    sim.space_charge = False
    sim.diagnostics = False
    sim.slice_step_diagnostics = False
    sim.tiny_profiler = False
    sim.memory_profiler = False
    sim.verbose = 0
    sim.init_grids()
    try:
        ref = RefPart()
        ref.set_species("proton").set_kin_energy_MeV(KE_MEV)
        beta, bg = ref.beta, ref.beta_gamma
        print(f"proton {KE_MEV:g} MeV: beta={g(beta)} beta*gamma={g(bg)}")
        rc = 1.0 / H
        # The maps form h^2 + k1 as k1 + 1/rc^2 with rc = 1/h; 0.3**2 == 0.09 exactly, 1/rc^2 is not.
        print(f"h={H} k1={K1}: h^2 + k1 as the maps form it, k1 + 1/rc^2 = {K1 + 1.0 / (rc * rc):.4g} m^-2")

        def tmap(el):
            return el.transfer_map(ref).to_numpy()

        reproduced = []

        # 1. ExactCFbend at cancelled horizontal focusing
        m = tmap(elements.ExactCFbend(ds=DS, k_normal=[H, K1], k_skew=[0.0, 0.0]))
        e = exact_map(generator(H, K1, beta, bg) * DS)
        limits = {
            "R16": (0, 5, -H * DS**2 / (2 * beta), "-h ds^2/(2 beta)"),
            "R52": (4, 1, H * DS**2 / (2 * beta), "h ds^2/(2 beta)"),
            "R56": (4, 5, DS / bg**2 - H**2 * DS**3 / (6 * beta**2), "ds/(beta gamma)^2 - h^2 ds^3/(6 beta^2)"),
            "R26": (1, 5, -H * DS / beta, "-h ds/beta"),
            "R51": (4, 0, H * DS / beta, "h ds/beta"),
        }
        for i, k, lim, _ in limits.values():
            assert abs(e[i, k] - lim) < 1e-15
        print(f"ExactCFbend(ds={DS:g}, k_normal=[{H}, {K1}]).transfer_map:")
        for label, (i, k, lim, formula) in limits.items():
            print(f"  {label}: observed={g(m[i, k])} expected={g(lim)} = {formula}")
        print(
            f"  max|observed - exp(A ds)| = {np.abs(m - e).max():.4g}; symplectic error "
            f"max|M^T J M - J|: observed {symplectic_error(m):.4g}, expected {symplectic_error(e):.2g}"
        )
        reproduced.append(np.abs(m - e).max() > 1e-6)

        # Envelope tracking applies the same map: sigma_1 = R sigma_0 R^T.
        pref = sim.beam.ref
        pref.set_species("proton").set_kin_energy_MeV(KE_MEV)
        sim.init_envelope(
            pref,
            distribution.Waterbag(
                lambdaX=2e-4, lambdaY=2e-4, lambdaT=1e-3, lambdaPx=1e-4, lambdaPy=1e-4, lambdaPt=1e-3
            ),
        )
        s0 = sim.envelope.envelope.to_numpy().copy()
        sim.lattice.append(elements.ExactCFbend(ds=DS, k_normal=[H, K1], k_skew=[0.0, 0.0]))
        sim.track_envelope()
        s1 = sim.envelope.envelope.to_numpy().copy()
        s1e = e @ s0 @ e.T
        print(
            f"  track_envelope: sigma_x observed={np.sqrt(s1[0, 0]):.6g} m expected={np.sqrt(s1e[0, 0]):.6g} m "
            f"(ratio {np.sqrt(s1[0, 0] / s1e[0, 0]):.4f}); -<x pt>/<pt^2> observed={-s1[0, 5] / s1[5, 5] + 0.0:.6g} m "
            f"expected={-s1e[0, 5] / s1e[5, 5]:.6g} m"
        )

        # Independent check: central-difference Jacobian of the same element's particle push
        # (sixth-order integrator of the exact Hamiltonian; it does not divide by h^2 + k1).
        d = 1e-5
        u = np.zeros((12, 6))
        for j in range(6):
            u[2 * j, j], u[2 * j + 1, j] = d, -d
        sim.beam.add_n_particles(
            x=u[:, 0].copy(), px=u[:, 1].copy(), y=u[:, 2].copy(),
            py=u[:, 3].copy(), t=u[:, 4].copy(), pt=u[:, 5].copy(),
            qm=pref.qm_ratio_SI, w=np.ones(12),
        )
        push(
            sim.beam,
            elements.ExactCFbend(ds=DS, k_normal=[H, K1], k_skew=[0.0, 0.0], int_order=6, mapsteps=20),
        )
        v = sim.beam.to_df(local=True).sort_index()[COLS].to_numpy()
        jac = np.column_stack([(v[2 * j] - v[2 * j + 1]) / (2 * d) for j in range(6)])
        print(
            f"  particle-push Jacobian: R16={g(jac[0, 5])} R52={g(jac[4, 1])} R56={g(jac[4, 5])}; "
            f"max|Jacobian - exp(A ds)| = {np.abs(jac - e).max():.2g}"
        )
        assert np.abs(jac - e).max() < 1e-8

        # 2. CFbend, the linear combined-function bend, has the same linearized dynamics.
        m = tmap(elements.CFbend(ds=DS, rc=1.0 / H, k=K1))
        print(
            f"CFbend(ds={DS:g}, rc=1/{H}, k={K1}).transfer_map: R16 observed={g(m[0, 5])} "
            f"expected={g(e[0, 5])}; R52 observed={g(m[4, 1])} expected={g(e[4, 1])}; "
            f"R56 observed={g(m[4, 5])} expected={g(e[4, 5])}"
        )
        reproduced.append(np.abs(m - e).max() > 1e-6)
        m = tmap(elements.CFbend(ds=DS, rc=2.0, k=-0.25))
        e0 = exact_map(generator(0.5, -0.25, beta, bg) * DS)
        print(
            f"CFbend(ds={DS:g}, rc=2, k=-0.25).transfer_map (h^2 + k1 = 0 exactly): non-finite entries "
            f"{nonfinite(m)}; expected finite, R12={g(e0[0, 1])} R16={g(e0[0, 5])} R56={g(e0[4, 5])}"
        )
        reproduced.append(bool(nonfinite(m)))

        # 3. Zero curvature: the map must be the straight quadrupole, or the drift for k = 0.
        for kn, ds in (([0.0, 0.8], 0.7), ([0.0], 0.7)):
            m = tmap(elements.ExactCFbend(ds=ds, k_normal=kn, k_skew=[0.0] * len(kn)))
            k = kn[1] if len(kn) > 1 else 0.0
            ez = exact_map(generator(0.0, k, beta, bg) * ds)
            # Straight quadrupole: R11 = cos(sqrt(k) ds), R33 = cosh(sqrt(k) ds), R56 = ds/(beta gamma)^2.
            assert abs(ez[0, 0] - np.cos(np.sqrt(k) * ds)) < 1e-15
            assert abs(ez[2, 2] - np.cosh(np.sqrt(k) * ds)) < 1e-15
            print(
                f"ExactCFbend(ds={ds:g}, k_normal={kn}).transfer_map: non-finite entries {nonfinite(m)}; "
                f"expected R11=cos(sqrt(k) ds)={g(ez[0, 0])} R12={g(ez[0, 1])} "
                f"R56=ds/(beta gamma)^2={g(ez[4, 5])}"
            )
            reproduced.append(bool(nonfinite(m)))

        # 4. Zero gradient: CFbend(k=0) is the pure sector bend Sbend. With k = 0 the vertical equations
        #    y' = py, py' = k y have the nilpotent generator [[0, 1], [0, 0]], so the vertical block is
        #    the drift [[1, ds], [0, 1]]: R34 = ds (the limit sinh(w ds)/w -> ds for w -> 0).
        rc0 = 3.0
        e0 = exact_map(generator(1.0 / rc0, 0.0, beta, bg) * DS)
        sb = tmap(elements.Sbend(ds=DS, rc=rc0))
        assert abs(e0[2, 3] - DS) < 1e-15 and np.abs(sb - e0).max() < 1e-15
        for k0 in (0.0, -0.0):
            m = tmap(elements.CFbend(ds=DS, rc=rc0, k=k0))
            ok = np.isfinite(m)
            print(
                f"CFbend(ds={DS:g}, rc={rc0:g}, k={k0!r}).transfer_map: non-finite entries {nonfinite(m)}; "
                f"R34 observed={g(m[2, 3])} expected=ds={g(e0[2, 3])} (Sbend R34={g(sb[2, 3])}); "
                f"max|observed - Sbend| over the other {int(ok.sum())} entries = {np.abs(m - sb)[ok].max():.2g}"
            )
            reproduced.append(bool(nonfinite(m)))

        # Envelope tracking through the zero-gradient bend; the uncoupled start makes sigma_y a drift's.
        sim.lattice.clear()
        sim.init_envelope(
            pref,
            distribution.Waterbag(
                lambdaX=2e-4, lambdaY=2e-4, lambdaT=1e-3, lambdaPx=1e-4, lambdaPy=1e-4, lambdaPt=1e-3
            ),
        )
        s0 = sim.envelope.envelope.to_numpy().copy()
        sim.lattice.append(elements.CFbend(ds=DS, rc=rc0, k=0.0))
        sim.track_envelope()
        s1 = sim.envelope.envelope.to_numpy().copy()
        s1e = e0 @ s0 @ e0.T  # sigma_y^2 = <y^2> + 2 ds <y py> + ds^2 <py^2>
        print(
            f"  track_envelope: sigma_y observed={np.sqrt(s1[2, 2]):.6g} m expected={np.sqrt(s1e[2, 2]):.6g} m; "
            f"sigma_x observed={np.sqrt(s1[0, 0]):.6g} m expected={np.sqrt(s1e[0, 0]):.6g} m"
        )

        # Controls: a gradient raised by 1e-9 m^-2, the smallest subnormal CFbend gradient, and an
        # exactly representable cancellation.
        for label, el, a in (
            ("ExactCFbend k_normal=[0.3, -0.09 + 1e-9]",
             elements.ExactCFbend(ds=DS, k_normal=[H, K1 + 1e-9], k_skew=[0.0, 0.0]),
             generator(H, K1 + 1e-9, beta, bg)),
            ("CFbend rc=1/0.3, k=-0.09 + 1e-9",
             elements.CFbend(ds=DS, rc=1.0 / H, k=K1 + 1e-9),
             generator(H, K1 + 1e-9, beta, bg)),
            ("CFbend rc=3, k=5e-324",
             elements.CFbend(ds=DS, rc=3.0, k=5e-324),
             generator(1.0 / 3.0, 5e-324, beta, bg)),
            ("ExactCFbend k_normal=[0.5, -0.25] (h^2 + k1 = 0 exactly)",
             elements.ExactCFbend(ds=DS, k_normal=[0.5, -0.25], k_skew=[0.0, 0.0]),
             generator(0.5, -0.25, beta, bg)),
        ):
            err = np.abs(tmap(el) - exact_map(a * DS)).max()
            print(f"control {label}: max|observed - exp(A ds)| = {err:.2g}")
            assert err < 1e-6
    finally:
        sim.finalize()

    print("DEFECT REPRODUCED" if any(reproduced) else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |
| Found<br><small class="bb-scope">linear CFbend map</small> | <span class="bb-nowrap">`claude-fable-5-2`</span> | high | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |
| Found<br><small class="bb-scope">zero-gradient CFbend R34</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | high | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |
| Confirmed<br><small class="bb-scope">linear CFbend map</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |
| Confirmed<br><small class="bb-scope">zero-gradient CFbend R34</small> | <span class="bb-nowrap">`claude-fable-5-2`</span> | high | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |

