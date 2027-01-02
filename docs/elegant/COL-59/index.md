---
title: "COL-59: SCMULT slice interpolation extrapolates beyond the last slice centre, giving tail particles negative charge and focusing kicks"
hide:
  - toc
---

# COL-59 — SCMULT slice interpolation extrapolates beyond the last slice centre, giving tail particles negative charge and focusing kicks

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/insertSCeffects.cc:517–523](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/insertSCeffects.cc#L517-L523)<br>[src/wake.c:582–602](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L582-L602)<br>[src/insertSCeffects.cc:611–634](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/insertSCeffects.cc#L611-L634)<br>[doc/elegant.tex:4771–4772](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L4771-L4772) |

With `slice_duration` and `slice_interpolation=1`, `SCMULT` pads an empty slice before the bunch head and none after the tail, so particles past the last slice centre are linearly extrapolated from the preceding slice with a fraction up to 1.5. When the last slice holds much less charge than the preceding slice, the extrapolated charge turns negative and reverses the repulsive space-charge kick into focusing in linear and nonlinear modes. For a 704-particle matched bunch with 320 core and 64 tail particles 0.4 slice past the last centre, the tail-to-core linear gradient ratio becomes −0.1200, against +0.2000 without interpolation. In a 2000-particle Gaussian bunch with 1 σ slices (σ the rms bunch duration), a tail particle receives a −5.642% focusing kick.

Run `python COL-59.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: COL-59.py"

    [Download COL-59.py](COL-59.py)

    ```python
    """COL-59: SCMULT slice interpolation extrapolates beyond the last slice centre, giving tail particles negative charge and focusing kicks

    With `slice_duration` and `slice_interpolation=1`, `SCMULT` pads an empty slice before the bunch head and none after the tail, so particles past the last slice centre are linearly extrapolated from the preceding slice with a fraction up to 1.5. When the last slice holds much less charge than the preceding slice, the extrapolated charge turns negative and reverses the repulsive space-charge kick into focusing in linear and nonlinear modes. For a 704-particle matched bunch with 320 core and 64 tail particles 0.4 slice past the last centre, the tail-to-core linear gradient ratio becomes −0.1200, against +0.2000 without interpolation. In a 2000-particle Gaussian bunch with 1 σ slices (σ the rms bunch duration), a tail particle receives a −5.642% focusing kick.

    The script tracks a 704-particle matched three-cluster bunch with identical transverse moments in every slice through a 1 m matched quarter-turn ring with linear and nonlinear sliced SCMULT, comparing slice_interpolation = 1 against slice_interpolation = 0, an analytic linear space-charge gradient, an independent complex-error-function nonlinear field, and the time-reversed bunch where the sparse cluster sits at the head. It also tracks a fixed-seed 2000-particle Gaussian bunch with slice_duration equal to the bunch duration and default slice_threshold = 20.
    """

    from __future__ import annotations

    import itertools
    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict
    from scipy.special import wofz

    # SDDS constants.h
    C = 299792458.0
    QE = 1.60217733e-19
    RE = 2.81794092e-15

    P0 = 10.0  # beta * gamma
    GAMMA = math.hypot(1.0, P0)
    BETA = P0 / GAMMA
    CHARGE = 0.8e-9  # C
    LENGTH = 1.0  # m
    SX, SY = 1.5e-3, 0.8e-3  # m, matched rms sizes at beta = 1 m
    DT = 100e-12  # s, slice duration
    RTOL = 1e-10
    NL_RTOL = 1e-6  # single-precision reciprocals in Elegant's complexErf (COL-06)

    # 1 m symplectic quarter turn matched at beta_x = beta_y = 1 m, alpha = 0.
    LATTICE = (
        f"Q: CHARGE,TOTAL={CHARGE!r}\n"
        f"R: EMATRIX,L={LENGTH!r},ORDER=1,R12=1,R21=-1,R34=1,R43=-1,R55=1,R66=1\n"
        "RING: LINE=(Q,R)\n"
    )

    # 16-point 4D matched phase-space replica: exact zero means, unit variances, zero covariances,
    # invariant under the quarter-turn R: (x, xp) -> (xp, -x), (y, yp) -> (yp, -y).
    _UNIT4 = np.array(list(itertools.product([-1.0, 1.0], repeat=4)), dtype=float)
    REPLICA = np.column_stack([SX * _UNIT4[:, 0], SX * _UNIT4[:, 1], SY * _UNIT4[:, 2], SY * _UNIT4[:, 3]])


    def make_cluster_beam(clusters: tuple[tuple[float, int], ...]) -> tuple[dict[str, np.ndarray], np.ndarray]:
        """Build a bunch from (time_s, n_replicas) clusters, interleaved so MPI ranks share every slice."""
        rows_xy = []
        rows_t = []
        labels = []
        for idx, (t_val, reps) in enumerate(clusters):
            for _ in range(reps):
                rows_xy.append(REPLICA)
                rows_t.append(np.full(len(REPLICA), t_val))
                labels.append(np.full(len(REPLICA), idx, dtype=int))
        xy = np.vstack(rows_xy)
        t = np.concatenate(rows_t)
        lbl = np.concatenate(labels)
        n = len(t)
        # Deterministic permutation so both MPI tracking ranks hold particles from every slice.
        perm = np.random.default_rng(20270101).permutation(n)
        ids = np.arange(1, n + 1, dtype=np.int32)
        beam = {
            "x": xy[perm, 0],
            "xp": xy[perm, 1],
            "y": xy[perm, 2],
            "yp": xy[perm, 3],
            "t": t[perm],
            "p": np.full(n, P0),
            "particleID": ids[perm],
        }
        return beam, lbl


    def linear_slice_gradients(q_slice: float) -> tuple[float, float]:
        """Analytic linear sliced SCMULT gradients (dx'/x, dy'/y) in 1/m for uniform slice density.

        In a constant-beta = 1 m segment of length L, each slice of charge q_slice and length
        beta * c * DT gives gradient 2 * (q_slice / e) * r_e * L / [beta^2 * gamma^3 * (beta*c*DT) * sigma_i*(sigma_x+sigma_y)].
        """
        k_per_m = 2.0 * (q_slice / QE) * RE / (BETA * BETA * GAMMA**3)
        density = 1.0 / (BETA * C * DT)
        gx = k_per_m * LENGTH * density / (SX * (SX + SY))
        gy = k_per_m * LENGTH * density / (SY * (SX + SY))
        return gx, gy


    def nonlinear_slice_kicks(q_slice: float, x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Bassetti-Erskine elliptical Gaussian space-charge kicks (dx', dy') for a uniform slice.

        Follows V. Ziemann, SLAC-PUB-5582 for SX > SY with uniform longitudinal density 1/(beta*c*DT)
        and matched beta = 1 m over LENGTH.
        """
        sd = math.sqrt(2.0 * (SX**2 - SY**2))
        ay = np.abs(y)
        w1 = wofz((x + 1j * ay) / sd)
        w2 = wofz((x * (SY / SX) + 1j * ay * (SX / SY)) / sd)
        c3 = np.exp(-0.5 * (x / SX) ** 2 - 0.5 * (y / SY) ** 2)
        w = w1 - c3 * w2
        # Prefactor: 2 * (q_slice/e) * r_e * L / (beta^2 * gamma^3 * beta * c * DT) * sqrt(pi / (2 * (SX^2 - SY^2)))
        pref = (
            2.0
            * (q_slice / QE)
            * RE
            * LENGTH
            / (BETA * BETA * GAMMA**3 * BETA * C * DT)
            * math.sqrt(math.pi / (2.0 * (SX**2 - SY**2)))
        )
        sign_y = np.where(y > 0.0, 1.0, -1.0)
        return pref * w.imag, pref * w.real * sign_y


    def run_scmult(
        mode: str,
        beam: dict[str, np.ndarray],
        *,
        nonlinear: int,
        interpolate: int,
        threshold: int = 1,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Track one turn and return (x_after, y_after, dxp_kick, dyp_kick) sorted by particleID."""
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            f'&insert_sceffects name="R",skip=1,horizontal=1,vertical=1,nonlinear={nonlinear},'
            f"slice_duration={DT!r},slice_threshold={threshold},slice_interpolation={interpolate} &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=RING,p_central={P0!r},default_order=1,"
            "output=out.sdds,load_balancing_on=0 &end\n"
            "&twiss_output matched=1 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        out = particles(run({"lattice.lte": LATTICE, "run.ele": commands}, mode, {"beam.sdds": beam})["out.sdds"])
        order = np.argsort(beam["particleID"], kind="stable")
        if not np.array_equal(out["particleID"], beam["particleID"][order]):
            sys.exit(f"{mode}: particles lost")
        # Without space charge, R maps (x, xp, y, yp) -> (xp, -x, yp, -y); SCMULT changes only slopes.
        x_in = beam["x"][order]
        xp_in = beam["xp"][order]
        y_in = beam["y"][order]
        yp_in = beam["yp"][order]
        return xp_in, yp_in, out["xp"] - (-x_in), out["yp"] - (-y_in)


    def make_gaussian_beam(seed: int = 3, n: int = 2000) -> dict[str, np.ndarray]:
        """Fixed-seed zero-mean matched 2000-particle Gaussian bunch with sigma_t = DT."""
        rng = np.random.default_rng(seed)
        x = rng.normal(0.0, SX, n)
        xp = rng.normal(0.0, SX, n)
        y = rng.normal(0.0, SY, n)
        yp = rng.normal(0.0, SY, n)
        x -= x.mean()
        xp -= xp.mean()
        y -= y.mean()
        yp -= yp.mean()
        return {
            "x": x,
            "xp": xp,
            "y": y,
            "yp": yp,
            "t": rng.normal(0.0, DT, n),
            "p": np.full(n, P0),
            "particleID": np.arange(1, n + 1, dtype=np.int32),
        }


    def slice_x_centroids(t: np.ndarray, x: np.ndarray, threshold: int) -> tuple[np.ndarray, np.ndarray]:
        """Per-particle effective slice x-centroid (without and with linear interpolation) matching Elegant."""
        tmin = float(t.min()) - DT / 2.0
        tmax = float(t.max()) + DT / 2.0
        ns = int((tmax - tmin) / DT + 1.0)
        ib = np.floor((t - tmin) / DT + 0.5).astype(int)
        x_mean = float(x.mean())
        cx = np.full(ns, x_mean)
        for s in range(ns):
            m = ib == s
            if int(m.sum()) >= threshold:
                cx[s] = float(x[m].mean())
        c0 = cx[ib]
        c1 = np.empty_like(c0)
        for i in range(len(t)):
            k = int(ib[i])
            toff = float(t[i]) - (tmin + k * DT)
            if k > 0 and (toff < 0.0 or k == ns - 1):
                k -= 1
                toff += DT
            c1[i] = cx[k] + (cx[k + 1] - cx[k]) / DT * toff
        return c0, c1


    # Forward bunch: 320 particles at t = 0 (ib = 1), 320 at t = 150 ps (ib = 2, centre 150 ps),
    # 64 at t = 290 ps (ib = 3 = nSlices - 1, 0.4 slice past centre 250 ps). Total 704 particles.
    # Reversed bunch (t -> 290 ps - t): 64 at t = 0 (ib = 1, 0.5 slice before centre 50 ps, beside
    # empty slice 0), 320 at 140 ps (ib = 2), 320 at 290 ps (ib = 3, Q[2] = Q[3] = 320).
    FWD_CLUSTERS = ((0.0, 20), (150e-12, 20), (290e-12, 4))
    REV_CLUSTERS = ((0.0, 4), (140e-12, 20), (290e-12, 20))
    N_TOTAL = 704
    Q_CORE = CHARGE * 320 / N_TOTAL
    Q_TAIL = CHARGE * 64 / N_TOTAL
    # Extrapolated charge at alpha = +0.4 past last centre: Q_core + 1.4*(Q_tail - Q_core) = -38.4 q.
    EXTRAP_RATIO = (64 + 0.4 * (64 - 320)) / 320  # -0.12
    EXACT_CORE_GX, EXACT_CORE_GY = linear_slice_gradients(Q_CORE)
    EXACT_TAIL_GX, EXACT_TAIL_GY = linear_slice_gradients(Q_TAIL)

    fwd_beam, fwd_lbl = make_cluster_beam(FWD_CLUSTERS)
    rev_beam, rev_lbl = make_cluster_beam(REV_CLUSTERS)
    gauss_beam = make_gaussian_beam()

    defect = False
    for mode in modes():
        # 1. Linear mode, no interpolation (control)
        x_a, y_a, dxp0, dyp0 = run_scmult(mode, fwd_beam, nonlinear=0, interpolate=0)
        core_gx0 = float(np.mean(dxp0[fwd_lbl == 1] / x_a[fwd_lbl == 1]))
        tail_gx0 = float(np.mean(dxp0[fwd_lbl == 2] / x_a[fwd_lbl == 2]))
        tail_gy0 = float(np.mean(dyp0[fwd_lbl == 2] / y_a[fwd_lbl == 2]))
        ratio0 = tail_gx0 / core_gx0
        print(
            f"{mode} linear slice_interpolation=0 (control): core gx={core_gx0:.6e} 1/m "
            f"(analytic {EXACT_CORE_GX:.6e}), tail/core={ratio0:+.6f} (expected +0.200000 = 64/320)"
        )
        if not (
            math.isclose(core_gx0, EXACT_CORE_GX, rel_tol=RTOL)
            and math.isclose(tail_gx0, EXACT_TAIL_GX, rel_tol=RTOL)
            and math.isclose(tail_gy0, EXACT_TAIL_GY, rel_tol=RTOL)
        ):
            sys.exit(f"{mode} linear control disagrees with analytic sliced gradient")

        # 2. Linear mode, slice_interpolation=1 (defect)
        x_a, y_a, dxp1, dyp1 = run_scmult(mode, fwd_beam, nonlinear=0, interpolate=1)
        core_gx1 = float(np.mean(dxp1[fwd_lbl == 1] / x_a[fwd_lbl == 1]))
        tail_gx1 = float(np.mean(dxp1[fwd_lbl == 2] / x_a[fwd_lbl == 2]))
        tail_gy1 = float(np.mean(dyp1[fwd_lbl == 2] / y_a[fwd_lbl == 2]))
        ratio1_x = tail_gx1 / core_gx1
        ratio1_y = tail_gy1 / float(np.mean(dyp1[fwd_lbl == 1] / y_a[fwd_lbl == 1]))
        print(
            f"{mode} linear slice_interpolation=1 (tail at +0.4 slice): tail gx={tail_gx1:+.6e} 1/m, "
            f"tail/core=({ratio1_x:+.6f}, {ratio1_y:+.6f}) (extrapolation {EXTRAP_RATIO:+.6f}; "
            "expected >= 0, repulsive space charge)"
        )
        if not math.isclose(core_gx1, EXACT_CORE_GX, rel_tol=RTOL):
            sys.exit(f"{mode} linear core gradient changed unexpectedly")
        if tail_gx1 < 0.0 or tail_gy1 < 0.0:
            if not (
                math.isclose(ratio1_x, EXTRAP_RATIO, rel_tol=RTOL)
                and math.isclose(ratio1_y, EXTRAP_RATIO, rel_tol=RTOL)
            ):
                sys.exit(f"{mode} linear negative tail gradient does not match extrapolation formula")
            defect = True

        # 3. Linear mode, time-reversed bunch with slice_interpolation=1 (asymmetry control)
        xr, yr, dxpr, dypr = run_scmult(mode, rev_beam, nonlinear=0, interpolate=1)
        head_gxr = float(np.mean(dxpr[rev_lbl == 0] / xr[rev_lbl == 0]))
        tail_gxr = float(np.mean(dxpr[rev_lbl == 2] / xr[rev_lbl == 2]))
        print(
            f"{mode} linear slice_interpolation=1, time-reversed head cluster (control): "
            f"head/core={head_gxr / EXACT_CORE_GX:+.6f} (expected +0.100000 = 0.5*64/320, defocusing), "
            f"tail/core={tail_gxr / EXACT_CORE_GX:+.6f} (expected +1.000000)"
        )
        if not (
            math.isclose(head_gxr / EXACT_CORE_GX, 0.1, rel_tol=RTOL)
            and math.isclose(tail_gxr / EXACT_CORE_GX, 1.0, rel_tol=RTOL)
        ):
            sys.exit(f"{mode} time-reversed control disagrees with head interpolation")

        # 4. Nonlinear mode, slice_interpolation=0 (control) and 1 (defect)
        xn, yn, nl_dx0, nl_dy0 = run_scmult(mode, fwd_beam, nonlinear=1, interpolate=0)
        ex_tail_x, ex_tail_y = nonlinear_slice_kicks(Q_TAIL, xn[fwd_lbl == 2], yn[fwd_lbl == 2])
        nl_err0 = float(
            max(
                np.max(np.abs(nl_dx0[fwd_lbl == 2] - ex_tail_x)) / np.max(np.abs(ex_tail_x)),
                np.max(np.abs(nl_dy0[fwd_lbl == 2] - ex_tail_y)) / np.max(np.abs(ex_tail_y)),
            )
        )
        print(
            f"{mode} nonlinear slice_interpolation=0 (control): max rel err vs wofz={nl_err0:.3e} "
            f"(tail x-kick sign={np.sign(nl_dx0[fwd_lbl == 2] / xn[fwd_lbl == 2]).mean():+.1f})"
        )
        if nl_err0 > NL_RTOL:
            sys.exit(f"{mode} nonlinear control disagrees with wofz field")

        _, _, nl_dx1, nl_dy1 = run_scmult(mode, fwd_beam, nonlinear=1, interpolate=1)
        nl_ratio_x = float(np.mean(nl_dx1[fwd_lbl == 2] / nl_dx0[fwd_lbl == 2]))
        nl_ratio_y = float(np.mean(nl_dy1[fwd_lbl == 2] / nl_dy0[fwd_lbl == 2]))
        expected_nl_ratio = EXTRAP_RATIO / (64 / 320)  # -0.6
        print(
            f"{mode} nonlinear slice_interpolation=1: tail kick / uninterped=("
            f"{nl_ratio_x:+.6f}, {nl_ratio_y:+.6f}) (extrapolation {expected_nl_ratio:+.6f}; "
            "expected >= 0, repulsive)"
        )
        if nl_ratio_x < 0.0 or nl_ratio_y < 0.0:
            if not (
                math.isclose(nl_ratio_x, expected_nl_ratio, rel_tol=NL_RTOL)
                and math.isclose(nl_ratio_y, expected_nl_ratio, rel_tol=NL_RTOL)
            ):
                sys.exit(f"{mode} nonlinear negative tail kick does not match extrapolation ratio")
            defect = True

        # 5. Realistic 2000-particle Gaussian bunch, 1 sigma slices, default slice_threshold=20
        xg, _, dxg0, _ = run_scmult(mode, gauss_beam, nonlinear=0, interpolate=0, threshold=20)
        _, _, dxg1, _ = run_scmult(mode, gauss_beam, nonlinear=0, interpolate=1, threshold=20)
        c0, c1 = slice_x_centroids(gauss_beam["t"], xg, threshold=20)
        dx0, dx1 = xg - c0, xg - c1
        g0 = dxg0[np.abs(dx0) > 1e-9] / dx0[np.abs(dx0) > 1e-9]
        g1 = dxg1[np.abs(dx1) > 1e-9] / dx1[np.abs(dx1) > 1e-9]
        if np.any(g0 <= 0.0):
            sys.exit(f"{mode} Gaussian control without interpolation has non-positive gradient")
        neg_count = int(np.sum(g1 < 0.0))
        worst_rel = float(np.min(g1) / np.max(g1))
        print(
            f"{mode} Gaussian 2000-particle bunch (1 sigma slices, threshold=20): "
            f"particles with focusing kick (gx < 0)={neg_count}, worst gx/peak={worst_rel:+.4%} "
            "(expected 0 particles with gx < 0)"
        )
        if neg_count > 0:
            defect = True

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

