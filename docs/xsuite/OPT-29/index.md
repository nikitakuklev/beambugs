---
title: "OPT-29: Scalar TwissInit scales initial dispersion by √bets"
hide:
  - toc
---

# OPT-29 — Scalar TwissInit scales initial dispersion by √bets

| | |
|---|---|
| Code | [Xsuite](../index.md) · Optics and matching |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on xtrack release [v0.122.0](https://github.com/xsuite/xtrack/tree/v0.122.0) (`0f32421`) |
| Source | [`_6d_w_matrix`, twiss_init.py:558–568](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/twiss/twiss_init.py#L558-L568)<br>[`TwissInit` dispersion properties, twiss_init.py:483–505](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/twiss/twiss_init.py#L483-L505)<br>[`_get_lattice_functions`, lattice_functions_from_W.py:131–139](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/twiss/lattice_functions_from_W.py#L131-L139)<br>[`TwissInit.__init__`, twiss_init.py:67–80](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/twiss/twiss_init.py#L67-L80)<br>[`twiss` docstring, twiss.py:137–146](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/twiss/twiss.py#L137-L146) |

Initializing open Twiss or `TwissInit` with scalar dispersion (`dx`, `dpx`, `dy`, `dpy`) and longitudinal beta function `bets` ≠ 1 scales all four initial dispersions by √`bets`, because the normalizing matrix W stores them unscaled in `W[0:4, 5]` while setting `W[5, 5]` = 1/√`bets`. Central finite-difference tracking in canonical momentum deviation pζ establishes the expected dispersion. For a 9.000 m, 5.000 GeV/c proton line with `dx` = 1.200 m, `dpx` = −0.08000, `dy` = −0.4500 m, `dpy` = 0.03000, and `bets` = 25.00 m, entrance `dx` is 6.000 m instead of 1.200 m and exit `dx` is −2.491 m instead of −0.1951 m (4D and 6D). Unset or unit `bets`, zero initial dispersion, periodic Twiss, `W_matrix` initialization, and transverse betas are unaffected.

Run `python OPT-29.py` with [_prebuilt.py](../helpers/_prebuilt.py) and [_common.py](../helpers/_common.py) in the same directory.

??? example "Reproducer: OPT-29.py"

    [Download OPT-29.py](OPT-29.py)

    ```python
    """OPT-29: Scalar TwissInit scales initial dispersion by √bets

    Initializing open Twiss or `TwissInit` with scalar dispersion (`dx`, `dpx`, `dy`, `dpy`) and longitudinal beta function `bets` ≠ 1 scales all four initial dispersions by √`bets`, because the normalizing matrix W stores them unscaled in `W[0:4, 5]` while setting `W[5, 5]` = 1/√`bets`. Central finite-difference tracking in canonical momentum deviation pζ establishes the expected dispersion. For a 9.000 m, 5.000 GeV/c proton line with `dx` = 1.200 m, `dpx` = −0.08000, `dy` = −0.4500 m, `dpy` = 0.03000, and `bets` = 25.00 m, entrance `dx` is 6.000 m instead of 1.200 m and exit `dx` is −2.491 m instead of −0.1951 m (4D and 6D). Unset or unit `bets`, zero initial dispersion, periodic Twiss, `W_matrix` initialization, and transverse betas are unaffected.

    Setup: Run on Linux so the script can list loaded prebuilt libraries through `/proc/self/maps`.

    The script builds a 9 m, 5 GeV/c proton transfer line with drifts, quadrupoles, and a dipole, and computes the expected exit dispersion from central finite-difference tracking of off-momentum rays (cross-checked against the tracked 6×6 transfer matrix and step halving). It tests open 4D and 6D Twiss and direct `TwissInit` properties across `bets` = 25, 9, and 0.25 m, together with deferred and reverse-default initialization. Controls exercise unset and unit `bets`, zero initial dispersion, and `W_matrix` initialization with `W[0:4, 5]` divided by √`bets`.
    """

    from _prebuilt import CTX, identity, kernels, np, xt

    P0C = 5e9  # eV, proton reference momentum
    MASS = xt.PROTON_MASS_EV
    OPTICS = {"betx": 4.5, "alfx": -0.6, "bety": 6.2, "alfy": 0.35}
    DISP = {"dx": 1.2, "dpx": -0.08, "dy": -0.45, "dpy": 0.03}
    D_IN = np.array([DISP["dx"], DISP["dpx"], DISP["dy"], DISP["dpy"]])
    TOL = 1e-8


    def make_line():
        line = xt.Line(
            elements=[
                xt.Marker(),
                xt.Drift(length=1.2),
                xt.Quadrupole(length=0.5, k1=0.25),
                xt.Drift(length=1.8),
                xt.Bend(length=2.4, angle=0.08, k0=0.08 / 2.4),
                xt.Drift(length=1.5),
                xt.Quadrupole(length=0.5, k1=-0.22),
                xt.Drift(length=1.1),
                xt.Marker(),
            ],
            element_names=["start", "d1", "qf", "d2", "mb", "d3", "qd", "d4", "end"],
        )
        line.particle_ref = xt.Particles(_context=CTX, p0c=P0C, mass0=MASS)
        line.build_tracker(_context=CTX)
        return line


    def track_dispersion_oracle(line, d_in, h=1e-7):
        # Xtrack dispersion is d(x, px, y, py)/d(pzeta). Launch +/-h rays directly
        # without constructing a W matrix or invoking Twiss.
        p = xt.Particles(
            _context=CTX,
            p0c=P0C,
            mass0=MASS,
            x=[d_in[0] * h, -d_in[0] * h],
            px=[d_in[1] * h, -d_in[1] * h],
            y=[d_in[2] * h, -d_in[2] * h],
            py=[d_in[3] * h, -d_in[3] * h],
            zeta=[0.0, 0.0],
            pzeta=[h, -h],
        )
        line.track(p)
        assert np.all(p.state == 1)
        dpz = float(p.pzeta[0] - p.pzeta[1])
        return np.array([
            float(p.x[0] - p.x[1]) / dpz,
            float(p.px[0] - p.px[1]) / dpz,
            float(p.y[0] - p.y[1]) / dpz,
            float(p.py[0] - p.py[1]) / dpz,
        ])


    def track_matrix(line, h=1e-7):
        pts = np.concatenate([np.eye(6) * h, -np.eye(6) * h], axis=1)
        p = xt.Particles(
            _context=CTX,
            p0c=P0C,
            mass0=MASS,
            x=pts[0],
            px=pts[1],
            y=pts[2],
            py=pts[3],
            zeta=pts[4],
            pzeta=pts[5],
        )
        line.track(p)
        assert np.all(p.state == 1)
        out = np.stack([p.x, p.px, p.y, p.py, p.zeta, p.pzeta])
        return (out[:, :6] - out[:, 6:]) / (2 * h)


    def disp_at(tw, idx):
        return np.array([
            float(tw.dx[idx]),
            float(tw.dpx[idx]),
            float(tw.dy[idx]),
            float(tw.dpy[idx]),
        ])


    def fmt(vec):
        return "[" + ", ".join(f"{v:+.6g}" for v in vec) + "]"


    def main():
        identity()
        line = make_line()

        d_end_exp = track_dispersion_oracle(line, D_IN, h=1e-7)
        d_end_half = track_dispersion_oracle(line, D_IN, h=5e-8)
        mat = track_matrix(line, h=1e-7)
        d_end_mat = mat[:4, :4] @ D_IN + mat[:4, 5]
        np.testing.assert_allclose(d_end_exp, d_end_half, rtol=0, atol=TOL)
        np.testing.assert_allclose(d_end_exp, d_end_mat, rtol=0, atol=TOL)
        print(
            f"ORACLE: exit={fmt(d_end_exp)} "
            f"step_half_diff={np.max(np.abs(d_end_exp - d_end_half)):.3e} "
            f"matrix_diff={np.max(np.abs(d_end_exp - d_end_mat)):.3e} "
            "derivation=central_pzeta_FD_tracking_and_6x6_matrix"
        )

        ref_tw = line.twiss(method="4d", chrom=False, **OPTICS, **DISP)
        ref_betx_end = float(ref_tw.betx[-1])
        ref_bety_end = float(ref_tw.bety[-1])

        defect = False
        for bets in (None, 1.0, 25.0, 9.0, 0.25):
            kw = dict(**OPTICS, **DISP)
            if bets is not None:
                kw["bets"] = bets
            is_control = bets in (None, 1.0)
            for method in ("4d", "6d"):
                tw = line.twiss(method=method, chrom=False, **kw)
                d_start = disp_at(tw, 0)
                d_end = disp_at(tw, -1)
                np.testing.assert_allclose(float(tw.betx[-1]), ref_betx_end, rtol=0, atol=1e-11)
                np.testing.assert_allclose(float(tw.bety[-1]), ref_bety_end, rtol=0, atol=1e-11)
                start_ok = np.allclose(d_start, D_IN, rtol=0, atol=TOL)
                end_ok = np.allclose(d_end, d_end_exp, rtol=0, atol=TOL)
                if is_control:
                    assert start_ok and end_ok
                else:
                    defect |= not (start_ok and end_ok)
                print(
                    f"OPEN bets={bets} method={method}: "
                    f"start_observed={fmt(d_start)} start_expected={fmt(D_IN)} "
                    f"exit_observed={fmt(d_end)} exit_expected={fmt(d_end_exp)} "
                    "derivation=central_pzeta_FD_tracking "
                    f"match={start_ok and end_ok}"
                )

        # Direct TwissInit readback and deferred TwissInit propagation.
        init_25 = xt.TwissInit(line=line, element_name="start", bets=25.0, **OPTICS, **DISP)
        d_init = np.array([float(init_25.dx), float(init_25.dpx), float(init_25.dy), float(init_25.dpy)])
        init_ok = np.allclose(d_init, D_IN, rtol=0, atol=TOL)
        defect |= not init_ok
        print(
            f"TWISS_INIT bets=25.0: observed={fmt(d_init)} expected={fmt(D_IN)} "
            "derivation=input_scalar_dispersion "
            f"match={init_ok}"
        )

        tw_def = line.twiss(method="4d", chrom=False, init=xt.TwissInit(bets=25.0, **OPTICS, **DISP))
        d_def_end = disp_at(tw_def, -1)
        def_ok = np.allclose(disp_at(tw_def, 0), D_IN, rtol=0, atol=TOL) and np.allclose(
            d_def_end, d_end_exp, rtol=0, atol=TOL
        )
        defect |= not def_ok
        print(
            f"DEFERRED_INIT bets=25.0: start_observed={fmt(disp_at(tw_def, 0))} "
            f"exit_observed={fmt(d_def_end)} exit_expected={fmt(d_end_exp)} "
            "derivation=central_pzeta_FD_tracking "
            f"match={def_ok}"
        )

        # Control: W_matrix with W[0:4, 5] = D / sqrt(bets) gives W[0:4, 5] / W[5, 5] = D.
        assert init_25.W_matrix is not None
        w_scaled = init_25.W_matrix.copy()
        w_scaled[:4, 5] = D_IN / np.sqrt(25.0)
        p_co = xt.Particles(_context=CTX, p0c=P0C, mass0=MASS)
        tw_w = line.twiss(
            method="4d",
            chrom=False,
            init=xt.TwissInit(particle_on_co=p_co, W_matrix=w_scaled, element_name="start"),
        )
        np.testing.assert_allclose(disp_at(tw_w, 0), D_IN, rtol=0, atol=TOL)
        np.testing.assert_allclose(disp_at(tw_w, -1), d_end_exp, rtol=0, atol=TOL)
        print(
            f"CONTROL W_matrix_scaled bets=25.0: start_observed={fmt(disp_at(tw_w, 0))} "
            f"exit_observed={fmt(disp_at(tw_w, -1))} exit_expected={fmt(d_end_exp)} "
            "derivation=W_col5_scaled_by_1_over_sqrt_bets match=True"
        )

        # Control: zero initial dispersion with bets=25.0 keeps bend-generated dispersion exact.
        d_zero_exp = track_dispersion_oracle(line, np.zeros(4), h=1e-7)
        tw_zero = line.twiss(method="4d", chrom=False, bets=25.0, **OPTICS)
        np.testing.assert_allclose(disp_at(tw_zero, 0), np.zeros(4), rtol=0, atol=TOL)
        np.testing.assert_allclose(disp_at(tw_zero, -1), d_zero_exp, rtol=0, atol=TOL)
        print(
            f"CONTROL zero_dispersion bets=25.0: start_observed={fmt(disp_at(tw_zero, 0))} "
            f"exit_observed={fmt(disp_at(tw_zero, -1))} exit_expected={fmt(d_zero_exp)} "
            "derivation=central_pzeta_FD_tracking match=True"
        )

        # Reverse-default scalar initialization inherits the same scaling.
        line.twiss_default["reverse"] = True
        tw_rev = line.twiss(method="4d", chrom=False, bets=25.0, **OPTICS, **DISP)
        d_rev_start = disp_at(tw_rev, 0)
        rev_ok = np.allclose(d_rev_start, D_IN, rtol=0, atol=TOL)
        defect |= not rev_ok
        print(
            f"REVERSE_DEFAULT bets=25.0: start_observed={fmt(d_rev_start)} "
            f"start_expected={fmt(D_IN)} derivation=input_scalar_dispersion match={rev_ok}"
        )

        kernels()
        print("DEFECT REPRODUCED" if defect else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-01</span> | xtrack main (`0f32421ef00350fec78b52994b8fd60fd62250fa`), main source worktrees (xsuite 0.72.1 a1ba222c3ad0, xtrack 0.122.0 0f32421ef003, xcoll 0.13.4 06d0ce045209, xfields 0.28.2 005368b944f5, xobjects 0.8.0 9db0fd93a4e9, xpart 0.23.26 f6c2f189658a, xdeps 0.11.2 6f713eaa654f), xdeps Cython extension built in place, serial kernels prebuilt from these sources, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-01</span> | xtrack main (`0f32421ef00350fec78b52994b8fd60fd62250fa`), main source worktrees (xsuite 0.72.1 a1ba222c3ad0, xtrack 0.122.0 0f32421ef003, xcoll 0.13.4 06d0ce045209, xfields 0.28.2 005368b944f5, xobjects 0.8.0 9db0fd93a4e9, xpart 0.23.26 f6c2f189658a, xdeps 0.11.2 6f713eaa654f), xdeps Cython extension built in place, serial kernels prebuilt from these sources, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | xtrack main (`0f32421ef00350fec78b52994b8fd60fd62250fa`), main source worktrees (xsuite 0.72.1 a1ba222c3ad0, xtrack 0.122.0 0f32421ef003, xcoll 0.13.4 06d0ce045209, xfields 0.28.2 005368b944f5, xobjects 0.8.0 9db0fd93a4e9, xpart 0.23.26 f6c2f189658a, xdeps 0.11.2 6f713eaa654f), xdeps Cython extension built in place, serial kernels prebuilt from these sources, CPU, double, serial |

