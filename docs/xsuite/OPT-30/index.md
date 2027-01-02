---
title: "OPT-30: TwissTable.reverse() retains the forward dmux/dmuy origin and negates dzeta"
hide:
  - toc
---

# OPT-30 — TwissTable.reverse() retains the forward dmux/dmuy origin and negates dzeta

| | |
|---|---|
| Code | [Xsuite](../index.md) · Optics and matching |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on xtrack release [v0.122.0](https://github.com/xsuite/xtrack/tree/v0.122.0) (`0f32421`) |
| Issue | [[gh:https://github.com/xsuite/xsuite/issues/1053]] |
| Pull request | [[gh:https://github.com/xsuite/xtrack/pull/1028]], fix |
| Source | [`TwissTable.reverse`, twiss_table.py:1012–1029](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/twiss/twiss_table.py#L1012-L1029)<br>[generic column reversal loop, twiss_table.py:1060–1065](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/twiss/twiss_table.py#L1060-L1065)<br>[twiss_table.py:1108–1109](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/twiss/twiss_table.py#L1108-L1109)<br>[twiss_table.py:1140–1147](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/twiss/twiss_table.py#L1140-L1147)<br>[`_get_chromatic_functions`, chromatic_functions.py:57–89](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/twiss/chromatic_functions.py#L57-L89)<br>[`TwissTable.get_twiss_init`, twiss_table.py:413–425](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/twiss/twiss_table.py#L413-L425) |

`TwissTable.reverse()` and `Line.twiss(reverse=True)` reverse the row order of chromatic phase advances `dmux` and `dmuy` without rebasing to the reversed entrance, and negate longitudinal dispersion `dzeta` before rebasing so every nonzero entry has the opposite sign. Central finite differences of reversed `mux`, `muy`, and longitudinal offset ζ − ζ₀ with respect to relative momentum deviation δ establish the expected profiles. In a 96.00 m, 18.00 GeV/c proton ring above transition, reversed `dmux` runs from +7.019 to 0 instead of 0 to +7.019, `dmuy` from +18.76 to 0 instead of 0 to +18.76, and exit `dzeta` is +35.38 m instead of −35.38 m; 6D and open reversed tables share the discrepancy. Forward tables, double reversal, scalar `dqx`/`dqy`, `slip_factor`, `mux`/`muy`, and transverse optics are unaffected.

Run `python OPT-30.py` with [_prebuilt.py](../helpers/_prebuilt.py) and [_common.py](../helpers/_common.py) in the same directory.

??? example "Reproducer: OPT-30.py"

    [Download OPT-30.py](OPT-30.py)

    ```python
    """OPT-30: TwissTable.reverse() retains the forward dmux/dmuy origin and negates dzeta

    `TwissTable.reverse()` and `Line.twiss(reverse=True)` reverse the row order of chromatic phase advances `dmux` and `dmuy` without rebasing to the reversed entrance, and negate longitudinal dispersion `dzeta` before rebasing so every nonzero entry has the opposite sign. Central finite differences of reversed `mux`, `muy`, and longitudinal offset ζ − ζ₀ with respect to relative momentum deviation δ establish the expected profiles. In a 96.00 m, 18.00 GeV/c proton ring above transition, reversed `dmux` runs from +7.019 to 0 instead of 0 to +7.019, `dmuy` from +18.76 to 0 instead of 0 to +18.76, and exit `dzeta` is +35.38 m instead of −35.38 m; 6D and open reversed tables share the discrepancy. Forward tables, double reversal, scalar `dqx`/`dqy`, `slip_factor`, `mux`/`muy`, and transverse optics are unaffected.

    Setup: Run on Linux so the script can list loaded prebuilt libraries through `/proc/self/maps`.

    The script builds an asymmetric 96 m, 18 GeV/c proton ring above transition with bends, quadrupoles, and sextupoles, and computes expected `dmux`, `dmuy`, and `dzeta` from central finite differences of `mux`, `muy`, and `zeta - zeta[0]` at `delta0 = ±1e-6`. It checks `twiss4d(chrom=True, reverse=True)`, `TwissTable.reverse()`, `get_twiss_init().dzeta`, a 6D cavity variant, and an open reversed segment. Forward tables, double reversal, and scalar chromaticity and slip-factor consistency supply controls.
    """

    from _prebuilt import CTX, identity, kernels, np, xt

    C_LIGHT = 299792458.0
    P0C = 18e9  # eV, proton reference momentum
    MASS = xt.PROTON_MASS_EV
    H_FD = 1e-6
    ATOL = 1e-3
    RTOL = 1e-4


    def make_ring(*, with_cavity=False):
        elements = []
        names = []
        n_cells = 8
        bend_angle = 2.0 * np.pi / (2 * n_cells)
        for i in range(n_cells):
            k1_f = 0.24 + (0.025 if i == 2 else 0.0)
            k1_d = -0.22 - (0.02 if i == 5 else 0.0)
            elements.extend([
                xt.Marker(),
                xt.Quadrupole(length=0.5, k1=k1_f),
                xt.Sextupole(length=0.2, k2=1.4),
                xt.Drift(length=0.8),
                xt.Bend(length=3.5, angle=bend_angle, k0=bend_angle / 3.5),
                xt.Drift(length=1.0),
                xt.Quadrupole(length=0.5, k1=k1_d),
                xt.Sextupole(length=0.2, k2=-2.1),
                xt.Drift(length=0.8),
                xt.Bend(length=3.5, angle=bend_angle, k0=bend_angle / 3.5),
                xt.Drift(length=1.0),
            ])
            names.extend([
                f"m{i}", f"qf{i}", f"sf{i}", f"d1_{i}", f"b1_{i}", f"d2_{i}",
                f"qd{i}", f"sd{i}", f"d3_{i}", f"b2_{i}", f"d4_{i}",
            ])
        if with_cavity:
            ref = xt.Particles(_context=CTX, p0c=P0C, mass0=MASS)
            length = sum(float(getattr(el, "length", 0.0)) for el in elements)
            f_rev = float(ref.beta0[0]) * C_LIGHT / length
            # Above transition: stable synchronous phase is pi rad.
            elements.append(xt.Cavity(voltage=2e6, frequency=10.0 * f_rev, phase=np.pi))
            names.append("rf")
        line = xt.Line(elements=elements, element_names=names)
        line.particle_ref = xt.Particles(_context=CTX, p0c=P0C, mass0=MASS)
        line.build_tracker(_context=CTX)
        return line


    def fd_profiles(line, *, reverse, h=H_FD):
        # Differentiate the table's own mux, muy, and (zeta - zeta[0]) with respect
        # to delta using central differences at delta0 = +/-h.
        tw_p = line.twiss4d(delta0=+h, chrom=False, reverse=reverse)
        tw_m = line.twiss4d(delta0=-h, chrom=False, reverse=reverse)
        dd = tw_p.delta - tw_m.delta
        return {
            "dmux": (tw_p.mux - tw_m.mux) / dd,
            "dmuy": (tw_p.muy - tw_m.muy) / dd,
            "dzeta": ((tw_p.zeta - tw_p.zeta[0]) - (tw_m.zeta - tw_m.zeta[0])) / dd,
        }


    def check_profiles(label, tw, expected, *, control=False, derivation="central_delta0_FD"):
        mismatch = False
        for col in ("dmux", "dmuy", "dzeta"):
            obs = np.asarray(tw[col], dtype=float)
            exp = np.asarray(expected[col], dtype=float)
            max_err = float(np.max(np.abs(obs - exp)))
            ok = np.allclose(obs, exp, rtol=RTOL, atol=ATOL)
            if control:
                assert ok, f"{label} {col} control failed: max_err={max_err}"
            else:
                mismatch |= not ok
            print(
                f"{label} {col}: "
                f"start_observed={obs[0]:+.6g} start_expected={exp[0]:+.6g} "
                f"end_observed={obs[-1]:+.6g} end_expected={exp[-1]:+.6g} "
                f"max_err={max_err:.6g} derivation={derivation} match={ok}"
            )
        return mismatch


    def main():
        identity()
        line = make_ring(with_cavity=False)
        tw_fwd = line.twiss4d(chrom=True)
        tw_rev_method = tw_fwd.reverse()
        tw_rev_call = line.twiss4d(chrom=True, reverse=True)
        tw_dbl = tw_rev_method.reverse()

        for col in ("dmux", "dmuy", "dzeta", "mux", "muy", "zeta"):
            np.testing.assert_allclose(tw_rev_method[col], tw_rev_call[col], rtol=0, atol=1e-15)

        # Controls: forward table matches central FD, double reversal recovers forward table,
        # and reversed scalars agree with forward values.
        fwd_fd = fd_profiles(line, reverse=False)
        check_profiles("CONTROL_FORWARD", tw_fwd, fwd_fd, control=True)

        dbl_exp = {"dmux": tw_fwd.dmux, "dmuy": tw_fwd.dmuy, "dzeta": tw_fwd.dzeta}
        check_profiles(
            "CONTROL_DOUBLE_REVERSE",
            tw_dbl,
            dbl_exp,
            control=True,
            derivation="involution_of_reverse",
        )

        np.testing.assert_allclose(tw_rev_call.dqx, tw_fwd.dqx, rtol=0, atol=1e-12)
        np.testing.assert_allclose(tw_rev_call.dqy, tw_fwd.dqy, rtol=0, atol=1e-12)
        np.testing.assert_allclose(tw_rev_call.slip_factor, tw_fwd.slip_factor, rtol=0, atol=1e-12)
        length = float(tw_fwd.s[-1])
        expected_exit_dzeta = -float(tw_rev_call.slip_factor) * length

        # Reversed 4D periodic table against central finite differences of reversed mux/muy/zeta.
        rev_fd = fd_profiles(line, reverse=True)
        # Cross-check FD against the rebased reverse identity (fwd[-1] - fwd[::-1]).
        for col in ("dmux", "dmuy", "dzeta"):
            alg = tw_fwd[col][-1] - tw_fwd[col][::-1]
            np.testing.assert_allclose(rev_fd[col], alg, rtol=RTOL, atol=ATOL)
        np.testing.assert_allclose(rev_fd["dzeta"][-1], expected_exit_dzeta, rtol=RTOL, atol=ATOL)

        defect = check_profiles("REVERSE_4D_CALL", tw_rev_call, rev_fd)
        defect |= check_profiles("REVERSE_4D_METHOD", tw_rev_method, rev_fd)

        # Downstream propagation: get_twiss_init copies dzeta verbatim.
        init_mid = tw_rev_call.get_twiss_init("m4")
        idx_mid = int(np.where(tw_rev_call.name == "m4")[0][0])
        dz_init_obs = float(init_mid.dzeta)
        dz_init_exp = float(rev_fd["dzeta"][idx_mid])
        init_ok = bool(np.isclose(dz_init_obs, dz_init_exp, rtol=RTOL, atol=ATOL))
        defect |= not init_ok
        print(
            f"GET_TWISS_INIT m4 dzeta: observed={dz_init_obs:+.6g} expected={dz_init_exp:+.6g} "
            "derivation=central_delta0_FD match="
            f"{init_ok}"
        )

        # 6D periodic reversed table (algebraic rebased reverse identity from forward table).
        line6 = make_ring(with_cavity=True)
        tw6_fwd = line6.twiss6d(chrom=True)
        tw6_rev = line6.twiss6d(chrom=True, reverse=True)
        rev6_exp = {col: tw6_fwd[col][-1] - tw6_fwd[col][::-1] for col in ("dmux", "dmuy", "dzeta")}
        defect |= check_profiles(
            "REVERSE_6D_CALL",
            tw6_rev,
            rev6_exp,
            derivation="rebased_reverse_of_forward_6D",
        )

        # Open Twiss table reversed with .reverse().
        tw_open_fwd = line.twiss4d(start="m0", end="m4", betx=10.0, bety=8.0, dx=0.5, chrom=True)
        tw_open_rev = tw_open_fwd.reverse()
        open_exp = {
            col: tw_open_fwd[col][-1] - tw_open_fwd[col][::-1]
            for col in ("dmux", "dmuy", "dzeta")
        }
        defect |= check_profiles(
            "REVERSE_OPEN_METHOD",
            tw_open_rev,
            open_exp,
            derivation="rebased_reverse_of_forward_open",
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

