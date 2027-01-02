---
title: "IO-38: Relative multipoles are dropped in MAD-X export and unscaled in MAD-NG export"
hide:
  - toc
---

# IO-38 — Relative multipoles are dropped in MAD-X export and unscaled in MAD-NG export

| | |
|---|---|
| Code | [Xsuite](../index.md) · Lattices, particles and I/O |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on xtrack release [v0.122.0](https://github.com/xsuite/xtrack/tree/v0.122.0) (`0f32421`) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`_knl_ksl_to_mad`, mad_writer.py:110–141](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/mad_writer.py#L110-L141)<br>[`multipole_to_mad_str`, mad_writer.py:331–344](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/mad_writer.py#L331-L344)<br>[`_HasKnlKsl.get_total_knl_ksl`, _common.py:470–489](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/beam_elements/_common.py#L470-L489)<br>[`Bend` docstring, bend.py:54–61](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/beam_elements/bend.py#L54-L61)<br>[`Multipole` docstring, multipole.py:59–75](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/beam_elements/multipole.py#L59-L75)<br>[`Line.to_madx_sequence` and `Line.to_madng`, line.py:886–927](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/line.py#L886-L927)<br>[`get_mult`, madl_etrck.mad:596–606](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L596-L606)<br>[`madl_twiss.mad:308–316`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L308-L316) |

Exporting magnets with relative multipole strengths (`knl_rel`, `ksl_rel`) omits them in MAD-X without warning and writes them unscaled into `dknl`/`dksl` in MAD-NG, where MAD-NG adds them as absolute integrated strengths, rescaling the relative field by the inverse main integrated strength (1/S). Analytic impulses, native tracking, and equivalent absolute-`knl`/`ksl` exports establish the expected kicks. For a proton at (x, y) = (3.000, 2.000) mm crossing a thin `Multipole` with quadrupole strength S = 0.02000 m⁻¹ and `knl_rel[2]` = 5.000 m⁻¹, normalized momenta (pₓ, pᵧ) should be (−6.025×10⁻⁵, +4.060×10⁻⁵), whereas MAD-X (`TWISS`, `TRACK`, PTC) gives (−6.000×10⁻⁵, +4.000×10⁻⁵) and MAD-NG gives (−7.250×10⁻⁵, +7.000×10⁻⁵) (50× scaling). Length-one straight `Multipole` kickers drop relative terms in both dialects; zero relative arrays and MAD-NG exports with S = 1 are unaffected.

Run `python IO-38.py` with [_madx_io.py](../helpers/_madx_io.py), [_prebuilt.py](../helpers/_prebuilt.py) and [_common.py](../helpers/_common.py) in the same directory.

??? example "Reproducer: IO-38.py"

    [Download IO-38.py](IO-38.py)

    ```python
    """IO-38: Relative multipoles are dropped in MAD-X export and unscaled in MAD-NG export

    Exporting magnets with relative multipole strengths (`knl_rel`, `ksl_rel`) omits them in MAD-X without warning and writes them unscaled into `dknl`/`dksl` in MAD-NG, where MAD-NG adds them as absolute integrated strengths, rescaling the relative field by the inverse main integrated strength (1/S). Analytic impulses, native tracking, and equivalent absolute-`knl`/`ksl` exports establish the expected kicks. For a proton at (x, y) = (3.000, 2.000) mm crossing a thin `Multipole` with quadrupole strength S = 0.02000 m⁻¹ and `knl_rel[2]` = 5.000 m⁻¹, normalized momenta (pₓ, pᵧ) should be (−6.025×10⁻⁵, +4.060×10⁻⁵), whereas MAD-X (`TWISS`, `TRACK`, PTC) gives (−6.000×10⁻⁵, +4.000×10⁻⁵) and MAD-NG gives (−7.250×10⁻⁵, +7.000×10⁻⁵) (50× scaling). Length-one straight `Multipole` kickers drop relative terms in both dialects; zero relative arrays and MAD-NG exports with S = 1 are unaffected.

    Setup: Requires `cpymad` (MAD-X) and `pymadng` (MAD-NG).

    Build matched element pairs carrying the same total field—one specified with `knl_rel`/`ksl_rel` and one with equivalent absolute `knl`/`ksl`—across thin `Multipole` (normal and skew main components, plus the length-one kicker branch), thick `Multipole`, `Quadrupole`, `Bend`, `RBend`, `Sextupole`, and `Octupole`. Verify that native Xtrack tracking agrees within each pair (and matches analytic impulses for thin lenses), then compare MAD-X (`TWISS`, `TRACK`, PTC) and MAD-NG (`Line.to_madng`) tracking of both exports. Controls verify the absolute-`knl`/`ksl` exports, zero relative arrays, and a thin `Multipole` with unit main strength in MAD-NG.
    """

    import math
    import sys
    import warnings
    from tempfile import TemporaryDirectory

    from _madx_io import madng_track, ptc_track
    from _prebuilt import CTX, identity, kernels, np, xt

    # Import after the helpers cap numerical threads and forbid compilation.
    # isort: split
    from importlib.metadata import version

    from cpymad.madx import Madx

    PC = 7e9
    INITIAL = np.array([0.003, 0.0, 0.002, 0.0])
    DRIFT = 0.5
    failures = []


    # Exact thin-multipole impulse: F = sum_n (KNL[n] + i KSL[n]) z^n / n!
    # with z = x + i y; dpx = -Re F, dpy = +Im F for positive reference charge.
    def thin_impulse(knl, ksl):
        z = complex(INITIAL[0], INITIAL[2])
        total = 0j
        for n in range(max(len(knl), len(ksl))):
            kn = knl[n] if n < len(knl) else 0.0
            ks = ksl[n] if n < len(ksl) else 0.0
            total += (kn + 1j * ks) * (z ** n) / math.factorial(n)
        return np.array([-total.real, total.imag])


    def make_line(element):
        return xt.Line(
            elements={"d1": xt.Drift(length=DRIFT), "m": element, "d2": xt.Drift(length=DRIFT)},
            particle_ref=xt.Particles(p0c=PC),
        )


    def native_p(line):
        line.build_tracker(_context=CTX)
        p = xt.Particles(
            _context=CTX, p0c=PC, x=INITIAL[0], px=INITIAL[1], y=INITIAL[2], py=INITIAL[3]
        )
        line.track(p)
        return np.array([float(p.px[0]), float(p.py[0])])


    def madx_twiss_track_p(source, *, do_track=True, do_ptc=False, sequence="testseq"):
        x, px, y, py = INITIAL
        with TemporaryDirectory(prefix="io38-madx-") as scratch, Madx(stdout=False, cwd=scratch) as mad:
            mad.input(source)
            mad.beam(particle="proton", pc=PC / 1e9)
            mad.use(sequence=sequence)
            tw = mad.twiss(betx=10, bety=10, x=x, px=px, y=y, py=py)
            out = {"TWISS": np.array([float(tw.px[-1]), float(tw.py[-1])])}
            if do_track:
                mad.input(
                    "track, onepass=true, onetable=true, file=false; "
                    f"start, x={x:.17g}, px={px:.17g}, y={y:.17g}, py={py:.17g}; "
                    "run, turns=1; endtrack;"
                )
                tab = mad.table.trackone
                out["TRACK"] = np.array([float(tab.px[-1]), float(tab.py[-1])])
            if do_ptc:
                mad.input(
                    "ptc_create_universe; "
                    "ptc_create_layout, model=2, method=6, nst=20, exact=false; "
                    f"ptc_start, x={x:.17g}, px={px:.17g}, y={y:.17g}, py={py:.17g}; "
                    "ptc_track, icase=4, onetable=true, dump=false; ptc_track_end; ptc_end;"
                )
                tab = mad.table.trackone
                out["PTC"] = np.array([float(tab.px[-1]), float(tab.py[-1])])
            return out


    def ptc_p(source):
        sys.stdout.flush()
        _, end = ptc_track(source, INITIAL.tolist(), PC / 1e9)
        return np.array([end[1], end[3]])


    def madng_p(line):
        sys.stdout.flush()
        end, _ = madng_track(line, INITIAL.tolist())
        return np.array([end[1], end[3]])


    def record(label, observed, expected, tol, derivation, *, is_control=False):
        err = float(np.max(np.abs(observed - expected)))
        ok = err <= tol
        if is_control:
            assert ok, (label, observed, expected, err)
        elif not ok:
            failures.append(label)
        print(
            f"{label} (px,py): observed=({observed[0]:+.8e},{observed[1]:+.8e}) "
            f"expected=({expected[0]:+.8e},{expected[1]:+.8e}) "
            f"max_err={err:.3e} tol={tol:g} derivation={derivation} {'pass' if ok else 'FAIL'}"
        )


    def check_pair(
        name,
        el_rel,
        el_abs,
        *,
        is_thin=False,
        thin_tot=None,
        do_track=True,
        check_twiss_defect=False,
        is_kicker=False,
        ng_is_control=False,
        tol_ptc=1e-9,
        tol_ng=1e-9,
    ):
        l_rel = make_line(el_rel)
        l_abs = make_line(el_abs)
        nat_rel = native_p(l_rel)
        nat_abs = native_p(l_abs)
        record(
            f"CONTROL {name} native rel vs abs",
            nat_rel,
            nat_abs,
            1e-16,
            "identical total field K_total = K_abs + S * K_rel",
            is_control=True,
        )
        if is_thin and thin_tot is not None:
            ana = thin_impulse(*thin_tot)
            record(
                f"CONTROL {name} native vs analytic",
                nat_rel,
                ana,
                1e-16,
                "analytic impulse -Re/+Im[sum (KNL+iKSL) z^n / n!]",
                is_control=True,
            )

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            src_rel = l_rel.to_madx_sequence("testseq")
            src_abs = l_abs.to_madx_sequence("testseq")
        print(f"EXPORT {name} MAD-X: warnings={len(caught)}")

        mx_abs = mx_rel = None
        if check_twiss_defect:
            mx_abs = madx_twiss_track_p(src_abs, do_track=do_track, do_ptc=is_kicker)
            mx_rel = madx_twiss_track_p(src_rel, do_track=do_track, do_ptc=is_kicker)
            record(
                f"CONTROL {name} abs MAD-X TWISS",
                mx_abs["TWISS"],
                nat_abs,
                1e-13,
                "absolute export matches native",
                is_control=True,
            )
            record(
                f"{name} rel MAD-X TWISS",
                mx_rel["TWISS"],
                mx_abs["TWISS"],
                1e-13,
                "relative export must match equivalent absolute export",
            )
            if do_track:
                record(
                    f"CONTROL {name} abs MAD-X TRACK",
                    mx_abs["TRACK"],
                    nat_abs,
                    1e-11,
                    "absolute export matches native",
                    is_control=True,
                )
                record(
                    f"{name} rel MAD-X TRACK",
                    mx_rel["TRACK"],
                    mx_abs["TRACK"],
                    1e-11,
                    "relative export must match equivalent absolute export",
                )

        if is_kicker:
            assert mx_abs is not None and mx_rel is not None
            p_abs_ptc, p_rel_ptc = mx_abs["PTC"], mx_rel["PTC"]
        else:
            p_abs_ptc = ptc_p(src_abs)
            p_rel_ptc = ptc_p(src_rel)
        record(
            f"CONTROL {name} abs MAD-X PTC",
            p_abs_ptc,
            nat_abs,
            tol_ptc,
            "absolute export matches native",
            is_control=True,
        )
        record(
            f"{name} rel MAD-X PTC",
            p_rel_ptc,
            p_abs_ptc,
            tol_ptc,
            "relative export must match equivalent absolute export",
        )

        p_abs_ng = madng_p(l_abs)
        p_rel_ng = madng_p(l_rel)
        record(
            f"CONTROL {name} abs MAD-NG",
            p_abs_ng,
            nat_abs,
            tol_ng,
            "absolute export matches native",
            is_control=True,
        )
        record(
            f"{'CONTROL ' if ng_is_control else ''}{name} rel MAD-NG",
            p_rel_ng,
            p_abs_ng,
            tol_ng,
            "relative export must match equivalent absolute export",
            is_control=ng_is_control,
        )


    def main():
        identity()
        print(f"PACKAGE cpymad {version('cpymad')}; pymadng {version('pymadng')}")

        # 1. Headline thin Multipole: normal knl_rel[2]=5 with main K1L=0.02 (50x in MAD-NG).
        check_pair(
            "ThinMultipole(K1L=0.02,knl_rel[2]=5)",
            xt.Multipole(knl=[0.0, 0.02], main_order=1, knl_rel=[0.0, 0.0, 5.0]),
            xt.Multipole(knl=[0.0, 0.02, 0.1]),
            is_thin=True,
            thin_tot=([0.0, 0.02, 0.1], [0.0]),
            check_twiss_defect=True,
            tol_ptc=1e-13,
            tol_ng=1e-13,
        )

        # 2. Thin Multipole with skew main component and both knl_rel and ksl_rel.
        check_pair(
            "ThinMultipole(K1SL=0.02,skew,knl_rel[2]=5,ksl_rel[2]=-3)",
            xt.Multipole(
                knl=[0.0, 0.0], ksl=[0.0, 0.02], main_order=1, main_is_skew=True,
                knl_rel=[0.0, 0.0, 5.0], ksl_rel=[0.0, 0.0, -3.0],
            ),
            xt.Multipole(knl=[0.0, 0.0, 0.1], ksl=[0.0, 0.02, -0.06]),
            is_thin=True,
            thin_tot=([0.0, 0.0, 0.1], [0.0, 0.02, -0.06]),
            check_twiss_defect=True,
            tol_ptc=1e-13,
            tol_ng=1e-13,
        )

        # 3. Thin Multipole length-one kicker branch: drops knl_rel/ksl_rel in BOTH dialects.
        check_pair(
            "ThinMultipole-kicker(K0L=1e-4,knl_rel[0]=0.5,ksl_rel[0]=-0.2)",
            xt.Multipole(knl=[1e-4], main_order=0, knl_rel=[0.5], ksl_rel=[-0.2]),
            xt.Multipole(knl=[1.5e-4], ksl=[-2e-5]),
            is_thin=True,
            thin_tot=([1.5e-4], [-2e-5]),
            check_twiss_defect=True,
            is_kicker=True,
            tol_ptc=1e-13,
            tol_ng=1e-13,
        )

        # 4. Thick Multipole (isthick=True).
        check_pair(
            "ThickMultipole(L=0.8,K1L=0.2,knl_rel[2]=0.5)",
            xt.Multipole(
                isthick=True, length=0.8, knl=[0.0, 0.2], main_order=1,
                knl_rel=[0.0, 0.0, 0.5], model="drift-kick-drift-exact",
                integrator="yoshida-6", num_multipole_kicks=20,
            ),
            xt.Multipole(
                isthick=True, length=0.8, knl=[0.0, 0.2, 0.1],
                model="drift-kick-drift-exact", integrator="yoshida-6", num_multipole_kicks=20,
            ),
            tol_ptc=1e-8,
            tol_ng=1e-8,
        )

        # 5. Thick Quadrupole (S = k1*L = 0.4 -> 2.5x in MAD-NG).
        check_pair(
            "Quadrupole(k1=0.4,L=1,knl_rel[2]=0.25,ksl_rel[2]=-0.15)",
            xt.Quadrupole(
                length=1.0, k1=0.4, knl_rel=[0.0, 0.0, 0.25], ksl_rel=[0.0, 0.0, -0.15],
                model="mat-kick-mat", integrator="yoshida-6", num_multipole_kicks=20,
            ),
            xt.Quadrupole(
                length=1.0, k1=0.4, knl=[0.0, 0.0, 0.1], ksl=[0.0, 0.0, -0.06],
                model="mat-kick-mat", integrator="yoshida-6", num_multipole_kicks=20,
            ),
            tol_ptc=1e-8,
            tol_ng=1e-8,
        )

        # 6. Thick Bend (S = angle = 0.05 -> 20x in MAD-NG).
        check_pair(
            "Bend(L=1.2,angle=0.05,knl_rel[1]=0.2,ksl_rel[1]=-0.1)",
            xt.Bend(
                length=1.2, angle=0.05, knl_rel=[0.0, 0.2], ksl_rel=[0.0, -0.1],
                model="bend-kick-bend", integrator="yoshida-6", num_multipole_kicks=20,
            ),
            xt.Bend(
                length=1.2, angle=0.05, knl=[0.0, 0.01], ksl=[0.0, -0.005],
                model="bend-kick-bend", integrator="yoshida-6", num_multipole_kicks=20,
            ),
            tol_ptc=1e-7,
            tol_ng=1e-7,
        )

        # 7. Thick RBend (S = angle = 0.05 -> 20x in MAD-NG).
        check_pair(
            "RBend(L_str=1.2,angle=0.05,knl_rel[1]=0.2,ksl_rel[1]=-0.1)",
            xt.RBend(
                length_straight=1.2, angle=0.05, knl_rel=[0.0, 0.2], ksl_rel=[0.0, -0.1],
                model="bend-kick-bend", integrator="yoshida-6", num_multipole_kicks=20,
            ),
            xt.RBend(
                length_straight=1.2, angle=0.05, knl=[0.0, 0.01], ksl=[0.0, -0.005],
                model="bend-kick-bend", integrator="yoshida-6", num_multipole_kicks=20,
            ),
            tol_ptc=1e-7,
            tol_ng=1e-7,
        )

        # 8. Thick Sextupole (S = k2*L = 2.0 -> 0.5x in MAD-NG).
        check_pair(
            "Sextupole(k2=4,L=0.5,knl_rel[2]=0.2,ksl_rel[2]=-0.1)",
            xt.Sextupole(
                length=0.5, k2=4.0, knl_rel=[0.0, 0.0, 0.2], ksl_rel=[0.0, 0.0, -0.1],
                model="drift-kick-drift-exact", integrator="yoshida-6", num_multipole_kicks=20,
            ),
            xt.Sextupole(
                length=0.5, k2=4.0, knl=[0.0, 0.0, 0.4], ksl=[0.0, 0.0, -0.2],
                model="drift-kick-drift-exact", integrator="yoshida-6", num_multipole_kicks=20,
            ),
            do_track=False,
            tol_ptc=1e-10,
            tol_ng=1e-10,
        )

        # 9. Thick Octupole (S = k3*L = 8.0 -> 0.125x in MAD-NG).
        check_pair(
            "Octupole(k3=20,L=0.4,knl_rel[2]=0.05,ksl_rel[2]=-0.025)",
            xt.Octupole(
                length=0.4, k3=20.0, knl_rel=[0.0, 0.0, 0.05], ksl_rel=[0.0, 0.0, -0.025],
                model="drift-kick-drift-exact", integrator="yoshida-6", num_multipole_kicks=20,
            ),
            xt.Octupole(
                length=0.4, k3=20.0, knl=[0.0, 0.0, 0.4], ksl=[0.0, 0.0, -0.2],
                model="drift-kick-drift-exact", integrator="yoshida-6", num_multipole_kicks=20,
            ),
            do_track=False,
            tol_ptc=1e-10,
            tol_ng=1e-10,
        )

        # 10. Control: S = 1.0 (unscaled MAD-NG happens to agree; MAD-X still drops it).
        check_pair(
            "ThinMultipole-unit-S(K1L=1.0,knl_rel[2]=0.1)",
            xt.Multipole(knl=[0.0, 1.0], main_order=1, knl_rel=[0.0, 0.0, 0.1]),
            xt.Multipole(knl=[0.0, 1.0, 0.1]),
            is_thin=True,
            thin_tot=([0.0, 1.0, 0.1], [0.0]),
            check_twiss_defect=True,
            ng_is_control=True,
            tol_ptc=1e-13,
            tol_ng=1e-13,
        )

        # 11. Control: zero relative arrays match in both dialects.
        zero_line = make_line(xt.Multipole(knl=[0.0, 0.02], main_order=1, knl_rel=[0.0, 0.0, 0.0]))
        zero_nat = native_p(zero_line)
        zero_src = zero_line.to_madx_sequence("testseq")
        record("CONTROL zero-knl_rel MAD-X TWISS", madx_twiss_track_p(zero_src)["TWISS"],
               zero_nat, 1e-13, "zero knl_rel adds nothing", is_control=True)
        record("CONTROL zero-knl_rel MAD-NG", madng_p(zero_line),
               zero_nat, 1e-13, "zero knl_rel adds nothing", is_control=True)

        kernels()
        print(f"COUNTS observed_failing_relative_comparisons={len(failures)} expected=0")
        print("DEFECT REPRODUCED" if failures else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">MAD-X export omission</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-01</span> | xtrack main (`0f32421ef00350fec78b52994b8fd60fd62250fa`), main source worktrees (xsuite 0.72.1 a1ba222c3ad0, xtrack 0.122.0 0f32421ef003, xcoll 0.13.4 06d0ce045209, xfields 0.28.2 005368b944f5, xobjects 0.8.0 9db0fd93a4e9, xpart 0.23.26 f6c2f189658a, xdeps 0.11.2 6f713eaa654f), xdeps Cython extension built in place, serial kernels prebuilt from these sources, CPU, double, serial |
| Found<br><small class="bb-scope">MAD-NG unscaled dknl/dksl export</small> | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-01</span> | xtrack main (`0f32421ef00350fec78b52994b8fd60fd62250fa`), main source worktrees (xsuite 0.72.1 a1ba222c3ad0, xtrack 0.122.0 0f32421ef003, xcoll 0.13.4 06d0ce045209, xfields 0.28.2 005368b944f5, xobjects 0.8.0 9db0fd93a4e9, xpart 0.23.26 f6c2f189658a, xdeps 0.11.2 6f713eaa654f), xdeps Cython extension built in place, serial kernels prebuilt from these sources, CPU, double, serial |
| Confirmed<br><small class="bb-scope">MAD-X export omission</small> | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-01</span> | xtrack main (`0f32421ef00350fec78b52994b8fd60fd62250fa`), main source worktrees (xsuite 0.72.1 a1ba222c3ad0, xtrack 0.122.0 0f32421ef003, xcoll 0.13.4 06d0ce045209, xfields 0.28.2 005368b944f5, xobjects 0.8.0 9db0fd93a4e9, xpart 0.23.26 f6c2f189658a, xdeps 0.11.2 6f713eaa654f), xdeps Cython extension built in place, serial kernels prebuilt from these sources, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | xtrack main (`0f32421ef00350fec78b52994b8fd60fd62250fa`), main source worktrees (xsuite 0.72.1 a1ba222c3ad0, xtrack 0.122.0 0f32421ef003, xcoll 0.13.4 06d0ce045209, xfields 0.28.2 005368b944f5, xobjects 0.8.0 9db0fd93a4e9, xpart 0.23.26 f6c2f189658a, xdeps 0.11.2 6f713eaa654f), xdeps Cython extension built in place, serial kernels prebuilt from these sources, CPU, double, serial |

