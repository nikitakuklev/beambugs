---
title: "IO-37: Inactive bend faces export as active in MAD-X and keep horizontal focusing in MAD-NG"
hide:
  - toc
---

# IO-37 — Inactive bend faces export as active in MAD-X and keep horizontal focusing in MAD-NG

| | |
|---|---|
| Code | [Xsuite](../index.md) · Lattices, particles and I/O |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on xtrack release [v0.122.0](https://github.com/xsuite/xtrack/tree/v0.122.0) (`0f32421`) |
| Source | [`bend_to_mad_str`, mad_writer.py:481–490](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/mad_writer.py#L481-L490)<br>[`rbend_to_mad_str`, mad_writer.py:499–501](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/mad_writer.py#L499-L501)<br>[`_for_docstring_edge_bend`, _common.py:151–154](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/beam_elements/_common.py#L151-L154)<br>[`Line.to_madx_sequence` and `Line.to_madng`, line.py:886–927](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/line.py#L886-L927)<br>[TWISS `tmbend`, twiss.f90:3933–3945](https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/7998e738eca575c82a424138517c2a17115f3cdb/src/twiss.f90#L3933-L3945)<br>[TRACK `tttdipole`, trrun.f90:4681–4772](https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/7998e738eca575c82a424138517c2a17115f3cdb/src/trrun.f90#L4681-L4772)<br>[`curex_fringe`, madl_dynmap.mad:2134–2168](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L2134-L2168) |

Exporting a `Bend` or `RBend` with `edge_entry_active=False` or `edge_exit_active=False` omits the activity flags in MAD-X—keeping both planes' edge focusing active in `TWISS`, `TRACK`, and PTC—and writes MAD-NG's `kill_ent_fringe`/`kill_exi_fringe` flags, which remove vertical fringe focusing while retaining horizontal pole-face focusing. Analytic sector-body and linear-edge matrices, native tracking, and handwritten MAD-X kill-flag controls establish the inactive-face map. For a 1.200 m sector `Bend` of bend angle 0.1200 rad with 0.06000/0.04000 rad faces, fringe integrals 0.5000/0.4000, and 0.02000 m half-gaps, disabling both faces should give transfer-matrix focusing entries (R₂₁, R₄₃) = (−0.01197, 0) m⁻¹, whereas MAD-X gives (−0.002005, −0.009620) m⁻¹ and MAD-NG gives (−0.002005, 0) m⁻¹. Active-face bends and zero-face, zero-fringe sector bends are unaffected.

Run `python IO-37.py` with [_madx_io.py](../helpers/_madx_io.py), [_prebuilt.py](../helpers/_prebuilt.py) and [_common.py](../helpers/_common.py) in the same directory.

??? example "Reproducer: IO-37.py"

    [Download IO-37.py](IO-37.py)

    ```python
    """IO-37: Inactive bend faces export as active in MAD-X and keep horizontal focusing in MAD-NG

    Exporting a `Bend` or `RBend` with `edge_entry_active=False` or `edge_exit_active=False` omits the activity flags in MAD-X—keeping both planes' edge focusing active in `TWISS`, `TRACK`, and PTC—and writes MAD-NG's `kill_ent_fringe`/`kill_exi_fringe` flags, which remove vertical fringe focusing while retaining horizontal pole-face focusing. Analytic sector-body and linear-edge matrices, native tracking, and handwritten MAD-X kill-flag controls establish the inactive-face map. For a 1.200 m sector `Bend` of bend angle 0.1200 rad with 0.06000/0.04000 rad faces, fringe integrals 0.5000/0.4000, and 0.02000 m half-gaps, disabling both faces should give transfer-matrix focusing entries (R₂₁, R₄₃) = (−0.01197, 0) m⁻¹, whereas MAD-X gives (−0.002005, −0.009620) m⁻¹ and MAD-NG gives (−0.002005, 0) m⁻¹. Active-face bends and zero-face, zero-fringe sector bends are unaffected.

    Setup: Requires `cpymad` (MAD-X) and `pymadng` (MAD-NG).

    Export unsliced `Bend` (with and without finite fringe integrals) and `RBend` elements across all four entrance/exit activity pairs to MAD-X (`TWISS`, direct `TRACK`, and PTC) and MAD-NG (`Line.to_madng`), comparing the extracted horizontal and vertical focusing matrix entries (R₂₁, R₄₃) against independent analytic sector-body and linear-edge 4×4 matrix products. Controls verify native Xtrack tracking on every configuration, both-faces-active exports in all engines, a zero-face zero-fringe sector bend, handwritten MAD-X `kill_ent_fringe`/`kill_exi_fringe` sequences, and MAD-NG zero-effective-face-angle sequences.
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

    PC = 3e9
    LENGTH = 1.2
    ANGLE = 0.12
    E1_SBEND, E2_SBEND = 0.06, 0.04
    E1_RBEND, E2_RBEND = 0.03, 0.02
    FINT1, FINT2 = 0.5, 0.4
    HGAP = 0.02
    EPS = 1e-7
    TOL = 1e-8
    failures = []


    # Independent linear 4x4 optics: exact sector dipole body (h = angle / L_arc)
    # flanked by thin linear dipole edges on active faces only. Each active face
    # contributes R21 = +h tan(e) horizontally and R43 = -h tan(e - psi) vertically
    # with psi = 2 h g_h F (1 + sin^2 e) / cos e.
    def sector_body(arc_length, angle):
        h = angle / arc_length
        c, s = math.cos(angle), math.sin(angle)
        m = np.eye(4)
        m[0, 0], m[0, 1] = c, s / h
        m[1, 0], m[1, 1] = -h * s, c
        m[2, 3] = arc_length
        return m


    def linear_edge(h, e, fint, hgap, active):
        m = np.eye(4)
        if not active:
            return m
        psi = 2.0 * h * hgap * fint * (1.0 + math.sin(e) ** 2) / math.cos(e)
        m[1, 0] = h * math.tan(e)
        m[3, 2] = -h * math.tan(e - psi)
        return m


    def oracle_r21_r43(arc_length, angle, e1, e2, fint1, fint2, hgap, ent_active, exi_active):
        h = angle / arc_length
        m = (
            linear_edge(h, e2, fint2, hgap, exi_active)
            @ sector_body(arc_length, angle)
            @ linear_edge(h, e1, fint1, hgap, ent_active)
        )
        return float(m[1, 0]), float(m[3, 2])


    def native_r21_r43(line):
        line.build_tracker(_context=CTX)
        p = xt.Particles(
            _context=CTX,
            p0c=PC,
            x=[EPS, -EPS, 0.0, 0.0],
            px=[0.0, 0.0, 0.0, 0.0],
            y=[0.0, 0.0, EPS, -EPS],
            py=[0.0, 0.0, 0.0, 0.0],
        )
        line.track(p)
        r21 = float((p.px[0] - p.px[1]) / (2.0 * EPS))
        r43 = float((p.py[2] - p.py[3]) / (2.0 * EPS))
        return r21, r43


    def madx_twiss_and_track_r21_r43(source, sequence="testseq"):
        with TemporaryDirectory(prefix="io37-madx-") as scratch, Madx(stdout=False, cwd=scratch) as mad:
            mad.input(source)
            mad.beam(particle="proton", pc=PC / 1e9)
            mad.use(sequence=sequence)
            tw = mad.twiss(betx=1, bety=1, rmatrix=True)
            r_tw = (float(tw.re21[-1]), float(tw.re43[-1]))
            mad.input(
                "track, onepass=true, onetable=true, file=false; "
                f"start, x={EPS:.17g}, px=0, y=0, py=0; "
                f"start, x={-EPS:.17g}, px=0, y=0, py=0; "
                f"start, x=0, px=0, y={EPS:.17g}, py=0; "
                f"start, x=0, px=0, y={-EPS:.17g}, py=0; "
                "run, turns=1; endtrack;"
            )
            tab = mad.table.trackone
            s_end = float(mad.sequence[sequence].length)
            rows = [
                (float(tab.px[i]), float(tab.py[i]))
                for i in range(len(tab.s))
                if abs(float(tab.s[i]) - s_end) < 1e-12
            ]
            assert len(rows) == 4, len(rows)
            r_tr = ((rows[0][0] - rows[1][0]) / (2.0 * EPS), (rows[2][1] - rows[3][1]) / (2.0 * EPS))
            return r_tw, r_tr


    def ptc_r21_r43(source):
        # Centered probes through _madx_io.ptc_track (model=2, method=6, nst=20, exact=false).
        sys.stdout.flush()
        _, px_p = ptc_track(source, [EPS, 0.0, 0.0, 0.0], PC / 1e9)
        _, px_m = ptc_track(source, [-EPS, 0.0, 0.0, 0.0], PC / 1e9)
        _, py_p = ptc_track(source, [0.0, 0.0, EPS, 0.0], PC / 1e9)
        _, py_m = ptc_track(source, [0.0, 0.0, -EPS, 0.0], PC / 1e9)
        return (px_p[1] - px_m[1]) / (2.0 * EPS), (py_p[3] - py_m[3]) / (2.0 * EPS)


    def madng_r21_r43(line):
        sys.stdout.flush()
        px_p, _ = madng_track(line, [EPS, 0.0, 0.0, 0.0])
        px_m, _ = madng_track(line, [-EPS, 0.0, 0.0, 0.0])
        py_p, _ = madng_track(line, [0.0, 0.0, EPS, 0.0])
        py_m, _ = madng_track(line, [0.0, 0.0, -EPS, 0.0])
        return (px_p[1] - px_m[1]) / (2.0 * EPS), (py_p[3] - py_m[3]) / (2.0 * EPS)


    def check_pair(label, observed, expected, derivation, *, is_control=False):
        err = max(abs(observed[0] - expected[0]), abs(observed[1] - expected[1]))
        ok = err <= TOL
        if is_control:
            assert ok, (label, observed, expected, err)
        elif not ok:
            failures.append(label)
        print(
            f"{label} (R21,R43): observed=({observed[0]:+.8e},{observed[1]:+.8e}) "
            f"expected=({expected[0]:+.8e},{expected[1]:+.8e}) "
            f"derivation={derivation} tol={TOL:g} {'pass' if ok else 'FAIL'}"
        )


    def run_family(name, make_el, arc_length, e1_eff, e2_eff, fint1, fint2, hgap):
        derivation = "analytic sector body + thin linear dipole edges on active faces only"
        active_source = None
        for ent, exi in ((True, True), (False, False), (False, True), (True, False)):
            is_ctrl = ent and exi
            tag = f"{name} active=({int(ent)},{int(exi)})"
            line = xt.Line(elements={"b": make_el(ent, exi)}, particle_ref=xt.Particles(p0c=PC))
            expected = oracle_r21_r43(arc_length, ANGLE, e1_eff, e2_eff, fint1, fint2, hgap, ent, exi)
            check_pair(f"CONTROL {tag} native", native_r21_r43(line), expected, derivation, is_control=True)

            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                source = line.to_madx_sequence("testseq")
            if is_ctrl:
                active_source = source
            else:
                identical = source == active_source
                print(
                    f"TEXT {tag} MAD-X: byte_identical_to_active={identical} expected=False "
                    f"warnings={len(caught)} "
                    "derivation=inactive face flags must alter exported MAD-X sequence"
                )

            r_tw, r_tr = madx_twiss_and_track_r21_r43(source)
            check_pair(f"{'CONTROL ' if is_ctrl else ''}{tag} MAD-X TWISS", r_tw, expected, derivation, is_control=is_ctrl)
            check_pair(f"{'CONTROL ' if is_ctrl else ''}{tag} MAD-X TRACK", r_tr, expected, derivation, is_control=is_ctrl)

            if (ent, exi) in ((True, True), (False, False)):
                r_ptc = ptc_r21_r43(source)
                check_pair(f"{'CONTROL ' if is_ctrl else ''}{tag} MAD-X PTC", r_ptc, expected, derivation, is_control=is_ctrl)

            r_ng = madng_r21_r43(line)
            check_pair(f"{'CONTROL ' if is_ctrl else ''}{tag} MAD-NG", r_ng, expected, derivation, is_control=is_ctrl)


    def controls():
        # 1. Handwritten MAD-X kill_ent_fringe / kill_exi_fringe controls (SBEND and RBEND).
        sb_expected = oracle_r21_r43(LENGTH, ANGLE, E1_SBEND, E2_SBEND, FINT1, FINT2, HGAP, False, False)
        sb_hw = (
            f"testseq: sequence, l={LENGTH:.17g};\n"
            f"b: sbend, l={LENGTH:.17g}, angle={ANGLE:.17g}, e1={E1_SBEND:.17g}, e2={E2_SBEND:.17g}, "
            f"fint={FINT1:.17g}, fintx={FINT2:.17g}, hgap={HGAP:.17g}, "
            f"kill_ent_fringe=true, kill_exi_fringe=true, at={LENGTH / 2:.17g};\n"
            "endsequence;\n"
        )
        r_tw, r_tr = madx_twiss_and_track_r21_r43(sb_hw)
        check_pair("CONTROL handwritten SBEND kill_ent/exi_fringe MAD-X TWISS", r_tw, sb_expected,
                   "MAD-X kill flags suppress both edge planes", is_control=True)
        check_pair("CONTROL handwritten SBEND kill_ent/exi_fringe MAD-X TRACK", r_tr, sb_expected,
                   "MAD-X kill flags suppress both edge planes", is_control=True)
        check_pair("CONTROL handwritten SBEND kill_ent/exi_fringe MAD-X PTC", ptc_r21_r43(sb_hw), sb_expected,
                   "MAD-X PTC (exact=false) kill flags suppress both edge planes", is_control=True)

        radius = LENGTH / (2.0 * math.sin(ANGLE / 2.0))
        rb_arc = radius * ANGLE
        rb_expected = oracle_r21_r43(
            rb_arc, ANGLE, ANGLE / 2.0 + E1_RBEND, ANGLE / 2.0 + E2_RBEND, FINT1, FINT2, HGAP, False, False
        )
        rb_hw = (
            f"testseq: sequence, l={rb_arc:.17g};\n"
            f"b: rbend, l={LENGTH:.17g}, angle={ANGLE:.17g}, e1={E1_RBEND:.17g}, e2={E2_RBEND:.17g}, "
            f"fint={FINT1:.17g}, fintx={FINT2:.17g}, hgap={HGAP:.17g}, "
            f"kill_ent_fringe=true, kill_exi_fringe=true, at={rb_arc / 2:.17g};\n"
            "endsequence;\n"
        )
        r_tw, r_tr = madx_twiss_and_track_r21_r43(rb_hw)
        check_pair("CONTROL handwritten RBEND kill_ent/exi_fringe MAD-X TWISS", r_tw, rb_expected,
                   "MAD-X kill flags suppress both edge planes", is_control=True)
        check_pair("CONTROL handwritten RBEND kill_ent/exi_fringe MAD-X PTC", ptc_r21_r43(rb_hw), rb_expected,
                   "MAD-X PTC (exact=false) kill flags suppress both edge planes", is_control=True)

        # 2. Zero-face, zero-fringe sector bend control (inactive face is identity).
        zero_el = xt.Bend(
            length=LENGTH, angle=ANGLE, edge_entry_angle=0.0, edge_exit_angle=0.0,
            edge_entry_fint=0.0, edge_exit_fint=0.0, edge_entry_hgap=0.0, edge_exit_hgap=0.0,
            edge_entry_active=False, edge_exit_active=False, model="bend-kick-bend",
        )
        zero_line = xt.Line(elements={"b": zero_el}, particle_ref=xt.Particles(p0c=PC))
        r_tw, _ = madx_twiss_and_track_r21_r43(zero_line.to_madx_sequence("testseq"))
        check_pair("CONTROL zero-face zero-fringe Bend MAD-X TWISS", r_tw, sb_expected,
                   "zero angle and zero fringe give identity edges", is_control=True)
        check_pair("CONTROL zero-face zero-fringe Bend MAD-NG", madng_r21_r43(zero_line), sb_expected,
                   "zero angle and kill flags give identity edges", is_control=True)

        # 3. MAD-NG compensated RBend control (e1=e2=-angle/2 removes pole-face wedge).
        comp_rb = xt.RBend(
            length_straight=LENGTH, angle=ANGLE,
            edge_entry_angle=-ANGLE / 2.0, edge_exit_angle=-ANGLE / 2.0,
            edge_entry_fint=FINT1, edge_exit_fint=FINT2, edge_entry_hgap=HGAP, edge_exit_hgap=HGAP,
            edge_entry_active=False, edge_exit_active=False, model="bend-kick-bend",
        )
        comp_line = xt.Line(elements={"b": comp_rb}, particle_ref=xt.Particles(p0c=PC))
        check_pair("CONTROL compensated RBend e1=e2=-angle/2 MAD-NG", madng_r21_r43(comp_line), rb_expected,
                   "zero effective face angle plus kill flags gives sector body", is_control=True)


    def main():
        identity()
        print(f"PACKAGE cpymad {version('cpymad')}; pymadng {version('pymadng')}")

        run_family(
            "Bend(fint=0.5/0.4,hgap=0.02)",
            lambda ent, exi: xt.Bend(
                length=LENGTH, angle=ANGLE,
                edge_entry_angle=E1_SBEND, edge_exit_angle=E2_SBEND,
                edge_entry_fint=FINT1, edge_exit_fint=FINT2,
                edge_entry_hgap=HGAP, edge_exit_hgap=HGAP,
                edge_entry_active=ent, edge_exit_active=exi,
                model="bend-kick-bend",
            ),
            LENGTH, E1_SBEND, E2_SBEND, FINT1, FINT2, HGAP,
        )

        run_family(
            "Bend(fint=0,hgap=0)",
            lambda ent, exi: xt.Bend(
                length=LENGTH, angle=ANGLE,
                edge_entry_angle=E1_SBEND, edge_exit_angle=E2_SBEND,
                edge_entry_fint=0.0, edge_exit_fint=0.0,
                edge_entry_hgap=0.0, edge_exit_hgap=0.0,
                edge_entry_active=ent, edge_exit_active=exi,
                model="bend-kick-bend",
            ),
            LENGTH, E1_SBEND, E2_SBEND, 0.0, 0.0, 0.0,
        )

        radius = LENGTH / (2.0 * math.sin(ANGLE / 2.0))
        rb_arc = radius * ANGLE
        run_family(
            "RBend(fint=0.5/0.4,hgap=0.02)",
            lambda ent, exi: xt.RBend(
                length_straight=LENGTH, angle=ANGLE,
                edge_entry_angle=E1_RBEND, edge_exit_angle=E2_RBEND,
                edge_entry_fint=FINT1, edge_exit_fint=FINT2,
                edge_entry_hgap=HGAP, edge_exit_hgap=HGAP,
                edge_entry_active=ent, edge_exit_active=exi,
                model="bend-kick-bend",
            ),
            rb_arc, ANGLE / 2.0 + E1_RBEND, ANGLE / 2.0 + E2_RBEND, FINT1, FINT2, HGAP,
        )

        controls()
        kernels()
        print(f"COUNTS observed_failing_inactive_comparisons={len(failures)} expected=0")
        print("DEFECT REPRODUCED" if failures else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-01</span> | xtrack main (`0f32421ef00350fec78b52994b8fd60fd62250fa`), main source worktrees (xsuite 0.72.1 a1ba222c3ad0, xtrack 0.122.0 0f32421ef003, xcoll 0.13.4 06d0ce045209, xfields 0.28.2 005368b944f5, xobjects 0.8.0 9db0fd93a4e9, xpart 0.23.26 f6c2f189658a, xdeps 0.11.2 6f713eaa654f), xdeps Cython extension built in place, serial kernels prebuilt from these sources, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-01</span> | xtrack main (`0f32421ef00350fec78b52994b8fd60fd62250fa`), main source worktrees (xsuite 0.72.1 a1ba222c3ad0, xtrack 0.122.0 0f32421ef003, xcoll 0.13.4 06d0ce045209, xfields 0.28.2 005368b944f5, xobjects 0.8.0 9db0fd93a4e9, xpart 0.23.26 f6c2f189658a, xdeps 0.11.2 6f713eaa654f), xdeps Cython extension built in place, serial kernels prebuilt from these sources, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | xtrack main (`0f32421ef00350fec78b52994b8fd60fd62250fa`), main source worktrees (xsuite 0.72.1 a1ba222c3ad0, xtrack 0.122.0 0f32421ef003, xcoll 0.13.4 06d0ce045209, xfields 0.28.2 005368b944f5, xobjects 0.8.0 9db0fd93a4e9, xpart 0.23.26 f6c2f189658a, xdeps 0.11.2 6f713eaa654f), xdeps Cython extension built in place, serial kernels prebuilt from these sources, CPU, double, serial |

