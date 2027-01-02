---
title: "LAT-32: deepcopy of a Beamline, Branch or Lattice drops BeamlineParams from its elements"
hide:
  - toc
---

# LAT-32 — `deepcopy` of a `Beamline`, `Branch` or `Lattice` drops `BeamlineParams` from its elements

| | |
|---|---|
| Code | [SciBmad](../index.md) · Lattice and API |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on Beamlines release [v0.15.2](https://github.com/bmad-sim/Beamlines.jl/tree/v0.15.2) (`0606c71`) |
| Source | [`Beamlines.jl/src/withvalues.jl:96-105`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/withvalues.jl#L96-L105)<br>[`Beamlines.jl/src/element.jl:359-361`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/element.jl#L359-L361)<br>[`Beamlines.jl/src/element.jl:364-376`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/element.jl#L364-L376)<br>[`Beamlines.jl/src/element.jl:367-369`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/element.jl#L367-L369)<br>[`Beamlines.jl/src/beamline.jl:239`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/beamline.jl#L239)<br>[`Beamlines.jl/src/beamline.jl:278-279`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/beamline.jl#L278-L279)<br>[`Beamlines.jl/src/element.jl:256-260`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/element.jl#L256-L260)<br>[`Beamlines.jl/src/beamline.jl:369`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/beamline.jl#L369)<br>[`Beamlines.jl/src/virtual.jl:61-65`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/virtual.jl#L61-L65)<br>[`Beamlines.jl/src/virtual.jl:526-529`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/virtual.jl#L526-L529)<br>[`BeamTracking.jl/ext/BeamTrackingBeamlinesExt/utils_bl.jl:339`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L339)<br>[`Beamlines.jl/test/runtests.jl:3932-3939`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/test/runtests.jl#L3932-L3939)<br>[`Beamlines.jl/test/runtests.jl:4040`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/test/runtests.jl#L4040) |

Calling `deepcopy` on a `Beamline`, `Branch` or `Lattice` — including inside `withvalues` to retain task-private parameter edits — leaves every copied element without `BeamlineParams`. As a result, `show`, `.s`, `.s_downstream`, `.Bn1` and a harmonic cavity's `.rf_frequency` raise `ErrorException` stating that the element is not in a `Beamline`, and `track!` on an `RFCavity` configured with `harmon` throws `FieldError: type Nothing has no field beamline`. On 1.500 m, 5.000 GeV electron lines, `copy` preserves `BeamlineParams`, gives `s` = 0.5000 m, `s_downstream` = 1.500 m, `Bn1` = −6.004 T/m and `rf_frequency` = 1.999 GHz, and tracks identically to the original. Ordinary elements whose tracking does not read the element's `Beamline` — such as quadrupoles, sector bends and explicit-frequency RF cavities — still track identically on the `deepcopy`.

Run `julia LAT-32.jl`.

??? example "Reproducer: LAT-32.jl"

    [Download LAT-32.jl](LAT-32.jl)

    ```julia
    # LAT-32: `deepcopy` of a `Beamline`, `Branch` or `Lattice` drops `BeamlineParams` from its elements
    #
    # Calling `deepcopy` on a `Beamline`, `Branch` or `Lattice` — including inside `withvalues` to
    # retain task-private parameter edits — leaves every copied element without `BeamlineParams`. As a
    # result, `show`, `.s`, `.s_downstream`, `.Bn1` and a harmonic cavity's `.rf_frequency` raise
    # `ErrorException` stating that the element is not in a `Beamline`, and `track!` on an `RFCavity`
    # configured with `harmon` throws `FieldError: type Nothing has no field beamline`. On 1.500 m,
    # 5.000 GeV electron lines, `copy` preserves `BeamlineParams`, gives `s` = 0.5000 m, `s_downstream`
    # = 1.500 m, `Bn1` = −6.004 T/m and `rf_frequency` = 1.999 GHz, and tracks identically to the
    # original. Ordinary elements whose tracking does not read the element's `Beamline` — such as
    # quadrupoles, sector bends and explicit-frequency RF cavities — still track identically on the
    # `deepcopy`.
    #
    # The script deep-copies a `Beamline`, a `Branch`, a `Lattice`, a `Beamline` inside `withvalues`,
    # and a `Beamline` containing an `RFCavity` with `harmon = 10`, checking `BeamlineParams`, `show`,
    # `.s`, `.s_downstream`, `.Bn1`, `.rf_frequency` and `BeamTracking.track!`. It compares against
    # `copy` controls and confirms that ordinary elements without `harmon` (`Quadrupole`, `SBend`,
    # explicit-frequency `RFCavity`) still track identically after `deepcopy`.
    using Beamlines, BeamTracking, Printf

    function attempt(f)
        try
            return f()
        catch err
            return "ERROR " * string(typeof(err)) * ": " * String(first(split(sprint(showerror, err), '\n')))
        end
    end

    function track_one(bl::Beamline)
        b = Bunch([1.0e-3 0.0 0.0 0.0 1.0e-4 0.0]; species=bl.species_ref, p_over_q_ref=bl.p_over_q_ref)
        track!(b, bl)
        return copy(vec(b.coords.v))
    end

    function main()
        println("Beamlines ", pkgversion(Beamlines), ", BeamTracking ", pkgversion(BeamTracking),
                ", Julia ", VERSION)

        bl = Beamline([Quadrupole(Kn1=0.36, L=0.5), Drift(L=1.0)];
                      species_ref=Species("electron"), E_ref=5.0e9)
        br = Branch([bl])
        lat = Lattice([Branch([bl])])

        d_bl  = deepcopy(bl)
        d_br  = deepcopy(br).beamlines[1]
        d_lat = deepcopy(lat).branches[1].beamlines[1]
        d_wv  = withvalues(bl.line[1] => (; Kn1=0.40)) do
            deepcopy(bl)
        end
        c_bl  = copy(bl)

        bp_flags(b) = [e.BeamlineParams !== nothing for e in b.line]
        println("BeamlineParams present per element:")
        println("  original bl:         ", bp_flags(bl))
        println("  deepcopy(bl):        ", bp_flags(d_bl))
        println("  deepcopy(br):        ", bp_flags(d_br))
        println("  deepcopy(lat):       ", bp_flags(d_lat))
        println("  deepcopy in wv:      ", bp_flags(d_wv),
                "  (private Kn1 kept: ", d_wv.line[1].Kn1, ", original Kn1: ", bl.line[1].Kn1, ")")
        println("  CONTROL copy(bl):    ", bp_flags(c_bl))

        println("Property access and show on original vs deepcopy(bl) vs copy(bl):")
        @printf("  E_ref:        orig=%.4e  deepcopy=%.4e  copy=%.4e\n", bl.E_ref, d_bl.E_ref, c_bl.E_ref)
        @printf("  Kn1:          orig=%.4f  deepcopy=%.4f  copy=%.4f\n",
                bl.line[1].Kn1, d_bl.line[1].Kn1, c_bl.line[1].Kn1)

        s_orig  = attempt(() -> bl.line[2].s)
        s_dc    = attempt(() -> d_bl.line[2].s)
        s_br    = attempt(() -> d_br.line[2].s)
        s_lat   = attempt(() -> d_lat.line[2].s)
        s_wv    = attempt(() -> d_wv.line[2].s)
        s_cp    = attempt(() -> c_bl.line[2].s)
        sd_orig = attempt(() -> bl.line[2].s_downstream)
        sd_dc   = attempt(() -> d_bl.line[2].s_downstream)
        bn_orig = attempt(() -> bl.line[1].Bn1)
        bn_dc   = attempt(() -> d_bl.line[1].Bn1)
        bn_cp   = attempt(() -> c_bl.line[1].Bn1)
        sh_orig = attempt(() -> (sprint(show, bl); "ok"))
        sh_dc   = attempt(() -> (sprint(show, d_bl); "ok"))
        sh_cp   = attempt(() -> (sprint(show, c_bl); "ok"))

        println("  line[2].s:            orig=", s_orig, "  deepcopy=", s_dc)
        println("  deepcopy(br).s:       ", s_br)
        println("  deepcopy(lat).s:      ", s_lat)
        println("  deepcopy(wv).s:       ", s_wv)
        println("  CONTROL copy(bl).s:   ", s_cp)
        println("  line[2].s_downstream: orig=", sd_orig, "  deepcopy=", sd_dc)
        println("  line[1].Bn1:          orig=", @sprintf("%.4f", bn_orig), "  deepcopy=", bn_dc)
        println("  CONTROL copy(bl).Bn1: ", @sprintf("%.4f", bn_cp))
        println("  show(bl):             orig=", sh_orig, "  deepcopy=", sh_dc)
        println("  CONTROL show(copy):   ", sh_cp)

        # Harmonic RF cavity: rf_frequency getter and BeamTracking.track! fail on deepcopy
        bl_rf = Beamline([RFCavity(L=0.5, voltage=1.0e6, harmon=10), Drift(L=1.0)];
                         species_ref=Species("electron"), E_ref=5.0e9)
        d_rf = deepcopy(bl_rf)
        c_rf = copy(bl_rf)

        f_orig = attempt(() -> bl_rf.line[1].rf_frequency)
        f_dc   = attempt(() -> d_rf.line[1].rf_frequency)
        f_cp   = attempt(() -> c_rf.line[1].rf_frequency)
        tr_rf_orig = attempt(() -> track_one(bl_rf))
        tr_rf_dc   = attempt(() -> track_one(d_rf))
        tr_rf_cp   = attempt(() -> track_one(c_rf))

        println("Harmonic RFCavity (harmon=10, L_total=1.5 m):")
        @printf("  rf_frequency: orig=%.4e Hz  copy=%.4e Hz\n", f_orig, f_cp)
        println("  rf_frequency deepcopy: ", f_dc)
        @printf("  track! orig:  z=%.4e, pz=%.4e\n", tr_rf_orig[5], tr_rf_orig[6])
        println("  track! deepcopy:       ", tr_rf_dc)
        println("  CONTROL track! copy == orig: ", tr_rf_cp == tr_rf_orig)

        # Scope controls: ordinary elements not reading beamlineparams.beamline still track identically
        bl_sb = Beamline([SBend(L=0.5, angle=0.01), Drift(L=1.0)];
                         species_ref=Species("electron"), E_ref=5.0e9)
        bl_rf_freq = Beamline([RFCavity(L=0.5, voltage=1.0e6, rf_frequency=5.0e8), Drift(L=1.0)];
                              species_ref=Species("electron"), E_ref=5.0e9)
        tr_qd_orig = track_one(bl)
        tr_qd_dc   = track_one(d_bl)
        tr_sb_orig = track_one(bl_sb)
        tr_sb_dc   = track_one(deepcopy(bl_sb))
        tr_fr_orig = track_one(bl_rf_freq)
        tr_fr_dc   = track_one(deepcopy(bl_rf_freq))
        println("Ordinary-element track! controls on deepcopy (no harmon):")
        @printf("  Quadrupole+Drift: (x=%.4e, px=%.4e), deepcopy == orig: %s\n",
                tr_qd_orig[1], tr_qd_orig[2], string(tr_qd_dc == tr_qd_orig))
        @printf("  SBend+Drift:      (x=%.4e, px=%.4e), deepcopy == orig: %s\n",
                tr_sb_orig[1], tr_sb_orig[2], string(tr_sb_dc == tr_sb_orig))
        @printf("  RFCavity(rf_freq):(z=%.4e, pz=%.4e), deepcopy == orig: %s\n",
                tr_fr_orig[5], tr_fr_orig[6], string(tr_fr_dc == tr_fr_orig))

        controls_ok = (bp_flags(bl) == [true, true]) && (bp_flags(c_bl) == [true, true]) &&
                      (s_orig == 0.5 && s_cp == 0.5 && sd_orig == 1.5) &&
                      (bn_cp == bn_orig && sh_orig == "ok" && sh_cp == "ok") &&
                      (f_cp == f_orig && tr_rf_cp == tr_rf_orig) &&
                      (d_wv.line[1].Kn1 == 0.40 && bl.line[1].Kn1 == 0.36) &&
                      (tr_qd_dc == tr_qd_orig && tr_sb_dc == tr_sb_orig && tr_fr_dc == tr_fr_orig)

        any_defect = any(b -> bp_flags(b) != [true, true], (d_bl, d_br, d_lat, d_wv)) ||
                     (s_dc != 0.5) || (s_br != 0.5) || (s_lat != 0.5) || (s_wv != 0.5) ||
                     (sd_dc != 1.5) || (bn_dc != bn_orig) || (sh_dc != "ok") ||
                     (f_dc != f_orig) || (tr_rf_dc != tr_rf_orig)

        println(controls_ok && any_defect ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | Beamlines 0.15.2 (`0606c7135cfd4a58848a628d937a4c79eb645deb`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | Beamlines 0.15.2 (`0606c7135cfd4a58848a628d937a4c79eb645deb`) |

