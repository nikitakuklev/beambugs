---
title: "LAT-33: Deferred reference energy uses DEFAULT_CONTEXT in show, writebl and deval"
hide:
  - toc
---

# LAT-33 — Deferred reference energy uses `DEFAULT_CONTEXT` in `show`, `writebl` and `deval`

| | |
|---|---|
| Code | [SciBmad](../index.md) · Lattice and API |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on Beamlines release [v0.15.2](https://github.com/bmad-sim/Beamlines.jl/tree/v0.15.2) (`0606c71`) |
| Source | [`Beamlines.jl/src/beamline.jl:683-685`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/beamline.jl#L683-L685)<br>[`Beamlines.jl/src/defexpr.jl:108`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/defexpr.jl#L108)<br>[`Beamlines.jl/src/beamline.jl:341-349`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/beamline.jl#L341-L349)<br>[`Beamlines.jl/src/branch.jl:43-51`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/branch.jl#L43-L51)<br>[`Beamlines.jl/src/beamline.jl:633-639`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/beamline.jl#L633-L639)<br>[`Beamlines.jl/src/element.jl:92-94`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/element.jl#L92-L94)<br>[`Beamlines.jl/src/abstractparams.jl:92-117`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/abstractparams.jl#L92-L117)<br>[`Beamlines.jl/src/abstractparams.jl:99`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/abstractparams.jl#L99)<br>[`Beamlines.jl/src/io.jl:11-27`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/io.jl#L11-L27)<br>[`Beamlines.jl/src/io.jl:1-4`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/io.jl#L1-L4)<br>[`Beamlines.jl/src/io.jl:19`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/io.jl#L19)<br>[`Beamlines.jl/src/io.jl:72-77`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/io.jl#L72-L77)<br>[`Beamlines.jl/src/defexpr.jl:100-106`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/defexpr.jl#L100-L106)<br>[`Beamlines.jl/src/virtual.jl:707`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/virtual.jl#L707) |

For a `Beamline` whose reference energy is a deferred expression (`E_ref = DefExpr(c -> c.E)`) with `E = 5.000 GeV` in `bl.context`, `InitialBeamlineParams` property access evaluates `ref` in `DEFAULT_CONTEXT` instead of `bl.context`. While `bl.E_ref`, `ele.E_ref`, `ele.Bn1` (−6.004 T/m) and `BeamTracking.track!` correctly use 5.000 GeV, `show(bl)`, `show(Branch([bl]))`, `show(bl.line[1])` and `show(ibp)` print `E_ref = Inferred` when `E` is absent from `DEFAULT_CONTEXT`, and `ibp.ref`, `ibp.E_ref`, `deval(ibp, bl.context)` and `writebl(io, bl)` raise `Variable E is not defined in DEFAULT_CONTEXT`. When `DEFAULT_CONTEXT.E = 1.000 GeV`, `show` silently prints `E_ref = 1.0e9`, `deval(ibp, bl.context)` returns 1.000 GeV, and `writebl` writes `E_ref=1.0e9`; other parameter groups' `DefExpr`s, such as `Kn1 = DefExpr(c -> c.k)`, evaluate in `bl.context` under `deval` and `writebl`. Tracking physics is unaffected.

Run `julia LAT-33.jl`.

??? example "Reproducer: LAT-33.jl"

    [Download LAT-33.jl](LAT-33.jl)

    ```julia
    # LAT-33: Deferred reference energy uses `DEFAULT_CONTEXT` in `show`, `writebl` and `deval`
    #
    # For a `Beamline` whose reference energy is a deferred expression (`E_ref = DefExpr(c -> c.E)`)
    # with `E = 5.000 GeV` in `bl.context`, `InitialBeamlineParams` property access evaluates `ref` in
    # `DEFAULT_CONTEXT` instead of `bl.context`. While `bl.E_ref`, `ele.E_ref`, `ele.Bn1` (−6.004 T/m)
    # and `BeamTracking.track!` correctly use 5.000 GeV, `show(bl)`, `show(Branch([bl]))`,
    # `show(bl.line[1])` and `show(ibp)` print `E_ref = Inferred` when `E` is absent from
    # `DEFAULT_CONTEXT`, and `ibp.ref`, `ibp.E_ref`, `deval(ibp, bl.context)` and `writebl(io, bl)`
    # raise `Variable E is not defined in DEFAULT_CONTEXT`. When `DEFAULT_CONTEXT.E = 1.000 GeV`, `show`
    # silently prints `E_ref = 1.0e9`, `deval(ibp, bl.context)` returns 1.000 GeV, and `writebl` writes
    # `E_ref=1.0e9`; other parameter groups' `DefExpr`s, such as `Kn1 = DefExpr(c -> c.k)`, evaluate in
    # `bl.context` under `deval` and `writebl`. Tracking physics is unaffected.
    #
    # The script builds a 5.000 GeV electron Beamline with `E_ref = DefExpr(c -> c.E)` in `bl.context`,
    # first with `E` absent from `DEFAULT_CONTEXT` and then with `DEFAULT_CONTEXT.E = 1.0e9`. In both
    # cases it compares `bl.E_ref`, `ele.E_ref`, `ele.Bn1` and `BeamTracking.track!` against a literal
    # 5.000 GeV Beamline, and checks `show` (on `Beamline`, `Branch`, first element and
    # `InitialBeamlineParams`), `ibp.ref`, `ibp.E_ref`, `deval(ibp, bl.context)` and `writebl(io, bl)`,
    # alongside a `Kn1 = DefExpr(c -> c.k)` control on `BMultipoleParams`.
    using Beamlines, BeamTracking, Printf

    function attempt(f)
        try
            return f()
        catch err
            return "ERROR " * string(typeof(err)) * ": " * String(first(split(sprint(showerror, err), '\n')))
        end
    end

    function ref_line(str::AbstractString)
        for l in split(str, '\n')
            occursin("E_ref", l) && return strip(l)
        end
        return "<no E_ref line>"
    end

    function track_one(bl::Beamline)
        b = Bunch([1.0e-3 0.0 0.0 0.0 0.0 0.0]; species=bl.species_ref, p_over_q_ref=bl.p_over_q_ref)
        track!(b, bl)
        return copy(vec(b.coords.v))
    end

    function main()
        println("Beamlines ", pkgversion(Beamlines), ", BeamTracking ", pkgversion(BeamTracking),
                ", Julia ", VERSION)

        sp = Species("electron")
        bl_lit = Beamline([Quadrupole(Kn1=0.36, L=0.5), Drift(L=1.0)]; species_ref=sp, E_ref=5.0e9)
        bn1_ref = bl_lit.line[1].Bn1
        v_ref = track_one(bl_lit)
        @printf("CONTROL literal 5 GeV: E_ref=%.4e, Bn1=%.4f, track! (x=%.4e, px=%.4e)\n",
                bl_lit.E_ref, bn1_ref, v_ref[1], v_ref[2])

        make_bl() = Beamline([Quadrupole(Kn1=0.36, L=0.5), Drift(L=1.0)];
                             species_ref=sp, E_ref=DefExpr(c -> c.E), context=Context(E=5.0e9))

        # Control: another parameter group's DefExpr evaluates in bl.context under deval and writebl
        DEFAULT_CONTEXT.k_ctrl = 0.10
        bl_ctrl = Beamline([Quadrupole(Kn1=DefExpr(c -> c.k_ctrl), L=0.5)];
                           species_ref=sp, E_ref=5.0e9, context=Context(k_ctrl=0.36))
        bm_deval = deval(bl_ctrl.line[1].BMultipoleParams, bl_ctrl.context)
        w_ctrl = sprint(Beamlines.writebl, bl_ctrl)
        ctrl_kn1_ok = (bm_deval.n[1] == 0.36) && occursin("Kn1=0.36,", w_ctrl)
        @printf("CONTROL BMultipoleParams DefExpr (DEFAULT=0.10, bl=0.36): deval Kn1=%.4f, writebl has Kn1=0.36: %s\n",
                bm_deval.n[1], string(occursin("Kn1=0.36,", w_ctrl)))

        results = Dict{String,Any}()
        for (tag, setup) in (("absent", () -> nothing),
                             ("global_1e9", () -> (DEFAULT_CONTEXT.E = 1.0e9)))
            setup()
            bl = make_bl()
            br = Branch([bl])
            ele1 = bl.line[1]
            ele2 = bl.line[2]
            ibp = ele1.InitialBeamlineParams

            e_bl   = bl.E_ref
            e_ele1 = ele1.E_ref
            e_ele2 = ele2.E_ref
            bn1    = ele1.Bn1
            v_trk  = track_one(bl)

            sh_bl   = ref_line(sprint(show, bl))
            sh_br   = ref_line(sprint(show, br))
            sh_ele1 = ref_line(sprint(show, ele1))
            sh_ibp  = ref_line(sprint(show, ibp))
            ibp_ref = attempt(() -> ibp.ref)
            ibp_e   = attempt(() -> ibp.E_ref)
            dv_e    = attempt(() -> deval(ibp, bl.context).E_ref)
            wbl     = attempt(() -> begin
                s = sprint(Beamlines.writebl, bl)
                m = match(r"E_ref=[^,\n]+", s)
                m === nothing ? "<no E_ref token>" : String(m.match)
            end)

            println("--- Case: ", tag, " (bl.context.E = 5.0e9) ---")
            @printf("  bl.E_ref=%.4e, ele1.E_ref=%.4e, ele2.E_ref=%.4e, Bn1=%.4f, track!==literal: %s\n",
                    e_bl, e_ele1, e_ele2, bn1, string(v_trk == v_ref))
            println("  show(bl):               ", sh_bl)
            println("  show(Branch([bl])):     ", sh_br)
            println("  show(bl.line[1]):       ", sh_ele1)
            println("  show(ibp):              ", sh_ibp)
            println("  ibp.ref:                ", ibp_ref)
            println("  ibp.E_ref:              ", ibp_e)
            println("  deval(ibp, bl.context): ", dv_e)
            println("  writebl(io, bl):        ", wbl)

            results[tag] = (; e_bl, e_ele1, e_ele2, bn1, trk_eq=(v_trk == v_ref),
                            sh_bl, sh_br, sh_ele1, sh_ibp, ibp_ref, ibp_e, dv_e, wbl)
        end

        a = results["absent"]
        g = results["global_1e9"]
        controls_ok = ctrl_kn1_ok &&
                      (a.e_bl == 5.0e9 && a.e_ele1 == 5.0e9 && a.e_ele2 == 5.0e9 &&
                       a.bn1 == bn1_ref && a.trk_eq) &&
                      (g.e_bl == 5.0e9 && g.e_ele1 == 5.0e9 && g.e_ele2 == 5.0e9 &&
                       g.bn1 == bn1_ref && g.trk_eq)

        defect_absent = (a.sh_bl == "E_ref = Inferred") &&
                        (a.sh_br == "E_ref = Inferred") &&
                        (a.dv_e isa String && occursin("DEFAULT_CONTEXT", a.dv_e)) &&
                        (a.wbl isa String && occursin("DEFAULT_CONTEXT", a.wbl))

        defect_global = occursin("1.0e9", g.sh_bl) &&
                        occursin("1.0e9", g.sh_br) &&
                        (g.dv_e == 1.0e9) &&
                        (g.wbl isa String && g.wbl == "E_ref=1.0e9")

        println(controls_ok && (defect_absent || defect_global) ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | Beamlines 0.15.2 (`0606c7135cfd4a58848a628d937a4c79eb645deb`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | Beamlines 0.15.2 (`0606c7135cfd4a58848a628d937a4c79eb645deb`) |

