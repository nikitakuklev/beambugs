---
title: "LAT-31: Typed dynamic-TPS DefExpr converts parameter-group numbers with the current Descriptor"
hide:
  - toc
---

# LAT-31 — Typed dynamic-TPS `DefExpr` converts parameter-group numbers with the current `Descriptor`

| | |
|---|---|
| Code | [SciBmad](../index.md) · Lattice and API |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on Beamlines release [v0.15.2](https://github.com/bmad-sim/Beamlines.jl/tree/v0.15.2) (`0606c71`) |
| Source | [`Beamlines.jl/src/defexpr.jl:145`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/defexpr.jl#L145)<br>[`Beamlines.jl/src/defexpr.jl:81`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/defexpr.jl#L81)<br>[`Beamlines.jl/src/defexpr.jl:88-97`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/defexpr.jl#L88-L97)<br>[`Beamlines.jl/src/abstractparams.jl:6-30`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/abstractparams.jl#L6-L30)<br>[`Beamlines.jl/src/abstractparams.jl:12-13`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/abstractparams.jl#L12-L13)<br>[`Beamlines.jl/src/bmultipole.jl:203-216`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/bmultipole.jl#L203-L216)<br>[`Beamlines.jl/src/bend.jl:1-17`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/bend.jl#L1-L17)<br>[`Beamlines.jl/src/abstractparams.jl:3-5`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/abstractparams.jl#L3-L5) |

Storing a deferred expression (`DefExpr`) inferred to return a dynamic truncated power series (TPS), such as `DefExpr(() -> k)` for a local knob `k` with GTPSA `Descriptor` `d1`, promotes plain numbers in the same parameter group to `DefExpr`s that convert using the `Descriptor` current at evaluation rather than `d1`. Even setting `Kn1` alone on a quadrupole promotes its implicit zero `Ks1` and `tilt1`, so switching to another current `Descriptor` `d2` makes `deval` and `track!` fail with a TPSA-definition mismatch across `BMultipoleParams`, `BendParams`, `EMultipoleParams`, `AlignmentParams`, `RFParams` and `PatchParams`, while reading `Kn2` or `e1` returns a `d2` TPS. Direct TPS storage, `DefExpr(c -> c.k)`, `DefExpr{Any}(() -> k)` and evaluation with `d1` current all track identically to x = 1.950 mm, pₓ = 1.777 × 10⁻³ and ∂pₓ/∂k = −7.345 × 10⁻⁴ m².

Run `julia LAT-31.jl`.

??? example "Reproducer: LAT-31.jl"

    [Download LAT-31.jl](LAT-31.jl)

    ```julia
    # LAT-31: Typed dynamic-TPS `DefExpr` converts parameter-group numbers with the current `Descriptor`
    #
    # Storing a deferred expression (`DefExpr`) inferred to return a dynamic truncated power series
    # (TPS), such as `DefExpr(() -> k)` for a local knob `k` with GTPSA `Descriptor` `d1`, promotes
    # plain numbers in the same parameter group to `DefExpr`s that convert using the `Descriptor`
    # current at evaluation rather than `d1`. Even setting `Kn1` alone on a quadrupole promotes its
    # implicit zero `Ks1` and `tilt1`, so switching to another current `Descriptor` `d2` makes `deval`
    # and `track!` fail with a TPSA-definition mismatch across `BMultipoleParams`, `BendParams`,
    # `EMultipoleParams`, `AlignmentParams`, `RFParams` and `PatchParams`, while reading `Kn2` or `e1`
    # returns a `d2` TPS. Direct TPS storage, `DefExpr(c -> c.k)`, `DefExpr{Any}(() -> k)` and
    # evaluation with `d1` current all track identically to x = 1.950 mm, pₓ = 1.777 × 10⁻³ and
    # ∂pₓ/∂k = −7.345 × 10⁻⁴ m².
    #
    # The script builds elements whose parameters use an inferred `DefExpr{TPS64{GTPSA.Dynamic}}` knob
    # attached to `d1 = Descriptor(7, 2)` — a quadrupole with `Kn1` alone, a quadrupole with `Kn1` and
    # `Kn2 = 0.1`, an `SBend` with `g_ref` and `e1 = 0.01`, and elements covering `EMultipoleParams`,
    # `AlignmentParams`, `RFParams` and `PatchParams`. It evaluates and tracks them with `d1` current
    # and again after switching the current `Descriptor` to `d2 = Descriptor(2, 1)`, comparing against
    # direct TPS, `DefExpr(c -> c.k)` and `DefExpr{Any}(() -> k)` controls.
    using Beamlines, BeamTracking, GTPSA, TPSAInterface, Printf
    const TI = TPSAInterface

    function attempt(f)
        try
            return f()
        catch err
            return "ERROR: " * String(first(split(sprint(showerror, err), '\n')))
        end
    end

    function track_tps(bl::Beamline, d::Descriptor)
        v0 = [1.0e-3, 2.0e-3, 0.0, 0.0, 0.0, 0.0]
        vt = reshape(v0 .+ vars(d)[1:6], 1, 6)
        b = Bunch(vt; species=bl.species_ref, p_over_q_ref=bl.p_over_q_ref)
        track!(b, bl)
        x = b.coords.v[1, 1]
        px = b.coords.v[1, 2]
        return (scalar(x), scalar(px), px[[0, 0, 0, 0, 0, 0, 1]])
    end

    fmt_res(r) = r isa String ? r : @sprintf("(x=%.6e, px=%.6e, dpx/dk=%.6e)", r[1], r[2], r[3])
    not_other_desc(v, d1) = !(TI.is_tps(v) isa TI.IsTPS) || (TI.getinit(v) == d1)

    function main()
        println("Beamlines ", pkgversion(Beamlines), ", BeamTracking ", pkgversion(BeamTracking),
                ", GTPSA ", pkgversion(GTPSA), ", TPSAInterface ", pkgversion(TPSAInterface),
                ", Julia ", VERSION)

        d1 = Descriptor(7, 2)
        k = 0.3 + vars(d1)[7]                  # local dynamic TPS knob attached to d1
        dk = DefExpr(() -> k)                  # inferred DefExpr{TPS64{GTPSA.Dynamic}}
        dk_any = DefExpr{Any}(() -> k)         # explicit DefExpr{Any}
        dk_ctx = DefExpr(c -> c.k)             # untyped Context lookup -> DefExpr{Any}
        println("types: DefExpr(()->k) = ", typeof(dk),
                ", DefExpr(c->c.k) = ", typeof(dk_ctx),
                ", DefExpr{Any}(()->k) = ", typeof(dk_any))

        mk_bl(ele; ctx=Context()) = Beamline([ele]; species_ref=Species("electron"), E_ref=5.0e9, context=ctx)

        # Defect cases built with d1 current
        q_only  = Quadrupole(L=0.5, Kn1=dk)                        # Kn1 alone (implicit zero Ks1, tilt1)
        bl_only = mk_bl(q_only)
        q_pair  = Quadrupole(L=0.5, Kn1=dk, Kn2=0.1)               # Kn1 + explicit second multipole Kn2
        bl_pair = mk_bl(q_pair)
        sb      = SBend(L=0.5, g_ref=DefExpr(() -> k / 100), e1=0.01)

        # Other parameter groups affected by the same promotion
        q_em = LatElement(L=0.5, En1=dk)
        q_al = Quadrupole(L=0.5, x_offset=dk)
        q_rf = RFCavity(L=0.5, voltage=dk, rf_frequency=5.0e8)
        q_pa = Patch(dx=dk)

        # Controls
        bl_direct   = mk_bl(Quadrupole(L=0.5, Kn1=k, Kn2=0.1))                       # direct TPS (#213)
        bl_ctx      = mk_bl(Quadrupole(L=0.5, Kn1=dk_ctx, Kn2=0.1); ctx=Context(k=k))# DefExpr{Any} via Context (#215)
        bl_any_pair = mk_bl(Quadrupole(L=0.5, Kn1=dk_any, Kn2=0.1))                  # explicit DefExpr{Any}
        bl_any_only = mk_bl(Quadrupole(L=0.5, Kn1=dk_any))                           # explicit DefExpr{Any}, Kn1 alone

        # Evaluate and track with d1 current (baseline: every case works)
        t_only_d1   = attempt(() -> track_tps(bl_only, d1))
        t_pair_d1   = attempt(() -> track_tps(bl_pair, d1))
        t_direct_d1 = attempt(() -> track_tps(bl_direct, d1))
        t_ctx_d1    = attempt(() -> track_tps(bl_ctx, d1))
        t_any_d1    = attempt(() -> track_tps(bl_any_pair, d1))
        kn2_ok_d1   = not_other_desc(q_pair.Kn2, d1)
        e1_ok_d1    = not_other_desc(sb.e1, d1)
        println("--- with d1 current ---")
        println("  Kn1=DefExpr(()->k) alone:         ", fmt_res(t_only_d1))
        println("  Kn1=DefExpr(()->k), Kn2=0.1:      ", fmt_res(t_pair_d1),
                "  Kn2_ok=", kn2_ok_d1)
        println("  SBend g_ref=DefExpr, e1=0.01:     e1_ok=", e1_ok_d1)
        println("  CONTROL direct TPS:               ", fmt_res(t_direct_d1))
        println("  CONTROL DefExpr(c->c.k):          ", fmt_res(t_ctx_d1))
        println("  CONTROL DefExpr{Any}(()->k):      ", fmt_res(t_any_d1))

        # Switch the current GTPSA Descriptor to d2
        d2 = Descriptor(2, 1)
        @assert d2 != d1

        t_only_d2   = attempt(() -> track_tps(bl_only, d1))
        t_pair_d2   = attempt(() -> track_tps(bl_pair, d1))
        deval_only  = attempt(() -> deval(q_only.BMultipoleParams))
        deval_pair  = attempt(() -> deval(q_pair.BMultipoleParams))
        deval_sb    = attempt(() -> deval(sb.BendParams))
        deval_em    = attempt(() -> deval(q_em.EMultipoleParams))
        deval_al    = attempt(() -> deval(q_al.AlignmentParams))
        deval_rf    = attempt(() -> deval(q_rf.RFParams))
        deval_pa    = attempt(() -> deval(q_pa.PatchParams))
        kn2_val_d2  = q_pair.Kn2
        e1_val_d2   = sb.e1
        kn2_is_d2   = (TI.is_tps(kn2_val_d2) isa TI.IsTPS) && (TI.getinit(kn2_val_d2) == d2)
        e1_is_d2    = (TI.is_tps(e1_val_d2) isa TI.IsTPS) && (TI.getinit(e1_val_d2) == d2)

        t_direct_d2   = attempt(() -> track_tps(bl_direct, d1))
        t_ctx_d2      = attempt(() -> track_tps(bl_ctx, d1))
        t_any_pair_d2 = attempt(() -> track_tps(bl_any_pair, d1))
        t_any_only_d2 = attempt(() -> track_tps(bl_any_only, d1))

        println("--- with d2 = Descriptor(2, 1) current ---")
        println("  Kn1=DefExpr(()->k) alone track!:  ", fmt_res(t_only_d2))
        println("  Kn1=DefExpr(()->k), Kn2=0.1:      ", fmt_res(t_pair_d2))
        println("  q_pair.Kn2 descriptor == d2:      ", kn2_is_d2, " (expected d1 or Float64)")
        println("  sb.e1 descriptor == d2:           ", e1_is_d2, " (expected d1 or Float64)")
        println("  deval(BMultipoleParams) alone:    ", deval_only)
        println("  deval(BMultipoleParams) pair:     ", deval_pair)
        println("  deval(BendParams):                ", deval_sb)
        println("  deval(EMultipoleParams):          ", deval_em)
        println("  deval(AlignmentParams):           ", deval_al)
        println("  deval(RFParams):                  ", deval_rf)
        println("  deval(PatchParams):               ", deval_pa)
        println("  CONTROL direct TPS track!:        ", fmt_res(t_direct_d2))
        println("  CONTROL DefExpr(c->c.k) track!:   ", fmt_res(t_ctx_d2))
        println("  CONTROL DefExpr{Any} pair track!: ", fmt_res(t_any_pair_d2))
        println("  CONTROL DefExpr{Any} only track!: ", fmt_res(t_any_only_d2))

        controls_ok = !(t_only_d1 isa String) && !(t_pair_d1 isa String) &&
                      kn2_ok_d1 && e1_ok_d1 &&
                      (t_pair_d1 == t_direct_d1 == t_ctx_d1 == t_any_d1) &&
                      (t_direct_d2 == t_pair_d1) && (t_ctx_d2 == t_pair_d1) &&
                      (t_any_pair_d2 == t_pair_d1) && (t_any_only_d2 == t_only_d1)

        any_defect = (t_only_d2 != t_only_d1) || (t_pair_d2 != t_pair_d1) ||
                     !not_other_desc(kn2_val_d2, d1) || !not_other_desc(e1_val_d2, d1) ||
                     any(r -> r isa String, (deval_only, deval_pair, deval_sb, deval_em,
                                             deval_al, deval_rf, deval_pa))

        println(controls_ok && any_defect ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | Beamlines 0.15.2 (`0606c7135cfd4a58848a628d937a4c79eb645deb`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | Beamlines 0.15.2 (`0606c7135cfd4a58848a628d937a4c79eb645deb`) |

