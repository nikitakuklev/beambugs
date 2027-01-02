---
title: "OPT-43: @FastTPSA and @FastTPSA! resolve end by syntactic position after a splat"
hide:
  - toc
---

# OPT-43 — `@FastTPSA` and `@FastTPSA!` resolve `end` by syntactic position after a splat

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on TPSAInterface release [v0.4.2](https://github.com/bmad-sim/TPSAInterface.jl/tree/v0.4.2) (`fcb35cf`) |
| Source | [`src/fast.jl:110-121`](https://github.com/bmad-sim/TPSAInterface.jl/blob/fcb35cf571065a9fc0ea4a450a4c80aa5db981c6/src/fast.jl#L110-L121)<br>[`src/fast.jl:130-135`](https://github.com/bmad-sim/TPSAInterface.jl/blob/fcb35cf571065a9fc0ea4a450a4c80aa5db981c6/src/fast.jl#L130-L135)<br>[`src/fast.jl:233-248`](https://github.com/bmad-sim/TPSAInterface.jl/blob/fcb35cf571065a9fc0ea4a450a4c80aa5db981c6/src/fast.jl#L233-L248)<br>[`src/fast.jl:254-278`](https://github.com/bmad-sim/TPSAInterface.jl/blob/fcb35cf571065a9fc0ea4a450a4c80aa5db981c6/src/fast.jl#L254-L278)<br>[`src/fast.jl:288-299`](https://github.com/bmad-sim/TPSAInterface.jl/blob/fcb35cf571065a9fc0ea4a450a4c80aa5db981c6/src/fast.jl#L288-L299) |

In `@FastTPSA` compound assignments (`+=`, `-=`, `*=`, `/=`, `^=`) and all `@FastTPSA!` assignments, an `end` or `begin` index after a splatted tuple `I...` is lowered using its syntactic argument position instead of the runtime dimension, silently mutating the wrong element or raising a spurious `BoundsError`. For a 2 × 3 × 4 array `B` and `I = (1, 2)`, `@FastTPSA B[I..., end] += 1.0` and `@FastTPSA! B[I..., end] = 7.0` emit `lastindex(B, 2)` and mutate `B[1, 2, 3]` instead of plain Julia's `B[1, 2, 4]` on both `Float64` and `TPS` arrays, while a 4 × 3 × 2 array throws `BoundsError` at `[1, 2, 3]`. Explicit indices (`B[1, 2, end]`), `end` before a splat (`B[end, K...]`), and non-compound `@FastTPSA` assignments (`B[I..., end] = 7.0`) match plain Julia.

Run `julia OPT-43.jl`.

??? example "Reproducer: OPT-43.jl"

    [Download OPT-43.jl](OPT-43.jl)

    ```julia
    # OPT-43: `@FastTPSA` and `@FastTPSA!` resolve `end` by syntactic position after a splat
    #
    # In `@FastTPSA` compound assignments (`+=`, `-=`, `*=`, `/=`, `^=`) and all `@FastTPSA!`
    # assignments, an `end` or `begin` index after a splatted tuple `I...` is lowered using its
    # syntactic argument position instead of the runtime dimension, silently mutating the wrong element
    # or raising a spurious `BoundsError`. For a 2 × 3 × 4 array `B` and `I = (1, 2)`,
    # `@FastTPSA B[I..., end] += 1.0` and `@FastTPSA! B[I..., end] = 7.0` emit `lastindex(B, 2)` and
    # mutate `B[1, 2, 3]` instead of plain Julia's `B[1, 2, 4]` on both `Float64` and `TPS` arrays,
    # while a 4 × 3 × 2 array throws `BoundsError` at `[1, 2, 3]`. Explicit indices (`B[1, 2, end]`),
    # `end` before a splat (`B[end, K...]`), and non-compound `@FastTPSA` assignments
    # (`B[I..., end] = 7.0`) match plain Julia.
    #
    # Inspects the macro expansion of `@FastTPSA B[I..., end] += 1.0` and compares `@FastTPSA` compound
    # assignments and `@FastTPSA!` assignments against plain Julia on 2 × 3 × 4 `Float64` and `TPS64`
    # arrays, a 4 × 3 × 2 array (spurious `BoundsError`), a 1D vector with an empty splat, and a custom
    # offset-indexed 3D array exercising `begin`. Explicit indices without a splat, `end` before a
    # splat, and non-compound `@FastTPSA` plain assignment are run as controls.
    using GTPSA, Printf
    import TPSAInterface as TI

    # Minimal 3D array with non-1-based axes to test `begin` after a splat without external packages.
    struct Shifted3D{T} <: AbstractArray{T,3}
        data::Array{T,3}
        offs::NTuple{3,Int}
    end
    Base.axes(A::Shifted3D) = ntuple(d -> (A.offs[d] + 1):(A.offs[d] + size(A.data, d)), 3)
    Base.size(A::Shifted3D) = size(A.data)
    Base.getindex(A::Shifted3D, i::Int, j::Int, k::Int) = A.data[i - A.offs[1], j - A.offs[2], k - A.offs[3]]
    Base.setindex!(A::Shifted3D, v, i::Int, j::Int, k::Int) = (A.data[i - A.offs[1], j - A.offs[2], k - A.offs[3]] = v)

    function main()
        println("TPSAInterface ", pkgversion(TI), ", GTPSA ", pkgversion(GTPSA), ", Julia ", VERSION)

        # --- Macro expansion inspection ---
        ex_text = string(@macroexpand TI.@FastTPSA B[I..., end] += 1.0)
        emits_dim2 = occursin("lastindex)(B, 2)", ex_text) || occursin("lastindex(B, 2)", ex_text)
        println("MACRO   @FastTPSA B[I..., end] += 1.0 emits lastindex(B, 2) for syntactic arg 2: ", emits_dim2)

        I = (1, 2)

        # --- Case 1: Float64 2x3x4 array, @FastTPSA compound assignment += ---
        B_ref = zeros(2, 3, 4); B_ref[I..., end] += 1.0
        B_mac = zeros(2, 3, 4); TI.@FastTPSA B_mac[I..., end] += 1.0
        c1_defect = (B_ref[1, 2, 4] == 1.0 && B_ref[1, 2, 3] == 0.0 &&
                     B_mac[1, 2, 3] == 1.0 && B_mac[1, 2, 4] == 0.0)
        @printf("DEFECT  Float64 @FastTPSA  B[I..., end] += 1.0: B[1,2,3]=%.1f B[1,2,4]=%.1f (plain Julia: B[1,2,3]=%.1f B[1,2,4]=%.1f)\n",
                B_mac[1, 2, 3], B_mac[1, 2, 4], B_ref[1, 2, 3], B_ref[1, 2, 4])

        # --- Case 2: Float64 2x3x4 array, @FastTPSA! plain assignment = ---
        B2_ref = zeros(2, 3, 4); B2_ref[I..., end] = 7.0
        B2_mac = zeros(2, 3, 4); TI.@FastTPSA! B2_mac[I..., end] = 7.0
        c2_defect = (B2_ref[1, 2, 4] == 7.0 && B2_ref[1, 2, 3] == 0.0 &&
                     B2_mac[1, 2, 3] == 7.0 && B2_mac[1, 2, 4] == 0.0)
        @printf("DEFECT  Float64 @FastTPSA! B[I..., end]  = 7.0: B[1,2,3]=%.1f B[1,2,4]=%.1f (plain Julia: B[1,2,3]=%.1f B[1,2,4]=%.1f)\n",
                B2_mac[1, 2, 3], B2_mac[1, 2, 4], B2_ref[1, 2, 3], B2_ref[1, 2, 4])

        # --- Case 3: TPS64 2x3x4 array, @FastTPSA += and @FastTPSA! = ---
        d = Descriptor(2, 2)
        x, _ = vars(d)
        T1_ref = [zero(x) for _ in 1:2, _ in 1:3, _ in 1:4]; T1_ref[I..., end] += x + 1.0
        T1_mac = [zero(x) for _ in 1:2, _ in 1:3, _ in 1:4]; TI.@FastTPSA T1_mac[I..., end] += x + 1.0
        T2_ref = [zero(x) for _ in 1:2, _ in 1:3, _ in 1:4]; T2_ref[I..., end] = x + 1.0
        T2_mac = [zero(x) for _ in 1:2, _ in 1:3, _ in 1:4]; TI.@FastTPSA! T2_mac[I..., end] = x + 1.0
        c3_defect = (T1_ref[1, 2, 4] == x + 1.0 && T1_mac[1, 2, 3] == x + 1.0 && T1_mac[1, 2, 4] == zero(x) &&
                     T2_ref[1, 2, 4] == x + 1.0 && T2_mac[1, 2, 3] == x + 1.0 && T2_mac[1, 2, 4] == zero(x))
        @printf("DEFECT  TPS64   @FastTPSA  T[I..., end] += x+1: scalar T[1,2,3]=%.1f T[1,2,4]=%.1f (plain Julia: T[1,2,3]=%.1f T[1,2,4]=%.1f)\n",
                scalar(T1_mac[1, 2, 3]), scalar(T1_mac[1, 2, 4]), scalar(T1_ref[1, 2, 3]), scalar(T1_ref[1, 2, 4]))
        @printf("DEFECT  TPS64   @FastTPSA! T[I..., end]  = x+1: scalar T[1,2,3]=%.1f T[1,2,4]=%.1f (plain Julia: T[1,2,3]=%.1f T[1,2,4]=%.1f)\n",
                scalar(T2_mac[1, 2, 3]), scalar(T2_mac[1, 2, 4]), scalar(T2_ref[1, 2, 3]), scalar(T2_ref[1, 2, 4]))

        # --- Case 4: Spurious BoundsError on 4x3x2 array (dim 2 length 3 > dim 3 length 2) ---
        B4_ref = zeros(4, 3, 2); B4_ref[I..., end] += 1.0
        B4_mac = zeros(4, 3, 2)
        err4 = try
            TI.@FastTPSA B4_mac[I..., end] += 1.0
            "no error"
        catch e
            sprint(showerror, e)
        end
        c4_defect = (B4_ref[1, 2, 2] == 1.0 && occursin("BoundsError", err4) && occursin("[1, 2, 3]", err4))
        println("DEFECT  Float64 4x3x2 @FastTPSA B[I..., end] += 1.0: ", err4,
                " (plain Julia sets B[1,2,2]=", B4_ref[1, 2, 2], ")")

        # --- Case 5: Empty splat () on 1D vector ---
        E = ()
        v_ref = zeros(4); v_ref[E..., end] += 1.0
        v_mac = zeros(4); TI.@FastTPSA v_mac[E..., end] += 1.0
        c5_defect = (v_ref == [0.0, 0.0, 0.0, 1.0] && v_mac == [1.0, 0.0, 0.0, 0.0])
        println("DEFECT  1D empty splat v[()..., end] += 1.0: observed=", v_mac, " expected=", v_ref)

        # --- Case 6: `begin` after splat on non-1-based Shifted3D ---
        Io = (1, 11)
        OA_ref = Shifted3D(zeros(2, 3, 4), (0, 10, 20)); OA_ref[Io..., begin] += 1.0
        OA_mac = Shifted3D(zeros(2, 3, 4), (0, 10, 20))
        err_begin = try
            TI.@FastTPSA OA_mac[Io..., begin] += 1.0
            "no error"
        catch e
            sprint(showerror, e)
        end
        c6_defect = (OA_ref[1, 11, 21] == 1.0 && occursin("BoundsError", err_begin))
        println("DEFECT  Shifted3D @FastTPSA OA[Io..., begin] += 1.0: ", err_begin,
                " (plain Julia sets OA[1,11,21]=", OA_ref[1, 11, 21], ")")

        # --- Controls where defect does not occur ---
        Bc1_ref = zeros(2, 3, 4); Bc1_ref[1, 2, end] += 1.0
        Bc1_mac = zeros(2, 3, 4); TI.@FastTPSA Bc1_mac[1, 2, end] += 1.0
        Bc2_ref = zeros(2, 3, 4); K = (3, 4); Bc2_ref[end, K...] += 1.0
        Bc2_mac = zeros(2, 3, 4); TI.@FastTPSA Bc2_mac[end, K...] += 1.0
        Bc3_ref = zeros(2, 3, 4); Bc3_ref[I..., end] = 7.0
        Bc3_mac = zeros(2, 3, 4); TI.@FastTPSA Bc3_mac[I..., end] = 7.0

        ctrl_explicit = (Bc1_mac == Bc1_ref && Bc1_mac[1, 2, 4] == 1.0)
        ctrl_before   = (Bc2_mac == Bc2_ref && Bc2_mac[2, 3, 4] == 1.0)
        ctrl_plain_eq = (Bc3_mac == Bc3_ref && Bc3_mac[1, 2, 4] == 7.0)
        println("CONTROL explicit B[1, 2, end] += 1.0 matches plain Julia: ", ctrl_explicit)
        println("CONTROL end before splat B[end, K...] += 1.0 matches plain Julia: ", ctrl_before)
        println("CONTROL non-compound @FastTPSA B[I..., end] = 7.0 matches plain Julia: ", ctrl_plain_eq)

        all_controls = ctrl_explicit && ctrl_before && ctrl_plain_eq
        all_defects = emits_dim2 && c1_defect && c2_defect && c3_defect && c4_defect && c5_defect && c6_defect
        println(all_controls && all_defects ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | TPSAInterface 0.4.2 (`fcb35cf571065a9fc0ea4a450a4c80aa5db981c6`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | TPSAInterface 0.4.2 (`fcb35cf571065a9fc0ea4a450a4c80aa5db981c6`) |

