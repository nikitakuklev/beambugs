---
title: "OPT-42: Aliased GTPSA.evaluate! overwrites inputs across chunks when parameters are present"
hide:
  - toc
---

# OPT-42 — Aliased `GTPSA.evaluate!` overwrites inputs across chunks when parameters are present

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on GTPSA commit [`9dc78c1`](https://github.com/bmad-sim/GTPSA.jl/commit/9dc78c1e2b1e), committed 2026-12-28 |
| Source | [`src/methods.jl:72-89`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/methods.jl#L72-L89)<br>[`src/methods.jl:80`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/methods.jl#L80)<br>[`:92-93`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/methods.jl#L92-L93)<br>[`src/methods.jl:82-86`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/methods.jl#L82-L86)<br>[`:95-99`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/methods.jl#L95-L99)<br>[`docs/src/upgrade.md:98`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/docs/src/upgrade.md#L98) |

Aliased `GTPSA.evaluate!(v, m, v)` on a map `m` with parameters (`np > 0`, map length `nv + np` exceeding variable count `nv`) silently corrupts entries beyond `nv`, although aliased evaluation is documented as supported. Because `evaluate!` processes `m` in chunks of `nv` series and writes directly into the contiguous output buffer, later chunks read values overwritten by earlier chunks. For `[x + 2p, p − x, k + 10x]` at `[0.1000, 0.2000, 0.3000]`, aliased `evaluate!(v, m, v)` returns `[0.5000, 0.1000, 5.300]` instead of the exact polynomial `[0.5000, 0.1000, 1.300]` for real and complex maps, and `np = 3` cascades errors across chunks. Separate-output `evaluate!(y, m, v)`, `evaluate(m, v)`, parameter-free maps (`np = 0`), non-contiguous views, and identity parameter rows return exact results.

Run `julia OPT-42.jl`.

??? example "Reproducer: OPT-42.jl"

    [Download OPT-42.jl](OPT-42.jl)

    ```julia
    # OPT-42: Aliased `GTPSA.evaluate!` overwrites inputs across chunks when parameters are present
    #
    # Aliased `GTPSA.evaluate!(v, m, v)` on a map `m` with parameters (`np > 0`, map length `nv + np`
    # exceeding variable count `nv`) silently corrupts entries beyond `nv`, although aliased evaluation
    # is documented as supported. Because `evaluate!` processes `m` in chunks of `nv` series and writes
    # directly into the contiguous output buffer, later chunks read values overwritten by earlier
    # chunks. For `[x + 2p, p − x, k + 10x]` at `[0.1000, 0.2000, 0.3000]`, aliased
    # `evaluate!(v, m, v)` returns `[0.5000, 0.1000, 5.300]` instead of the exact polynomial
    # `[0.5000, 0.1000, 1.300]` for real and complex maps, and `np = 3` cascades errors across chunks.
    # Separate-output `evaluate!(y, m, v)`, `evaluate(m, v)`, parameter-free maps (`np = 0`),
    # non-contiguous views, and identity parameter rows return exact results.
    #
    # Evaluates maps with `np = 1` (real, complex, and contiguous `SubArray` views) and `np = 3`
    # (three chunks of size `nv = 2`) using aliased `GTPSA.evaluate!(v, m, v)` and compares against an
    # exact polynomial oracle and the chunk-overwrite model. Separate-output `evaluate!(y, m, v)`,
    # out-of-place `evaluate(m, v)`, parameter-free (`np = 0`) aliased evaluation, identity parameter
    # rows, and strided non-contiguous views are run as controls.
    using GTPSA, Printf

    # Exact polynomial oracle for the 2-variable, 1-parameter map [x + 2p, p - x, k + 10x].
    poly_np1(v) = [v[1] + 2 * v[2], v[2] - v[1], v[3] + 10 * v[1]]

    # Predicted result when chunk 1 (indices 1:2) overwrites v[1:2] before chunk 2 (index 3) runs.
    chunk_overwrite_np1(v) = [v[1] + 2 * v[2], v[2] - v[1], v[3] + 10 * (v[1] + 2 * v[2])]

    # Exact polynomial oracle for the 2-variable, 3-parameter map
    # [x + 2p, p - x, k1 + 3x, k2 + 4p, k3 + 5x + 2k1].
    poly_np3(v) = [v[1] + 2 * v[2], v[2] - v[1], v[3] + 3 * v[1], v[4] + 4 * v[2], v[5] + 5 * v[1] + 2 * v[3]]

    # Predicted result across three chunks of size nv = 2: 1:2, 3:4, 5:5.
    function chunk_overwrite_np3(v)
        y1 = v[1] + 2 * v[2]
        y2 = v[2] - v[1]
        y3 = v[3] + 3 * y1
        y4 = v[4] + 4 * y2
        y5 = v[5] + 5 * y1 + 2 * y3
        return [y1, y2, y3, y4, y5]
    end

    # Exact polynomial oracle for the parameter-free (np = 0) nonlinear control map.
    poly_np0(v) = [v[1] + 2 * v[2] + 3 * v[1]^2 - v[2]^2, v[2] - v[1] + 4 * v[1] * v[2]]

    function main()
        println("GTPSA ", pkgversion(GTPSA), ", Julia ", VERSION)

        # --- Case 1: Real map, nv = 2, np = 1 ---
        d1 = Descriptor(2, 3; np=1, po=1, ko=1, to=3)
        x, p = vars(d1)
        k = prms(d1)[1]
        m1 = [x + 2p, p - x, k + 10x]
        v0 = [0.1, 0.2, 0.3]
        ex1 = poly_np1(v0)
        pred1 = chunk_overwrite_np1(v0)

        y_sep = zeros(3)
        GTPSA.evaluate!(y_sep, m1, v0)
        y_out = GTPSA.evaluate(m1, v0)
        v_alias = copy(v0)
        GTPSA.evaluate!(v_alias, m1, v_alias)

        sep_ok = maximum(abs.(y_sep .- ex1)) < 1e-15
        out_ok = maximum(abs.(y_out .- ex1)) < 1e-15
        real_defect = (maximum(abs.(v_alias .- ex1)) > 1.0 &&
                       maximum(abs.(v_alias .- pred1)) < 1e-15)
        @printf("CONTROL real np=1 separate y:   observed=%s expected=%s max_err=%.3e\n",
                string(round.(y_sep; digits=4)), string(round.(ex1; digits=4)), maximum(abs.(y_sep .- ex1)))
        @printf("CONTROL real np=1 out-of-place: observed=%s expected=%s max_err=%.3e\n",
                string(round.(y_out; digits=4)), string(round.(ex1; digits=4)), maximum(abs.(y_out .- ex1)))
        @printf("DEFECT  real np=1 aliased:      observed=%s expected=%s chunk_model=%s max_err=%.4f\n",
                string(round.(v_alias; digits=4)), string(round.(ex1; digits=4)),
                string(round.(pred1; digits=4)), maximum(abs.(v_alias .- ex1)))

        # --- Case 2: Complex map, nv = 2, np = 1 ---
        mc1 = ComplexTPS64.(m1)
        vc0 = ComplexF64[0.1 + 0.05im, 0.2 - 0.1im, 0.3 + 0.2im]
        exc1 = poly_np1(vc0)
        predc1 = chunk_overwrite_np1(vc0)
        yc_sep = zeros(ComplexF64, 3)
        GTPSA.evaluate!(yc_sep, mc1, vc0)
        vc_alias = copy(vc0)
        GTPSA.evaluate!(vc_alias, mc1, vc_alias)

        csep_ok = maximum(abs.(yc_sep .- exc1)) < 1e-15
        complex_defect = (maximum(abs.(vc_alias .- exc1)) > 1.0 &&
                          maximum(abs.(vc_alias .- predc1)) < 1e-15)
        @printf("CONTROL complex np=1 separate:  max_err=%.3e\n", maximum(abs.(yc_sep .- exc1)))
        @printf("DEFECT  complex np=1 aliased:   observed[3]=%.4f%+.4fim expected[3]=%.4f%+.4fim chunk_model[3]=%.4f%+.4fim\n",
                real(vc_alias[3]), imag(vc_alias[3]),
                real(exc1[3]), imag(exc1[3]),
                real(predc1[3]), imag(predc1[3]))

        # --- Case 3: Multi-chunk cascading overwrite, nv = 2, np = 3 (chunks 1:2, 3:4, 5:5) ---
        d3 = Descriptor(2, 3; np=3, po=2, ko=2, to=3)
        x3, p3 = vars(d3)
        k1, k2, k3 = prms(d3)
        m3 = [x3 + 2p3, p3 - x3, k1 + 3x3, k2 + 4p3, k3 + 5x3 + 2k1]
        v30 = [0.1, 0.2, 0.3, 0.4, 0.5]
        ex3 = poly_np3(v30)
        pred3 = chunk_overwrite_np3(v30)
        v3_alias = copy(v30)
        GTPSA.evaluate!(v3_alias, m3, v3_alias)
        multi_defect = (maximum(abs.(v3_alias .- ex3)) > 1.0 &&
                        maximum(abs.(v3_alias .- pred3)) < 1e-15)
        @printf("DEFECT  real np=3 (3 chunks):   observed=%s expected=%s chunk_model=%s err=%s\n",
                string(round.(v3_alias; digits=4)), string(round.(ex3; digits=4)),
                string(round.(pred3; digits=4)), string(round.(v3_alias .- ex3; digits=4)))

        # --- Case 4: Contiguous SubArray view aliasing vs strided non-contiguous view control ---
        buf = copy(v0)
        GTPSA.evaluate!(view(buf, 1:3), m1, view(buf, 1:3))
        view_defect = maximum(abs.(buf .- pred1)) < 1e-15
        mat = [0.1 0.2 0.3; 0.0 0.0 0.0]
        GTPSA.evaluate!(view(mat, 1, :), m1, view(mat, 1, :))
        strided_ok = maximum(abs.(mat[1, :] .- ex1)) < 1e-15
        @printf("DEFECT  contiguous view alias:  observed=%s expected=%s\n",
                string(round.(buf; digits=4)), string(round.(ex1; digits=4)))
        @printf("CONTROL strided view alias:     observed=%s expected=%s (cmem copies non-unit stride)\n",
                string(round.(mat[1, :]; digits=4)), string(round.(ex1; digits=4)))

        # --- Controls where defect does not occur ---
        # np = 0 (single chunk, real and complex nonlinear map)
        d0 = Descriptor(2, 3)
        x0, p0 = vars(d0)
        m0 = [x0 + 2p0 + 3x0^2 - p0^2, p0 - x0 + 4x0 * p0]
        v00 = [0.1, 0.2]
        ex0 = poly_np0(v00)
        v0_alias = copy(v00)
        GTPSA.evaluate!(v0_alias, m0, v0_alias)
        mc0 = ComplexTPS64.(m0)
        vc00 = ComplexF64[0.1 + 0.05im, 0.2 - 0.1im]
        exc0 = poly_np0(vc00)
        vc0_alias = copy(vc00)
        GTPSA.evaluate!(vc0_alias, mc0, vc0_alias)
        np0_ok = (maximum(abs.(v0_alias .- ex0)) < 1e-15 &&
                  maximum(abs.(vc0_alias .- exc0)) < 1e-15)
        @printf("CONTROL np=0 single chunk:      real_err=%.3e complex_err=%.3e\n",
                maximum(abs.(v0_alias .- ex0)), maximum(abs.(vc0_alias .- exc0)))

        # Identity parameter row (chunk 2 reads only index 3, not overwritten by chunk 1)
        m_id = [x + 2p, p - x, k]
        v_id = copy(v0)
        GTPSA.evaluate!(v_id, m_id, v_id)
        ex_id = [ex1[1], ex1[2], v0[3]]
        id_ok = maximum(abs.(v_id .- ex_id)) < 1e-15
        @printf("CONTROL identity param row:     observed=%s expected=%s max_err=%.3e\n",
                string(round.(v_id; digits=4)), string(round.(ex_id; digits=4)), maximum(abs.(v_id .- ex_id)))

        all_controls = sep_ok && out_ok && csep_ok && strided_ok && np0_ok && id_ok
        all_defects = real_defect && complex_defect && multi_defect && view_defect
        println(all_controls && all_defects ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | GTPSA 2.0.0 (`9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | GTPSA 2.0.0 (`9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34`) |

