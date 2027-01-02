---
title: "OPT-12: Spin normal form exact-zero n0 guard lets rounding noise corrupt the normalizer"
hide:
  - toc
---

# OPT-12 — Spin normal form exact-zero `n0` guard lets rounding noise corrupt the normalizer

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on NonlinearNormalForm release [v0.7.0](https://github.com/bmad-sim/NonlinearNormalForm.jl/tree/v0.7.0) (`e21cf88`) |
| Pull request | [[gh:https://github.com/bmad-sim/NonlinearNormalForm.jl/pull/84]], fix<br>[[gh:https://github.com/bmad-sim/NonlinearNormalForm.jl/pull/98]], fix<br>[[gh:https://github.com/bmad-sim/NonlinearNormalForm.jl/pull/103]], fix |
| Source | [`src/normal.jl:195-209`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/normal.jl#L195-L209)<br>[`test/runtests.jl:627`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/test/runtests.jl#L627)<br>[`src/normal.jl:219`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/normal.jl#L219)<br>[`src/normal.jl:259-265`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/normal.jl#L259-L265)<br>[`src/normal.jl:219-228`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/normal.jl#L219-L228)<br>[`src/normal.jl:219-224`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/7e40539857368faf9784736ad29c8f0ae6e70a23/src/normal.jl#L219-L224)<br>[`forest/code/Ci_tpsa.f90:13342`](https://github.com/bmad-sim/bmad-ecosystem/blob/19b8afb46a400d12a53a92d616e02359b3b2b71f/forest/code/Ci_tpsa.f90#L13342)<br>[`:13369-13383`](https://github.com/bmad-sim/bmad-ecosystem/blob/19b8afb46a400d12a53a92d616e02359b3b2b71f/forest/code/Ci_tpsa.f90#L13369-L13383) |

NonlinearNormalForm's spin normal form guards an undefined closed-orbit invariant spin axis `n0` (integer closed-orbit spin tune, `q = ±1`) by testing `iszero(n0)` for exact zero, so a rounding-size closed-orbit rotation silently passes the guard and can corrupt the spin normalizer without warning. For an order-2 map with uncoupled orbital rotation (tune 0.21), first-order spin kicks `0.1x i + 0.2p k`, and closed-orbit quaternion `q = (1, 0, 0, 0)`, `normal` raises the expected error `"The closed orbit spin tune is an integer: n0 is not defined"`. Adding a rounding-size closed-orbit rotation `ε = (1e-17, 0, 2e-17)` passes the guard, picks an axis from that noise, and silently returns a normalizer `a.q` with coefficients up to `2.737e13` and a transverse residual of `0.01896` in `inv(a) ∘ m ∘ a`, whereas aligning with the second-order axis (`ε = (0, 1e-16, 0)`) gives `a.q` coefficients of `1.026` and residual `2.568e-17`. Exact vertical and near-vertical tilted spin axes (including `1e-9` rad from `±ŷ`) now normalize accurately, with closed-orbit transverse residual at most `4.163e-17`.

Run `julia OPT-12.jl`.

??? example "Reproducer: OPT-12.jl"

    [Download OPT-12.jl](OPT-12.jl)

    ```julia
    # OPT-12: Spin normal form exact-zero `n0` guard lets rounding noise corrupt the normalizer
    #
    # NonlinearNormalForm's spin normal form guards an undefined closed-orbit invariant spin axis `n0`
    # (integer closed-orbit spin tune, `q = ±1`) by testing `iszero(n0)` for exact zero, so a
    # rounding-size closed-orbit rotation silently passes the guard and can corrupt the spin normalizer
    # without warning. For an order-2 map with uncoupled orbital rotation (tune 0.21), first-order spin
    # kicks `0.1x i + 0.2p k`, and closed-orbit quaternion `q = (1, 0, 0, 0)`, `normal` raises the
    # expected error `"The closed orbit spin tune is an integer: n0 is not defined"`. Adding a
    # rounding-size closed-orbit rotation `ε = (1e-17, 0, 2e-17)` passes the guard, picks an axis from
    # that noise, and silently returns a normalizer `a.q` with coefficients up to `2.737e13` and a
    # transverse residual of `0.01896` in `inv(a) ∘ m ∘ a`, whereas aligning with the second-order axis
    # (`ε = (0, 1e-16, 0)`) gives `a.q` coefficients of `1.026` and residual `2.568e-17`. Exact vertical
    # and near-vertical tilted spin axes (including `1e-9` rad from `±ŷ`) now normalize accurately, with
    # closed-orbit transverse residual at most `4.163e-17`.
    #
    # The script imports `NonlinearNormalForm`, `GTPSA` and `TPSAInterface` directly. Part 1 checks
    # exact `q = ±1` on an order-2 `Descriptor(2, 2)` map with orbit-dependent spin kicks, verifying the
    # deliberate error from NonlinearNormalForm#98. Part 2 adds rounding-size closed-orbit spin
    # rotations `ε` to the same map and measures the largest coefficient of `a.q` and the transverse
    # residual of `inv(a) ∘ m ∘ a`. Part 3 checks the fixed alignment controls (`#98` and `#103`) on a
    # `Descriptor(6, 1)` map for axes along `±ŷ`, `1e-9` rad from `±ŷ`, `1e-5` rad from `+ŷ`, and
    # `(0.48, -0.6, 0.64)`.
    using NonlinearNormalForm, GTPSA
    import NonlinearNormalForm as NNF, TPSAInterface as TI

    function main()
        println("ENV Julia=", VERSION, " NonlinearNormalForm=", pkgversion(NNF),
                " GTPSA=", pkgversion(GTPSA), " TPSAInterface=", pkgversion(TI))

        res(f) = try
            (true, f())
        catch err
            (false, first(split(sprint(showerror, err), '\n')))
        end

        # Part 1 & 2: order-2 map with uncoupled orbital rotation (Q = 0.21) and spin kicks 0.1x i + 0.2p k.
        # At second order the noncommuting kicks generate an amplitude-dependent rotation about ŷ.
        d2 = Descriptor(2, 2)
        x, p = vars(d2)
        c, s = cospi(0.42), sinpi(0.42)
        m(q0, ε) = DAMap(v = [c * x + s * p, -s * x + c * p],
                         q = [q0 + 0 * x, ε[1] + 0.1 * x, ε[2] + 0 * x, ε[3] + 0.2 * p], nv = 2)

        ok_p1, msg_p1 = res(() -> normal(m(1.0, [0.0, 0.0, 0.0])))
        ok_m1, msg_m1 = res(() -> normal(m(-1.0, [0.0, 0.0, 0.0])))
        println("exact q = +1: ", ok_p1 ? "unexpected success" : "ERROR " * msg_p1,
                "  expected = error(n0 is not defined)")
        println("exact q = -1: ", ok_m1 ? "unexpected success" : "ERROR " * msg_m1,
                "  expected = error(n0 is not defined)")
        @assert !ok_p1 && occursin("n0 is not defined", msg_p1)
        @assert !ok_m1 && occursin("n0 is not defined", msg_m1)

        aq_noise = 0.0
        rtr_noise = 0.0
        for (label, ε) in (
            ("axis y, 1e-16",        [0.0,   1e-16, 0.0]),
            ("axis (1,0,2), 1e-17",  [1e-17, 0.0,   2e-17]),
            ("axis (1,10,2), 1e-17", [1e-17, 1e-16, 2e-17]),
        )
            M = m(1.0, ε)
            a = normal(M)
            r = inv(a) ∘ M ∘ a
            max_aq = maximum(TI.norm_tps(a.q[i]) for i in 1:4)
            max_tr = maximum(TI.norm_tps(r.q[i]) for i in (2, 4))
            println(rpad(label, 24), "max|a.q| = ", max_aq, "  max|r.q1,q3| = ", max_tr)
            if label == "axis (1,0,2), 1e-17"
                aq_noise = max_aq
                rtr_noise = max_tr
            end
        end

        # Part 3: fixed controls (NonlinearNormalForm#98 atan tilt/tune and #103 n0 pointing up).
        d6 = Descriptor(6, 1)
        R(q) = [cospi(2q) sinpi(2q); -sinpi(2q) cospi(2q)]
        A = zeros(6, 6)
        for (j, q) in enumerate((0.21, 0.31, 0.07))
            A[2j-1:2j, 2j-1:2j] = R(q)
        end
        θ = 0.3
        mk(n0) = DAMap(tpsa = d6, nv = 6, v_matrix = A, q = Float64[cos(θ); sin(θ) .* n0])
        worst_tr = 0.0
        tilt_1e9_tr = NaN
        for (label, n0) in (
            ("+y",               [0.0, 1.0, 0.0]),
            ("-y",               [0.0, -1.0, 0.0]),
            ("1e-9 rad from +y", [sin(1e-9), cos(1e-9), 0.0]),
            ("1e-9 rad from -y", [sin(1e-9), -cos(1e-9), 0.0]),
            ("1e-5 rad from +y", [0.0, cos(1e-5), sin(1e-5)]),
            ("(0.48,-0.6,0.64)", [0.48, -0.6, 0.64]),
        )
            M = mk(n0)
            a = normal(M)
            r = inv(a) ∘ M ∘ a
            svec = [scalar(r.q[i]) for i in 1:4]
            tr = hypot(svec[2], svec[4])
            tune = -atan(svec[3], svec[1]) / pi
            worst_tr = max(worst_tr, tr)
            label == "1e-9 rad from +y" && (tilt_1e9_tr = tr)
            @assert abs(abs(tune) - 2θ / (2pi)) < 1e-14
            println("fixed control ", rpad(label, 18), "q0 = ", svec[1], "  q2 = ", svec[3],
                    "  transverse = ", tr, "  tune = ", tune)
        end
        println("fixed controls: tilt 1e-9 rad transverse = ", tilt_1e9_tr,
                "  worst transverse = ", worst_tr, "  expected <= 1e-15")
        @assert worst_tr < 1e-15

        reproduced = aq_noise > 1e6 || rtr_noise > 1e-6
        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), release sources, Julia 1.13.2, CPU, Float64; SciBmad 0.6.0 (62399f930847) for the twiss path |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), release sources, Julia 1.13.2, CPU, Float64; SciBmad 0.6.0 (62399f930847) for the twiss path |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), release sources, Julia 1.13.2, CPU, Float64; SciBmad 0.6.0 (62399f930847) for the twiss path |

