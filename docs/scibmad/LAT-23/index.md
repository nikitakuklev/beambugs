---
title: "LAT-23: BatchParam scalar shortcuts at ≈ 1 and / 0 drop factors, derivatives and knobs"
hide:
  - toc
---

# LAT-23 — `BatchParam` scalar shortcuts at `≈ 1` and `/ 0` drop factors, derivatives and knobs

| | |
|---|---|
| Code | [SciBmad](../index.md) · Lattice and API |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Pull request | [[gh:https://github.com/bmad-sim/BeamTracking.jl/pull/385]], fix<br>[[gh:https://github.com/bmad-sim/GTPSA.jl/pull/188]], fix |
| Source | [`BeamTracking.jl/src/batch.jl:141`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L141)<br>[`:152`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L152)<br>[`:183`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L183)<br>[`:181-182`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L181-L182)<br>[`:167-169`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L167-L169)<br>[`:198-200`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L198-L200)<br>[`:105-106`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L105-L106)<br>[`:144-145`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L144-L145)<br>[`:186-187`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L186-L187)<br>[`:92-96`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L92-L96)<br>[`BeamTracking.jl/ext/BeamTrackingBeamlinesExt/utils_bl.jl:188-189`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L188-L189)<br>[`BeamTracking.jl/ext/BeamTrackingBeamlinesExt/utils_bl.jl:164-165`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L164-L165)<br>[`BeamTracking.jl/ext/BeamTrackingBeamlinesExt/driftkick_bl.jl:40`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/driftkick_bl.jl#L40)<br>[`BeamTracking.jl/ext/BeamTrackingBeamlinesExt/solenoidkick_bl.jl:39`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/solenoidkick_bl.jl#L39)<br>[`BeamTracking.jl/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:270`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L270)<br>[`:279`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L279)<br>[`GTPSA.jl/src/operators.jl:70-114`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/operators.jl#L70-L114)<br>[`batch.jl:102`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L102)<br>[`:111`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L111)<br>[`:139`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L139)<br>[`:150`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L150) |

Multiplication and batch-by-scalar division of an array-backed `BatchParam` take an `≈ 1` shortcut that drops ForwardDiff derivatives, GTPSA series terms and plain factors within 1.490×10⁻⁸ of 1 in Float64 (3.453×10⁻⁴ in Float32), while division by zero gives +∞ in every lane instead of lane-wise ±∞ or `NaN`. Tracking divides integrated strengths and RF voltages by element length L, so at L = 1 m differentiating a quadrupole (`Kn1L = BatchParam([0.3, 0.6])`, 1 m drift, 1 GeV electron, x = 1 mm) gives dx/dL = [−5.413×10⁻⁴, −9.706×10⁻⁴] instead of [−1.281×10⁻⁴, −2.144×10⁻⁴] (scalar tracking and finite differences); RF voltage division has a relative error of 9.608, and `cos(2·tilt) ≈ 1` drops second-order tilt terms at zero. Scaling `Kn1 = s * BatchParam([0.3, 0.6])` at s = 1 gives dx/ds = [0, 0] instead of [−1.833×10⁻⁴, −3.583×10⁻⁴] m. Addition, subtraction and multiplication at zero keep derivatives, and scalar-backed batches are unaffected.

Run `julia LAT-23.jl`.

??? example "Reproducer: LAT-23.jl"

    [Download LAT-23.jl](LAT-23.jl)

    ```julia
    # LAT-23: `BatchParam` scalar shortcuts at `≈ 1` and `/ 0` drop factors, derivatives and knobs
    #
    # Multiplication and batch-by-scalar division of an array-backed `BatchParam` take an `≈ 1`
    # shortcut that drops ForwardDiff derivatives, GTPSA series terms and plain factors within
    # 1.490×10⁻⁸ of 1 in Float64 (3.453×10⁻⁴ in Float32), while division by zero gives +∞ in every lane
    # instead of lane-wise ±∞ or `NaN`. Tracking divides integrated strengths and RF voltages by
    # element length L, so at L = 1 m differentiating a quadrupole (`Kn1L = BatchParam([0.3, 0.6])`,
    # 1 m drift, 1 GeV electron, x = 1 mm) gives dx/dL = [−5.413×10⁻⁴, −9.706×10⁻⁴] instead of
    # [−1.281×10⁻⁴, −2.144×10⁻⁴] (scalar tracking and finite differences); RF voltage division has a
    # relative error of 9.608, and `cos(2·tilt) ≈ 1` drops second-order tilt terms at zero. Scaling `Kn1 = s *
    # BatchParam([0.3, 0.6])` at s = 1 gives dx/ds = [0, 0] instead of [−1.833×10⁻⁴, −3.583×10⁻⁴] m.
    # Addition, subtraction and multiplication at zero keep derivatives, and scalar-backed batches are
    # unaffected.
    #
    # With b = [1, −2, 0.5] and [1, −2, 0], the script checks (a) Float64 factor 1 + 10⁻⁹, Float32
    # factor 1.0001, and division by 0 and −0.0 against lane-wise arithmetic; (b) ForwardDiff
    # derivatives at scalar 1 and the second derivative of cos(d) at 0 against central differences,
    # plus zero-scalar controls; (c) GTPSA order-2 series at scalar 1 and cos(x) against lane-by-lane
    # evaluation, with zero-scalar series as fixed controls; and (d) tracking derivatives without user
    # arithmetic—dx/dL at L = 1 m for Quadrupole(L, Kn1L=BatchParam([0.3, 0.6])) and an RFCavity with
    # batched voltage, plus the tilt1 = 0 second-order term—alongside Kn1 = s * BatchParam([0.3, 0.6])
    # at s = 1 and L = 1.25 m / L = 1.2 m / tilt1 = 0.1 controls.
    using BeamTracking, Beamlines, Printf
    import GTPSA, ForwardDiff
    using BeamTracking: track!
    using GTPSA: Descriptor, TPS64, vars

    const D = ForwardDiff.Dual
    const e_sp = Species("electron")
    b = [1.0, -2.0, 0.5]
    bp = BatchParam(b)
    lanes(r, n=length(b)) = r.batch isa Number ? fill(r.batch, n) : collect(r.batch)
    bad = false

    # (a) Plain floating-point ≈ 1 window and division by zero
    println("(a) Float factors near 1 and division by zero (expected: lane-wise operations)")
    f64 = 1.0 + 1e-9
    for (name, r, e) in (("bp * f64", bp * f64, b .* f64),
                         ("f64 * bp", f64 * bp, f64 .* b),
                         ("bp / f64", bp / f64, b ./ f64))
        global bad |= lanes(r) != e
        println("  ", rpad(name, 10), "observed ", lanes(r), " == b: ", lanes(r) == b,
                "; lane-wise ", e)
    end
    b32 = Float32[2.0, -3.0]; bp32 = BatchParam(b32); f32 = Float32(1.0001)
    r32 = lanes(f32 * bp32, 2); e32 = f32 .* b32
    global bad |= r32 != e32
    println("  f32*bp32  observed ", r32, " == b32: ", r32 == b32, "; lane-wise ", e32)
    b0 = [1.0, -2.0, 0.0]; bp0 = BatchParam(b0)
    for (name, r, e) in (("bp / 0", bp / 0, b ./ 0),
                         ("bp / -0.0", bp / -0.0, b ./ -0.0),
                         ("[1,-2,0] / 0", bp0 / 0, b0 ./ 0))
        obs = lanes(r)
        global bad |= !isequal(Float64.(obs), e)
        println("  ", rpad(name, 14), "observed ", obs, "; lane-wise ", e)
    end

    # (b) ForwardDiff derivatives: ≈ 1 drops partials (first and second order); == 0 keeps them
    println("(b) ForwardDiff derivatives vs central differences (h = 1e-5, outside sqrt(eps) = 1.49e-8)")
    h = 1e-5
    for (name, g, x0, is_ctrl) in (
        ("d * bp",        d -> d * bp,        1.0, false),
        ("bp * d",        d -> bp * d,        1.0, false),
        ("bp / d",        d -> bp / d,        1.0, false),
        ("d + bp (ctrl)", d -> d + bp,        0.0, true),
        ("d * bp (ctrl)", d -> d * bp,        0.0, true),
    )
        ad = ForwardDiff.derivative(d -> lanes(g(d)), x0)
        fd = (lanes(g(x0 + h)) - lanes(g(x0 - h))) / 2h
        err = maximum(abs, ad - fd)
        is_ctrl || (global bad |= err > 1e-6)
        println("  ", rpad(name * " at $x0", 24), "ForwardDiff ", ad,
                "  central diff ", round.(fd; digits=8), "  max|diff| ", @sprintf("%.2e", err))
    end
    ad2_cos = ForwardDiff.derivative(q -> ForwardDiff.derivative(d -> lanes(cos(d) * bp), q), 0.0)
    ref2_cos = -b # d^2/dd^2 (cos(d) * b)|_{d=0} = -b
    global bad |= maximum(abs, ad2_cos - ref2_cos) > 1e-12
    println("  d²/dd²(cos(d)*bp) at 0  ForwardDiff ", ad2_cos, "  analytic -b ", ref2_cos)

    # (c) GTPSA 2.0 order-2 series: == compares all coefficients (zero controls pass), ≈ 1 still drops terms
    println("(c) GTPSA order-2 (scalar, d1, d2/2) vs lane-by-lane evaluation")
    d2 = Descriptor(1, 2)
    x = vars(d2)[1]
    co(t) = t isa TPS64 ? (t[0], t[1], t[2]) : (Float64(t), 0.0, 0.0)
    for (name, g, is_ctrl) in (
        ("x + bp (ctrl)",  (t, s) -> t + s,        true),
        ("x * bp (ctrl)",  (t, s) -> t * s,        true),
        ("(1 + x) * bp",   (t, s) -> (1 + t) * s,  false),
        ("bp / (1 + x)",   (t, s) -> s / (1 + t),  false),
        ("cos(x) * bp",    (t, s) -> cos(t) * s,   false),
    )
        obs = co.(lanes(g(x, bp)))
        exp = [co(g(x, bi)) for bi in b]
        is_ctrl || (global bad |= obs != exp)
        println("  ", rpad(name, 16), "observed ", obs, "\n", " "^18, "lane-wise ", exp)
    end
    println("  comparisons: x==0 ", x == 0, ", 1+x==1 ", (1 + x) == 1,
            ", (1+x)≈1 ", (1 + x) ≈ 1, ", cos(x)≈1 ", cos(x) ≈ 1,
            ", Dual(1,1)≈1 ", D(1.0, 1.0) ≈ 1)

    # (d) Tracking triggers without user arithmetic (L = 1 m internal division, tilt = 0 cos(2*tilt))
    #     and explicit Kn1 = s * BatchParam(K) at s = 1
    println("(d) Tracking derivatives (1 GeV e-, x0 = 1 mm, 1 m drift after quadrupole)")
    K = [0.3, 0.6]
    function xfinal(mk, s; n=2)
        bl = Beamline([mk(s), Drift(L=1.0)]; species_ref=e_sp, E_ref=1e9)
        v0 = repeat([1e-3 0.0 0.0 0.0 0.0 0.0], n, 1)
        v = s isa TPS64 ? TPS64{GTPSA.Dynamic}[v0[i, j] + zero(s) for i in 1:n, j in 1:6] : v0 .+ zero(s)
        bunch = Bunch(v; p_over_q_ref=bl.p_over_q_ref, species=e_sp, t_ref=zero(s))
        track!(bunch, bl)
        return bunch.coords.v[:, 1]
    end
    function check_quad(label, mkb, mks, s0; check_d2=false, is_ctrl=false)
        ad = ForwardDiff.derivative(s -> xfinal(mkb, s), s0)
        ref = [ForwardDiff.derivative(s -> xfinal(q -> mks(q, k), s; n=1)[1], s0) for k in K]
        fd = (xfinal(mkb, s0 + h) - xfinal(mkb, s0 - h)) / 2h
        tps_out = xfinal(mkb, s0 + x)
        tps_ref = [xfinal(q -> mks(q, k), s0 + x; n=1)[1] for k in K]
        tp1 = [t[1] for t in tps_out]
        tp2 = [t[2] for t in tps_out]
        r2  = [t[2] for t in tps_ref]
        if !is_ctrl
            global bad |= check_d2 ? maximum(abs, tp2 - r2) > 1e-9 : maximum(abs, ad - ref) > 1e-9
        end
        println("  ", label)
        println("    batched Dual d1: ", ad, "   TPS d1: ", tp1)
        println("    lane-by-lane d1: ", ref, "   central diff: ", fd)
        if check_d2
            println("    batched TPS d2/2: ", tp2, "   lane-by-lane d2/2: ", r2)
        end
    end
    check_quad("Kn1L=BatchParam(K), L=s at s=1.0 m (no user arithmetic)",
               s -> Quadrupole(L=s, Kn1L=BatchParam(K)), (s, k) -> Quadrupole(L=s, Kn1L=k), 1.0)
    check_quad("Kn1L=BatchParam(K), L=s at s=1.25 m (control)",
               s -> Quadrupole(L=s, Kn1L=BatchParam(K)), (s, k) -> Quadrupole(L=s, Kn1L=k), 1.25; is_ctrl=true)
    check_quad("Kn1=BatchParam(K), tilt1=s at s=0.0 (no user arithmetic, 2nd order)",
               s -> Quadrupole(L=0.5, Kn1=BatchParam(K), tilt1=s), (s, k) -> Quadrupole(L=0.5, Kn1=k, tilt1=s),
               0.0; check_d2=true)
    check_quad("Kn1=BatchParam(K), tilt1=s at s=0.1 (control)",
               s -> Quadrupole(L=0.5, Kn1=BatchParam(K), tilt1=s), (s, k) -> Quadrupole(L=0.5, Kn1=k, tilt1=s),
               0.1; check_d2=true, is_ctrl=true)
    check_quad("Kn1=s*BatchParam(K) at s=1.0 (explicit scaling)",
               s -> Quadrupole(L=0.5, Kn1=s * BatchParam(K)), (s, k) -> Quadrupole(L=0.5, Kn1=s * k), 1.0)

    # RF cavity with batched voltage divided internally by L (no user arithmetic)
    V = BatchParam([1e6, 2e6])
    const X_rf = [1e-3 2e-4 -5e-4 1e-4 1e-3 2e-3]
    function rf_out(tm, L)
        bl = Branch([Marker(species_ref=e_sp, E_ref=1e9),
                     RFCavity(L=L, voltage=V, rf_frequency=5e8, phi0=0.3, tracking_method=tm),
                     Drift(L=0.3)]).beamlines[1]
        v0 = repeat(X_rf, 2, 1)
        v = L isa TPS64 ? TPS64{GTPSA.Dynamic}[v0[i, j] + zero(L) for i in 1:2, j in 1:6] : v0 .+ zero(L)
        bunch = Bunch(v; p_over_q_ref=bl.p_over_q_ref, species=e_sp, t_ref=zero(L))
        track!(bunch, bl; notify=false)
        return vec(bunch.coords.v)
    end
    for (label, tm, L0, is_ctrl) in (
        ("RFCavity DriftKick,    L=1.0 m",       DriftKick(),            1.0, false),
        ("RFCavity SolenoidKick, L=1.0 m",       SolenoidKick(),         1.0, false),
        ("RFCavity SaganCavity,  L=1.0 m",       SaganCavity(n_cells=2), 1.0, false),
        ("RFCavity SaganCavity,  L=1.2 m (ctrl)", SaganCavity(n_cells=2), 1.2, true),
    )
        ad = ForwardDiff.derivative(L -> rf_out(tm, L), L0)
        tp = [t[1] for t in rf_out(tm, L0 + x)]
        fd = (rf_out(tm, L0 + h) - rf_out(tm, L0 - h)) / 2h
        rel_ad = maximum(abs, ad - fd) / maximum(abs, fd)
        rel_tp = maximum(abs, tp - fd) / maximum(abs, fd)
        is_ctrl || (global bad |= rel_ad > 1e-4 || rel_tp > 1e-4)
        println("  ", rpad(label, 38), @sprintf("Dual rel.err=%.4g  TPS rel.err=%.4g", rel_ad, rel_tp))
    end

    println(bad ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-10-23</span> | BeamTracking 0.8.7 (`65e343f9afda`), BeamTracking main, same tree as the 0.8.7 release, Julia 1.13.2, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-23</span> | BeamTracking 0.8.7 (`65e343f9afda`), BeamTracking main, same tree as the 0.8.7 release, Julia 1.13.2, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-30</span> | BeamTracking 0.8.7 (`d8e45fdc25db`), source (SciBmad 5f0fb83ac889, BeamTracking d8e45fdc25db, Beamlines 35fe0162c72d), Julia 1.13.2, CPU, Float64, one thread |

