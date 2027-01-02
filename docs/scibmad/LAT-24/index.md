---
title: "LAT-24: A ForwardDiff or GTPSA scalar combined with a Float32 BatchParam throws"
hide:
  - toc
---

# LAT-24 — A ForwardDiff or GTPSA scalar combined with a Float32 `BatchParam` throws

| | |
|---|---|
| Code | [SciBmad](../index.md) · Lattice and API |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Source | [`BeamTracking.jl/src/batch.jl:83-90`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L83-L90)<br>[`:86`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L86)<br>[`:88`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L88)<br>[`:105`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L105)<br>[`:114`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L114)<br>[`:144`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L144)<br>[`:155`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L155)<br>[`:176`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L176)<br>[`:186`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L186)<br>[`:208`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L208)<br>[`:213`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L213)<br>[`:224-225`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L224-L225)<br>[`:239`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L239)<br>[`:244`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/batch.jl#L244)<br>[`BeamTracking.jl/ext/BeamTrackingBeamlinesExt/utils_bl.jl:164-165`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L164-L165)<br>[`:188-189`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L188-L189)<br>[`BeamTracking.jl/src/kernel.jl:15-17`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernel.jl#L15-L17) |

Combining a ForwardDiff `Dual` or GTPSA power-series scalar with a Float32 or Float16 array-backed `BatchParam` raises a `MethodError` during precision lowering (`eltype(batch).(x)`): `Dual(2.0, 1.0) * BatchParam(Float32[1, -2])`, Float32 `Dual` scalars, zero-scalar and nonzero GTPSA series, and `+`, `-`, `*`, `/` and `^` all fail. Tracking triggers this path without user arithmetic when differentiating a quadrupole with `Kn1L = BatchParam(Float32[0.3, 0.6])` at length L = 1.25 m, or batched `Kn1` with a differentiated tilt at 0.1 rad. The same scalars with a Float64 batch produce the lane-wise result (`[2, −4]`, derivatives `[1, −2]`). Multiplication and division at scalar value 1 instead bypass lowering through the `≈ 1` shortcut.

Run `julia LAT-24.jl`.

??? example "Reproducer: LAT-24.jl"

    [Download LAT-24.jl](LAT-24.jl)

    ```julia
    # LAT-24: A ForwardDiff or GTPSA scalar combined with a Float32 `BatchParam` throws
    #
    # Combining a ForwardDiff `Dual` or GTPSA power-series scalar with a Float32 or Float16
    # array-backed `BatchParam` raises a `MethodError` during precision lowering (`eltype(batch).(x)`):
    # `Dual(2.0, 1.0) * BatchParam(Float32[1, -2])`, Float32 `Dual` scalars, zero-scalar and nonzero
    # GTPSA series, and `+`, `-`, `*`, `/` and `^` all fail. Tracking triggers this path without user
    # arithmetic when differentiating a quadrupole with `Kn1L = BatchParam(Float32[0.3, 0.6])` at
    # length L = 1.25 m, or batched `Kn1` with a differentiated tilt at 0.1 rad. The same scalars with
    # a Float64 batch produce the lane-wise result (`[2, −4]`, derivatives `[1, −2]`). Multiplication
    # and division at scalar value 1 instead bypass lowering through the `≈ 1` shortcut.
    #
    # The script combines BatchParam(Float32[1, -2]) with Float64 and Float32 ForwardDiff Dual scalars
    # and with nonzero and zero-scalar GTPSA series across +, -, *, / and ^, plus a Float16 batch,
    # comparing against lane-wise arithmetic and Float64-batch / Float64-scalar controls. It also
    # checks that multiplication and division at scalar value 1 bypass lowering through the ≈ 1
    # shortcut, and tracks a quadrupole with Kn1L = BatchParam(Float32[0.3, 0.6]) at differentiated L =
    # 1.25 m and with batched Kn1 at differentiated tilt1 = 0.1 rad without user arithmetic.
    using BeamTracking, Beamlines
    import GTPSA, ForwardDiff
    using BeamTracking: track!
    using GTPSA: Descriptor, TPS64, vars

    const D = ForwardDiff.Dual
    const e_sp = Species("electron")
    x = vars(Descriptor(1, 1))[1]
    b32 = Float32[1, -2]; bp32 = BatchParam(b32)
    attempt(f) = try
        f()
    catch e
        "ERROR " * first(split(sprint(showerror, e), '\n'))
    end
    fmt(v) = v isa Vector{<:TPS64} ? map(t -> (t[0], t[1]), v) : v

    # For a Float32 or Float16 batch, batch_num_lower converts the scalar with eltype(batch).(scalar),
    # which has no method for a Dual or a TPS.
    bad = false
    println("(a) Scalar operations with Float32 and Float16 BatchParams (expected: lane-wise values)")
    cases = (
        ("Dual(2.0, 1.0) * bp32",  D(2.0, 1.0), (s, b) -> s * b, b32),
        ("Dual(2.0, 1.0) + bp32",  D(2.0, 1.0), (s, b) -> s + b, b32),
        ("Dual(2.0, 1.0) - bp32",  D(2.0, 1.0), (s, b) -> s - b, b32),
        ("bp32 / Dual(2.0, 1.0)",  D(2.0, 1.0), (s, b) -> b / s, b32),
        ("bp32_pos ^ Dual(2,1)",   D(2.0, 1.0), (s, b) -> b ^ s, Float32[1, 2]),
        ("Dual(2f0, 1f0) * bp32",  D(2f0, 1f0), (s, b) -> s * b, b32),
        ("Dual(0.0, 1.0) + bp32",  D(0.0, 1.0), (s, b) -> s + b, b32),
        ("(2 + x) * bp32",         2 + x,       (s, b) -> s * b, b32),
        ("x + bp32 (zero scalar)", x,           (s, b) -> s + b, b32),
        ("x * bp32 (zero scalar)", x,           (s, b) -> s * b, b32),
        ("Dual(2,1) * Float16 bp", D(2.0, 1.0), (s, b) -> s * b, Float16[1, -2]),
    )
    for (name, s, op, arr) in cases
        r = attempt(() -> op(s, BatchParam(arr)).batch)
        e = map(bi -> op(s, bi), arr) # lane-wise scalar arithmetic
        global bad |= r isa String
        println("  ", rpad(name, 25), "observed ", r)
        println("  ", " "^25, "expected lane-wise ", fmt(e))
    end

    # Scalars with value 1 bypass batch_num_lower via the ≈ 1 shortcut (LAT-23) instead of throwing
    println("  bypass at 1: Dual(1,1)*bp32 = ", (D(1.0, 1.0) * bp32).batch,
            "; (1+x)*bp32 = ", ((1 + x) * bp32).batch)

    # Controls: Float64 scalar lowers to Float32 as intended; Float64 batch passes Dual and TPS through
    println("  controls: 2.0 * bp32 = ", (2.0 * bp32).batch, " (", eltype((2.0 * bp32).batch), ")",
            "; Dual(2,1) * Float64 bp = ", (D(2.0, 1.0) * BatchParam([1.0, -2.0])).batch,
            "; (2+x) * Float64 bp = ", fmt(((2 + x) * BatchParam([1.0, -2.0])).batch))

    # (b) Tracking without user arithmetic: internal np/L and n*cos(2*tilt) hit batch_num_lower
    println("(b) Tracking a Float32 batched quadrupole without user arithmetic")
    function xfinal(ele, s)
        bl = Beamline([ele, Drift(L=1.0)]; species_ref=e_sp, E_ref=1e9)
        v0 = repeat([1e-3 0.0 0.0 0.0 0.0 0.0], 2, 1)
        v = s isa TPS64 ? TPS64{GTPSA.Dynamic}[v0[i, j] + zero(s) for i in 1:2, j in 1:6] : v0 .+ zero(s)
        bunch = Bunch(v; p_over_q_ref=bl.p_over_q_ref, species=e_sp, t_ref=zero(s))
        track!(bunch, bl)
        return bunch.coords.v[:, 1]
    end
    K32 = Float32[0.3, 0.6]; h = 1e-4
    for (name, mk, s0) in (
        ("Kn1L=bp32, L=s at 1.25 m",    s -> Quadrupole(L=s, Kn1L=BatchParam(K32)),           1.25),
        ("Kn1=bp32, tilt1=s at 0.1 rad", s -> Quadrupole(L=0.5, Kn1=BatchParam(K32), tilt1=s), 0.1),
    )
        r_ad = attempt(() -> ForwardDiff.derivative(s -> xfinal(mk(s), s), s0))
        r_tp = attempt(() -> [t[1] for t in xfinal(mk(s0 + x), x)])
        fd = (xfinal(mk(s0 + h), 0.0) - xfinal(mk(s0 - h), 0.0)) / 2h # central-difference reference
        global bad |= (r_ad isa String) || (r_tp isa String)
        println("  ", name)
        println("    Dual: ", r_ad)
        println("    TPS:  ", r_tp)
        println("    expected (central diff): ", fd)
    end

    println(bad ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-23</span> | BeamTracking 0.8.7 (`65e343f9afda`), BeamTracking main, same tree as the 0.8.7 release, with the proposed fix for LAT-05 applied, Julia 1.13.2, CPU |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-23</span> | BeamTracking 0.8.7 (`65e343f9afda`), BeamTracking main, same tree as the 0.8.7 release, Julia 1.13.2, CPU, serial |

