---
title: "OPT-12: Spin normal form gives NaN for absent spin rotation and loses near-vertical tilts"
hide:
  - toc
---

# OPT-12 — Spin normal form gives NaN for absent spin rotation and loses near-vertical tilts

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-05 on NonlinearNormalForm release [v0.5.5](https://github.com/bmad-sim/NonlinearNormalForm.jl/tree/v0.5.5) (`c9eeff4`) |
| Pull request | [[gh:https://github.com/bmad-sim/NonlinearNormalForm.jl/pull/84]], fix |
| Source | [`src/normal.jl:219-228`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/normal.jl#L219-L228)<br>[`normal.jl:219-224`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/7e40539857368faf9784736ad29c8f0ae6e70a23/src/normal.jl#L219-L224)<br>[`normal.jl:217`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/normal.jl#L217)<br>[`forest/code/Ci_tpsa.f90:13369-13383`](https://github.com/bmad-sim/bmad-ecosystem/blob/19b8afb46a400d12a53a92d616e02359b3b2b71f/forest/code/Ci_tpsa.f90#L13369-L13383)<br>[`:13342`](https://github.com/bmad-sim/bmad-ecosystem/blob/19b8afb46a400d12a53a92d616e02359b3b2b71f/forest/code/Ci_tpsa.f90#L13342) |

NonlinearNormalForm's spin normal form throws `InexactError: Float64(NaN + NaN*im)` when the closed-orbit map has no spin rotation (quaternion q = ±1): the step that aligns the spin axis with ŷ divides by the zero length of the rotation axis, although every axis is then invariant and the normal form is the identity. For a straight cell of thin quadrupoles, `twiss(spin=true)` fails this way instead of returning the spin tune 0. The alignment angle, taken with `acos`, also loses small tilts: for a synthetic map that rotates spin by 0.6 rad about an axis 1e-9 rad from ŷ, the spin tune 0.09549 is correct but the normal form keeps a transverse quaternion component of 2.955e-10 instead of 0. Axes exactly along ±ŷ normalize correctly.

Run `julia OPT-12.jl`.

??? example "Reproducer: OPT-12.jl"

    [Download OPT-12.jl](OPT-12.jl)

    ```julia
    # OPT-12: Spin normal form gives NaN for absent spin rotation and loses near-vertical tilts
    #
    # NonlinearNormalForm's spin normal form throws `InexactError: Float64(NaN + NaN*im)` when the
    # closed-orbit map has no spin rotation (quaternion q = ±1): the step that aligns the spin axis with
    # ŷ divides by the zero length of the rotation axis, although every axis is then invariant and the
    # normal form is the identity. For a straight cell of thin quadrupoles, `twiss(spin=true)` fails
    # this way instead of returning the spin tune 0. The alignment angle, taken with `acos`, also loses
    # small tilts: for a synthetic map that rotates spin by 0.6 rad about an axis 1e-9 rad from ŷ, the
    # spin tune 0.09549 is correct but the normal form keeps a transverse quaternion component of
    # 2.955e-10 instead of 0. Axes exactly along ±ŷ normalize correctly.
    #
    # The script builds a stable uncoupled `Descriptor(6, 1)` map whose spin quaternion (cos θ, sin θ
    # n), θ = 0.3, rotates spin by 2θ about the axis n, normalizes it with n exactly along ŷ (control)
    # and tilted by 1e-9 rad, and prints the transverse quaternion part left after normalization, which
    # should be 0. It computes the spin tune of the same map without spin rotation, which should be 0,
    # and runs `twiss(rf_on=false, spin=true)` for 1 GeV/c electrons on a straight cell of thin
    # quadrupoles, whose one-turn spin map is the identity.
    using SciBmad, LinearAlgebra
    const TI = SciBmad.TI
    d = Descriptor(6, 1); init = TI.InitGTPSA{GTPSA.Dynamic,Descriptor}(dynamic_descriptor = d)
    R(q) = [cospi(2q) sinpi(2q); -sinpi(2q) cospi(2q)]
    A = zeros(6, 6); for (j, q) in enumerate([0.21, 0.31, 0.07]); A[2j-1:2j, 2j-1:2j] = R(q); end
    θ = 0.3
    # Spin quaternion (cos θ, sin θ·n), a rotation by 2θ about the axis n = (sin ε, cos ε, 0), ε from ŷ
    spinmap(θ, ε) = DAMap(init = init, nv = 6, v_matrix = A, q = [cos(θ), sin(θ) * sin(ε), sin(θ) * cos(ε), 0.0])
    res(f) = try f() catch err; "ERROR " * first(split(sprint(showerror, err), '\n')) end
    # The normal form rotates n0 = vect(q)/|vect(q)| onto ŷ by α = acos(n0y) about a horizontal axis.
    # With no spin rotation (q = ±1) vect(q) = 0, so n0 = 0/0 = NaN, although every axis is invariant and
    # the normal form is the identity (spin tune 0). Near ŷ, acos(n0y) loses the tilt: n0y = cos ε
    # rounds to 1 for ε ≲ 1e-8, so the normalized map keeps a transverse quaternion part ≈ sin θ·ε
    # instead of 0.
    function normalized(m)
        a = normal(m); r = inv(a) ∘ m ∘ a
        return scalar(r.q.q0), hypot(scalar(r.q.q1), scalar(r.q.q3))  # (cos of half the spin tune angle, transverse part)
    end
    rv = res(() -> normalized(spinmap(θ, 0.0)))
    rt = res(() -> normalized(spinmap(θ, 1e-9)))
    rn = res(() -> SciBmad._a_r_tunes(spinmap(0.0, 0.0))[3][4])
    println("control, axis exactly +y: normalized (q0, transverse) = ", rv, "   expected (", cos(θ), ", 0)")
    println("axis tilted 1e-9 rad    : normalized (q0, transverse) = ", rt, "   expected (", cos(θ), ", 0)")
    println("axis tilted 1e-9 rad    : spin tune = ", scalar(SciBmad._a_r_tunes(spinmap(θ, 1e-9))[3][4]),
            "   expected |ν| = 2θ/2π = ", 2θ / 2pi)
    println("no spin rotation (q = 1): spin tune -> ", rn isa String ? rn : scalar(rn), "   expected 0")
    # Public path: twiss(spin=true) on a straight cell of thin quadrupoles, whose one-turn spin map is
    # the identity at every orbit.
    qf = Multipole(Kn1L = 0.8); qd = Multipole(Kn1L = -0.7); dr = Drift(L = 1.0)
    bl = Beamline([qf, dr, qd, dr], species_ref = Species("electron"), pc_ref = 1e9)
    q = track(bl, v0 = zeros(1, 6), spin = true).q[turn=1, particle=1]
    rs = res(() -> twiss(bl, rf_on = false, spin = true).qspin)
    println("twiss(spin=true), straight cell: closed-orbit q = ", q, " -> ", rs, "   expected qspin = 0")
    bad = rn isa String || rs isa String || rt isa String || rt[2] > 1e-15
    println(bad ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), release sources, Julia 1.13.2, CPU, Float64; SciBmad 0.6.0 (62399f930847) for the twiss path |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), release sources, Julia 1.13.2, CPU, Float64; SciBmad 0.6.0 (62399f930847) for the twiss path |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), release sources, Julia 1.13.2, CPU, Float64; SciBmad 0.6.0 (62399f930847) for the twiss path |

