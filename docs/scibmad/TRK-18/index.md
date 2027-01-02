---
title: "TRK-18: GTPSA differentiation drops the derivative at a zero bend face angle e1 or e2"
hide:
  - toc
---

# TRK-18 — GTPSA differentiation drops the derivative at a zero bend face angle `e1` or `e2`

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P1 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-10-23 on BeamTracking release [v0.8.7](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.8.7) (`65e343f`) |
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/BeamTracking.jl/pull/411]], fix |
| Source | [src/kernels/fringe.jl:13](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/fringe.jl#L13)<br>[:17](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/fringe.jl#L17)<br>[:63](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/fringe.jl#L63)<br>[:67](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/fringe.jl#L67)<br>[ext/BeamTrackingBeamlinesExt/utils_bl.jl:82–89](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L82-L89)<br>[symplectic_bl.jl:147](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/symplectic_bl.jl#L147)<br>[symplectic_bl.jl:190](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/symplectic_bl.jl#L190)<br>[symplectic_bl.jl:239](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/symplectic_bl.jl#L239)<br>[symplectic_bl.jl:268](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/symplectic_bl.jl#L268)<br>[symplectic_bl.jl:306](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/symplectic_bl.jl#L306)<br>[symplectic_bl.jl:403](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/symplectic_bl.jl#L403)<br>[symplectic_bl.jl:425](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/symplectic_bl.jl#L425)<br>[symplectic_bl.jl:459](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/symplectic_bl.jl#L459)<br>[symplectic_bl.jl:558](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/symplectic_bl.jl#L558)<br>[symplectic_bl.jl:599](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/symplectic_bl.jl#L599)<br>[src/kernels/bend_kick.jl:37–39](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/src/kernels/bend_kick.jl#L37-L39)<br>[src/kernels/fringe.jl:13](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/src/kernels/fringe.jl#L13)<br>[src/kernels/fringe.jl:17](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/src/kernels/fringe.jl#L17)<br>[src/kernels/fringe.jl:63](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/src/kernels/fringe.jl#L63)<br>[src/kernels/fringe.jl:67](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/src/kernels/fringe.jl#L67)<br>[ext/BeamTrackingBeamlinesExt/utils_bl.jl:115–116](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L115-L116)<br>[src/operators.jl:116–118](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/operators.jl#L116-L118) |

Differentiating tracking with GTPSA, the truncated power series package behind SciBmad's Taylor maps, with respect to a bend face angle `e1` or `e2` whose nominal value is zero silently returns zero for its first-order response. Finite differences of floating-point tracking and ForwardDiff derivatives establish the response: for a 5.000 GeV electron entering a 0.5000 m bend of curvature 0.02000 m⁻¹ at horizontal offset 13.00 mm, the GTPSA derivative of the exit normalized horizontal momentum with respect to `e1` is 0 instead of 2.599 × 10⁻⁴ rad⁻¹. Tilts, skew strengths and the bend reference tilt keep their derivatives, and ForwardDiff and floating-point tracking are unaffected.

Run `julia TRK-18.jl`.

??? example "Reproducer: TRK-18.jl"

    [Download TRK-18.jl](TRK-18.jl)

    ```julia
    # TRK-18: GTPSA differentiation drops the derivative at a zero bend face angle `e1` or `e2`
    #
    # Differentiating tracking with GTPSA, the truncated power series package behind SciBmad's Taylor
    # maps, with respect to a bend face angle `e1` or `e2` whose nominal value is zero silently returns
    # zero for its first-order response. Finite differences of floating-point tracking and ForwardDiff
    # derivatives establish the response: for a 5.000 GeV electron entering a 0.5000 m bend of curvature
    # 0.02000 m⁻¹ at horizontal offset 13.00 mm, the GTPSA derivative of the exit normalized horizontal
    # momentum with respect to `e1` is 0 instead of 2.599 × 10⁻⁴ rad⁻¹. Tilts, skew strengths and the
    # bend reference tilt keep their derivatives, and ForwardDiff and floating-point tracking are
    # unaffected.
    #
    # The script tracks a 5 GeV electron through one element at a time (default method unless stated)
    # and differentiates the six exit coordinates with respect to an angle a at a = 0 with ForwardDiff
    # and GTPSA. The angle is a quadrupole `tilt1` of either sign or skew strength, a dipole `tilt0`, a
    # `BendKick` dipole-plus-sextupole `tilt0`, an `SBend` `tilt_ref`, `e1` or `e2`, or a separator `etilt0`.
    # Each derivative is compared with a four-point finite difference of floating-point tracking; the
    # quadrupole's alignment tilt is the control, and ForwardDiff at a = 10⁻⁹ shows that the derivative
    # is lost only at exactly zero.
    using BeamTracking, Beamlines, GTPSA, ForwardDiff, AtomicAndPhysicalConstants
    const sp = Species("electron")
    const R = Beamlines.E_to_R(sp, 5e9)
    const v0 = [0.013 0.021 -0.009 -0.017 0.025 0.08]
    const NE = Fringe.NoEnd
    function trackv(ele, z)
        b = Bunch(v0 .+ z, species=sp, p_over_q_ref=R)
        track!(b, Beamline([ele], species_ref=sp, p_over_q_ref=R))
        return vec(b.coords.v)
    end
    const X = vars(Descriptor(1, 1))[1]
    fd4(f, h) = (f(-2h) - 8f(-h) + 8f(h) - f(2h)) / (12h)    # independent: Float tracking only
    bad = false
    println(rpad("element, angle a", 50), rpad("max|FD|", 12), rpad("|ForwardDiff - FD|", 20), rpad("|GTPSA - FD|", 16), "|ForwardDiff at 1e-9 - FD|")
    # On BeamTracking 0.8 the builders constructed the frame-rotation quaternion only if !(angle ≈ 0),
    # and the curved-bend fringe applies e1, e2 only if they are nonzero. GTPSA 1's isapprox and ==
    # compared only the scalar part, so a knob on a nominally zero angle took the no-rotation (no-face)
    # branch; a ForwardDiff Dual with value ±0 took the ≈ branch for one sign of its partial. The angle
    # of a straight multipole is atan2(ks, kn) of the tilted strengths. BeamTracking 0.10.4 checked
    # rotations with `exactly_zero` (isequal for a TPS), BeamTracking 0.10.5 added `has_face` in
    # src/kernels/fringe.jl, and BeamTracking 0.11 / GTPSA 2 compares all TPS coefficients with ==.
    for (name, mk, defect) in (
            ("Quadrupole, tilt1 = a  (MatrixKick)", a -> Quadrupole(L=0.2, Kn1=0.5 + zero(a), tilt1=a), true),
            ("Quadrupole, tilt1 = -a (MatrixKick)", a -> Quadrupole(L=0.2, Kn1=0.5 + zero(a), tilt1=-a), true),
            ("Quadrupole, Kn1 = 0.5, Ks1 = a  (MatrixKick)", a -> Quadrupole(L=0.2, Kn1=0.5 + zero(a), Ks1=a), true),
            ("Quadrupole, alignment tilt = a (control)", a -> Quadrupole(L=0.2, Kn1=0.5 + zero(a), tilt=a), false),
            ("Kn0 = 0.01, tilt0 = a  (BendKick)", a -> LatElement(L=0.2, Kn0=0.01 + zero(a), tilt0=a, tracking_method=BendKick()), true),
            ("Kn0 + Kn2, BendKick NoEnd, tilt0 = a", a -> LatElement(L=0.2, Kn0=0.3 + zero(a), Kn2=0.8, tilt0=a,
                                                                     tracking_method=BendKick(), fringe_at=NE), true),
            ("SBend, tilt_ref = a  (BendKick)", a -> SBend(L=0.5, g=0.02, Kn0=0.02 + zero(a), tilt_ref=a), true),
            ("SBend, e1 = a  (fringe.jl)", a -> SBend(L=0.5, g=0.02, Kn0=0.02 + zero(a), e1=a), true),
            ("SBend, e2 = a  (fringe.jl)", a -> SBend(L=0.5, g=0.02, Kn0=0.02 + zero(a), e2=a), true),
            ("En0 = 1e6 V/m, etilt0 = a  (Exact)", a -> LatElement(L=0.2, En0=1e6 + zero(a), etilt0=a, tracking_method=Exact()), true))
        f(a) = trackv(mk(a), zero(a))
        fd = fd4(f, 1e-4)
        ad = ForwardDiff.derivative(f, 0.0)
        tp = map(t -> t[1], f(X))
        ad9 = ForwardDiff.derivative(a -> f(a + 1e-9), 0.0)
        ea, et, e9 = maximum(abs, ad - fd), maximum(abs, tp - fd), maximum(abs, ad9 - fd)
        defect && (global bad |= max(ea, et) > 1e-6 * maximum(abs, fd))
        println(rpad(name, 50), rpad(round(maximum(abs, fd); sigdigits=6), 12), rpad(round(ea; sigdigits=4), 20),
                rpad(round(et; sigdigits=4), 16), round(e9; sigdigits=4))
        startswith(name, "SBend, e1") && println("    d(exit coordinates)/de1: finite difference ", fd, ", GTPSA ", tp)
    end
    q1 = trackv(Quadrupole(L=0.2, Kn1=0.5, tilt1=0.01), 0.0); q2 = trackv(Quadrupole(L=0.2, Kn1=0.5, tilt=0.01), 0.0)
    println("recheck: Float tilt1 = 0.01 and alignment tilt = 0.01 agree to ", maximum(abs, q1 - q2))
    println(bad ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-23</span> | BeamTracking 0.8.7 (`65e343f9afda`), release sources, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-23</span> | BeamTracking 0.8.7 (`65e343f9afda`), release sources, Julia 1.13.2, CPU, Float64 |

