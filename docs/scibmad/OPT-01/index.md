---
title: "OPT-01: Open-line twiss from a_initial ignores the initial transverse orbit v0"
hide:
  - toc
---

# OPT-01 — Open-line `twiss` from `a_initial` ignores the initial transverse orbit `v0`

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on SciBmad commit [`10ee7eb`](https://github.com/bmad-sim/SciBmad.jl/commit/10ee7ebb700e), committed 2026-12-30 |
| Pull request | [[gh:https://github.com/bmad-sim/SciBmad.jl/pull/172]], fix |
| Source | [`julia/src/twiss/twiss.jl:310-321`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/julia/src/twiss/twiss.jl#L310-L321)<br>[`twiss.jl:335`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/julia/src/twiss/twiss.jl#L335)<br>[`twiss.jl:381`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/julia/src/twiss/twiss.jl#L381)<br>[`twiss.jl:508-509`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/julia/src/twiss/twiss.jl#L508-L509)<br>[`twiss.jl:848-854`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/julia/src/twiss/twiss.jl#L848-L854)<br>[`twiss.jl:139-146`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/julia/src/twiss/twiss.jl#L139-L146)<br>[`src/twiss/twiss.jl:472-480`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/twiss/twiss.jl#L472-L480)<br>[`twiss.jl:505-509`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/twiss/twiss.jl#L505-L509)<br>[`twiss_operators.jl:531`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/twiss/twiss_operators.jl#L531)<br>[`twiss.jl:247-251`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/twiss/twiss.jl#L247-L251)<br>[`twiss.jl:111-116`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/twiss/twiss.jl#L111-L116)<br>[`twiss.jl:248`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/twiss/twiss.jl#L248) |

An open-line `twiss` started from an initial normalizing map `a_initial` ignores the transverse orbit given by the `v0` keyword or by `a_initial.v0`, although the docstring says `v0` overrides the orbit expansion origin of `a_initial`; the optics are computed about the zero orbit. For 1 GeV/c electrons through a 0.2 m sextupole (K₂ = 50 m⁻³) and a 1 m drift, started at x = 10 mm from a normalizing map with β₁ = 1 m, `twiss` returns x = 0 and β₁ = 2.440 m at the end instead of 9.452 mm and 2.208 m, the tracked orbit and the β₁ of its tracked Jacobian. Periodic runs, including coasting runs at a momentum offset `delta0`, are unaffected.

Run `julia OPT-01.jl`.

??? example "Reproducer: OPT-01.jl"

    [Download OPT-01.jl](OPT-01.jl)

    ```julia
    # OPT-01: Open-line `twiss` from `a_initial` ignores the initial transverse orbit `v0`
    #
    # An open-line `twiss` started from an initial normalizing map `a_initial` ignores the transverse
    # orbit given by the `v0` keyword or by `a_initial.v0`, although the docstring says `v0` overrides
    # the orbit expansion origin of `a_initial`; the optics are computed about the zero orbit. For 1
    # GeV/c electrons through a 0.2 m sextupole (K₂ = 50 m⁻³) and a 1 m drift, started at x = 10 mm from
    # a normalizing map with β₁ = 1 m, `twiss` returns x = 0 and β₁ = 2.440 m at the end instead of
    # 9.452 mm and 2.208 m, the tracked orbit and the β₁ of its tracked Jacobian. Periodic runs,
    # including coasting runs at a momentum offset `delta0`, are unaffected.
    #
    # The script runs coasting `twiss` at δ₀ = ±0.01 on a periodic cell of thin quadrupoles and 1 m
    # drifts for 1 GeV/c electrons, whose closed orbit is zero at every δ, and compares q₁, β₁ and `pz`
    # with thin-lens matrices that use the exact-drift chromatic length L/(1+δ) and with the ForwardDiff
    # Jacobian of `track` at δ₀. It then starts open-line runs from normalizing maps given as
    # `a_initial`, with an x offset in `v0` or in `a_initial.v0`: on the cell from the periodic map with
    # δ₀ = 0.01 and x = 1 mm, and on a sextupole line with x = 10 mm, where it compares the end orbit
    # and β₁ with tracking. As a control, the same offset placed in the constant part of the map gives
    # the tracked values.
    using SciBmad, LinearAlgebra
    const FD = SciBmad.ForwardDiff
    num(x) = x isa AmplitudeDependentValue ? getterm(x) : x

    # The closed orbit of this cell is x = px = y = py = 0 at every δ, so only δ itself changes the
    # optics.
    qf = Multipole(Kn1L = 0.8); qd = Multipole(Kn1L = -0.7); d = Drift(L = 1.0)
    bl = Beamline([qf, d, qd, d], species_ref = Species("electron"), pc_ref = 1e9)

    # Thin-lens matrices in normalized px, kicks normalized to p0, drifts with the exact-drift chromatic
    # length L/(1+δ).
    D(δ) = [1.0 1 / (1 + δ); 0 1]
    K(k) = [1.0 0; -k 1]
    M(δ) = D(δ) * K(-0.7) * D(δ) * K(0.8)              # horizontal, start of qf
    tunebeta(m) = (mu = acos(tr(m) / 2); (mu / 2pi, m[1, 2] / sin(mu)))

    bad = false
    for δ in (-0.01, 0.01)
        tw = twiss(bl, rf_on = false, delta0 = δ, cols = ["beta1", "pz"])
        qa, ba = tunebeta(M(δ))
        jac = FD.jacobian(v -> vec(track(bl, v0 = reshape(v, 1, 6)).v[turn=1, particle=1]), [0, 0, 0, 0, 0, δ])
        qt, bt = tunebeta(jac[1:2, 1:2])
        println("delta0=$δ  observed q1=", num(tw.q1), " beta1=", tw.beta1[1], " pz=", tw.pz[1])
        println("            analytic q1=", qa, " beta1=", ba, " pz=", δ)
        println("            tracking-Jacobian q1=", qt, " beta1=", bt,
                "  |analytic-tracking|=", max(abs(qa - qt), abs(ba - bt)))
        global bad |= abs(num(tw.q1) - qa) > 1e-6 || abs(tw.pz[1] - δ) > 1e-12
    end
    q00, _ = tunebeta(M(0.0)); println("on-momentum analytic q1=", q00)

    # a_initial branch: start an open-line Twiss from the periodic normalizing map,
    # requesting δ=0.01 and a 1 mm x offset of the expansion origin.
    tw0 = twiss(bl, rf_on = false, cols = ["a"], as_taylor_series = true)
    a = tw0.a[1]
    tw1 = twiss(bl, rf_on = false, a_initial = a, delta0 = 0.01, v0 = [1e-3 0.0 0.0 0.0 0.0 0.01], cols = ["x", "pz", "beta1"])
    println("a_initial + delta0=0.01, v0 x=1e-3: observed x[1]=", tw1.x[1], " pz[1]=", tw1.pz[1],
            " beta1[end]=", tw1.beta1[end], "; expected x[1]=1e-3, pz[1]=0.01")
    bad |= abs(tw1.pz[1] - 0.01) > 1e-12 || abs(tw1.x[1] - 1e-3) > 1e-12

    # Orbit-dependent optics: a 0.2 m sextupole (K2 = 50 m^-3) and a 1 m drift, started at x0 = 10 mm
    # from the identity normalizing map (β1 = 1 m, α1 = 0). Expected: the tracked orbit, and β1(end) =
    # M11² + M12² from the ForwardDiff Jacobian M of `track` at x0. The orbit is given as `a_initial.v0`,
    # as the `v0` keyword, and (control) as the constant part of the map, which is the convention of
    # the normalizing maps twiss returns.
    sl = Beamline([Sextupole(Kn2 = 50.0, L = 0.2), Drift(L = 1.0)], species_ref = Species("electron"), pc_ref = 1e9)
    x0 = 1e-2
    X = vars(Descriptor([1, 1, 1, 1, 1, 1], 1))
    Xc = copy.(X); Xc[1] += x0
    cases = (("a_initial.v0 x=1e-2", (a_initial = DAMap(v = copy.(X), v0 = [x0, 0, 0, 0, 0], nv = 5, np = 1),)),
             ("v0 keyword x=1e-2  ", (a_initial = DAMap(v = copy.(X), v0 = zeros(5), nv = 5, np = 1), v0 = [x0 0.0 0.0 0.0 0.0 0.0])),
             ("control: constant  ", (a_initial = DAMap(v = Xc, v0 = zeros(5), nv = 5, np = 1),)))
    xt = track(sl, v0 = [x0 0.0 0.0 0.0 0.0 0.0]).x[turn=1, particle=1]
    Ms = FD.jacobian(v -> vec(track(sl, v0 = reshape(v, 1, 6)).v[turn=1, particle=1]), [x0, 0, 0, 0, 0, 0])
    bt = Ms[1, 1]^2 + Ms[1, 2]^2
    println("sextupole line, tracking from x0=1e-2: x(end)=", xt, " beta1(end)=", bt, "   (zero orbit: beta1(end)=1+1.2^2=", 1 + 1.2^2, ")")
    for (lab, kw) in cases
        t = twiss(sl; rf_on = false, cols = ["x", "beta1"], kw...)
        ok = abs(t.x[end] - xt) < 1e-12 && abs(t.beta1[end] - bt) < 1e-9
        println("  ", lab, ": observed x(end)=", t.x[end], " beta1(end)=", t.beta1[end], ok ? "  (agrees)" : "  (differs)")
        global bad |= !ok
    end
    println(bad ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), release sources, Julia 1.13.2, CPU, Float64 |
| Found | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), release sources, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), release sources, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), release sources, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), release sources, Julia 1.13.2, CPU, Float64 |

