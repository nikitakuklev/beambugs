---
title: "COL-04: twiss(spin=true) fails when the spin axis is exactly vertical"
hide:
  - toc
---

# COL-04 — `twiss(spin=true)` fails when the spin axis is exactly vertical

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-10-22 on NonlinearNormalForm release [v0.5.3](https://github.com/bmad-sim/NonlinearNormalForm.jl/tree/v0.5.3) (`7e40539`) |
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with NonlinearNormalForm release [v0.7.0](https://github.com/bmad-sim/NonlinearNormalForm.jl/tree/v0.7.0) (`e21cf88`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/NonlinearNormalForm.jl/pull/84]], fix |
| Source | [`NonlinearNormalForm.jl/src/normal.jl:219-227`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/7e40539857368faf9784736ad29c8f0ae6e70a23/src/normal.jl#L219-L227)<br>[`SciBmad.jl/src/twiss/twiss.jl:518-536`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/twiss/twiss.jl#L518-L536)<br>[`SciBmad.jl/src/twiss/twiss.jl:117`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/twiss/twiss.jl#L117)<br>[`352`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/twiss/twiss.jl#L358)<br>[`756-762`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/twiss/twiss.jl#L762-L768)<br>[`forest/code/Ci_tpsa.f90:13369-13381`](https://github.com/bmad-sim/bmad-ecosystem/blob/19b8afb46a400d12a53a92d616e02359b3b2b71f/forest/code/Ci_tpsa.f90#L13369-L13381) |

`twiss(spin=true)` fails for a ring whose closed-orbit spin axis is exactly vertical, because the normal-form step that aligns this axis divides by zero. In a flat ring the one-turn spin motion is a regular rotation about the vertical by 2π·aγ, where a is the magnetic anomaly and γ the Lorentz factor, and directly tracked spin quaternions agree with that analytic rotation. For electrons with γ = 100.0 in a ring of 40 identical combined-function bends, spin Twiss throws `InexactError` instead of returning a spin tune of magnitude 0.1160. Orbital Twiss succeeds, and tilting one bend by 1.000 × 10⁻⁹ rad makes spin Twiss succeed; roundoff-sized departures from vertical can also hide the failure.

Run `julia COL-04.jl`.

??? example "Reproducer: COL-04.jl"

    [Download COL-04.jl](COL-04.jl)

    ```julia
    # COL-04: `twiss(spin=true)` fails when the spin axis is exactly vertical
    #
    # `twiss(spin=true)` fails for a ring whose closed-orbit spin axis is exactly vertical, because the
    # normal-form step that aligns this axis divides by zero. In a flat ring the one-turn spin motion is
    # a regular rotation about the vertical by 2π·aγ, where a is the magnetic anomaly and γ the Lorentz
    # factor, and directly tracked spin quaternions agree with that analytic rotation. For electrons
    # with γ = 100.0 in a ring of 40 identical combined-function bends, spin Twiss throws `InexactError`
    # instead of returning a spin tune of magnitude 0.1160. Orbital Twiss succeeds, and tilting one bend
    # by 1.000 × 10⁻⁹ rad makes spin Twiss succeed; roundoff-sized departures from vertical can also
    # hide the failure.
    #
    # The script imports `BeamTracking`, `Beamlines`, `NonlinearNormalForm`, `GTPSA`, `TPSAInterface`
    # and `AtomicAndPhysicalConstants` directly. It builds a flat ring of 40 identical combined-function
    # `SBend`s for electrons at γ = 100, tracks one turn with spin directly to verify exact zeros in
    # q_x and q_z against the analytic rotation by 2π·aγ about y, then tracks a 6-variable order-2 TPS
    # one-turn `DAMap` (`nv = 5, np = 1`) and runs orbital and spin `NonlinearNormalForm.normal`
    # (extracting the spin tune with `-atan(real(r.q.q2), real(r.q.q0)) / pi`, as SciBmad's `twiss`
    # does). As a control, it tilts one bend by 10⁻⁹ rad and verifies agreement in spin tune and
    # chromatic derivative.
    using BeamTracking, Beamlines, NonlinearNormalForm, GTPSA, AtomicAndPhysicalConstants, LinearAlgebra, Printf
    import NonlinearNormalForm as NNF, TPSAInterface as TI
    const BT = BeamTracking
    BLAS.set_num_threads(1)

    function main()
        @printf("ENV Julia=%s NonlinearNormalForm=%s BeamTracking=%s Beamlines=%s GTPSA=%s threads=%d\n",
                VERSION, pkgversion(NNF), pkgversion(BT), pkgversion(Beamlines), pkgversion(GTPSA), Threads.nthreads())

        sp = Species("electron"); gam = 100.0; m0 = massof(sp); a = gyromagnetic_anomaly(sp); ag = a * gam
        tm = isdefined(BT, :Symplectic) ?
            (tracking_method = BT.Symplectic(order = 4, n_steps = 4, fringe_at = Fringe.NoEnd),) :
            (tracking_method = BendKick(order = 4), n_steps = 4, fringe_at = Fringe.NoEnd)
        mk(tl) = SBend(; L = 2pi * 10 / 40, angle = 2pi / 40, Kn1 = -0.003, tilt_ref = tl, tm...)
        ring = Beamline([mk(0.0) for _ in 1:40], species_ref = sp, E_ref = gam * m0)

        # Direct single-particle spin tracking on the closed orbit.
        b_sp = Bunch(v = zeros(1, 6), spin = true, species = sp, p_over_q_ref = ring.p_over_q_ref)
        BT.track!(b_sp, ring; use_KA = false, use_explicit_SIMD = false)
        q = vec(b_sp.coords.q)
        println("tracked one-turn quaternion = ", q)
        println("analytic (rotation 2*pi*a*gamma about y) = ", [cos(pi * ag), 0.0, -sin(pi * ag), 0.0])
        println("exact zeros in q_x, q_z: ", q[2] == 0.0 && q[4] == 0.0)
        println("expected spin tune magnitude frac(a*gamma) = ", mod(ag, 1))

        # One-turn 6-variable order-2 TPS map about the closed orbit (nv = 5, np = 1 coasting delta = x6).
        desc = Descriptor(6, 2)
        X = vars(desc)
        z0 = 0 * X[1]
        function oneturn_map(bl)
            b = Bunch(v = reshape([copy(t) for t in X], 1, 6),
                      q = [1 + z0  z0  0 * z0  0 * z0],
                      species = bl.species_ref, p_over_q_ref = bl.p_over_q_ref)
            BT.track!(b, bl; use_KA = false, use_explicit_SIMD = false)
            return DAMap(v = vec(b.coords.v), q = vec(b.coords.q), nv = 5, np = 1)
        end

        function extract_spin_tune(m)
            an = normal(m)
            cm = c_map(m)
            r = inv(cm) ∘ inv(an) ∘ m ∘ an ∘ cm
            # Same formula as SciBmad's `_a_r_tunes`: Q_spin = -atan(real(r.q.q2), real(r.q.q0)) / pi.
            Q = -atan(real(r.q.q2), real(r.q.q0)) / pi
            tr = maximum(TI.norm_tps.((r.q.q1, r.q.q3)))
            return TI.scalar(Q), TI.geti(Q, 6), tr
        end

        m = oneturn_map(ring)
        q0 = TI.scalar.([m.q[i] for i in 1:4])
        @printf("closed orbit residual = %.3e   TPS exact zeros in q1, q3: %s\n",
                maximum(abs, TI.scalar.(m.v[1:5])), string(q0[2] == 0.0 && q0[4] == 0.0))

        # Orbital normal form succeeds.
        m_orb = DAMap(v = m.v, nv = 5, np = 1)
        a_orb = normal(m_orb)
        c_orb = c_map(m_orb)
        r_orb = inv(c_orb) ∘ inv(a_orb) ∘ m_orb ∘ a_orb ∘ c_orb
        q1 = mod(-angle(TI.geti(r_orb.v[1], 1)) / (2pi), 1)
        q2 = mod(-angle(TI.geti(r_orb.v[3], 3)) / (2pi), 1)
        println("orbital normal succeeds: q1=", q1, ", q2=", q2)

        # Spin normal form on the flat ring.
        reproduced = false
        try
            nu0, dnu_ddelta, tr = extract_spin_tune(m)
            @printf("flat ring spin normal: qspin = %.17g + %.17g * delta   transverse_residual = %.3e   expected_mag = %.17g\n",
                    nu0, dnu_ddelta, tr, mod(ag, 1))
            if abs(abs(nu0) - mod(ag, 1)) >= 1e-12 || tr >= 1e-12
                reproduced = true
            end
        catch err
            reproduced = true
            st = stacktrace(catch_backtrace())
            k = findfirst(f -> occursin("normal.jl", string(f.file)), st)
            println("flat ring spin normal: ", typeof(err), ": ", sprint(showerror, err)[1:min(end, 80)])
            isnothing(k) || println("  thrown from ", st[k].func, " at ", basename(string(st[k].file)), ":", st[k].line)
        end

        # Independent recheck: tilt one of the 40 bends by 1e-9 rad.
        ring2 = Beamline([mk(1e-9); [mk(0.0) for _ in 1:39]], species_ref = sp, E_ref = gam * m0)
        m2 = oneturn_map(ring2)
        nu2, dnu2, tr2 = extract_spin_tune(m2)
        @printf("recheck: perturbed ring (tilt=1e-9) q1=%.3e q3=%.3e  qspin = %.17g + %.17g * delta  transverse_residual = %.3e\n",
                TI.scalar(m2.q[2]), TI.scalar(m2.q[4]), nu2, dnu2, tr2)
        @assert abs(abs(nu2) - mod(ag, 1)) < 1e-12 && tr2 < 1e-12

        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), source, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), source, Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), source, Julia 1.13.2, CPU, Float64, serial |

