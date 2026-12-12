# TRK-28: `SaganCavity` rejects a cavity whose RF is off
#
# Tracking an `RFCavity` that uses the `SaganCavity` method raises "SaganCavity Tracking through
# element … without RFParams is undefined" whenever its RF is off: at zero voltage, with
# `rf_on=false` in `track` or `twiss`, or with `RFParams` in the element's `ignore_params`. The
# documented `rf_on=false` option ignores the RF parameters of every cavity, and under
# `SolenoidKick` and `DriftKick` the same cavity then tracks as a field-free drift, agreeing with
# the analytic drift map to roundoff. A ring containing such a cavity therefore cannot compute the
# coasting-beam tunes or chromaticity, which the `twiss` documentation says require `rf_on=false`.
# With its RF on, the cavity tracks normally.
#
# The script places a 0.5000 m `RFCavity` after a 1.000 m drift in a 5.000 GeV electron line and
# tracks one particle with the cavity at zero voltage, with `track(...; rf_on=false)` at 1.000 MV,
# and with `RFParams` in the cavity's `ignore_params`, under `SaganCavity` (multi-cell and single-kick)
# and under `SolenoidKick` and `DriftKick`. It compares each result with the analytic drift map over
# 1.500 m, and computes the tunes of a 20-cell FODO ring containing the cavity with
# `twiss(ring; rf_on=false)` against the same ring with the cavity replaced by a drift. Tracking the
# `SaganCavity` with RF on is the control.
using SciBmad, Printf

const electron = Species("electron")
const E_ref = 5e9       # total reference energy [eV]
const Lc = 0.5          # cavity length [m]
const Ld = 1.0          # drift before the cavity [m]
const v_in = [1e-3 2e-4 -5e-4 1e-4 2e-3 1e-3]   # x px y py z pz

cavity(tm; voltage) = RFCavity(L=Lc, voltage=voltage, rf_frequency=5e8,
                               zero_phase=PhaseRef.AboveTransition, tracking_method=tm)
line(cav) = Beamline([Drift(L=Ld), cav]; E_ref=E_ref, species_ref=electron)
exit_coords(bl; kw...) = vec(track(bl; v0=copy(v_in), verbose=false, kw...).v[turn=1])

# Field-free drift of length s in (x, px, y, py, z, pz) with pz = δ = P/P₀ − 1 and z = −βc(t − t₀):
# x += s px/ps, y += s py/ps, z += s (β/β₀ − (1+δ)/ps), ps = √((1+δ)² − px² − py²).
function drift_map(v, s)
    x, px, y, py, z, d = v
    m = massof(electron)
    P0 = sqrt(E_ref^2 - m^2)
    ps = sqrt((1 + d)^2 - px^2 - py^2)
    beta0 = P0 / E_ref
    beta = (1 + d) * P0 / hypot((1 + d) * P0, m)
    return [x + s * px / ps, px, y + s * py / ps, py, z + s * (beta / beta0 - (1 + d) / ps), d]
end

function attempt(f)
    try
        return f()
    catch err
        return String(first(split(sprint(showerror, err), '\n')))
    end
end

function ring(cell_end)
    qf, qd, d = Quadrupole(L=0.5, Kn1=0.36), Quadrupole(L=0.5, Kn1=-0.36), Drift(L=1.0)
    b = SBend(L=2.0, g_ref=2pi/40/2.0, Kn0=2pi/40/2.0)
    elements = Any[]
    for _ in 1:20
        append!(elements, [qf, d, b, d, qd, d, b, d])
    end
    push!(elements, cell_end)
    return Beamline(elements; E_ref=E_ref, species_ref=electron)
end
tunes(t) = (t.q1[end], t.q2[end])

function main()
    println("SciBmad ", pkgversion(SciBmad), ", BeamTracking ", pkgversion(SciBmad.BeamTracking),
            ", Beamlines ", pkgversion(SciBmad.Beamlines), ", Julia ", VERSION)
    expected = drift_map(vec(v_in), Ld + Lc)
    sagan_rejects = true
    others_drift = true
    cases = (("voltage=0", tm -> exit_coords(line(cavity(tm; voltage=0.0)))),
             ("voltage=1 MV, rf_on=false", tm -> exit_coords(line(cavity(tm; voltage=1e6)); rf_on=false)),
             ("voltage=1 MV, ignore_params=[RFParams]",
              tm -> (c = cavity(tm; voltage=1e6); push!(c.ignore_params, RFParams); exit_coords(line(c)))))
    for (label, run) in cases
        for (name, tm) in (("SaganCavity()", SaganCavity()), ("SaganCavity(n_cells=0)", SaganCavity(n_cells=0)),
                           ("SolenoidKick()", SolenoidKick()), ("DriftKick()", DriftKick()))
            r = attempt(() -> run(tm))
            if r isa String
                println("$label $name: ERROR $r")
                sagan_rejects &= tm isa SaganCavity && occursin("without RFParams is undefined", r)
                others_drift &= tm isa SaganCavity
            else
                err = maximum(abs, r .- expected)
                @printf("%s %s: max |v - analytic drift| = %.3e\n", label, name, err)
                sagan_rejects &= !(tm isa SaganCavity)
                others_drift &= err <= 1e-15
            end
        end
    end

    # Coasting optics: twiss with rf_on=false; the expected tunes are those of the ring whose
    # cavity is a drift of the same length.
    q_drift = tunes(twiss(ring(Drift(L=Lc)); at=[1]))
    @printf("twiss expected (cavity replaced by Drift): q1=%.10f q2=%.10f\n", q_drift...)
    twiss_ok = true
    for (name, tm) in (("SaganCavity()", SaganCavity()), ("SolenoidKick()", SolenoidKick()))
        r = attempt(() -> tunes(twiss(ring(cavity(tm; voltage=1e6)); rf_on=false, at=[1])))
        if r isa String
            println("twiss rf_on=false $name: ERROR $r")
            sagan_rejects &= tm isa SaganCavity && occursin("without RFParams is undefined", r)
        else
            @printf("twiss rf_on=false %s: q1=%.10f q2=%.10f\n", name, r...)
            twiss_ok &= maximum(abs, r .- q_drift) < 1e-9
            sagan_rejects &= !(tm isa SaganCavity)
        end
    end

    # Control: with RF on, the SaganCavity tracks and agrees with SolenoidKick on the energy gain.
    on = Dict(name => attempt(() -> exit_coords(line(cavity(tm; voltage=1e6))))
              for (name, tm) in (("SaganCavity()", SaganCavity()), ("SolenoidKick()", SolenoidKick())))
    control = !(on["SaganCavity()"] isa String) && isapprox(on["SaganCavity()"][6], on["SolenoidKick()"][6]; rtol=1e-5)
    @printf("CONTROL rf on, voltage=1 MV: pz SaganCavity %s, SolenoidKick %s\n",
            on["SaganCavity()"] isa String ? on["SaganCavity()"] : @sprintf("%.6e", on["SaganCavity()"][6]),
            @sprintf("%.6e", on["SolenoidKick()"][6]))

    println(sagan_rejects && others_drift && twiss_ok && control ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
end

main()
