# TRK-15: `SciBmadStandard` docstring names a nonexistent `Yoshida` integrator
#
# The docstring of the default tracking method `SciBmadStandard` says that elements without an exact
# map use "the symplectic integrator `Yoshida(order=4, num_steps=1)`". No `Yoshida` type exists in
# SciBmad, Beamlines or BeamTracking, and no tracking method has a `num_steps` field. The default
# method maps to `Symplectic` with keyword `n_steps`, at order 2 for exact bodies and order 4
# otherwise. A user who copies the documented method gets an `UndefVarError`; tracking itself is
# unaffected.
#
# The script reads the `SciBmadStandard` docstring of the loaded Beamlines and checks whether
# `Yoshida` is defined in SciBmad, Beamlines or BeamTracking. It reports the defect while the
# docstring names `Yoshida` and no such name is defined, so its verdict reflects the build it runs on.
# Beamlines 0.12 removed `SciBmadStandard` and `Symplectic`; the script then reads the docstrings of
# every tracking method Beamlines defines and reports any that names a `Yoshida(...)` call.
using SciBmad
const BL = SciBmad.Beamlines
const BT = SciBmad.BeamTracking

const METHODS = (:SciBmadStandard, :Symplectic, :DriftKick, :MatrixKick, :BendKick, :SolenoidKick,
                 :Implicit, :Exact, :SaganCavity, :RK4)
docof(n) = replace(string(Core.eval(@__MODULE__, :(@doc BL.$n))), r"\s+" => " ")
present = [n for n in METHODS if isdefined(BL, n)]
println("tracking methods defined in Beamlines: ", join(present, ", "))
println("SciBmadStandard defined: ", isdefined(BL, :SciBmadStandard))
doc_yoshida = isdefined(BL, :SciBmadStandard) && occursin("Yoshida(order=4, num_steps=1)", docof(:SciBmadStandard))
println("SciBmadStandard docstring names Yoshida(order=4, num_steps=1): ", doc_yoshida)
calls = [n for n in present if occursin(r"Yoshida\(", docof(n))]
println("tracking-method docstrings naming a Yoshida(...) call: ", isempty(calls) ? "none" : join(calls, ", "))
# Control that the docstrings are read: the symplectic methods describe their `opt_scheme = false`
# integrator as "the standard Yoshida scheme", a scheme name, not a binding.
isdefined(BL, :DriftKick) && println("control: DriftKick docstring mentions the Yoshida scheme: ", occursin("Yoshida scheme", docof(:DriftKick)))
defined = isdefined(SciBmad, :Yoshida) || isdefined(BL, :Yoshida) || isdefined(BT, :Yoshida)
println("Yoshida defined in SciBmad, Beamlines or BeamTracking: ", defined)
println((doc_yoshida || !isempty(calls)) && !defined ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
