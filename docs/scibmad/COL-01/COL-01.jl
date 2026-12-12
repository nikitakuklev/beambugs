# COL-01: IBS throws on lost particles with non-finite coordinates
#
# The intrabeam scattering (IBS) kick gives particles marked lost zero weight in the particle count,
# centroid and covariance, but multiplies their coordinates by that zero weight, so a lost particle
# whose coordinates hold NaN or Inf still makes the statistics non-finite. The kernel kicks only live
# particles, so a lost row must leave the live kicks unchanged whatever its coordinates, as the same
# row with finite coordinates does. For 200 live protons at 1.000 GeV, each representing
# 1.000 × 10⁴ particles, one lost particle with NaN or Inf coordinates makes tracking through a
# 1.000 m drift with IBS throw `SingularException` instead of applying the live-only kick. Lost rows
# with finite coordinates, at any distance, give the live-only kick exactly.
#
# The script tracks 200 Gaussian-distributed live protons, each representing 10⁴ particles, through a
# 1 m drift with deterministic IBS damping only, once with an extra lost row of NaN or of Inf
# coordinates, for no, a scalar and per-particle weights, and compares with the bunch without that
# row. As controls, a lost row 20 standard deviations out and a lost row of zeros must give the
# live-only kick. It also evaluates the weighted mean that the statistics use, with the lost row at
# zero weight, to show where the non-finite value enters.
using SciBmad, Random, LinearAlgebra
const BT = SciBmad.BeamTracking

Random.seed!(1)
n = 200
sig = [1e-4, 1e-5, 1e-4, 1e-5, 1e-3, 1e-4]
vlive = randn(n, 6) .* sig'
sp = Species("proton")
# Deterministic IBS damping only. Up to BeamTracking 0.9 IBS is switched on through the `Symplectic`
# tracking method; from BeamTracking 0.10 on it is the element's `ibs_model`.
drift = isdefined(SciBmad, :IBSModel) ? Drift(L = 1.0, ibs_model = SciBmad.IBSModel.GaussianDampingOnly) :
        Drift(L = 1.0, tracking_method = SciBmad.Symplectic(ibs_damping_on = true, ibs_fluctuations_on = false))
line = Beamline([drift], species_ref = sp, E_ref = 1.0e9)
const W = 1e4                               # macroparticle weight: N = W * live rows

function run(v, w)
    state = vcat(fill(BT.STATE_ALIVE, n), fill(BT.STATE_LOST, size(v, 1) - n))
    b = Bunch(v = copy(v), state = state, weight = w, species = sp, p_over_q_ref = line.p_over_q_ref)
    BT.track!(b, line; use_explicit_SIMD = false)
    return b
end
dp(b) = b.coords.v[1:n, [2, 4, 6]] .- vlive[:, [2, 4, 6]]   # IBS momentum change of the live rows
weights = (("none", nothing, nothing), ("scalar", W, W), ("per-particle", fill(W, n + 1), fill(W, n)))
ref = Dict(name => dp(run(vlive, wr)) for (name, _, wr) in weights)   # live-only kicks, row removed

failed = 0
for (label, row) in (("NaN", fill(NaN, 1, 6)), ("Inf", fill(Inf, 1, 6)),
                     ("20 sigma (control)", 20 .* sig'), ("zeros (control)", zeros(1, 6)))
    for (name, w, _) in weights
        result = try
            b = run(vcat(vlive, row), w)
            "max |dp - dp(row removed)| / max |dp| = $(maximum(abs, dp(b) .- ref[name]) / maximum(abs, ref[name]))"
        catch err
            occursin("control", label) || (global failed += 1)
            first(sprint(showerror, err), 75)
        end
        println("lost row of ", label, ", weight ", name, ": ", result, "   (expected 0)")
    end
end
# The statistics give the lost row zero weight, and the weighted mean multiplies its coordinates by
# that weight: 0 * NaN = NaN in IEEE arithmetic.
w0 = vcat(fill(W, n), 0.0)
mu, _ = BT.mean_and_cov(vcat(vlive, fill(NaN, 1, 6)), w0, BT.CPU())
println("weighted mean with the NaN lost row at weight 0 = ", collect(mu))
println(failed > 0 ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
