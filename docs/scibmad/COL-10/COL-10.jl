# COL-10: IBS statistics are taken before the element's entrance aperture
#
# The intrabeam scattering (IBS) kick of an element takes its bunch statistics before the element's
# entrance aperture acts, so it counts particles that this aperture removes. A particle removed at
# the entrance does not traverse the element, and the same aperture placed in the preceding element
# gives the live-only kick exactly. For 200 protons at 1.000 GeV with horizontal beam size 100.0 µm,
# each representing 1.000 × 10⁴ particles, an outlier at 20 beam sizes removed by a 1.000 m drift's
# entrance aperture changes the largest IBS kick in that drift by 66.02% of the live-only value
# instead of zero. Element offsets do not change the kick.
#
# The script tracks 200 Gaussian-distributed protons, each representing 10⁴ particles, plus an
# outlier at 20 beam sizes through a 1 m drift with deterministic IBS damping only and an entrance
# aperture that removes the outlier, and compares the live kicks with those of the bunch without
# the outlier. As an independent check it moves the same aperture into a preceding drift without
# IBS. Controls offset the drift horizontally, which must leave the kick unchanged, and remove the
# aperture, which leaves the live kicks identical.
using SciBmad, Random
const BT = SciBmad.BeamTracking

Random.seed!(1)
n = 200
sig = [1e-4 1e-5 1e-4 1e-5 1e-3 1e-4]
v0 = randn(n, 6) .* sig
sp = Species("proton")
const W = 1e4                               # macroparticle weight
# Deterministic IBS damping only. Up to BeamTracking 0.9 IBS is switched on through the `Symplectic`
# tracking method; from BeamTracking 0.10 on it is the element's `ibs_model`.
ibs = isdefined(SciBmad, :IBSModel) ? (ibs_model = SciBmad.IBSModel.GaussianDampingOnly,) :
      (tracking_method = SciBmad.Symplectic(ibs_damping_on = true, ibs_fluctuations_on = false),)
drift(; kw...) = Drift(; L = 1.0, ibs..., kw...)
line(eles...) = Beamline(collect(eles), species_ref = sp, E_ref = 1.0e9)
aperture = (x1_limit = -1e-3, x2_limit = 1e-3, y1_limit = -1e-3, y2_limit = 1e-3)  # 10 sigma

function run(v, ln; state = fill(BT.STATE_ALIVE, size(v, 1)))
    b = Bunch(v = copy(v), state = copy(state), weight = W, species = sp, p_over_q_ref = ln.p_over_q_ref)
    BT.track!(b, ln; use_explicit_SIMD = false)
    return b
end
dp(b, v) = b.coords.v[1:n, [2, 4, 6]] .- v[1:n, [2, 4, 6]]   # momentum change of the first n rows
rel(a, r) = maximum(abs, a .- r) / maximum(abs, r)

println("(a) outlier removed by the drift's own entrance aperture; expected 0:")
vo = vcat(v0, 20 .* sig)                   # outlier alive at the entrance, outside the aperture
bA = run(vo, line(drift(; aperture...)))
ref = dp(run(v0, line(drift(; aperture...))), v0)     # live-only kick: the bunch without the outlier
rel_aperture = rel(dp(bA, vo), ref)
println("    max |kick| without the outlier = ", maximum(abs, ref))
println("    outlier state after tracking = ", bA.coords.state[end], " (alive = ", BT.STATE_ALIVE, ")")
println("    max |kick - kick without outlier| / max |kick| = ", rel_aperture)
# Independent check: the same aperture at the entrance of a preceding drift without IBS removes the
# outlier before the IBS drift; the lost row must then not change the live kicks.
bP = run(vo, line(Drift(; L = 1e-3, aperture...), drift()))
refP = dp(run(v0, line(Drift(; L = 1e-3, aperture...), drift())), v0)
println("    recheck: aperture in the preceding drift: outlier state = ", bP.coords.state[end],
        ", max |kick - kick without outlier| / max |kick| = ", rel(dp(bP, vo), refP))
# Control: the same bunch through the drift without the aperture, where the outlier stays alive.
# Identical live kicks mean the statistics never see the aperture.
println("    control: live kicks with vs without the aperture: max |difference| = ",
        maximum(abs, dp(bA, vo) .- dp(run(vo, line(drift())), vo)))

println("(b) control, element offset; expected 0:")
ref0 = dp(run(v0, line(drift())), v0)
for dx in (1e-5, 1e-4)
    println("    x_offset = $dx (", dx / sig[1], " sigma_x): max |kick - aligned| / max |kick| = ",
            rel(dp(run(v0, line(drift(x_offset = dx))), v0), ref0))
end
println(rel_aperture > 1e-6 ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
