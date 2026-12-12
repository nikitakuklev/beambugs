# LAT-15: GPU batch documentation assigns a raw array instead of a `BatchParam`
#
# The GPU example of the batch documentation assigns a raw `CuArray` of quadrupole strengths to
# `fodo.context.K1`, but only a `BatchParam` is expanded into per-particle values, and any other
# value passes through unchanged. The CPU examples on the same page wrap the array in `BatchParam`,
# and a source search finds no GPU-array conversion in Beamlines or BeamTracking. Run on the CPU
# with an ordinary array in place of the `CuArray`, the page's FODO cell fails with `MethodError: no
# method matching ^(::Vector{Float64}, ::Int64)`, while the same strengths wrapped in `BatchParam`
# track.
#
# Setup: `SCIBMAD_SOURCE` set to a clone of bmad-sim/SciBmad.jl at the commit of the build under
# test; the script reads the batch documentation page from the clone.
#
# The script reads the GPU example's assignment to `fodo.context.K1` from the batch documentation
# page. It builds the page's FODO cell, with quadrupole strengths `Kn1` = ±K1 and ten values of K1
# from 0.1 to 0.55, and tracks it once with `BatchParam(K)` and once with the documented assignment
# applied to a plain CPU array K, which takes the same path as the `CuArray`. The documented
# assignment should behave as the `BatchParam` scan; a bare plain array is also tracked as an
# observation. No GPU is used.
using SciBmad
haskey(ENV, "SCIBMAD_SOURCE") || error("set SCIBMAD_SOURCE to a SciBmad.jl clone at the commit of the build under test")
page = joinpath(ENV["SCIBMAD_SOURCE"], "docs", "src", "batch.md")
isfile(page) || error("documentation page not found at $page")
lines = readlines(page)
k = findfirst(l -> occursin("CuArray", l) && occursin("context.K1", l), lines)
isnothing(k) && error("no assignment of a CuArray to context.K1 in $page")
wraps = occursin(r"=\s*BatchParam\(", lines[k])
println("GPU example, docs/src/batch.md line $k: ", strip(lines[k]), "  (wrapped in BatchParam: ", wraps, ")")

@elements begin
  qf = Quadrupole(Kn1=DefExpr(c -> c.K1), L=0.4)
  d = Drift(L=0.5)
  qd = Quadrupole(Kn1=DefExpr(c -> -c.K1), L=0.4)
end
fodo = Beamline([qf, d, qd, d], E_ref=18e9, species_ref=Species("electron"))
K = collect(range(start=0.1, stop=0.55, length=10))
v0 = repeat([1e-3 0 0 0 0 1e-3], 10, 1)
function xfinal(K1)
    fodo.context.K1 = K1
    try
        track(fodo; v0=v0).x[turn=1]
    catch e
        "ERROR: " * first(split(sprint(showerror, e), '\n'))
    end
end
xb = xfinal(BatchParam(K))
println("BatchParam(K):        x = ", xb)
# Only a BatchParam is lowered to per-particle values; any other value passes through unchanged, and no
# GPU-array conversion exists in Beamlines or BeamTracking, so a CPU array takes the same path as a CuArray.
xd = xfinal(wraps ? BatchParam(K) : K)  # the documented GPU assignment, with a CPU array
println("documented pattern:   x = ", xd)
println("raw array K:          x = ", xfinal(K))
println("expected (doc): the documented assignment behaves as the BatchParam scan")
println(xd == xb ? "NOT REPRODUCED" : "DEFECT REPRODUCED")
