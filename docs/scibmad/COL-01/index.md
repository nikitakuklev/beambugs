---
title: "COL-01: IBS throws on lost particles with non-finite coordinates"
hide:
  - toc
---

# COL-01 — IBS throws on lost particles with non-finite coordinates

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Issue | [[gh:https://github.com/bmad-sim/BeamTracking.jl/issues/380]], filed from this evidence |
| Pull request | [[gh:https://github.com/bmad-sim/BeamTracking.jl/pull/381]], filed from this evidence<br>[[gh:https://github.com/bmad-sim/BeamTracking.jl/pull/393]], fix |
| Source | [`BeamTracking.jl/ext/BeamTrackingBeamlinesExt/general_bl.jl:17-22`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/general_bl.jl#L17-L22)<br>[`36-38`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/general_bl.jl#L36-L38)<br>[`39-45`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/general_bl.jl#L39-L45)<br>[`52-54`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/general_bl.jl#L52-L54)<br>[`BeamTracking.jl/src/utils/beam_statistics.jl:16-23`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/utils/beam_statistics.jl#L16-L23)<br>[`41-48`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/utils/beam_statistics.jl#L41-L48)<br>[`SciBmad.jl/julia/src/track.jl:544-545`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/track.jl#L544-L545)<br>[`BeamTracking.jl/src/kernels/ibs_kick.jl:7`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/ibs_kick.jl#L7)<br>[`87-89`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/ibs_kick.jl#L87-L89)<br>[`bmad/multiparticle/beam_utils.f90:1367,1379-1380`](https://github.com/bmad-sim/bmad-ecosystem/blob/19b8afb46a400d12a53a92d616e02359b3b2b71f/bmad/multiparticle/beam_utils.f90#L1367-L1380) |

The intrabeam scattering (IBS) kick gives particles marked lost zero weight in the particle count, centroid and covariance, but multiplies their coordinates by that zero weight, so a lost particle whose coordinates hold NaN or Inf still makes the statistics non-finite. The kernel kicks only live particles, so a lost row must leave the live kicks unchanged whatever its coordinates, as the same row with finite coordinates does. For 200 live protons at 1.000 GeV, each representing 1.000 × 10⁴ particles, one lost particle with NaN or Inf coordinates makes tracking through a 1.000 m drift with IBS throw `SingularException` instead of applying the live-only kick. In direct `track!`, finite lost rows give the live-only kick exactly and an all-lost bunch is skipped; in prepared tracking (used by multi-turn `track`), an all-lost bunch resets all weights to one and throws `SingularException` when the lost rows are non-finite or identical.

Run `julia COL-01.jl`.

??? example "Reproducer: COL-01.jl"

    [Download COL-01.jl](COL-01.jl)

    ```julia
    # COL-01: IBS throws on lost particles with non-finite coordinates
    #
    # The intrabeam scattering (IBS) kick gives particles marked lost zero weight in the particle count,
    # centroid and covariance, but multiplies their coordinates by that zero weight, so a lost particle
    # whose coordinates hold NaN or Inf still makes the statistics non-finite. The kernel kicks only live
    # particles, so a lost row must leave the live kicks unchanged whatever its coordinates, as the same
    # row with finite coordinates does. For 200 live protons at 1.000 GeV, each representing
    # 1.000 × 10⁴ particles, one lost particle with NaN or Inf coordinates makes tracking through a
    # 1.000 m drift with IBS throw `SingularException` instead of applying the live-only kick. In direct
    # `track!`, finite lost rows give the live-only kick exactly and an all-lost bunch is skipped; in
    # prepared tracking (used by multi-turn `track`), an all-lost bunch resets all weights to one and
    # throws `SingularException` when the lost rows are non-finite or identical.
    #
    # The script tracks 200 Gaussian-distributed live protons, each representing 10⁴ particles, through a
    # 1 m drift with deterministic IBS damping only, using both direct `track!` and prepared tracking
    # (`prepare` + `track!(b, chains)`). It tests an extra lost row of NaN or Inf coordinates across no,
    # scalar and per-particle weights in Float64 (and scalar weights in Float32), alongside finite lost
    # rows at 20 standard deviations and at zero as controls. It then tracks an all-lost bunch (0 live
    # particles) with finite spread, NaN and identical coordinates through both direct `track!` and
    # prepared tracking, and evaluates the weighted mean with a NaN lost row at weight zero.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, Random, LinearAlgebra
    const BT = BeamTracking
    const EXT = Base.get_extension(BT, :BeamTrackingBeamlinesExt)

    println("ENV Julia=", VERSION, " BeamTracking=", pkgversion(BT), " Beamlines=", pkgversion(Beamlines))

    Random.seed!(1)
    const N_LIVE = 200
    const SIG = [1e-4, 1e-5, 1e-4, 1e-5, 1e-3, 1e-4]
    const VLIVE = randn(N_LIVE, 6) .* SIG'
    const SP = Species("proton")
    const DRIFT = Drift(L = 1.0, ibs_model = IBSModel.GaussianDampingOnly)
    const LINE = Beamline([DRIFT], species_ref = SP, E_ref = 1.0e9)
    const W = 1e4                               # macroparticle weight: N = W * live rows

    function run_direct(v, state, w)
        b = Bunch(v = copy(v), state = copy(state), weight = w, species = SP, p_over_q_ref = LINE.p_over_q_ref)
        BT.track!(b, LINE; use_explicit_SIMD = false)
        return b
    end

    function run_prepared(v, state, w)
        b = Bunch(v = copy(v), state = copy(state), weight = w, species = SP, p_over_q_ref = LINE.p_over_q_ref)
        chains = EXT.prepare(b, LINE)
        BT.track!(b, chains; use_explicit_SIMD = false)
        return b
    end

    dp(b, v0) = b.coords.v[1:N_LIVE, [2, 4, 6]] .- v0[:, [2, 4, 6]]

    weights64 = (("none", nothing, nothing), ("scalar", W, W), ("per-particle", fill(W, N_LIVE + 1), fill(W, N_LIVE)))
    live_state = fill(BT.STATE_ALIVE, N_LIVE)
    ext_state = vcat(live_state, BT.STATE_LOST)

    failed_direct = 0
    failed_prepared_nonfinite = 0
    failed_prepared_all_lost = 0

    for (mode, runner) in (("direct", run_direct), ("prepared", run_prepared))
        ref = Dict(name => dp(runner(VLIVE, live_state, wr), VLIVE) for (name, _, wr) in weights64)
        for (label, row) in (("NaN", fill(NaN, 1, 6)), ("Inf", fill(Inf, 1, 6)),
                             ("20 sigma (control)", 20 .* SIG'), ("zeros (control)", zeros(1, 6)))
            is_ctrl = occursin("control", label)
            for (name, w, _) in weights64
                result = try
                    b = runner(vcat(VLIVE, row), ext_state, w)
                    err = maximum(abs, dp(b, VLIVE) .- ref[name]) / maximum(abs, ref[name])
                    is_ctrl && @assert err == 0.0
                    "max |dp - dp(row removed)| / max |dp| = $err"
                catch err
                    is_ctrl && rethrow()
                    if mode == "direct"
                        global failed_direct += 1
                    else
                        global failed_prepared_nonfinite += 1
                    end
                    first(sprint(showerror, err), 75)
                end
                println(mode, " Float64 lost row of ", label, ", weight ", name, ": ", result, "   (expected 0)")
            end
        end
    end

    # Float32 check with scalar weight for both direct and prepared tracking.
    v32 = Float32.(VLIVE)
    row_ctrl32 = Float32.(20 .* SIG')
    for (mode, runner) in (("direct", run_direct), ("prepared", run_prepared))
        ref32 = dp(runner(v32, live_state, Float32(W)), v32)
        for (label, row) in (("NaN", fill(NaN32, 1, 6)), ("Inf", fill(Inf32, 1, 6)),
                             ("20 sigma (control)", row_ctrl32))
            is_ctrl = occursin("control", label)
            result = try
                b = runner(vcat(v32, row), ext_state, Float32(W))
                err = maximum(abs, dp(b, v32) .- ref32) / maximum(abs, ref32)
                is_ctrl && @assert err == 0.0f0
                "max |dp - dp(row removed)| / max |dp| = $err"
            catch err
                is_ctrl && rethrow()
                first(sprint(showerror, err), 75)
            end
            println(mode, " Float32 lost row of ", label, ", weight scalar: ", result, "   (expected 0)")
        end
    end

    # All-lost bunch (0 live particles): direct track! skips IBS; prepared tracking resets weights to 1
    # and throws SingularException when lost rows are NaN or identical.
    lost_state = fill(BT.STATE_LOST, N_LIVE)
    all_lost_cases = (
        ("finite spread", VLIVE, false),
        ("NaN", fill(NaN, N_LIVE, 6), true),
        ("identical rows", repeat([1e-3 0.0 0.0 0.0 0.0 0.0], N_LIVE), true),
    )
    for (mode, runner) in (("direct", run_direct), ("prepared", run_prepared))
        for (label, v, expect_prep_throw) in all_lost_cases
            result = try
                b = runner(v, lost_state, W)
                @assert isequal(b.coords.v, v)
                "ok (unchanged)"
            catch err
                mode == "direct" && rethrow()
                !expect_prep_throw && rethrow()
                global failed_prepared_all_lost += 1
                first(sprint(showerror, err), 75)
            end
            println(mode, " Float64 all-lost bunch, ", label, ": ", result, "   (expected unchanged)")
        end
    end

    # The statistics give the lost row zero weight, and the weighted mean multiplies its coordinates by
    # that weight: 0 * NaN = NaN in IEEE arithmetic.
    w0 = vcat(fill(W, N_LIVE), 0.0)
    mu, _ = BT.mean_and_cov(vcat(VLIVE, fill(NaN, 1, 6)), w0, BT.CPU())
    println("weighted mean with the NaN lost row at weight 0 = ", collect(mu))

    reproduced = failed_direct == 6 && failed_prepared_nonfinite == 6 && failed_prepared_all_lost == 2
    println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), source, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), source, Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), source, Julia 1.13.2, CPU, Float64, serial |

