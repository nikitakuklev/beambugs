---
title: "COL-06: track_spin does not validate a matrix initial spin"
hide:
  - toc
---

# COL-06 — `track_spin` does not validate a matrix initial spin

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2027-01-02 on SciBmad commit [`10ee7eb`](https://github.com/bmad-sim/SciBmad.jl/commit/10ee7ebb700e), committed 2026-12-30 |
| Source | [`SciBmad.jl/julia/src/track.jl:874-925`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/track.jl#L874-L925)<br>[`track.jl:851-853`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/track.jl#L851-L853)<br>[`track.jl:879-880`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/track.jl#L879-L880)<br>[`track.jl:899-909`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/track.jl#L899-L909) |

The postprocessing helper `track_spin`, which applies tracked spin quaternions to initial spins, accepts an initial-spin matrix of the wrong shape and silently returns wrong spins that are not unit vectors. Its documented input is one three-component row per particle, and identity quaternions must return those spins unchanged; column-major indexing of the misshaped matrix predicts the wrong result. For four particles, a transposed 3×4 matrix is accepted and turns the fourth spin from the intended (0.6000, 0.8000, 0) into (0, 0, 0.6000), shortening it from length 1.000 to 0.6000 instead of rejecting the shape. An undersized 1×3 row matrix `[0 1 0]` is likewise accepted and reads past the end of the array under `@inbounds`, corrupting 3 of 4 spins (8 of 9 for nine particles) while correctly shaped input works.

Run `julia COL-06.jl`.

??? example "Reproducer: COL-06.jl"

    [Download COL-06.jl](COL-06.jl)

    ```julia
    # COL-06: `track_spin` does not validate a matrix initial spin
    #
    # The postprocessing helper `track_spin`, which applies tracked spin quaternions to initial spins,
    # accepts an initial-spin matrix of the wrong shape and silently returns wrong spins that are not
    # unit vectors. Its documented input is one three-component row per particle, and identity
    # quaternions must return those spins unchanged; column-major indexing of the misshaped matrix
    # predicts the wrong result. For four particles, a transposed 3×4 matrix is accepted and turns the
    # fourth spin from the intended (0.6000, 0.8000, 0) into (0, 0, 0.6000), shortening it from length
    # 1.000 to 0.6000 instead of rejecting the shape. An undersized 1×3 row matrix `[0 1 0]` is likewise
    # accepted and reads past the end of the array under `@inbounds`, corrupting 3 of 4 spins (8 of 9
    # for nine particles) while correctly shaped input works.
    #
    # The script first passes four initial spins with identity quaternions to `track_spin`, once
    # correctly shaped (4×3, one row per particle) and once transposed (3×4, memory-safe because every
    # read stays inside the 12-element buffer), checking the returned spins and lengths against Julia's
    # column-major linear indexing. It then passes an undersized 1×3 row matrix `[0.0 1.0 0.0]` for
    # N = 4 and N = 9 particles, alongside correctly shaped N×3 matrix and length-3 vector controls, to
    # demonstrate the unchecked out-of-bounds read under `@inbounds`.
    using SciBmad, LinearAlgebra

    println("ENV Julia=", VERSION, " SciBmad=", pkgversion(SciBmad))

    # Part 1: transposed (3, 4) matrix for 4 particles (in-bounds, memory-safe).
    n = 4
    q = zeros(n, 4, 1); q[:, 1, 1] .= 1.0                 # identity rotation for every particle
    S = [1.0 0 0; 0 1.0 0; 0 0 1.0; 0.6 0.8 0]            # intended initial spins, one row each
    s_ok = track_spin(q, S)
    @assert [s_ok[i, :, 1] for i in 1:n] == [S[i, :] for i in 1:n]

    # A matrix s0 must have size (n_particles, 3). The matrix branch of track_spin! re-checks
    # size(s, 1) == size(q, 1) instead of the shape of s0, and _rotate_spin! reads s0[i, 1:3] under
    # @inbounds. Expected: an AssertionError, or output identical to the correctly shaped input.
    local s_bad
    accepted_transposed = try
        global s_bad = track_spin(q, permutedims(S))       # (3, 4): wrong shape
        true
    catch err
        println("transposed (3, 4) rejected: ", typeof(err)); false
    end
    println("correct input   s[:, :, 1] = ", [s_ok[i, :, 1] for i in 1:n])
    if accepted_transposed
        println("transposed input accepted, s[:, :, 1] = ", [s_bad[i, :, 1] for i in 1:n])
        println("unit-length check of returned spins: ", [round(norm(s_bad[i, :, 1]), digits = 6) for i in 1:n])
    end
    # Independent recheck: column-major prediction s[i, j] = vec(M)[i + 3(j-1)] for M = permutedims(S).
    lin = vec(permutedims(S))
    pred4 = [lin[4 + 3 * (j - 1)] for j in 1:3]
    println("recheck: predicted particle-4 spin from linear indexing = ", pred4)
    accepted_transposed && @assert s_bad[4, :, 1] == pred4

    # Part 2: undersized (1, 3) row matrix [0.0 1.0 0.0] for N = 4 and N = 9 particles.
    # Column-major indexing reads vec(s0)[i + j - 1], so i >= 2 reads shifted elements and past the end.
    oob_corrupted = true
    for N in (4, 9)
        qd = zeros(N, 4, 1, 1); qd[:, 1, :, :] .= 1.0
        s_mat_ctrl = track_spin(qd, repeat([0.0 1.0 0.0], N))[:, :, 1, 1]
        s_vec_ctrl = track_spin(qd, [0.0, 1.0, 0.0])[:, :, 1, 1]
        @assert all(i -> s_mat_ctrl[i, :] == [0.0, 1.0, 0.0], 1:N)
        @assert all(i -> s_vec_ctrl[i, :] == [0.0, 1.0, 0.0], 1:N)

        local s_row
        acc = try
            s_row = track_spin(qd, [0.0 1.0 0.0])[:, :, 1, 1]
            true
        catch err
            println("1x3 row N=", N, " rejected: ", typeof(err))
            false
        end
        if acc
            bad = count(i -> s_row[i, :] != [0.0, 1.0, 0.0], 1:N)
            norms = [norm(s_row[i, :]) for i in 1:N]
            println("1x3 row [0 1 0] N=", N, ": accepted; ", bad, " of ", N,
                    " spins wrong; particle 2 sx,sy = (", s_row[2, 1], ", ", s_row[2, 2],
                    "); |s| in [", minimum(norms), ", ", maximum(norms), "]")
            global oob_corrupted &= (bad >= 1 && s_row[2, 1] == 1.0 && s_row[2, 2] == 0.0)
        else
            global oob_corrupted = false
        end
    end

    println(accepted_transposed && s_bad != s_ok && oob_corrupted ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), source, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), source, Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), source, Julia 1.13.2, CPU, Float64, serial |

