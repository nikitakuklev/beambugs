---
title: "OPT-34: Full-circle dynamic-aperture scans abort during analysis"
hide:
  - toc
---

# OPT-34 — Full-circle dynamic-aperture scans abort during analysis

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-28 on SciBmad commit [`5f0fb83`](https://github.com/bmad-sim/SciBmad.jl/commit/5f0fb83ac889), committed 2026-10-15 |
| Status | **Fixed upstream**: not reproduced on 2026-12-05 with SciBmad release [v0.9.1](https://github.com/bmad-sim/SciBmad.jl/tree/v0.9.1) (`b93a922`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/SciBmad.jl/pull/172]], fix |
| Source | [`src/dynamic_aperture.jl:189`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/dynamic_aperture.jl#L189)<br>[`:193`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/dynamic_aperture.jl#L193)<br>[`:32-33`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/dynamic_aperture.jl#L32-L33) |

`dynamic_aperture` with a polar scan range outside [−π, π], such as `theta_lims=(0, 2π)` or (2π, 3π), aborts after tracking with `Something went wrong with the analysis`. The cause is a sanity check that compares the principal angle `atan(y, x)` with the requested angle as given. Directions are periodic modulo 2π, the docstring does not restrict the range, and the same scan over (−π, π) returns infinite acceptance on an aperture-free orthogonal one-turn map. At the requested angle 3π/2 (4.712 rad), the principal angle is −1.571 rad, so the check fails after all four turns have been tracked. Scans within [−π, π] are unaffected.

Run `julia OPT-34.jl`.

??? example "Reproducer: OPT-34.jl"

    [Download OPT-34.jl](OPT-34.jl)

    ```julia
    # OPT-34: Full-circle dynamic-aperture scans abort during analysis
    #
    # `dynamic_aperture` with a polar scan range outside [−π, π], such as `theta_lims=(0, 2π)` or (2π,
    # 3π), aborts after tracking with `Something went wrong with the analysis`. The cause is a sanity
    # check that compares the principal angle `atan(y, x)` with the requested angle as given. Directions
    # are periodic modulo 2π, the docstring does not restrict the range, and the same scan over (−π, π)
    # returns infinite acceptance on an aperture-free orthogonal one-turn map. At the requested angle
    # 3π/2 (4.712 rad), the principal angle is −1.571 rad, so the check fails after all four turns have
    # been tracked. Scans within [−π, π] are unaffected.
    #
    # The script wraps an uncoupled six-dimensional rotation map with angles (0.29, 0.51, 0.83) in a
    # user transport element with no apertures and runs `dynamic_aperture` with four radial and nine
    # angular samples and four turns over `theta_lims` (0, π), (−π, π), (0, 2π) and (2π, 3π). The two
    # principal ranges are the control and return infinite acceptance; the other two cover the same
    # directions and must too, and the defect is reported when they throw the analysis error. The
    # script prints the principal `atan` of the direction 3π/2. It runs in a temporary directory, which
    # holds and then removes the diagnostic files that a failing call writes.
    using SciBmad, LinearAlgebra, Printf
    BLAS.set_num_threads(1)
    rotation(t) = [cos(t) sin(t); -sin(t) cos(t)]
    function linear_transport(v,q,matrix)
        (ntuple(i -> sum(matrix[i,j]*v[j] for j in 1:6),6),q)
    end
    function main()
        M=zeros(6,6)
        for (i,theta) in enumerate((.29,.51,.83))
            M[2i-1:2i,2i-1:2i] = rotation(theta)
        end
        @assert norm(M'*M-I) < 1e-15
        ring=Beamline([LatElement(L=1.,transport_map=linear_transport,transport_map_params=M,tracking_method=Exact())],species_ref=Species("electron"),pc_ref=1e9)
        failed=Dict{String,Bool}()
        for (label,limits) in (("upper_half",(0.,pi)),("principal_full",(-pi,pi)),("unwrapped_full",(0.,2pi)),("shifted_half",(2pi,3pi)))
            println("SCAN ",label," theta_lims=",limits)
            failed[label]=false
            try
                da = dynamic_aperture(ring;n_r=4,n_theta=9,deltas=[0.],max_sig_x=3.,max_sig_y=2.,emit_1=2e-6,emit_2=3e-6,n_turns=4,theta_lims=limits,output_file=label*".csv")
                println("RETURN all_infinite=",all(isinf,da.x)&&all(isinf,da.y))
                # The map is orthogonal and has no apertures: no particle can be lost.
                @assert all(isinf,da.x)&&all(isinf,da.y)
            catch e
                e isa ErrorException || rethrow()
                occursin("Something went wrong with the analysis",e.msg) || rethrow()
                failed[label]=true
                println("ANALYSIS_EXCEPTION ",e.msg)
            end
        end
        # Control: the principal ranges must succeed, otherwise the run says nothing about the defect.
        @assert !failed["upper_half"] && !failed["principal_full"]
        @printf("3pi/2 principal_atan=%.16g requested=%.16g difference=%.16g\n",atan(sin(3pi/2),cos(3pi/2)),3pi/2,3pi/2-atan(sin(3pi/2),cos(3pi/2)))
        println(failed["unwrapped_full"] || failed["shifted_half"] ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end
    # The failing API writes error.dlm; contain and clean up its diagnostic files.
    mktempdir(; prefix="OPT-34-") do output_dir
        cd(output_dir) do
            main()
        end
    end

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | SciBmad main (`5f0fb83ac889`), source, Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | SciBmad main (`5f0fb83ac889`), source, Julia 1.13.2, CPU, Float64, serial |

