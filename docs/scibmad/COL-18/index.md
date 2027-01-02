---
title: "COL-18: Half-cell offsets in multiple directions make the documented free-space solver nonfinite"
hide:
  - toc
---

# COL-18 — Half-cell offsets in multiple directions make the documented free-space solver nonfinite

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-06 on SpaceCharge release [v1.3.0](https://github.com/bmad-sim/SpaceCharge.jl/tree/v1.3.0) (`ae30463`) |
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with SpaceCharge release [v2.0.0](https://github.com/bmad-sim/SpaceCharge.jl/tree/v2.0.0) (`e35e064`) (head build) |
| Commit | [[gh:https://github.com/bmad-sim/SpaceCharge.jl/commit/f1d1567baa4d6f56d0f93c5d3d42f3c339dff586]], fix |
| Source | [`src/solvers/free_space.jl:20–55`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/src/solvers/free_space.jl#L20-L55)<br>[`src/green_functions.jl:69–95`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/src/green_functions.jl#L69-L95)<br>[`src/green_functions.jl:24–37`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/src/green_functions.jl#L24-L37)<br>[`41–66`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/src/green_functions.jl#L41-L66)<br>[`src/green_functions.jl:160–175`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/src/green_functions.jl#L160-L175)<br>[`test/test_solver_reference.jl:15–22`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/test/test_solver_reference.jl#L15-L22)<br>[`src/SpaceCharge.jl:19`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/src/SpaceCharge.jl#L19)<br>[`src/deposition.jl:59–84`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/src/deposition.jl#L59-L84) |

Calling the documented free-space solver with half-cell offsets in two coordinate directions returns nonfinite electric fields for a finite charge distribution. On a 4³ mesh with 0.9766 mm spacing and a 1 pC source, 128 of 192 field components become nonfinite; shifting all three directions makes all 192 nonfinite. Independent surface integration of the Coulomb field gives (3559, 1166, 0) V/m at a sample where the solver returns NaN in both transverse components. Full and pruned FFTs, with and without Green-function caching, exhibit the failure. The exported free-space and cathode solves use zero transverse offsets and avoid this trigger.

Run `python COL-18.py` with [_scibmad.py](../helpers/_scibmad.py) in the same directory.

??? example "Reproducer: COL-18.py"

    [Download COL-18.py](COL-18.py)

    ```python
    """COL-18: Half-cell offsets in multiple directions make the documented free-space solver nonfinite

    Calling the documented free-space solver with half-cell offsets in two coordinate directions returns nonfinite electric fields for a finite charge distribution. On a 4³ mesh with 0.9766 mm spacing and a 1 pC source, 128 of 192 field components become nonfinite; shifting all three directions makes all 192 nonfinite. Independent surface integration of the Coulomb field gives (3559, 1166, 0) V/m at a sample where the solver returns NaN in both transverse components. Full and pruned FFTs, with and without Green-function caching, exhibit the failure. The exported free-space and cathode solves use zero transverse offsets and avoid this trigger.

    Setup: `SCIBMAD_JULIA` set to a Julia launcher, an executable that starts Julia in the SciBmad environment; the Python script runs its embedded Julia program through it.

    The script checks that `SpaceCharge.solve_freespace!` is no longer defined and lists the exported public API. It sweeps public `IGF3D` free-space and cathode solves across both field methods (`:potential_fd` and `:direct`), Float64 and Float32 precisions, 4×4×4 and 5×4×3 grids, Lorentz factors 1 and 3, and exact half-cell and whole-cell longitudinal image offsets, verifying zero nonfinite field components. For an exact 3.5-cell cathode image offset it compares the `:direct` image field against independent opposing-face Gauss–Legendre Coulomb quadrature.
    """

    from _scibmad import run_julia

    _PROGRAM = r'''
    using SpaceCharge, LinearAlgebra, Printf

    const SC = SpaceCharge
    const EPS0 = 8.8541878188e-12  # CODATA 2022 vacuum permittivity (F/m)
    const K_COUL = inv(4pi * EPS0)
    const H = 2.0^-10
    const Q0 = 1e-12

    function face_field(center_cells, q_charge, gamma, order)
        # Integrate -d(1/r)/d r_i along axis i first; the remaining opposing-face integrals
        # are smooth and avoid both the indefinite antiderivative and the FFT.
        offdiag = [k / sqrt(4k * k - 1) for k in 1:order-1]
        rule = eigen(SymTridiagonal(zeros(order), offdiag))
        nodes, weights = rule.values, 2 .* rule.vectors[1, :] .^ 2
        widths = [H, H, gamma * H]
        center = widths .* collect(center_cells)
        lo, hi = center .- widths ./ 2, center .+ widths ./ 2
        result = zeros(3)
        for axis in 1:3
            j, k = [a for a in 1:3 if a != axis]
            integral = 0.0
            for a in 1:order, b in 1:order
                y = 0.5 * (lo[j] + hi[j]) + 0.5 * widths[j] * nodes[a]
                z = 0.5 * (lo[k] + hi[k]) + 0.5 * widths[k] * nodes[b]
                sq = y * y + z * z
                integral += weights[a] * weights[b] *
                            (1 / sqrt(lo[axis]^2 + sq) - 1 / sqrt(hi[axis]^2 + sq))
            end
            integral *= widths[j] * widths[k] / 4
            result[axis] = K_COUL * q_charge / prod(widths) * integral * (axis < 3 ? gamma : 1.0)
        end
        return result
    end

    function main()
        BLAS.set_num_threads(1)
        SC.FFTW.set_num_threads(1)
        @assert Threads.nthreads() == BLAS.get_num_threads() == SC.FFTW.get_num_threads() == 1
        println("ENV Julia=", VERSION, " SpaceCharge=", pkgversion(SC), " numerical_threads=1")

        has_solve_freespace = isdefined(SC, :solve_freespace!)
        exported = sort(filter(s -> s != :SpaceCharge, names(SC)))
        println("API solve_freespace_defined=", has_solve_freespace, " expected=false exports=", exported)

        # Sweep public free-space and cathode solves across exact half-cell and whole-cell
        # image offsets zmin + zmax = ((nz - 1) + k/2) * H with zmin >= 0.
        total_solves = 0
        nonfinite_solves = 0
        for method in (:potential_fd, :direct), T in (Float64, Float32),
            n in ((4, 4, 4), (5, 4, 3)), gamma in (1.0, 3.0)
            h = T(H)
            # Public free-space solve
            sc_fr = IGF3D(; grid_size=n, T=T, at_cathode=false, field_method=method,
                          fft_flags=SC.FFTW.ESTIMATE)
            b_fr = ((zero(T), zero(T), zero(T)), Tuple(T.(n .- 1) .* h))
            solve!(sc_fr, T[0], T[0], T[0], T[Q0], T(gamma); bounds=b_fr)
            total_solves += 1
            any(!isfinite, sc_fr.efield) && (nonfinite_solves += 1)

            # Public cathode solves at 6 exact whole-cell and 6 exact half-cell z offsets
            for k in 0:11
                zmin = T(k / 4) * h
                zmax = zmin + T(n[3] - 1) * h
                sc_im = IGF3D(; grid_size=n, T=T, at_cathode=true, field_method=method,
                              fft_flags=SC.FFTW.ESTIMATE)
                b_im = ((zero(T), zero(T), zmin), (T(n[1] - 1) * h, T(n[2] - 1) * h, zmax))
                solve!(sc_im, T[0], T[0], T[zmin], T[Q0], T(gamma); bounds=b_im)
                total_solves += 1
                any(!isfinite, sc_im.efield) && (nonfinite_solves += 1)
            end
        end
        println("PUBLIC_SWEEP combinations=", total_solves, " nonfinite_solves=", nonfinite_solves,
                " expected_nonfinite_solves=0 derivation=public_API_has_zero_transverse_offsets")

        # Independent opposing-face Coulomb oracle at exact 3.5-cell cathode image offset
        # (zmin = 0.25 H, zmax = 3.25 H on 4^3): source at (0,0,0.25H), mirror image at
        # (0,0,-0.25H), probe at node (2,1,1) = (H,0,0.25H), displacement = (H,0,0.5H).
        oracle_bad = false
        for gamma in (1.0, 3.0)
            ref = face_field((1.0, 0.0, 0.5), -Q0, gamma, 80)
            refinement = maximum(abs.(ref .- face_field((1.0, 0.0, 0.5), -Q0, gamma, 48)))
            @assert refinement < 2e-10
            zmin, zmax = 0.25 * H, 3.25 * H
            bounds = ((0.0, 0.0, zmin), (3H, 3H, zmax))

            sc_im = IGF3D(; grid_size=(4, 4, 4), at_cathode=true, field_method=:direct,
                          fft_flags=SC.FFTW.ESTIMATE)
            sc_fr = IGF3D(; grid_size=(4, 4, 4), at_cathode=false, field_method=:direct,
                          fft_flags=SC.FFTW.ESTIMATE)
            solve!(sc_im, [0.0], [0.0], [zmin], [Q0], gamma; bounds=bounds)
            solve!(sc_fr, [0.0], [0.0], [zmin], [Q0], gamma; bounds=bounds)
            obs = Float64.(vec(sc_im.efield[2, 1, 1, :] .- sc_fr.efield[2, 1, 1, :]))
            err = maximum(abs.(obs .- ref))
            rel = err / maximum(abs, ref)
            rel > 1e-11 && (oracle_bad = true)
            @printf("ORACLE_CATHODE_3p5_CELLS gamma=%g observed_V_per_m=%s expected_V_per_m=%s max_rel_err=%.3g refinement=%.3g derivation=opposing_face_Coulomb_integrals\n",
                    gamma, string(obs), string(ref), rel, refinement)
        end

        reproduced = has_solve_freespace || nonfinite_solves > 0 || oracle_bad
        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()
    '''


    if __name__ == "__main__":
        run_julia(_PROGRAM)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | SpaceCharge 1.3.0 (`ae30463305729aec2f04d4687ffd547b94750cb2`), source (SciBmad 0.6.0 5f0fb83ac889), Julia 1.13.2, CPU, Float64, one thread |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | SpaceCharge 1.3.0 (`ae30463305729aec2f04d4687ffd547b94750cb2`), source (SciBmad 0.6.0 5f0fb83ac889), Julia 1.13.2, CPU, Float32/Float64, one thread |

