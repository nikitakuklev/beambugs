---
title: "OPT-38: Equal-tune normal form divides by a zero resonance denominator"
hide:
  - toc
---

# OPT-38 — Equal-tune normal form divides by a zero resonance denominator

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on NonlinearNormalForm release [v0.7.0](https://github.com/bmad-sim/NonlinearNormalForm.jl/tree/v0.7.0) (`e21cf88`) |
| Pull request | [[gh:https://github.com/bmad-sim/GTPSA.jl/pull/188]], fix |
| Discussed in | [[gh:https://github.com/bmad-sim/NonlinearNormalForm.jl/issues/65]] |
| Source | [`normal`, `src/normal.jl:160–166`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/normal.jl#L160-L166)<br>[`src/normal.jl:264`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/normal.jl#L264)<br>[`res=nothing`, `src/normal.jl:8`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/normal.jl#L8)<br>[`is_orbital_resonance`, `src/normal.jl:465–491`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/normal.jl#L465-L491)<br>[`src/normal.jl:99–107`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/normal.jl#L99-L107)<br>[`src/matrix.jl:122–154`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/matrix.jl#L122-L154) |

In NonlinearNormalForm, `normal(m)` divides non-tune-shift monomials by `1 - λ` without checking for a zero or near-zero resonance denominator, so equal-tune maps with finite, correctly paired linear eigenvectors silently produce nonfinite normalizer coefficients or a finite, non-symplectic normalizer without any error or warning. For a 1 GeV/c proton FODO cell with quadrupole strengths ±1.600 m⁻², 0.3000 m magnets and 1.700 m drifts (tune 0.1505 in both planes, β = 6.848 m and 2.825 m), the upright cell at order 3 silently returns 114 nonfinite entries (largest finite coefficient 3.304×10¹⁷), while at order 2 adding a thin skew kick `Ks1L = 10⁻¹⁸ m⁻¹` silently returns 88 nonfinite entries and `Ks1L = 10⁻¹⁷ m⁻¹` silently returns a finite normalizer with symplectic defect 1.439 and spurious cross-plane `x–δ` coefficient 0.5915 in the `y` ray (analytic 0). Retaining the matching resonances (`res = [1; -1]` at order 2, `res = [1 2; -1 -2]` at order 3) or splitting the defocusing strength by 10⁻⁵ gives finite normalizers that are symplectic to at most 2.842×10⁻¹⁴. GTPSA v2.0.0 (`GTPSA#188`) replaced the earlier native C process abort on `NaN` with catchable `GTPSAError` exceptions, leaving the unguarded division in `normal`.

Run `python OPT-38.py` with [_scibmad.py](../helpers/_scibmad.py) in the same directory.

??? example "Reproducer: OPT-38.py"

    [Download OPT-38.py](OPT-38.py)

    ```python
    """OPT-38: Equal-tune normal form divides by a zero resonance denominator

    In NonlinearNormalForm, `normal(m)` divides non-tune-shift monomials by `1 - λ` without checking for a zero or near-zero resonance denominator, so equal-tune maps with finite, correctly paired linear eigenvectors silently produce nonfinite normalizer coefficients or a finite, non-symplectic normalizer without any error or warning. For a 1 GeV/c proton FODO cell with quadrupole strengths ±1.600 m⁻², 0.3000 m magnets and 1.700 m drifts (tune 0.1505 in both planes, β = 6.848 m and 2.825 m), the upright cell at order 3 silently returns 114 nonfinite entries (largest finite coefficient 3.304×10¹⁷), while at order 2 adding a thin skew kick `Ks1L = 10⁻¹⁸ m⁻¹` silently returns 88 nonfinite entries and `Ks1L = 10⁻¹⁷ m⁻¹` silently returns a finite normalizer with symplectic defect 1.439 and spurious cross-plane `x–δ` coefficient 0.5915 in the `y` ray (analytic 0). Retaining the matching resonances (`res = [1; -1]` at order 2, `res = [1 2; -1 -2]` at order 3) or splitting the defocusing strength by 10⁻⁵ gives finite normalizers that are symplectic to at most 2.842×10⁻¹⁴. GTPSA v2.0.0 (`GTPSA#188`) replaced the earlier native C process abort on `NaN` with catchable `GTPSAError` exceptions, leaving the unguarded division in `normal`.

    Setup: `SCIBMAD_JULIA` set to a Julia launcher in an environment with `BeamTracking`, `Beamlines`, `NonlinearNormalForm`, `GTPSA` and `TPSAInterface`, and `taskset` on `PATH` with CPU 0 among the allowed CPUs; the script runs each case in an isolated child process pinned to CPU 0.

    The script tracks the one-turn `DAMap` directly with `BeamTracking.track!` (no `SciBmad` import) and compares linear and chromatic optics against 256-bit hard-edge Courant–Snyder matrices. It verifies that GTPSA v2.0.0 throws catchable `GTPSAError` on `NaN` rather than terminating the process, confirms that `normal(m)` produces no warning or error on stderr while returning 114 nonfinite entries on the upright cell at order 3, 88 nonfinite entries at `Ks1L = 10⁻¹⁸ m⁻¹` (order 2), 22 nonfinite entries at `Ks1L = 3×10⁻¹⁷ m⁻¹` (order 2), and a finite non-symplectic normalizer (defect 1.439, spurious `y`-ray `x–δ` coefficient 0.5915) at `Ks1L = 10⁻¹⁷ m⁻¹` (order 2), and verifies that retaining the matching resonances or splitting the defocusing tune by `10⁻⁵` restores finite symplectic normalizers.
    """

    import os
    import subprocess
    import sys
    from pathlib import Path

    from _scibmad import run_julia

    _PROGRAM = r'''
    using BeamTracking, Beamlines, GTPSA, NonlinearNormalForm, LinearAlgebra, Printf
    import TPSAInterface as TI
    const NNF = NonlinearNormalForm
    BLAS.set_num_threads(1)
    @assert Threads.nthreads() == BLAS.get_num_threads() == 1

    case_name = ENV["SCIBMAD_REPRO_CASE"]
    k, L, dl = 1.6, 0.3, 1.7

    setprecision(BigFloat, 256)
    function analytic_plane(sgn, delta, split_strength=0.0)
        r = 1 + delta
        kb, lb, db = BigFloat(k), BigFloat(L), BigFloat(dl)
        function q(kk)
            omega = sqrt(abs(kk) / r)
            c = kk > 0 ? cos(omega * lb) : cosh(omega * lb)
            s = kk > 0 ? sin(omega * lb) : sinh(omega * lb)
            [c s / (r * omega); -sign(kk) * r * omega * s c]
        end
        Qf = q(sgn * kb)
        Qd = q(-sgn * kb * BigFloat(1 + split_strength))
        D = [one(r) db / r; zero(r) one(r)]
        M = D * Qd * D * Qf
        mu = acos(tr(M) / 2)
        beta = M[1, 2] / sin(mu)
        alpha = (M[1, 1] - M[2, 2]) / (2 * sin(mu))
        A = [sqrt(beta) zero(r); -alpha / sqrt(beta) 1 / sqrt(beta)]
        R = [cos(mu) sin(mu); -sin(mu) cos(mu)]
        return (; M, mu, beta, alpha, A, R)
    end

    function build_map(order; split_strength=0.0, ks1L=0.0)
        eles = Any[
            Quadrupole(L=L, Kn1=k), Drift(L=dl),
            Quadrupole(L=L, Kn1=-k * (1 + split_strength)), Drift(L=dl),
        ]
        ks1L != 0.0 && push!(eles, Multipole(Ks1L=ks1L))
        bl = Beamline([eles...], species_ref=Species("proton"), pc_ref=1e9)
        X = vars(Descriptor(6, order))
        b = Bunch(v=reshape(copy.(X), 1, 6), species=Species("proton"),
                  p_over_q_ref=1e9 / BeamTracking.C_LIGHT)
        track!(b, bl; rf_on=false, use_explicit_SIMD=false)
        return DAMap(v=vec(copy.(b.v)), v0=zeros(5), nv=5, np=1)
    end

    function term_stats(v)
        nbad = 0
        maxfin = 0.0
        for t in v
            TI.foreach_term(t) do _mono, val
                if isfinite(val)
                    maxfin = max(maxfin, abs(val))
                else
                    nbad += 1
                end
            end
        end
        return nbad, maxfin
    end

    function max_abs_term(t, pred=_ -> true)
        mx = 0.0
        TI.foreach_term(t) do mono, val
            if pred(mono) && isfinite(val)
                mx = max(mx, abs(val))
            end
        end
        return mx
    end

    symp_defect(m) = maximum(max_abs_term, NNF.checksymp(m))

    function check_linear(m, split_strength=0.0)
        M = Matrix(NNF.jacobian(m, NNF.HVARS))
        Mref = zeros(4, 4)
        for (p, sgn) in enumerate((1, -1))
            idx = 2p - 1:2p
            Mref[idx, idx] = Float64.(analytic_plane(sgn, big"0", split_strength).M)
        end
        Mt = Matrix(transpose(M))
        F = NNF.mat_eigen(Mt; phase_modes=false)
        pair_err = maximum(norm(F.vectors[:, 2j - 1] - conj(F.vectors[:, 2j])) for j in 1:2)
        eig_err = norm(Mt * F.vectors - F.vectors * Diagonal(F.values)) / norm(Mt)
        return maximum(abs, M - Mref), rank(F.vectors), pair_err, eig_err
    end

    function run_case(case_name)
        if case_name == "upright_ord2"
        println("ENV Julia=", VERSION, " NonlinearNormalForm=", pkgversion(NNF),
                " GTPSA=", pkgversion(GTPSA), " TPSAInterface=", pkgversion(TI),
                " BeamTracking=", pkgversion(BeamTracking), " Beamlines=", pkgversion(Beamlines),
                " numerical_threads=1")
        # Verify GTPSA v2.0.0 throws catchable GTPSAError instead of aborting the process.
        d2 = Descriptor(2, 2)
        caught_msg = ""
        try
            1 / sqrt(TPS64(NaN, d2))
            error("expected GTPSAError on 1/sqrt(NaN)")
        catch err
            @assert err isa GTPSA.GTPSAError
            caught_msg = first(split(sprint(showerror, err), '\n'))
        end
        println("GTPSA_V2 caught=", caught_msg)

        h = big"1e-20"
        dbeta_ref = Float64[]
        for (sgn, label) in ((1, "x"), (-1, "y"))
            s = analytic_plane(sgn, big"0")
            sp = analytic_plane(sgn, h)
            sm = analytic_plane(sgn, -h)
            Ap = (sp.A - sm.A) / (2h)
            db = Float64((sp.beta - sm.beta) / (2h))
            push!(dbeta_ref, db)
            J = BigFloat[0 1; -1 0]
            Z = -transpose(s.A) * J * Ap
            res_A = maximum(abs, inv(s.A) * s.M * s.A - s.R)
            sym_Z = maximum(abs, Z - transpose(Z))
            @assert res_A < big"1e-74" && abs(det(s.A) - 1) < big"1e-74" && sym_Z < big"1e-38"
            @printf("ANALYTIC %s tune=%.16g beta_m=%.16g dbeta_ddelta=%.10g res=%.4g z_sym=%.4g\n",
                    label, Float64(s.mu / (2 * big(pi))), Float64(s.beta), db, Float64(res_A), Float64(sym_Z))
        end

        m = build_map(2)
        map_err, rk, pair_err, eig_err = check_linear(m)
        @assert map_err < 2e-14 && rk == 4 && pair_err < 2e-14 && eig_err < 2e-14
        @printf("LINEAR map_err=%.4g rank=%d pair_err=%.4g eig_err=%.4g\n", map_err, rk, pair_err, eig_err)

        a = normal(m)
        nb, mxf = term_stats(a.v)
        sd = symp_defect(a)
        f = factorise(a; canonise=1)
        g(i, mono) = TI.getm(f.a.v[i], mono)
        e(i; d=0) = (v = zeros(Int, 6); v[i] = 1; v[6] = d; v)
        db_obs = [2 * (g(2i - 1, e(2i - 1)) * g(2i - 1, e(2i - 1; d=1)) +
                       g(2i - 1, e(2i)) * g(2i - 1, e(2i; d=1))) for i in 1:2]
        db_rel = maximum(abs.(db_obs ./ dbeta_ref .- 1))
        @assert nb == 0 && sd < 2e-14 && db_rel < 2e-14
        @printf("RESULT nonfinite=%d max_finite=%.4g symp_defect=%.4g dbeta_rel_err=%.4g\n", nb, mxf, sd, db_rel)

    elseif case_name == "upright_ord3"
        m = build_map(3)
        _, rk, pair_err, eig_err = check_linear(m)
        @assert rk == 4 && pair_err < 2e-14 && eig_err < 2e-14
        a = normal(m)
        nb, mxf = term_stats(a.v)
        a_r1 = normal(m; res=reshape([1, -1], 2, 1))
        nb_r1, _ = term_stats(a_r1.v)
        @printf("RESULT nonfinite=%d max_finite=%.4g res1_nonfinite=%d\n", nb, mxf, nb_r1)

    elseif case_name == "ks1e-18_ord2"
        m = build_map(2; ks1L=1e-18)
        _, rk, pair_err, eig_err = check_linear(m)
        @assert rk == 4 && pair_err < 2e-14 && eig_err < 2e-14
        a = normal(m)
        nb, mxf = term_stats(a.v)
        @printf("RESULT nonfinite=%d max_finite=%.4g\n", nb, mxf)

    elseif case_name == "ks1e-17_ord2"
        m = build_map(2; ks1L=1e-17)
        _, rk, pair_err, eig_err = check_linear(m)
        @assert rk == 4 && pair_err < 2e-14 && eig_err < 2e-14
        a = normal(m)
        nb, mxf = term_stats(a.v)
        sd = nb == 0 ? symp_defect(a) : NaN
        y_xd = TI.getm(a.v[3], [1, 0, 0, 0, 0, 1])
        @printf("RESULT nonfinite=%d max_finite=%.4g symp_defect=%.4g y_x_delta=%.6g expected_y_x_delta=0\n",
                nb, mxf, sd, y_xd)

    elseif case_name == "ks3e-17_ord2"
        m = build_map(2; ks1L=3e-17)
        _, rk, pair_err, eig_err = check_linear(m)
        @assert rk == 4 && pair_err < 2e-14 && eig_err < 2e-14
        a = normal(m)
        nb, mxf = term_stats(a.v)
        @printf("RESULT nonfinite=%d max_finite=%.4g\n", nb, mxf)

    elseif case_name == "controls"
        for (tag, ks1L) in (("ks1e-18_res1", 1e-18), ("ks1e-17_res1", 1e-17))
            m = build_map(2; ks1L=ks1L)
            a = normal(m; res=reshape([1, -1], 2, 1))
            nb, _ = term_stats(a.v)
            sd = symp_defect(a)
            fa = factorise(a; canonise=1)
            fnb, _ = term_stats(fa.a.v)
            @assert nb == 0 && fnb == 0 && sd < 2e-14
            @printf("CONTROL %s nonfinite=%d factorise_nonfinite=%d symp_defect=%.4g\n", tag, nb, fnb, sd)
        end

        m3 = build_map(3)
        a3 = normal(m3; res=[1 2; -1 -2])
        nb3, _ = term_stats(a3.v)
        sd3 = symp_defect(a3)
        c3 = c_map(m3)
        R3 = inv(c3) ∘ inv(a3) ∘ m3 ∘ a3 ∘ c3
        driven = abs(TI.getm(R3.v[1], [0, 1, 2, 0, 0, 0]))
        @assert nb3 == 0 && sd3 < 5e-14 && driven > 1.0
        @printf("CONTROL upright_ord3_res12 nonfinite=%d symp_defect=%.4g driven_2Q1_2Q2=%.6g\n", nb3, sd3, driven)

        ms = build_map(2; split_strength=1e-5)
        as = normal(ms)
        nbs, _ = term_stats(as.v)
        sds = symp_defect(as)
        J = NNF.jacobian(factorise(as; canonise=1).a, NNF.HVARS)
        beta_obs = [J[1, 1]^2 + J[1, 2]^2, J[3, 3]^2 + J[3, 4]^2]
        beta_ref = [Float64(analytic_plane(s, big"0", 1e-5).beta) for s in (1, -1)]
        rel_err = maximum(abs.((beta_obs .- beta_ref) ./ beta_ref))
        @assert nbs == 0 && sds < 2e-14 && rel_err < 5e-14
        @printf("CONTROL split_ord2 nonfinite=%d symp_defect=%.4g beta_rel_err=%.4g\n", nbs, sds, rel_err)
        else
            error("unknown case: $case_name")
        end
        println("CASE COMPLETED")
    end

    run_case(case_name)
    '''

    _CASES = (
        "upright_ord2",
        "upright_ord3",
        "ks1e-18_ord2",
        "ks1e-17_ord2",
        "ks3e-17_ord2",
        "controls",
    )


    def _parse_kv(line: str) -> dict[str, str]:
        pairs: dict[str, str] = {}
        for token in line.split():
            if "=" in token:
                key, val = token.split("=", 1)
                pairs[key] = val
        return pairs


    def main() -> None:
        """Run each regime in an isolated child process and verify no abort or warning."""
        checks = {
            "upright_ord3": False,
            "ks1e-18_ord2": False,
            "ks1e-17_ord2": False,
            "ks3e-17_ord2": False,
        }
        for case in _CASES:
            env = os.environ.copy()
            env["SCIBMAD_REPRO_CASE"] = case
            result = subprocess.run(
                ["taskset", "-c", "0", sys.executable, str(Path(__file__).resolve()), "--case"],
                env=env,
                capture_output=True,
                text=True,
                check=False,
                timeout=180,
            )
            if result.returncode != 0 or "CASE COMPLETED" not in result.stdout:
                raise RuntimeError(
                    f"{case}: failed with exit {result.returncode}\n{result.stdout}{result.stderr}"
                )
            if result.stderr.strip():
                raise RuntimeError(f"{case}: unexpected stderr from normal():\n{result.stderr}")
            for line in result.stdout.splitlines():
                if line == "CASE COMPLETED":
                    continue
                print(f"{case} {line}", flush=True)
                if line.startswith("RESULT "):
                    kv = _parse_kv(line)
                    nb = int(kv["nonfinite"])
                    if case == "upright_ord3":
                        checks[case] = nb > 0 and float(kv["max_finite"]) > 1e15
                    elif case in ("ks1e-18_ord2", "ks3e-17_ord2"):
                        checks[case] = nb > 0
                    elif case == "ks1e-17_ord2":
                        checks[case] = (
                            nb == 0
                            and float(kv["symp_defect"]) > 0.1
                            and abs(float(kv["y_x_delta"])) > 0.1
                        )
        print("DEFECT REPRODUCED" if all(checks.values()) else "NOT REPRODUCED", flush=True)


    if __name__ == "__main__":
        if sys.argv[1:] == ["--case"]:
            try:
                run_julia(_PROGRAM)
            except subprocess.CalledProcessError as exc:
                sys.exit(exc.returncode)
        elif sys.argv[1:]:
            raise ValueError("Run without arguments")
        else:
            main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-06</span> | NonlinearNormalForm 0.5.3 (`7e40539857368faf9784736ad29c8f0ae6e70a23`), managed warm-cache packages; SciBmad 5f0fb83ac889, BeamTracking d8e45fdc25db, Beamlines 35fe0162c72d, GTPSA a5790a7deaa6; Julia 1.13.2, CPU, Float64, one thread |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | NonlinearNormalForm 0.5.3 (`7e40539857368faf9784736ad29c8f0ae6e70a23`), managed warm-cache packages; SciBmad 5f0fb83ac889, BeamTracking d8e45fdc25db, Beamlines 35fe0162c72d, GTPSA a5790a7deaa6; Julia 1.13.2, CPU, Float64, one thread |

