---
title: "OPT-45: is_orbital_resonance ignores orbital resonances listed after a spin resonance"
hide:
  - toc
---

# OPT-45 — `is_orbital_resonance` ignores orbital resonances listed after a spin resonance

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on NonlinearNormalForm release [v0.7.0](https://github.com/bmad-sim/NonlinearNormalForm.jl/tree/v0.7.0) (`e21cf88`) |
| Source | [`src/normal.jl:465-491`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/normal.jl#L465-L491)<br>[`src/normal.jl:473-476`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/normal.jl#L473-L476)<br>[`src/normal.jl:160-169`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/normal.jl#L160-L169)<br>[`src/normal.jl:509-544`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/normal.jl#L509-L544)<br>[`src/normal.jl:454`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/normal.jl#L454)<br>[`src/normal.jl:500-507`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/normal.jl#L500-L507) |

In `NonlinearNormalForm.is_orbital_resonance`, encountering a column with `spin_res[curresidx] != 0` executes `return false` instead of `continue`, silently ignoring every orbital resonance column placed after a spin-resonance column. Passing the same resonance set to `normal` in different column orders therefore gives different orbital normalizing maps: on a 4D symplectic spin map with tunes near `3Q₁ = 1` (`Q₁ = 1/3 + 1e-6`, sextupole `k₂ = 0.1500`) and `ν_s + Q₂ = 1` (`Q₂ = 0.2137`, `ν_s = 1 − Q₂ + 1e-6`), `res = [3 0; 0 1], spin_res = [0, -1]` retains both resonances (`max ‖a.v‖ = 1.097`, `max ‖a.q‖ = 1.000`, phasor resonant term `0.05303 = k₂/(2√2)`), whereas swapping columns to `res = [0 3; 1 0], spin_res = [-1, 0]` silently drops `3Q₁` (`max ‖a.v‖ = 3980`, matching the analytic denominator blowup `k₂/(2√2 |1 − exp(6πi δ₁)|) = 2813` in phasor basis, identical to running with spin resonance only). Three-column mixed inputs `[O₁ S O₂]` likewise drop `O₂` while retaining `O₁`; swapping two orbital columns before `S` or swapping two spin columns is invariant (`0.000` difference).

Run `julia OPT-45.jl`.

??? example "Reproducer: OPT-45.jl"

    [Download OPT-45.jl](OPT-45.jl)

    ```julia
    # OPT-45: `is_orbital_resonance` ignores orbital resonances listed after a spin resonance
    #
    # In `NonlinearNormalForm.is_orbital_resonance`, encountering a column with
    # `spin_res[curresidx] != 0` executes `return false` instead of `continue`, silently ignoring every
    # orbital resonance column placed after a spin-resonance column. Passing the same resonance set to
    # `normal` in different column orders therefore gives different orbital normalizing maps: on a 4D
    # symplectic spin map with tunes near `3Q₁ = 1` (`Q₁ = 1/3 + 1e-6`, sextupole `k₂ = 0.1500`) and
    # `ν_s + Q₂ = 1` (`Q₂ = 0.2137`, `ν_s = 1 − Q₂ + 1e-6`), `res = [3 0; 0 1], spin_res = [0, -1]`
    # retains both resonances (`max ‖a.v‖ = 1.097`, `max ‖a.q‖ = 1.000`, phasor resonant term
    # `0.05303 = k₂/(2√2)`), whereas swapping columns to `res = [0 3; 1 0], spin_res = [-1, 0]`
    # silently drops `3Q₁` (`max ‖a.v‖ = 3980`, matching the analytic denominator blowup
    # `k₂/(2√2 |1 − exp(6πi δ₁)|) = 2813` in phasor basis, identical to running with spin resonance
    # only). Three-column mixed inputs `[O₁ S O₂]` likewise drop `O₂` while retaining `O₁`; swapping
    # two orbital columns before `S` or swapping two spin columns is invariant (`0.000` difference).
    #
    # Imports `NonlinearNormalForm`, `GTPSA`, `TPSAInterface`, and `LinearAlgebra` directly. Constructs
    # self-contained 4D symplectic spin maps near simultaneous orbital and spin resonances, verifies
    # symplecticity, compares `[O S]` against `[S O]`, `O`-only, and `S`-only normalizations against
    # the exact analytic sextupole phasor coefficient `k₂/(2√2)` and resonance denominator
    # `|1 − exp(6πi δ₁)|`, tests a three-column `[O₁ S O₂]` vs `[O₁ O₂ S]` case, and runs column-swap
    # controls for orbital-only and spin-only permutations.
    using NonlinearNormalForm, GTPSA, LinearAlgebra, Printf
    import NonlinearNormalForm as NNF, TPSAInterface as TI
    BLAS.set_num_threads(1)

    function build_spin_map(Q1, Q2, nu_s; k2=0.15, k_coup=0.0, cs=0.05, order=2)
        d = Descriptor(4, order)
        x, px, y, py = vars(d)
        # Symplectic thin sextupole kick from H = -(k2/3) x^3 - k_coup x y^2:
        #   px -> px + k2 x^2 + k_coup y^2,   py -> py + 2 k_coup x y
        px1 = px + k2 * x^2 + k_coup * y^2
        py1 = py + 2 * k_coup * x * y
        c1, s1 = cospi(2 * Q1), sinpi(2 * Q1)
        c2, s2 = cospi(2 * Q2), sinpi(2 * Q2)
        v = [c1 * x + s1 * px1, -s1 * x + c1 * px1,
             c2 * y + s2 * py1, -s2 * y + c2 * py1]
        # Closed-orbit spin rotation about +y by 2π ν_s composed with a y-dependent x-axis kick.
        q_rot = Quaternion(cospi(nu_s) + 0 * x, 0 * x, sinpi(nu_s) + 0 * x, 0 * x)
        q_kick = exp(Quaternion(0 * x, cs * y, 0 * x, 0 * x))
        return DAMap(nv=4, v=v, q=q_rot * q_kick)
    end

    max_v(a) = maximum(TI.norm_tps(a.v[i]) for i in 1:4)
    max_q(a) = maximum(TI.norm_tps(a.q[i]) for i in 1:4)
    diff_v(a, b) = maximum(TI.norm_tps(a.v[i] - b.v[i]) for i in 1:4)
    diff_q(a, b) = maximum(TI.norm_tps(a.q[i] - b.q[i]) for i in 1:4)
    symp_err(m) = maximum(TI.norm_tps(t) for t in checksymp(m))

    function main()
        println("NonlinearNormalForm ", pkgversion(NNF), ", GTPSA ", pkgversion(GTPSA),
                ", TPSAInterface ", pkgversion(TI), ", Julia ", VERSION)

        # --- Case 1: Two columns [O S] vs [S O] near 3Q1 = 1 and ν_s + Q2 = 1 ---
        d1 = 1e-6
        ds = 1e-6
        k2 = 0.15
        Q1 = 1 / 3 + d1
        Q2 = 0.2137
        nu_s = 1.0 - Q2 + ds
        m1 = build_spin_map(Q1, Q2, nu_s; k2=k2, k_coup=0.0, cs=0.05, order=2)
        symp1 = symp_err(m1)

        a_OS = normal(m1, 2; res=[3 0; 0 1], spin_res=[0, -1])
        a_SO = normal(m1, 2; res=[0 3; 1 0], spin_res=[-1, 0])
        a_O  = normal(m1, 2; res=[3; 0],     spin_res=[0])
        a_S  = normal(m1, 2; res=[0; 1],     spin_res=[-1])

        # Analytic oracle in phasor basis c: x = (h1 + h1*)/√2, px = -i(h1 - h1*)/√2
        # => Δh1 = i k2 x^2 / √2 = i k2 / (2√2) * (h1^2 + 2 h1 h1* + h1*^2)
        c = c_map(m1)
        ci = ci_map(m1)
        RJ_OS = ci ∘ inv(a_OS) ∘ m1 ∘ a_OS ∘ c
        RJ_SO = ci ∘ inv(a_SO) ∘ m1 ∘ a_SO ∘ c
        a_SO_J = ci ∘ a_SO ∘ c

        ora_res = k2 / (2 * sqrt(2))
        ora_blowup = ora_res / abs(1 - cis(6 * pi * d1))
        obs_res_OS = abs(TI.getm(RJ_OS.v[1], [0, 2, 0, 0]))
        obs_res_SO = abs(TI.getm(RJ_SO.v[1], [0, 2, 0, 0]))
        obs_a_SO_J = abs(TI.getm(a_SO_J.v[1], [0, 2, 0, 0]))

        @printf("ORACLE  Case 1 checksymp=%.3e |v_res|=k2/(2√2)=%.5g |v_res/(1-e^{6πiδ1})|=%.6g\n",
                symp1, ora_res, ora_blowup)
        @printf("PASS    Case 1 [O S] (O first): max_v=%.4g max_q=%.4g |RJ[0,2,0,0]|=%.5g diff_v_vs_O=%.3e\n",
                max_v(a_OS), max_q(a_OS), obs_res_OS, diff_v(a_OS, a_O))
        @printf("DEFECT  Case 1 [S O] (S first): max_v=%.4g max_q=%.4g |RJ[0,2,0,0]|=%.3e |aJ[0,2,0,0]|=%.6g diff_v_vs_S=%.3e\n",
                max_v(a_SO), max_q(a_SO), obs_res_SO, obs_a_SO_J, diff_v(a_SO, a_S))
        @printf("REF     Case 1 O-only max_q=%.4g (blows up without S); S-only max_v=%.4g (blows up without O)\n",
                max_q(a_O), max_v(a_S))

        c1_ok = (symp1 < 1e-14 &&
                 abs(obs_res_OS - ora_res) / ora_res < 1e-12 &&
                 obs_res_SO < 1e-10 &&
                 abs(obs_a_SO_J - ora_blowup) / ora_blowup < 1e-8 &&
                 diff_v(a_OS, a_O) == 0.0 &&
                 diff_v(a_SO, a_S) == 0.0 &&
                 max_v(a_OS) < 2.0 && max_q(a_OS) < 2.0 &&
                 max_v(a_SO) > 1000.0 && max_q(a_SO) < 2.0 &&
                 max_q(a_O) > 1e6)

        # --- Case 2: Three columns [O1 S O2] vs [O1 O2 S] near 3Q1 = 1, Q1 - 2Q2 = 0, ν_s + Q2 = 1 ---
        Q1_2 = 1 / 3 + 1e-4
        Q2_2 = 1 / 6 + 1.5e-4   # Q1 - 2 Q2 = -2e-4
        nu_s2 = 1.0 - Q2_2 + 1e-4
        m2 = build_spin_map(Q1_2, Q2_2, nu_s2; k2=0.15, k_coup=0.12, cs=0.05, order=2)

        a_O1O2S = normal(m2, 2; res=[3 1 0; 0 -2 1], spin_res=[0, 0, -1])
        a_O1SO2 = normal(m2, 2; res=[3 0 1; 0 1 -2], spin_res=[0, -1, 0])
        a_O1S   = normal(m2, 2; res=[3 0; 0 1],     spin_res=[0, -1])
        a_O2O1S = normal(m2, 2; res=[1 3 0; -2 0 1], spin_res=[0, 0, -1])
        a_OS1S2 = normal(m2, 2; res=[3 0 1; 0 1 0], spin_res=[0, -1, -1])
        a_OS2S1 = normal(m2, 2; res=[3 1 0; 0 0 1], spin_res=[0, -1, -1])

        @printf("PASS    Case 2 [O1 O2 S]: max_v=%.4g max_q=%.4g\n", max_v(a_O1O2S), max_q(a_O1O2S))
        @printf("DEFECT  Case 2 [O1 S O2]: max_v=%.4g max_q=%.4g diff_v_vs_[O1 S]=%.3e (O2 silently dropped)\n",
                max_v(a_O1SO2), max_q(a_O1SO2), diff_v(a_O1SO2, a_O1S))
        @printf("CONTROL Case 2 swap orbital cols [O2 O1 S] vs [O1 O2 S]: diff_v=%.3e diff_q=%.3e\n",
                diff_v(a_O2O1S, a_O1O2S), diff_q(a_O2O1S, a_O1O2S))
        @printf("CONTROL Case 2 swap spin cols    [O S1 S2] vs [O S2 S1]: diff_v=%.3e diff_q=%.3e\n",
                diff_v(a_OS1S2, a_OS2S1), diff_q(a_OS1S2, a_OS2S1))

        c2_ok = (max_v(a_O1O2S) < 2.0 && max_v(a_O1SO2) > 50.0 &&
                 diff_v(a_O1SO2, a_O1S) == 0.0 &&
                 diff_v(a_O2O1S, a_O1O2S) == 0.0 && diff_q(a_O2O1S, a_O1O2S) == 0.0 &&
                 diff_v(a_OS1S2, a_OS2S1) == 0.0 && diff_q(a_OS1S2, a_OS2S1) == 0.0)

        println(c1_ok && c2_ok ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | NonlinearNormalForm 0.7.0 (`e21cf88831f2f627548d16229866d15698b0bbde`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | NonlinearNormalForm 0.7.0 (`e21cf88831f2f627548d16229866d15698b0bbde`) |

