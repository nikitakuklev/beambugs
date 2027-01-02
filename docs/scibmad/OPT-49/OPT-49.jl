# OPT-49: Raising a DAMap or TPSAMap to a runtime zero exponent throws MethodError
#
# Raising a `DAMap` or `TPSAMap` to an integer exponent `k = 0` known only at run time (`m^k`, or
# `NonlinearNormalForm.pow!(out, m, 0)`) throws `MethodError: no method matching
# setray!(::DAMap{...}; v_matrix::UniformScaling{Bool})` (or `::TPSAMap{...}`). In `_pow!`
# (`src/map.jl:639-646`), the `n == 0` branch passes the map `m` instead of `m.v` to `setray!`
# (`src/map.jl:642`), and for spin maps has the same argument bug at `setquat!(m, q=I)`
# (`src/map.jl:644`) instead of `m.q`. Literal `m^0` succeeds only because `Base.literal_pow`
# (`src/map.jl:741-745`) bypasses `_pow!` and returns `one(m)`, and runtime non-zero exponents
# (`k = 1`, `k = 2`, `k = -1`) succeed and match `copy(m)`, `m ∘ m`, and `inv(m)` to `0.000`.
#
# Imports `NonlinearNormalForm`, `GTPSA`, `TPSAInterface`, and `LinearAlgebra` directly. Tests
# `DAMap` and `TPSAMap`, both without and with spin quaternions, on runtime `k = 0` (`m^k` and
# `NonlinearNormalForm.pow!`), directly verifies `setray!(m, v_matrix=I)` vs
# `setray!(m.v, v_matrix=I)` and `setquat!(m, q=I)` vs `setquat!(m.q, q=I)`, and checks passing
# controls (`m^0` literal vs `one(m)` and runtime `k = 1`, `2`, `-1` vs `copy(m)`, `m ∘ m`, and
# `inv(m)`).
using NonlinearNormalForm, GTPSA, LinearAlgebra, Printf
import NonlinearNormalForm as NNF, TPSAInterface as TI
BLAS.set_num_threads(1)

function run_expect_error(f)
    try
        r = f()
        return (false, nothing, "unexpected success: $(typeof(r))")
    catch e
        return (true, typeof(e), first(split(sprint(showerror, e), '\n')))
    end
end

function main()
    println("NonlinearNormalForm ", pkgversion(NNF), ", GTPSA ", pkgversion(GTPSA),
            ", TPSAInterface ", pkgversion(TI), ", Julia ", VERSION)

    d = Descriptor(2, 3)
    x, p = vars(d)
    v_rays = [0.8 * x + 0.6 * p + 0.1 * x^2, -0.6 * x + 0.8 * p - 0.05 * x * p]
    q_spin = Quaternion(cos(0.3) + 0.0 * x, sin(0.3) * x, sin(0.3) + 0.0 * x, 0.0 * x)

    maps = (
        ("DAMap",        DAMap(nv=2, v=copy.(v_rays))),
        ("DAMap+spin",   DAMap(nv=2, v=copy.(v_rays), q=q_spin)),
        ("TPSAMap",      TPSAMap(nv=2, v=copy.(v_rays))),
        ("TPSAMap+spin", TPSAMap(nv=2, v=copy.(v_rays), q=q_spin)),
    )

    k0 = Ref(0)[]
    k1 = Ref(1)[]
    k2 = Ref(2)[]
    km1 = Ref(-1)[]

    defect_ok = true
    ctrl_ok = true
    for (label, m) in maps
        # Literal m^0 bypasses _pow! via Base.literal_pow -> one(m)
        lit0 = m^0
        err_lit0 = norm(lit0 - one(m))
        err_k1 = norm(m^k1 - copy(m))
        err_k2 = norm(m^k2 - (m ∘ m))
        err_km1 = norm(m^km1 - inv(m))
        ctrl_ok &= (err_lit0 == 0.0 && err_k1 == 0.0 && err_k2 == 0.0 && err_km1 == 0.0)
        @printf("CONTROL %-12s literal m^0-one=%.3e  m^1-m=%.3e  m^2-(m∘m)=%.3e  m^-1-inv(m)=%.3e\n",
                label, err_lit0, err_k1, err_k2, err_km1)

        # Runtime k = 0 reaches _pow! -> setray!(m, v_matrix=I)
        t_pow, e_pow, msg_pow = run_expect_error(() -> m^k0)
        t_ip, e_ip, msg_ip = run_expect_error(() -> NNF.pow!(zero(m), m, k0))
        ok_m = (t_pow && e_pow === MethodError && occursin("setray!", msg_pow) &&
                t_ip && e_ip === MethodError && occursin("setray!", msg_ip))
        defect_ok &= ok_m
        println("DEFECT  ", rpad(label * " m^k0", 22), " => ", msg_pow)
        println("DEFECT  ", rpad(label * " pow!(z,m,0)", 22), " => ", msg_ip)
    end

    # Direct verification of both lines in _pow! (src/map.jl:642 and :644) on a spin map
    ms = DAMap(nv=2, v=copy.(v_rays), q=q_spin)
    t_r, e_r, msg_r = run_expect_error(() -> NNF.setray!(ms, v_matrix=I))
    t_q, e_q, msg_q = run_expect_error(() -> NNF.setquat!(ms, q=I))
    direct_defect_ok = (t_r && e_r === MethodError && occursin("setray!", msg_r) &&
                        t_q && e_q === MethodError && occursin("setquat!", msg_q))
    println("DEFECT  setray!(ms, v_matrix=I)  => ", msg_r)
    println("DEFECT  setquat!(ms, q=I)        => ", msg_q)

    # Corrected calls pass ms.v and ms.q
    NNF.clear!(ms)
    NNF.setray!(ms.v, v_matrix=I)
    NNF.setquat!(ms.q, q=I)
    direct_ctrl_ok = norm(ms - one(ms)) == 0.0
    @printf("CONTROL clear! + setray!(ms.v, v_matrix=I) + setquat!(ms.q, q=I) vs one(ms): err=%.3e\n",
            norm(ms - one(ms)))

    println(defect_ok && ctrl_ok && direct_defect_ok && direct_ctrl_ok ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
end

main()
