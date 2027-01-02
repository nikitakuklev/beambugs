# OPT-11: The spin Lie bracket uses the result field instead of the second input
#
# For vector fields with spin, written as (orbital part, spin quaternion), NonlinearNormalForm's
# in-place Lie bracket `lb!` uses the result field G instead of the second input H in its spin part,
# so the bracket is not antisymmetric. The commutator of the package's own Lie operators, and the
# bracket in Forest's FPP, require the term H·∇f where the code computes G·∇f. For F = (0, x·i) and
# H = (∂ₓ, 0), the spin component [F,H].q₁ is 0 instead of −1, and for generic polynomial fields the
# spin part is off by 5.0 in norm while the orbital part is exact. `lb!` is unexported, and its only
# caller, the correction step of `log!`, affects only convergence speed rather than the converged
# generator.
#
# The script imports `NonlinearNormalForm`, `GTPSA` and `TPSAInterface` directly on `Descriptor(2,
# 4)`. Test 1 brackets F = (0, x·i) and F₄ = (0, x(1+2i+3j+4k)) with H = (∂ₓ, 0) in both orders and
# compares every spin component against the exact −H·∇f. Test 2 takes generic polynomial fields, forms
# the commutator L_F L_H − L_H L_F via `mul!` on the identity spin map, checks the orbital, spin and
# antisymmetry residuals, and verifies the negative control where −H·∇f is replaced by −G·∇f. Test 3
# checks the commutator and Jacobi identity on fields with noncommuting scalar spin parts.
using NonlinearNormalForm, GTPSA
import NonlinearNormalForm as NNF, TPSAInterface as TI

function main()
    println("ENV Julia=", VERSION, " NonlinearNormalForm=", pkgversion(NNF),
            " GTPSA=", pkgversion(GTPSA), " TPSAInterface=", pkgversion(TI))
    d = Descriptor(2, 4); x, p = vars(d); z = zero(x); o = one(x)
    vf(v, q) = VectorField(v = v, q = q)
    br(A, B) = (local out = zero(A); NNF.lb!(out, A, B); out)
    qs(A) = [A.q.q0, A.q.q1, A.q.q2, A.q.q3]
    nrm(a) = maximum(GTPSA.normTPS.(a))

    # Test 1: exact [F, H] spin part is -H·∇f = -i, and [H, F] = +i.
    F = vf([z, z], [z, x, z, z]); H = vf([o, z], [z, z, z, z])
    gfh, ghf = br(F, H), br(H, F)
    asym1 = scalar(gfh.q.q1 + ghf.q.q1)
    println("test 1: [F,H].q1 = ", scalar(gfh.q.q1), " (exact -1);  [H,F].q1 = ", scalar(ghf.q.q1),
            " (exact +1);  antisymmetry = ", asym1, "  derivation=-H.grad(f)")

    # Test 1b: all four quaternion fgrad! calls via f = x(1 + 2i + 3j + 4k), H = (∂x, 0).
    F4 = vf([z, z], [x, 2x, 3x, 4x])
    g4fh, g4hf = br(F4, H), br(H, F4)
    q4_fh = scalar.(qs(g4fh)); q4_hf = scalar.(qs(g4hf))
    e4 = max(maximum(abs.(q4_fh .- [-1.0, -2.0, -3.0, -4.0])),
             maximum(abs.(q4_hf .- [1.0, 2.0, 3.0, 4.0])))
    println("test 1b: [F4,H].q = ", q4_fh, " (exact [-1, -2, -3, -4]);  [H,F4].q = ", q4_hf,
            "  max_err = ", e4, "  derivation=-H.grad(f)")

    # Test 2: generic polynomial fields compared against the Lie-operator commutator L_F L_H - L_H L_F.
    F2 = vf([p^2, -x], [z, x * p, z, 0.3x]); H2 = vf([o + x, p], [z, z, p, x^2])
    G = br(F2, H2)
    m0 = DAMap(v = [x, p], q = [o, z, z, z], nv = 2)
    L(A, m) = (local r = zero(m); NNF.mul!(r, A, m); r)
    C1 = L(F2, L(H2, m0)); C2 = L(H2, L(F2, m0))
    cq = [C1.q.q0 - C2.q.q0, C1.q.q1 - C2.q.q1, C1.q.q2 - C2.q.q2, C1.q.q3 - C2.q.q3]
    cv = [C1.v[i] - C2.v[i] for i in 1:2]
    eorb = nrm(cv .- G.v)
    espin = nrm(cq .- qs(G))
    asym2 = nrm(qs(G) .+ qs(br(H2, F2)))
    println("test 2: |orbital lb! - commutator| = ", eorb, "  |spin lb! - commutator| = ", espin,
            "  spin antisymmetry = ", asym2, "  expected = 0  derivation=operator_commutator")

    # Negative control: replacing -H·∇f by -G·∇f reproduces the v0.5.5 residual (5.0).
    fg(V, t) = (local r = zero(t); TI.fgrad!(r, V, t); r)
    fq = qs(F2)
    g_old = [qs(G)[i] + fg(H2.v, fq[i]) - fg(G.v, fq[i]) for i in 1:4]
    println("        negative control (-G.grad f formula): |spin - commutator| = ", nrm(cq .- g_old))

    # Test 3: noncommuting scalar spin parts and Jacobi identity.
    F3 = vf([p^2, -x], [z, 0.3 + x * p, 0.1p, 0.3x])
    H3 = vf([o + x, p], [z, 0.2x, 0.4 + p, x^2])
    K3 = vf([x * p, o], [z, p, x, 0.5 + x])
    G3 = br(F3, H3)
    D1 = L(F3, L(H3, m0)); D2 = L(H3, L(F3, m0))
    dq = [D1.q[i] - D2.q[i] for i in 1:4]
    espin3 = nrm(dq .- qs(G3))
    J = [br(F3, br(H3, K3)), br(H3, br(K3, F3)), br(K3, br(F3, H3))]
    ejac_q = nrm([sum(getfield(g.q, k) for g in J) for k in 1:4])
    ejac_v = nrm([sum(g.v[i] for g in J) for i in 1:2])
    println("test 3: |spin lb! - commutator| = ", espin3, "  Jacobi spin = ", ejac_q,
            "  Jacobi orbital = ", ejac_v, "  expected = 0  derivation=Jacobi_identity")

    reproduced = abs(scalar(gfh.q.q1) + 1) > 1e-12 || abs(scalar(ghf.q.q1) - 1) > 1e-12 ||
                 e4 > 1e-12 || eorb > 1e-12 || espin > 1e-12 || asym2 > 1e-12 ||
                 espin3 > 1e-12 || ejac_q > 1e-12 || ejac_v > 1e-12
    println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
end

main()
