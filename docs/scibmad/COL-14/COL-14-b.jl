# COL-14: finite active RF length and RF edge (fringe) spin
#
# For 250.0 MeV/c protons in a 0.4000 m, 100.0 MHz `SaganCavity` with normalized solenoid strength
# K = −0.3000, 0 and +0.3000 m⁻¹, accelerating crest, fixed reference energy and finite active
# length, the script checks two Thomas–BMT oracles: a single RF entrance or exit kick at x = 5.000 mm,
# y = 0, whose radial electric field restricts the spin rotation axis to y, and the derivative of the
# transverse spin with respect to voltage at zero voltage through the whole cavity at
# (x, y) = (5.000, 3.000) mm, from an analytic solution of the linearized Lorentz and BMT equations,
# for 0 to 256 RF cells. Particles start with canonical momenta equal to the vector potential, so
# they move longitudinally. A replay of the same upstream kernels that subtracts the vector
# potential only around the RF calls meets the edge oracle; the difference between public tracking
# and this replay is the vector-potential term, compared with its analytic value and with the
# correct derivative. K = 0, the on-axis particle and a standing-wave cavity are controls, and
# scalar and explicit SIMD tracking are compared.
using BeamTracking, Beamlines, AtomicAndPhysicalConstants, LinearAlgebra, Printf
using BeamTracking: SA
import BeamTracking as BT
BLAS.set_num_threads(1)

const sp = Species("proton")
const m = massof(sp)
const a = gyromagnetic_anomaly(sp)
const P = 250e6                 # reference momentum times c, eV
const L = 0.4
const omega = 2pi * 100e6
const r = 0.005 + 0.003im       # x + iy, m
const K0 = 0.3                  # normalized solenoid strength, 1/m
const gamma0 = sqrt(1 + (P / m)^2)
const beta0 = (P / m) / gamma0
# Spin-impulse coefficient of a transverse momentum kick from an electric field (BMT):
# C = (P/mc²) [a + 1/(1 + γ)].
const C = (P / m) * (a + 1 / (1 + gamma0))

# Symmetric gauge A⊥ = (−Ky/2, Kx/2); canonical p⊥ = A⊥ makes the mechanical motion longitudinal.
function bunch(K; radius=r, rows=1)
    v = zeros(rows, 6)
    v[:, 1] .= real(radius); v[:, 3] .= imag(radius)
    v[:, 2] .= -K * imag(radius) / 2
    v[:, 4] .= K * real(radius) / 2
    Bunch(v=v, spin=true, species=sp, p_over_q_ref=P / C_LIGHT)
end

function public_run(V, K, n; simd=false, rows=1, radius=r, traveling_wave=true)
    rf = RFCavity(L=L, Ksol=K, voltage=V, rf_frequency=omega / 2pi,
                  zero_phase=PhaseRef.Accelerating, traveling_wave=traveling_wave,
                  tracking_method=SaganCavity(n_cells=n, L_active=L))
    br = Branch([Beamline([Marker()], species_ref=sp, pc_ref=P), Beamline([rf], dE_ref=0.0)])
    b = bunch(K; rows, radius)
    track!(b, br.beamlines[2]; use_explicit_SIMD=simd)
    all(b.state .== BT.STATE_ALIVE) || error("particle lost")
    b
end

# RF orbital impulses add to px, py, so converting to mechanical momenta around an RF call leaves
# the orbital map unchanged and supplies the spin evaluation with the mechanical momentum.
function rf_call!(fun, b, K, subtract, args...)
    ax = -K * b.v[1, 3] / 2; ay = K * b.v[1, 1] / 2
    subtract && (b.v[1, 2] -= ax; b.v[1, 4] -= ay)
    fun(1, b.coords, args...)
    subtract && (b.v[1, 2] += ax; b.v[1, 4] += ay)
end

# Replay of the traveling-wave cavity with active length L from the upstream kernels.
function replay(V, K, n; subtract, radius=r)
    b = bunch(K; radius)
    drift(ds) = BT.sagan_cavity_outside_drift!(1, b.coords, Val(false), nothing, Val(true), Val(true),
                                               SA[0], SA[K], SA[0.0], 1, a, m, P, ds)
    edge(e) = rf_call!(BT.sagan_cavity_fringe!, b, K, subtract, a, V / L, omega, 0.0, 0.0, m, P, e)
    kick(dV) = rf_call!(BT.sagan_cavity_kick!, b, K, subtract, a, dV, omega, 0.0, 0.0, m, P)
    edge(1)
    if n == 0
        drift(L / 2); kick(V); drift(L / 2)
    else
        for j in 0:n
            kick(V / (n * (j == 0 || j == n ? 2 : 1)))
            j == n || drift(L / n)
        end
    end
    edge(-1)
    b
end

# Transverse spin Sx + iSy of an initially longitudinal unit spin rotated by quaternion q.
function transverse(b)
    q0, qx, qy, qz = b.q[1, :]
    2 * (q0 * qy + qx * qz) + 2im * (qy * qz - q0 * qx)
end

# With u = (ux + iuy)/P₀ the mechanical transverse momentum and w = Sx + iSy, first order in voltage
# in a uniform solenoid gives u′ = −iKu and w′ = −i(1+a)Kw − i a(γ−1)K u. On crest the model's field
# is a forward wave synchronous with the particle, whose body forces vanish at this order. The
# entrance edge field ∫E⊥ds = −(V/L) r/2 acts for the crossing time ds/(βc), so u₀/V = −r/(2βP₀cL);
# its spin impulse depends on ∫E⊥ds alone (BMT per unit length: the 1/β of dt/ds cancels the β of
# β × E), w₀/V = −r[a + 1/(1+γ)]/(2mc²L) = βC u₀/V. The exit edge gives −w₀. The longitudinal electric
# torque vanishes at this order because the unperturbed motion is longitudinal.
function oracle(K, u0)
    w0 = -r * (a + 1 / (1 + gamma0)) / (2m * L)
    exp(-im * (1 + a) * K * L) * (w0 - (gamma0 - 1) * u0 * expm1(im * a * K * L)) - w0
end
physical_derivative(K) = oracle(K, -r / (2beta0 * P * L))
# The kernels' edge kick is −r V/(2P₀cL), the β = 1 limit of the Lorentz impulse; this oracle is what
# they give with mechanical momenta, and the mechanical-momentum replay converges to it.
model_derivative(K) = oracle(K, -r / (2P * L))
# Canonical momenta equal to A give each energy impulse's spin evaluation a false transverse
# direction A/P₀: its two full-strength evaluations add, to first order,
# δ = −iCKr/[P₀c√(1 − K²|r|²/4)] Σⱼ κⱼ exp[−i(1+a)K(L − sⱼ)], with impulse positions sⱼ and voltage
# weights κⱼ (one central impulse for n = 0, else 1/(2n) at the ends and 1/n inside). One
# evaluation at the correct strength adds δ/2. The edge spin evaluations add no first-order term.
function potential_term(K, n)
    s = n == 0 ? [L / 2] : collect(0:n) .* (L / n)
    k = n == 0 ? [1.0] : [j == 0 || j == n ? 1 / (2n) : 1 / n for j in 0:n]
    -im * C * K * r / (P * sqrt(1 - K^2 * abs2(r) / 4)) * sum(k .* exp.(-im * (1 + a) * K .* (L .- s)))
end
derivative(run, h) = (transverse(run(h)) - transverse(run(-h))) / (2h)

println("Julia=", VERSION, " BeamTracking=", pkgversion(BT), " threads=", Threads.nthreads())
defect = false

# (1) Single edge kick at y = 0: the mechanical motion stays in the x–s plane and E is along x, so
# β × E points along y before and after the kick: the quaternion is (cos θ/2, 0, sin θ/2, 0) with
# θ = −edge · G x C / (2P₀c), edge = +1 at the entrance, G the charge times voltage gradient in V/m.
for K in (-K0, 0.0, K0), edge in (1, -1), G in (1e6, 5e6)
    b = bunch(K; radius=0.005 + 0im); bm = bunch(K; radius=0.005 + 0im)
    args = (a, G, omega, 0.0, 0.0, m, P, edge)
    BT.sagan_cavity_fringe!(1, b.coords, args...)
    rf_call!(BT.sagan_cavity_fringe!, bm, K, true, args...)
    theta = -edge * G * 0.005 / (2P) * C
    q_expected = [cos(theta / 2), 0.0, sin(theta / 2), 0.0]
    err = maximum(abs, b.q[1, :] - q_expected)
    maximum(abs, bm.q[1, :] - q_expected) < 3e-16 || error("mechanical-momentum replay misses the fringe oracle")
    K == 0 && err > 3e-16 && error("K = 0 fringe control misses the oracle")
    global defect |= err > 1e-12
    @printf("fringe K=%+.4g edge=%+d G=%.4g V/m: qz=%.4g expected 0; quaternion error %.4g (replay with mechanical momenta %.4g)\n",
            K, edge, G, b.q[1, 4], err, maximum(abs, bm.q[1, :] - q_expected))
end

# (2) Voltage derivative of the transverse spin through the whole cavity, central step ±100 V.
for K in (-K0, 0.0, K0), n in (0, 1, 4, 16, 64, 256)
    measured = derivative(v -> public_run(v, K, n), 100.0)
    replayed = derivative(v -> replay(v, K, n; subtract=true), 100.0)
    expected = physical_derivative(K)
    term = measured - replayed
    # The replay's residual is the solenoid spin quadrature of the drift steps; it falls as n grows.
    n >= 64 && abs(replayed - model_derivative(K)) > 3e-18 && error("mechanical-momentum replay misses the model oracle")
    K == 0 && abs(measured - expected) > 2e-20 && error("K = 0 control misses the analytic derivative")
    abs(term - potential_term(K, n)) > 1e-21 && error("vector-potential term misses its analytic value")
    global defect |= K != 0 && abs(term) > 1e-13
    @printf("derivative K=%+.4g n_cells=%d dS/dV=(%.4g, %.4g)/V expected (%.4g, %.4g)/V; vector-potential term %.4g/V (analytic value differs by %.4g/V) = %.4g%% of expected, %.4g%% at single impulse strength; remainder from the kernels' β = 1 edge kick %.4g/V (replay minus its oracle %.4g/V)\n",
            K, n, real(measured), imag(measured), real(expected), imag(expected), abs(term),
            abs(term - potential_term(K, n)), K == 0 ? 0.0 : 100abs(term) / abs(expected),
            K == 0 ? 0.0 : 50abs(term) / abs(expected), abs(model_derivative(K) - expected),
            abs(replayed - model_derivative(K)))
end
# The standing-wave cavity adds only the ponderomotive kick, quadratic in voltage.
sw = derivative(v -> public_run(v, K0, 4; traveling_wave=false), 100.0)
tw = derivative(v -> public_run(v, K0, 4), 100.0)
@printf("standing wave K=+0.3 n_cells=4: dS/dV differs from the traveling wave by %.4g/V\n", abs(sw - tw))

# Magnitude at 1 MV, four cells: final transverse spin with and without the vector potential.
pub = public_run(1e6, K0, 4)
mech = replay(1e6, K0, 4; subtract=true)
@printf("1 MV, 4 cells, K=+0.3: transverse spin %.4g vs %.4g with mechanical momenta, difference %.4g\n",
        abs(transverse(pub)), abs(transverse(mech)), abs(transverse(pub) - transverse(mech)))
for (K, radius) in ((0.0, r), (K0, 0.0im))
    d = maximum(abs, public_run(1e6, K, 4; radius).q - replay(1e6, K, 4; subtract=true, radius).q)
    d < 3e-15 || error("zero-field or on-axis control differs")
    @printf("control K=%.4g, offset %.4g m: quaternion difference from mechanical-momentum replay %.4g\n", K, abs(radius), d)
end
bs = public_run(1e6, K0, 4; rows=16, simd=false)
bv = public_run(1e6, K0, 4; rows=16, simd=true)
@printf("16 particles scalar vs explicit SIMD: quaternion difference %.4g\n", maximum(abs, bs.q - bv.q))
println(defect ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
