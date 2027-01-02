# COL-20: `SaganCavity` ignores the element's intrabeam-scattering model
#
# With an intrabeam-scattering (IBS) model selected through `ibs_model` on a positive-length `RFCavity` tracked by `SaganCavity()`, tracking leaves every particle exactly as with IBS off. The cavity must apply the IBS kick for its length at its entrance, as the `SolenoidKick()` and `DriftKick()` methods do for the same element. For 1.000 × 10¹⁰ electrons at 100.0 MeV/c in one 0.6000 m, 500.0 MHz, 0.7500 MV cavity at the RF zero crossing, an analytic damping kick for equal rest-frame momentum widths predicts a 7.040 × 10⁻⁷ rms change in the relative momentum deviation pz, which both other methods reproduce. `SaganCavity()` gives exactly zero for the damping-only, fluctuation-only and combined models, in direct and prepared tracking.
#
# The script tracks 1600 electrons with exactly prescribed Gaussian moments through one unsliced cavity with each method and each IBS model, and compares the exit coordinates with the same method's IBS-off result. The expected damping-only change applies the analytic entrance kick to each particle and tracks the kicked coordinates through the method's own IBS-off cavity. `SolenoidKick()` and `DriftKick()` are the controls; the RF field changes pz by far more than the IBS kick under every method.
using BeamTracking, Beamlines, AtomicAndPhysicalConstants
const BTBL = Base.get_extension(BeamTracking, :BeamTrackingBeamlinesExt)
import BeamTracking
using LinearAlgebra, Printf, Random

BLAS.set_num_threads(1)
Threads.nthreads() == 1 || error("Run with JULIA_NUM_THREADS=1")

const NMAC = 1600
const NREAL = 1.0e10
const PC = 100.0e6                    # reference momentum times c, eV
const LEN = 0.60
const ELECTRON = Species("electron")
const U0 = PC / massof(ELECTRON)      # reference beta*gamma
const GAMMA0 = hypot(1, U0)
const SP = 3.0e-6
# rms of (x, px, y, py, z, pz); the pz width is gamma0 times the transverse momentum width, so the
# three momentum widths are equal in the bunch rest frame
const WIDTHS = [80e-6, SP, 40e-6, SP, 1.2e-3, GAMMA0 * SP]
const MOM = [2, 4, 6]
const MODELS = (IBSModel.GaussianDampingOnly, IBSModel.Gaussian, IBSModel.GaussianFluctuationsOnly)

function input_bunch()
    z = randn(Xoshiro(20261205), NMAC, 6)
    z .-= sum(z, dims=1) ./ NMAC
    # Whiten the sample so that its population covariance is exactly diag(WIDTHS.^2).
    z = z / cholesky(Symmetric(z' * z / NMAC)).U
    return z .* WIDTHS'
end

# The Gaussian IBS damping for equal rest-frame momentum widths. The angular integral of the model
# reduces to the integral of n_i^2 over the sphere, 4pi/3, so each particle's three momenta are damped
# by the same fraction A*rho_i/beta_s,i, with rho_i the Gaussian density relative to its peak and beta_s,i the
# longitudinal speed; the Coulomb logarithm uses b_min = 4 r_e/(3 sp^2 u0^2) and the smallest rms
# rest-frame size as b_max.
function analytic_damping(v)
    r = R_ELECTRON
    bmin = 4r / (3 * SP^2 * U0^2)
    bmax = min(WIDTHS[1], WIDTHS[3], GAMMA0 * WIDTHS[5])
    A = 8NREAL * r^2 * log(bmax / bmin) * LEN / (3pi * U0^3 * prod(WIDTHS) * GAMMA0)
    kicked = copy(v)
    for i in axes(v, 1)
        p = 1 + v[i, 6]
        beta_s = sqrt(p^2 - v[i, 2]^2 - v[i, 4]^2) / hypot(p, inv(U0))
        density = exp(-sum(abs2, v[i, :] ./ WIDTHS) / 2)
        kicked[i, MOM] .*= 1 - A * density / beta_s
    end
    return kicked
end

function cavity_track(method, model, v; prepared=false)
    ele = RFCavity(L=LEN, rf_frequency=5.0e8, voltage=7.5e5, dE_ref=0.0,
                   zero_phase=PhaseRef.AboveTransition, n_slices=1, n_steps=1,
                   tracking_method=method, ibs_model=model)
    bl = Branch([Marker(species_ref=ELECTRON, pc_ref=PC), ele]).beamlines[2]
    b = BeamTracking.Bunch(v=copy(v), species=ELECTRON, p_over_q_ref=bl.p_over_q_ref,
                           weight=NREAL / NMAC)
    Random.seed!(271828)
    if prepared
        BeamTracking.track!(b, BTBL.prepare(b, bl; notify=false))
    else
        BeamTracking.track!(b, bl; notify=false)
    end
    all(==(BeamTracking.STATE_ALIVE), b.coords.state) && all(isfinite, b.coords.v) ||
        error("particle lost or nonfinite")
    return Array(b.coords.v)
end

rms(x) = sqrt(sum(abs2, x) / length(x))
changed_words(a, b) = count(reinterpret(UInt64, a) .!= reinterpret(UInt64, b))

function main()
    @printf("ENV Julia=%s BeamTracking=%s Beamlines=%s threads=%d\n", VERSION,
            pkgversion(BeamTracking), pkgversion(Beamlines), Threads.nthreads())
    v = input_bunch()
    damped = analytic_damping(v)
    sagan_ignores = true
    for method in (SaganCavity(), SolenoidKick(), DriftKick())
        name = string(nameof(typeof(method)))
        off = cavity_track(method, IBSModel.None, v)
        expected = cavity_track(method, IBSModel.None, damped)[:, MOM] - off[:, MOM]
        exp_rms = [rms(expected[:, j]) for j in 1:3]
        @printf("METHOD %s rf_rms_pz_change=%.4e expected_damping_rms_change_px_py_pz=(%.4e, %.4e, %.4e) derivation=analytic equal-width entrance damping tracked through the IBS-off cavity\n",
                name, rms(off[:, 6] - v[:, 6]), exp_rms...)
        for model in MODELS, prepared in (false, true)
            on = cavity_track(method, model, v; prepared)
            delta = on[:, MOM] - off[:, MOM]
            obs_rms = [rms(delta[:, j]) for j in 1:3]
            changed = changed_words(on, off)
            expected_text = model == IBSModel.GaussianDampingOnly ?
                @sprintf("(%.4e, %.4e, %.4e)", exp_rms...) : "nonzero"
            @printf("CASE method=%s model=%s prepared=%s changed_coordinates=%d/%d observed_rms_change_px_py_pz=(%.4e, %.4e, %.4e) expected=%s\n",
                    name, model, prepared, changed, length(off), obs_rms..., expected_text)
            if method isa SaganCavity
                sagan_ignores &= changed == 0
            elseif changed == 0 || !all(>(0), obs_rms)
                error("$name control applied no IBS kick")
            elseif model == IBSModel.GaussianDampingOnly
                # Every particle and plane, including the RF transport of the kick.
                for j in 1:3
                    rms(delta[:, j] - expected[:, j]) < 1e-5 * exp_rms[j] ||
                        error("$name control differs from the analytic damping")
                end
            end
        end
    end
    println(sagan_ignores ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
end

main()
