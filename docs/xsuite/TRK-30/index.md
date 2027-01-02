---
title: "TRK-30: Unsliced Bend omits all quantum-radiation photon records"
hide:
  - toc
---

# TRK-30 — Unsliced Bend omits all quantum-radiation photon records

| | |
|---|---|
| Code | [Xsuite](../index.md) · Tracking |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-13 on xtrack release [v0.119.0](https://github.com/xsuite/xtrack/tree/v0.119.0) (`81c4ad1`) |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with xtrack release [v0.122.0](https://github.com/xsuite/xtrack/tree/v0.122.0) (`0f32421`) (head build) |
| Issue | [[gh:https://github.com/xsuite/xsuite/issues/1018]] |
| Pull request | [[gh:https://github.com/xsuite/xtrack/pull/963]], fix |
| Source | [`Bend_track_local_particle`, bend.h:31–44](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/elements_src/bend.h#L31-L44)<br>[`magnet_radiation`, track_magnet_radiation.h:246–265](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/elements_src/track_magnet_radiation.h#L246-L265)<br>[when a record exists, synrad_spectrum.h:505](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/headers/synrad_spectrum.h#L505)<br>[Multipole wrapper, multipole.h:36–42](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/elements_src/multipole.h#L36-L42)<br>[`Line.configure_radiation`, line.py:5016–5036](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/line.py#L5016-L5036)<br>[`start_internal_logging_for_elements_of_type`, line.py:5317–5337](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/line.py#L5317-L5337)<br>[`Bend`, bend.py:65–80](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/bend.py#L65-L80) |

With quantum radiation (`model='quantum'`) and internal photon logging started for `Bend`, tracking through an unsliced Bend leaves the photon record empty, although every emission removes energy from the particles. A static magnetic field does no work, so the recorded photon energies must equal the particles' energy loss, as they do for a Multipole carrying the same field. For 4,096 electrons at 3.000 GeV/c in a 1.200 m bend of radius 20.00 m, the particles lose 13.98 MeV in total, matching the classical synchrotron-radiation loss within statistics, yet zero photons are recorded. Logging leaves the tracked coordinates unchanged.

Run `python TRK-30.py`.

??? example "Reproducer: TRK-30.py"

    [Download TRK-30.py](TRK-30.py)

    ```python
    """TRK-30: Unsliced Bend omits all quantum-radiation photon records

    With quantum radiation (`model='quantum'`) and internal photon logging started for `Bend`, tracking through an unsliced Bend leaves the photon record empty, although every emission removes energy from the particles. A static magnetic field does no work, so the recorded photon energies must equal the particles' energy loss, as they do for a Multipole carrying the same field. For 4,096 electrons at 3.000 GeV/c in a 1.200 m bend of radius 20.00 m, the particles lose 13.98 MeV in total, matching the classical synchrotron-radiation loss within statistics, yet zero photons are recorded. Logging leaves the tracked coordinates unchanged.

    Setup: Run on Linux so the script can list the loaded prebuilt libraries through /proc/self/maps.

    The script tracks seeded electrons through one Bend with photon logging and compares the recorded photon energy with the particles' energy loss, computed from the energy coordinate and checked against the mass shell. For a single emission step it inverts the sampler's momentum rescaling to obtain the exact photon energy that must be recorded. A Multipole with the same field records photons that balance the loss particle by particle; disabled, mean and quantum-kick radiation produce no records by design.
    """

    import importlib
    import json
    import os
    import platform
    from pathlib import Path

    for _name in (
        "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS", "NPROC", "PJRT_NPROC",
    ):
        os.environ[_name] = "1"
    os.environ["XSUITE_ALLOW_KERNEL_COMPILATION"] = "0"
    os.environ["XSUITE_CFFI_FORBID_COMPILE"] = "1"

    import numpy as np
    import scipy.constants as sc
    import xobjects as xo
    import xtrack as xt

    xo.settings.allow_kernel_compilation = False
    N = 4096
    P0C = 3.0e9
    LENGTH = 1.2
    RHO = 20.0
    CAPACITY = 200_000
    SEED0 = 72_390
    CTX = xo.ContextCpu(omp_num_threads=0)


    def particles():
        result = xt.Particles(
            _context=CTX, p0c=P0C, mass0=xt.ELECTRON_MASS_EV, q0=-1, x=np.zeros(N),
        )
        result._init_random_number_generator(
            seeds=np.arange(SEED0, SEED0 + N, dtype=np.uint32)
        )
        return result


    def bend(**kwargs):
        return xt.Bend(length=LENGTH, angle=LENGTH / RHO, k0=1 / RHO, **kwargs)


    def run_case(label, element, mode, logging=True):
        line = xt.Line(elements={"dipole": element})
        line.build_tracker(_context=CTX)
        line.configure_radiation(model=mode)
        record = None
        if logging:
            record = line.start_internal_logging_for_elements_of_type(
                type(element), capacity=CAPACITY
            )
            # The record is attached to the element and the tracker buffer.
            assert line["dipole"].record is record
            assert line["dipole"].io_buffer is line.tracker.io_buffer
        p = particles()
        delta_i = np.asarray(p.delta).copy()
        ptau_i = np.asarray(p.ptau).copy()
        line.track(p)
        assert np.all(p.state == 1)
        # Energy loss from the public energy coordinate: E - E0 = p0c * ptau.
        loss = -P0C * (np.asarray(p.ptau) - ptau_i)
        delta_f = np.asarray(p.delta)
        # Mass-shell check, E = sqrt((p0c(1+delta))^2 + (mc^2)^2), rationalized to
        # avoid subtracting nearly equal GeV energies.
        e_i = np.hypot(P0C * (1 + delta_i), p.mass0)
        e_f = np.hypot(P0C * (1 + delta_f), p.mass0)
        shell = -P0C**2 * (delta_f - delta_i) * (2 + delta_i + delta_f) / (e_i + e_f)
        np.testing.assert_allclose(loss, shell, rtol=2e-15, atol=2e-6)
        count = int(record._index.num_recorded) if record is not None else None
        photons = float(np.sum(record.photon_energy[:count])) if count else 0.0
        if count is not None:
            assert count < CAPACITY
        # One sampler call rescales momentum as p_f/p_i = 1 - U/E_i, with U the
        # sampled photon-energy sum; inverting it gives U exactly for that step.
        sampled = -e_i * (delta_f - delta_i) / (1 + delta_i)
        if count:
            per_particle = np.bincount(
                np.asarray(record.particle_id[:count], dtype=np.int64),
                weights=np.asarray(record.photon_energy[:count]), minlength=N,
            )
            np.testing.assert_allclose(per_particle, sampled, rtol=0, atol=1e-5)
        coords = np.column_stack([p.x, p.px, p.y, p.py, p.zeta, p.delta])
        if record is not None:
            line.stop_internal_logging_for_elements_of_type(type(element))
        return dict(label=label, count=count, photons=photons, loss=float(np.sum(loss)),
                    mean=float(np.mean(loss)), sem=float(np.std(loss, ddof=1) / np.sqrt(N)),
                    sampled=float(np.sum(sampled)), emitting=int(np.count_nonzero(loss > 0)),
                    coords=coords)


    def main():
        print(f"RUNTIME python={platform.python_version()} context=ContextCpu(serial) "
              f"double seeds={SEED0}..{SEED0 + N - 1} compilation=forbidden")
        for name in ("xsuite", "xtrack", "xobjects", "xpart", "xfields", "xdeps", "xcoll"):
            module = importlib.import_module(name)
            print(f"PACKAGE {name} {module.__version__} {module.__file__}")

        exact = dict(model="bend-kick-bend", integrator="uniform",
                     edge_entry_active=False, edge_exit_active=False)
        default = run_case("bend_default", bend(), "quantum")
        unlogged = run_case("bend_default_no_logging", bend(), "quantum", logging=False)
        same = np.array_equal(default["coords"], unlogged["coords"])
        print(f"CONTROL logging_changes_tracking: observed={not same} expected=False "
              "derivation=record writes do not enter the particle update")
        assert same
        failing = [
            default,
            run_case("bend_exact_body_4_kicks", bend(num_multipole_kicks=4, **exact), "quantum"),
            run_case("bend_exact_body_1_kick", bend(num_multipole_kicks=1, **exact), "quantum"),
        ]
        for row in failing:
            expected = (f"{row['sampled'] / 1e6:.4f}_MeV(sampler_inversion)"
                        if row["label"].endswith("1_kick") else f"{row['loss'] / 1e6:.4f}_MeV")
            print(f"CASE {row['label']}: observed_photons={row['count']} "
                  f"observed_photon_energy={row['photons'] / 1e6:.4f}_MeV "
                  f"particle_energy_loss={row['loss'] / 1e6:.4f}_MeV "
                  f"emitting_particles={row['emitting']}/{N} "
                  f"expected_photon_energy={expected} "
                  "derivation=static_B_does_no_work;photon_energy=particle_energy_loss")

        control = run_case("multipole_control",
                           xt.Multipole(length=LENGTH, knl=[LENGTH / RHO], hxl=LENGTH / RHO),
                           "quantum")
        print(f"CONTROL multipole_same_field: observed_photons={control['count']} "
              f"observed_photon_energy={control['photons'] / 1e6:.6f}_MeV "
              f"expected_photon_energy={control['sampled'] / 1e6:.6f}_MeV "
              "derivation=per-particle sampler inversion within 10 ueV")
        assert control["count"] > 0

        for mode in (None, "mean", "quantum-kick"):
            row = run_case(f"bend_mode_{mode}", bend(), mode)
            print(f"CONTROL bend_mode_{mode}: observed_photons={row['count']} expected=0 "
                  f"mean_loss={row['mean']:.4g}_eV derivation=mode records no individual photons")
            assert row["count"] == 0
            if mode is None:
                assert row["loss"] == 0

        # Classical ultrarelativistic loss on a circle: U = (2/3) r_e mc^2 gamma^4 L/rho^2.
        gamma = np.hypot(P0C, xt.ELECTRON_MASS_EV) / xt.ELECTRON_MASS_EV
        r_e = sc.physical_constants["classical electron radius"][0]
        classical = 2 / 3 * r_e * xt.ELECTRON_MASS_EV * gamma**4 * LENGTH / RHO**2
        pull = (default["mean"] - classical) / default["sem"]
        print(f"SCALE mean_loss_per_electron: observed={default['mean']:.4f}_eV "
              f"classical={classical:.4f}_eV pull={pull:.4f}_standard_errors "
              f"field={P0C / (sc.c * RHO):.4f}_T electrons={N} p0c={P0C / 1e9:.3f}_GeV "
              f"L={LENGTH:.3f}_m rho={RHO:.2f}_m derivation=(2/3)r_e*mc^2*gamma^4*L/rho^2")
        assert abs(pull) < 5

        libraries = sorted({row.split()[-1] for row in Path("/proc/self/maps").read_text().splitlines()
                            if "/xsuite/lib/" in row and ".so" in row})
        print("KERNEL_LIBRARIES", json.dumps(libraries))
        defect = all(row["count"] == 0 and row["loss"] > 0 for row in failing)
        print("DEFECT REPRODUCED" if defect else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | xtrack 0.118.2 (`ad5e808cdc5b`), installed packages, prebuilt kernels (compilation forbidden), CPU, serial |
| Confirmed<br><small class="bb-scope">unsliced Bend quantum photon logging on serial CPU</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xtrack 0.119.0 (`81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f`), Xsuite 0.69.0 head set, serial CPU prebuilt kernels (compilation forbidden), double |

