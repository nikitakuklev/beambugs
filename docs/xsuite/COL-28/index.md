---
title: "COL-28: IBS Coulomb-log widths apply an extra β₀² to momentum dispersion"
hide:
  - toc
---

# COL-28 — IBS Coulomb-log widths apply an extra β₀² to momentum dispersion

| | |
|---|---|
| Code | [Xsuite](../index.md) · Collective effects |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-28 on xfields release [v0.28.2](https://github.com/xsuite/xfields/tree/v0.28.2) (`005368b`) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`AnalyticalIBS.coulomb_log`, _analytical.py:271–388](https://github.com/xsuite/xfields/blob/005368b944f52cd75e540a0684513cd2f7c81a45/xfields/ibs/_analytical.py#L271-L388)<br>[Lines 368–369](https://github.com/xsuite/xfields/blob/005368b944f52cd75e540a0684513cd2f7c81a45/xfields/ibs/_analytical.py#L368-L369)<br>[line 748](https://github.com/xsuite/xfields/blob/005368b944f52cd75e540a0684513cd2f7c81a45/xfields/ibs/_analytical.py#L748)<br>[line 1436](https://github.com/xsuite/xfields/blob/005368b944f52cd75e540a0684513cd2f7c81a45/xfields/ibs/_analytical.py#L1436)<br>[the maximum impact parameter as the smaller of σₓ and the Debye length, xfields.tex:2514–2523](https://github.com/xsuite/xsuite/blob/54569d7408238c560265728a45b2ce87ee900223/docs/physics_manual/xfields.tex#L2514-L2523)<br>[MAD-X `ibs`, ibsdb.f90](https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/7998e738eca575c82a424138517c2a17115f3cdb/src/ibsdb.f90) |

Analytical intrabeam-scattering (IBS) rates in the Nagaitsev and Bjorken–Mtingwa formalisms compute the Coulomb logarithm from beam widths whose dispersive part is Dσδβ₀² instead of Dσδ, where D is the momentum dispersion, σδ the rms relative momentum spread and β₀ the reference speed over c. Below the ultrarelativistic limit, whenever a dispersive width enters the cutoff, this shrinks the maximum impact parameter and reduces every growth rate in magnitude. Tracked closed-orbit derivatives establish the dispersive displacement Dδ. For a coasting beam of 3.000×10⁷ antiprotons at β₀ = 0.1060 on ring-averaged ELENA optics with D = 1.242 m, 5.000 µm geometric emittances and σδ = 0.002000, the logarithm falls 0.7997% short of native MAD-X IBS, shrinking every growth rate by 0.7997%.

Run `python COL-28.py`.

??? example "Reproducer: COL-28.py"

    [Download COL-28.py](COL-28.py)

    ```python
    """COL-28: IBS Coulomb-log widths apply an extra β₀² to momentum dispersion

    Analytical intrabeam-scattering (IBS) rates in the Nagaitsev and Bjorken–Mtingwa formalisms compute the Coulomb logarithm from beam widths whose dispersive part is Dσδβ₀² instead of Dσδ, where D is the momentum dispersion, σδ the rms relative momentum spread and β₀ the reference speed over c. Below the ultrarelativistic limit, whenever a dispersive width enters the cutoff, this shrinks the maximum impact parameter and reduces every growth rate in magnitude. Tracked closed-orbit derivatives establish the dispersive displacement Dδ. For a coasting beam of 3.000×10⁷ antiprotons at β₀ = 0.1060 on ring-averaged ELENA optics with D = 1.242 m, 5.000 µm geometric emittances and σδ = 0.002000, the logarithm falls 0.7997% short of native MAD-X IBS, shrinking every growth rate by 0.7997%.

    Setup: Run on Linux so the script can list the loaded prebuilt libraries through /proc/self/maps.

    The script builds constant-optics rings, one with ELENA's ring-averaged optics and antiproton reference and the others proton fixtures, and takes the dispersion from central differences of tracked closed orbits. Changing dispersion at fixed emittance, beta function, energy and population leaves the temperature and minimum impact parameter unchanged, so the expected logarithm is the zero-dispersion logarithm plus the log ratio of the maximum impact parameters computed from the physical width √(εβ + D²σδ²). The fixtures cover the beam-width and Debye-length cutoff branches, both planes, bunched and coasting beams; zero dispersion, a non-limiting vertical width and β₀ → 1 are controls. Replacing only the returned logarithm by the expected one shows the growth-rate factor in both formalisms.
    """

    import importlib
    import json
    import os
    import platform
    from pathlib import Path
    from unittest.mock import patch

    for _name in (
        "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS", "NPROC", "PJRT_NPROC",
    ):
        os.environ[_name] = "1"
    os.environ["XSUITE_ALLOW_KERNEL_COMPILATION"] = "0"
    os.environ["XSUITE_CFFI_FORBID_COMPILE"] = "1"

    import numpy as np
    import xobjects as xo
    import xtrack as xt
    from xfields.ibs import BjorkenMtingwaIBS, NagaitsevIBS

    xo.settings.allow_kernel_compilation = False
    CTX = xo.ContextCpu(omp_num_threads=0)
    BEAM = dict(gemitt_x=1.2e-7, gemitt_y=2e-7, sigma_delta=1.4e-3, bunch_length=0.8)
    FIXTURE = dict(length=43.0, betx=7.0, bety=11.0, alfx=0.2, alfy=-0.3)
    FIXTURE_SLOPES = (0.07, -0.04)  # dpx/dx and dpy/dy
    # ELENA with its 0.1000 GeV/c antiproton reference (kinetic energy 5.314 MeV):
    # circumference and length-weighted mean beta functions from MAD-X 5.09.03 TWISS
    # of the ELENA lattice in Xtrack's test data. The mean momentum dispersion is
    # beta0 times MAD-X's energy-convention dx/dpt; the vertical mean is zero.
    # Native MAD-X IBS on this lattice returns the Coulomb logarithm that the
    # expected value below reproduces, so the case needs neither the lattice nor MAD-X.
    ELENA = dict(length=30.405312779755484, betx=3.767083679024573, bety=3.580692141960383)
    ELENA_D = 1.2418449668461478
    ELENA_BEAM = dict(gemitt_x=5e-6, gemitt_y=5e-6, sigma_delta=2e-3, bunch_length=1.0,
                      total_beam_intensity=30_000_000, bunched=False)


    def make_line(reference, optics, dx, dy, slopes=(0.0, 0.0)):
        line = xt.Line(elements=[xt.LineSegmentMap(
            qx=0.23, qy=0.31, dx=dx, dy=dy, dpx=slopes[0] * dx, dpy=slopes[1] * dy,
            longitudinal_mode="frozen", **optics)])
        line.particle_ref = xt.Particles(**reference)
        line.build_tracker(_context=CTX)
        return line, line.twiss(method="4d")


    def tracked_dispersion(line):
        # Central differences of tracked closed orbits; the halved step must agree.
        result = []
        for step in (2e-5, 1e-5):
            plus = line.find_closed_orbit(delta0=step)
            minus = line.find_closed_orbit(delta0=-step)
            result.append([(float(getattr(plus, a)[0]) - float(getattr(minus, a)[0])) / (2 * step)
                           for a in ("x", "y")])
        return result


    def max_impact(tw, params, dx, dy):
        # Physical widths: x = x_beta + D*delta gives sigma^2 = eps*beta + (D*sigma_delta)^2.
        sx = np.sqrt(params["gemitt_x"] * tw.betx[0] + (dx * params["sigma_delta"])**2)
        sy = np.sqrt(params["gemitt_y"] * tw.bety[0] + (dy * params["sigma_delta"])**2)
        # Documented prescription: b_max = min(sigma_x, Debye length), with the Debye
        # length proportional to sqrt(T/n) and n proportional to 1/(sigma_x*sigma_y).
        # 7434*sqrt(T*V/N) m is Xfields' 743.4*sqrt(T/n) cm for |q0| = 1. The absolute
        # value selects the branch; within one branch only ratios enter.
        temperature = (tw.gamma0**2 - 1) * tw.particle_on_co.mass0 * params["gemitt_x"] / tw.betx[0]
        volume = (8 * np.pi**1.5 * sx * sy * params["bunch_length"] if params["bunched"]
                  else 4 * np.pi * sx * sy * tw.line_length)
        debye = 7434 * np.sqrt(temperature * volume / params["total_beam_intensity"])
        return float(min(sx, debye)), ("width" if sx < debye else "Debye"), float(sx)


    def compare_log(label, reference, optics, slopes, dx, dy, params):
        line, tw = make_line(reference, optics, dx, dy, slopes)
        disp = tracked_dispersion(line)
        np.testing.assert_allclose(disp, [[dx, dy], [dx, dy]], rtol=2e-10, atol=2e-10)
        _, tw0 = make_line(reference, optics, 0.0, 0.0, slopes)
        base = float(BjorkenMtingwaIBS(tw0).coulomb_log(**params))
        b0, _, _ = max_impact(tw0, params, 0.0, 0.0)
        b1, branch, sx = max_impact(tw, params, *disp[-1])
        expected = base + np.log(b1 / b0)
        observed = float(BjorkenMtingwaIBS(tw).coulomb_log(**params))
        assert float(NagaitsevIBS(tw).coulomb_log(**params)) == observed
        print(f"{label}: observed_log={observed:.10g} expected_log={expected:.10g} "
              f"difference={observed - expected:.4g} deficit={100 * (1 - observed / expected):.4f}% "
              f"branch={branch} sigma_x={sx * 1e3:.4f}_mm "
              f"tracked_D=({disp[-1][0]:.10g},{disp[-1][1]:.10g})_m "
              "derivation=L(0)+ln[bmax(D)/bmax(0)],bmax=min(sigma,Debye),"
              "sigma^2=eps*beta+(D*sigma_delta)^2; Nagaitsev log identical")
        return tw, observed, expected


    def compare_rates(tw, params, observed, expected):
        for cls in (NagaitsevIBS, BjorkenMtingwaIBS):
            model = cls(tw)
            rates = np.array(model.growth_rates(**params).as_tuple())
            # Replace only the shared logarithm; all collision coefficients
            # stay at their implemented values.
            with patch.object(model, "coulomb_log", return_value=expected):
                fixed = np.array(model.growth_rates(**params).as_tuple())
            ratio = rates / fixed
            np.testing.assert_allclose(ratio, observed / expected, rtol=2e-12)
            print(f"RATES {cls.__name__} (Kx,Ky,Kz)_per_s: observed={rates.tolist()} "
                  f"expected={fixed.tolist()} ratio={ratio[0]:.6f} "
                  f"deficit={100 * (1 - ratio[0]):.4f}% "
                  "derivation=rates proportional to the Coulomb logarithm")


    def main():
        print(f"RUNTIME python={platform.python_version()} context=ContextCpu(serial) double "
              "deterministic compilation=forbidden")
        for name in ("xsuite", "xtrack", "xobjects", "xpart", "xfields", "xdeps", "xcoll"):
            module = importlib.import_module(name)
            print(f"PACKAGE {name} {module.__version__} {module.__file__}")

        antiproton = dict(mass0=xt.PROTON_MASS_EV, q0=-1, p0c=1e8)
        ref = xt.Particles(**antiproton)
        print(f"ELENA_INPUTS: antiproton p0c=0.1000_GeV beta0={ref.beta0[0]:.4f} "
              f"kinetic_energy={(ref.energy0[0] - ref.mass0) / 1e6:.4f}_MeV "
              f"circumference={ELENA['length']:.4f}_m betx={ELENA['betx']:.4f}_m "
              f"bety={ELENA['bety']:.4f}_m D=({ELENA_D:.4f},0)_m "
              f"gemitt=({ELENA_BEAM['gemitt_x']:.3e},{ELENA_BEAM['gemitt_y']:.3e})_m "
              f"sigma_delta={ELENA_BEAM['sigma_delta']:.6f} "
              f"N={ELENA_BEAM['total_beam_intensity']:.3e} coasting "
              "source=MAD-X TWISS ring averages of the ELENA lattice")
        defects = []
        tw, observed, expected = compare_log(
            "ELENA_ring_average_coasting", antiproton, ELENA, (0.0, 0.0), ELENA_D, 0.0, ELENA_BEAM)
        defects.append(observed < expected - 0.02)
        compare_rates(tw, ELENA_BEAM, observed, expected)

        cases = [
            # label, beta0, Dx, Dy, population, bunched, kind
            ("horizontal_width_branch", 0.42, 2.3, 0.0, 30_000_000, True, "defect"),
            ("horizontal_Debye_branch", 0.42, 2.3, 0.0, 10**12, True, "defect"),
            ("vertical_Debye_branch", 0.42, 0.0, 1.6, 10**12, True, "defect"),
            ("both_planes_Debye_branch", 0.42, 2.3, 1.6, 10**12, True, "defect"),
            ("both_planes_coasting", 0.42, 2.3, 1.6, 10**12, False, "defect"),
            ("CONTROL_zero_dispersion", 0.42, 0.0, 0.0, 1000, True, "exact"),
            ("CONTROL_vertical_width_not_limiting", 0.42, 0.0, 1.6, 1000, True, "exact"),
            ("CONTROL_ultrarelativistic", 0.99999999, 2.3, 0.0, 1000, True, "limit"),
        ]
        for label, beta0, dx, dy, population, bunched, kind in cases:
            params = dict(BEAM, total_beam_intensity=population, bunched=bunched)
            proton = dict(mass0=xt.PROTON_MASS_EV, beta0=beta0)
            tw, observed, expected = compare_log(
                label, proton, FIXTURE, FIXTURE_SLOPES, dx, dy, params)
            if kind == "exact":
                assert abs(observed - expected) < 2e-13
            elif kind == "limit":
                assert abs(observed - expected) < 2e-8
            else:
                defects.append(observed < expected - 0.02)
            if label == "horizontal_width_branch":
                compare_rates(tw, params, observed, expected)

        libraries = sorted({row.split()[-1] for row in Path("/proc/self/maps").read_text().splitlines()
                            if "/xsuite/lib/" in row and ".so" in row})
        print("KERNEL_LIBRARIES", json.dumps(libraries))
        print("DEFECT REPRODUCED" if defects and all(defects) else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-29</span> | xfields 0.27.5 (`223b4fa134a1`), installed wheel, prebuilt kernels, compilation forbidden, CPU, serial |
| Confirmed<br><small class="bb-scope">finite-β dispersion widths in the shared analytical IBS Coulomb log</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xfields 0.28.0 (`c453e93bce93866a6ae65a8557569b1a128fbdb7`), Xsuite 0.69.0 head set, xtrack 0.119.0, serial prebuilt kernels (compilation forbidden), CPU, double; cpymad 1.19.0, MAD-X 5.09.03 |

