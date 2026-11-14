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
| Last reproduced | 2026-11-13 on xfields release [v0.28.0](https://github.com/xsuite/xfields/tree/v0.28.0) (`c453e93`) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`AnalyticalIBS.coulomb_log`, _analytical.py:271–395](https://github.com/xsuite/xfields/blob/c453e93bce93866a6ae65a8557569b1a128fbdb7/xfields/ibs/_analytical.py#L271-L395)<br>[Lines 368–369](https://github.com/xsuite/xfields/blob/c453e93bce93866a6ae65a8557569b1a128fbdb7/xfields/ibs/_analytical.py#L368-L369)<br>[line 748](https://github.com/xsuite/xfields/blob/c453e93bce93866a6ae65a8557569b1a128fbdb7/xfields/ibs/_analytical.py#L748)<br>[line 1436](https://github.com/xsuite/xfields/blob/c453e93bce93866a6ae65a8557569b1a128fbdb7/xfields/ibs/_analytical.py#L1436)<br>[the maximum impact parameter as the smaller of σₓ and the Debye length, xfields.tex:2514–2523](https://github.com/xsuite/xsuite/blob/b04bac5604e67eaa10d7055514f0c44b26b4ac97/docs/physics_manual/xfields.tex#L2514-L2523)<br>[MAD-X `ibs`, ibsdb.f90](https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/7998e738eca575c82a424138517c2a17115f3cdb/src/ibsdb.f90) |

Analytical intrabeam-scattering (IBS) rates in both the Nagaitsev and Bjorken–Mtingwa formalisms compute the Coulomb logarithm from beam widths whose dispersive part is Dσδβ₀² instead of Dσδ, where D is the momentum dispersion, σδ the rms relative momentum spread and β₀ the reference speed over c. Below the ultrarelativistic limit this shrinks the maximum impact parameter and lowers every growth rate. Tracked closed-orbit derivatives establish the dispersive displacement Dδ, and native MAD-X IBS on matching averaged optics uses the full width. For 3.000×10⁷ protons at β₀ = 0.4200 with D = 2.300 m and σδ = 0.001400, the logarithm is 14.76 instead of 15.90 and every growth rate is 7.127% too small in magnitude.

Run `python COL-28.py`.

??? example "Reproducer: COL-28.py"

    [Download COL-28.py](COL-28.py)

    ```python
    """COL-28: IBS Coulomb-log widths apply an extra β₀² to momentum dispersion

    Analytical intrabeam-scattering (IBS) rates in both the Nagaitsev and Bjorken–Mtingwa formalisms compute the Coulomb logarithm from beam widths whose dispersive part is Dσδβ₀² instead of Dσδ, where D is the momentum dispersion, σδ the rms relative momentum spread and β₀ the reference speed over c. Below the ultrarelativistic limit this shrinks the maximum impact parameter and lowers every growth rate. Tracked closed-orbit derivatives establish the dispersive displacement Dδ, and native MAD-X IBS on matching averaged optics uses the full width. For 3.000×10⁷ protons at β₀ = 0.4200 with D = 2.300 m and σδ = 0.001400, the logarithm is 14.76 instead of 15.90 and every growth rate is 7.127% too small in magnitude.

    Setup: Run on Linux so the script can list the loaded prebuilt libraries through /proc/self/maps.

    The script builds constant-optics proton rings and takes the dispersion from central differences of tracked closed orbits. Changing dispersion at fixed emittance, beta function, energy and population leaves the temperature and minimum impact parameter unchanged, so the expected logarithm is the zero-dispersion logarithm plus the log ratio of the maximum impact parameters computed from the physical width √(εβ + D²σδ²). Cases cover the beam-width and Debye-length cutoff branches, both planes, bunched and coasting beams; zero dispersion, a non-limiting vertical width and β₀ → 1 are controls. Replacing only the returned logarithm by the expected one shows the growth-rate factor in both formalisms.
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


    def make_line(beta0, dx, dy):
        line = xt.Line(elements=[xt.LineSegmentMap(
            length=43.0, qx=0.23, qy=0.31, betx=7.0, bety=11.0, alfx=0.2, alfy=-0.3,
            dx=dx, dy=dy, dpx=0.07 * dx, dpy=-0.04 * dy, longitudinal_mode="frozen")])
        line.particle_ref = xt.Particles(mass0=xt.PROTON_MASS_EV, beta0=beta0)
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
        # Only ratios at fixed temperature enter, so the absolute constants cancel.
        temperature = (tw.gamma0**2 - 1) * tw.particle_on_co.mass0 * params["gemitt_x"] / tw.betx[0]
        volume = (8 * np.pi**1.5 * sx * sy * params["bunch_length"] if params["bunched"]
                  else 4 * np.pi * sx * sy * tw.line_length)
        debye = 7434 * np.sqrt(temperature * volume / params["total_beam_intensity"])
        return float(min(sx, debye)), ("width" if sx < debye else "Debye"), float(sx)


    def main():
        print(f"RUNTIME python={platform.python_version()} context=ContextCpu(serial) double "
              "deterministic compilation=forbidden")
        for name in ("xsuite", "xtrack", "xobjects", "xpart", "xfields", "xdeps", "xcoll"):
            module = importlib.import_module(name)
            print(f"PACKAGE {name} {module.__version__} {module.__file__}")

        defects = []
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
            line, tw = make_line(beta0, dx, dy)
            disp = tracked_dispersion(line)
            np.testing.assert_allclose(disp, [[dx, dy], [dx, dy]], rtol=2e-10, atol=2e-10)
            _, tw0 = make_line(beta0, 0.0, 0.0)
            base = float(BjorkenMtingwaIBS(tw0).coulomb_log(**params))
            b0, _, _ = max_impact(tw0, params, 0.0, 0.0)
            b1, branch, sx = max_impact(tw, params, *disp[-1])
            expected = base + np.log(b1 / b0)
            observed = float(BjorkenMtingwaIBS(tw).coulomb_log(**params))
            assert float(NagaitsevIBS(tw).coulomb_log(**params)) == observed
            print(f"{label}: observed_log={observed:.10g} expected_log={expected:.10g} "
                  f"difference={observed - expected:.4g} branch={branch} sigma_x={sx * 1e3:.4f}_mm "
                  f"tracked_D=({disp[-1][0]:.10g},{disp[-1][1]:.10g})_m "
                  "derivation=L(0)+ln[bmax(D)/bmax(0)],bmax=min(sigma,Debye),"
                  "sigma^2=eps*beta+(D*sigma_delta)^2; Nagaitsev log identical")
            if kind == "exact":
                assert abs(observed - expected) < 2e-13
            elif kind == "limit":
                assert abs(observed - expected) < 2e-8
            else:
                defects.append(observed < expected - 0.02)

            if label == "horizontal_width_branch":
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

