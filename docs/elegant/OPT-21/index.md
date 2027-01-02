---
title: "OPT-21: Tracking tune shift with amplitude ignores nuy_roi_width"
hide:
  - toc
---

# OPT-21 — Tracking tune shift with amplitude ignores nuy_roi_width

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`computeTuneShiftWithAmplitude`, peak windows, src/twiss.cc:3647–3650](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L3647-L3650)<br>[the namelist, src/twiss.nl:34–38](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.nl#L34-L38)<br>[`nux_roi_width`, `nuy_roi_width` are the widths of the regions of interest for the x and y tunes, doc/elegant.tex:8763–8768](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8763-L8768) |

In tracking mode, Elegant's `tune_shift_with_amplitude` searches the vertical tune peak within `nux_roi_width` and never reads the documented `nuy_roi_width`. For eight FODO cells with a thin octupole on a 4×4 amplitude grid up to 2 mm, where the vertical tune νy varies by 2.115×10⁻⁵ across the grid, changing `nuy_roi_width` from 0.02 to 10⁻¹⁰ leaves every tracked tune and fitted coefficient bit-identical. On a 3×3 grid reaching 60 mm horizontally (y₁ = 10⁻⁵ m), setting `nux_roi_width` = 2×10⁻³ with `nuy_roi_width` = 0.02 excludes the true vertical peaks without a NAFF failure message and flips the tune-shift coefficient dνy/dAx (where Ax is horizontal action) from −8.014 m⁻¹ to +0.8991 m⁻¹. Independent map tracking confirms the −8.014 m⁻¹ tunes.

Run `python OPT-21.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-21.py"

    [Download OPT-21.py](OPT-21.py)

    ```python
    """OPT-21: Tracking tune shift with amplitude ignores nuy_roi_width

    In tracking mode, Elegant's `tune_shift_with_amplitude` searches the vertical tune peak within
    `nux_roi_width` and never reads the documented `nuy_roi_width`. For eight FODO cells with a thin
    octupole on a 4×4 amplitude grid up to 2 mm, where the vertical tune νy varies by 2.115×10⁻⁵ across
    the grid, changing `nuy_roi_width` from 0.02 to 10⁻¹⁰ leaves every tracked tune and fitted
    coefficient bit-identical. On a 3×3 grid reaching 60 mm horizontally (y₁ = 10⁻⁵ m), setting
    `nux_roi_width` = 2×10⁻³ with `nuy_roi_width` = 0.02 excludes the true vertical peaks without a NAFF
    failure message and flips the tune-shift coefficient dνy/dAx (where Ax is horizontal action) from
    −8.014 m⁻¹ to +0.8991 m⁻¹. Independent map tracking confirms the −8.014 m⁻¹ tunes.

    The script runs serial Elegant (and with `--mpi`, 3-rank Pelegant) `tune_shift_with_amplitude` in
    tracking mode on eight FODO cells with one thin octupole. It compares `nuy_roi_width` = 0.02 and
    10⁻¹⁰ on a 4×4 grid up to 2 mm, tests a 3×3 large-amplitude grid (x₁ = 60 mm, y₁ = 10⁻⁵ m) where
    `nux_roi_width` = 2×10⁻³ with `nuy_roi_width` = 0.02 flips the sign of dνy/dAx, and verifies the
    amplitude-scaling controls (`scale_up_factor`, `scale_up_limit`, `scale_down_factor`) with valid
    `scale_up_limit < scale_down_limit` settings.
    """

    import numpy as np
    from _elegant import modes, run, verdict

    LATTICE = """F: QUAD,L=0.25,K1=1.1,ORDER=1
    G: QUAD,L=0.25,K1=-1.0,ORDER=1
    D: DRIF,L=0.7
    E: DRIF,L=0.9
    O: MULT,ORDER=3,KNL=3.0
    C: LINE=(F,D,G,E)
    A: LINE=(O,8*C)
    """
    COMMON = "turns=4096, x0=1e-6, y0=1e-6, x1=0.002, y1=0.002, grid_size=4, order=1"
    COEFFICIENTS = ["dnux/dAx", "dnux/dAy", "dnuy/dAx", "dnuy/dAy"]
    X0, X1 = 1e-6, 2e-3


    def tswa(options, mode, common=COMMON):
        """Tracked grid (x, y, nux, nuy), fitted coefficients, and log for one set of options."""
        commands = (
            "&run_setup lattice=lattice.lte, use_beamline=A, p_central_mev=2400, default_order=3 &end\n"
            f"&tune_shift_with_amplitude {common}, tune_output=tunes.sdds, {options} &end\n"
            "&twiss_output filename=twiss.sdds, matched=1, output_at_each_step=1, concat_order=3 &end\n"
            "&run_control &end\n&bunched_beam &end\n&track &end\n"
        )
        result = run(
            {"lattice.lte": LATTICE, "run.ele": commands}, mode, outputs=("tunes.sdds", "twiss.sdds")
        )
        grid = np.array(
            [np.asarray(result["tunes.sdds"][0, c], float) for c in ("x", "y", "nux", "nuy")]
        )
        coefficients = np.array([float(result["twiss.sdds"][name][0]) for name in COEFFICIENTS])
        return grid, coefficients, result["log"]


    def identical(a, b):
        return a[0].shape == b[0].shape and np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])


    def largest(x1):
        """Largest grid amplitude on a square grid, sqrt((x1 - x0)^2 + x0^2)."""
        return float(np.hypot(x1 - X0, X0))


    OFF = "scale_up_factor=1"
    # Above both planes' tune changes at 2 mm (1.16e-5, 2.11e-5) and below those at 4 mm.
    UP = "scale_up_limit=2e-5"
    # Below both planes' tune changes at 2 mm and above those at 1 mm.
    DOWN = "scale_up_factor=1, scale_down_limit=5e-6"

    defect = False
    for mode in modes():
        base = tswa(f"{OFF}, nuy_roi_width=0.02", mode)
        dx, dy = np.ptp(base[0][2]), np.ptp(base[0][3])
        print(
            f"{mode} control: tune ranges on the grid nux={dx:.4g}, nuy={dy:.4g}; "
            f"largest x={base[0][0].max():.10g} m; coefficients {', '.join(COEFFICIENTS)} (1/m)="
            f"{np.array2string(base[1], precision=8)}"
        )
        narrow = tswa(f"{OFF}, nuy_roi_width=1e-10", mode)
        same = identical(base, narrow)
        print(
            f"{mode} nuy_roi_width 0.02 -> 1e-10: observed={'identical' if same else 'different'} "
            "expected=different"
        )
        defect |= same

        # Horizontal amplitudes to 60 mm move nux by 6.7e-4 per grid step and nuy by 3.8e-3, so a
        # 2e-3 horizontal window keeps the horizontal peak and a 0.02 vertical window keeps the
        # vertical peak when nuy_roi_width is honored.
        large = (
            "turns=4096, x0=1e-6, y0=1e-6, x1=0.06, y1=1e-5, grid_size=3, order=1, scale_down_limit=0.4"
        )
        wide = tswa(f"{OFF}, nux_roi_width=0.02, nuy_roi_width=0.02", mode, large)
        shared = tswa(f"{OFF}, nux_roi_width=2e-3, nuy_roi_width=0.02", mode, large)
        ok = np.allclose(shared[0][2:], wide[0][2:], rtol=0, atol=1e-6)
        print(
            f"{mode} nux_roi_width=2e-3, nuy_roi_width=0.02: nuy observed={np.round(shared[0][3], 6)} "
            f"expected={np.round(wide[0][3], 6)}; dnuy/dAx observed={shared[1][2]:.4g} "
            f"expected={wide[1][2]:.4g} 1/m; NAFF failures={shared[2].count('NAFF failed')}"
        )
        defect |= not ok

        # Amplitude scaling checks (valid scale_up_limit < scale_down_limit).
        for label, options, expected in (
            ("no scaling", OFF, X1),
            ("scale_up_factor=2", f"{UP}, scale_up_factor=2", 2 * X1),
            ("scale_up_factor=5", f"{UP}, scale_up_factor=5", 5 * X1),
            ("scale_up_factor=2, scale_up_limit=1e-10", "scale_up_limit=1e-10, scale_up_factor=2", X1),
            ("scale_down_factor=2", f"{DOWN}, scale_down_factor=2", X1 / 2),
            ("scale_down_factor=10", f"{DOWN}, scale_down_factor=10", X1 / 10),
        ):
            grid, _, _ = tswa(options, mode)
            scale_ok = np.allclose(
                [grid[0].max(), grid[1].max()], largest(expected), rtol=1e-12, atol=0
            )
            print(
                f"{mode} {label}: largest x, y observed=[{grid[0].max():.10g}, {grid[1].max():.10g}] m "
                f"expected={largest(expected):.10g} m; tune ranges=[{np.ptp(grid[2]):.4g}, "
                f"{np.ptp(grid[3]):.4g}]"
            )
            defect |= not scale_ok
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |
| Confirmed<br><small class="bb-scope">nuy_roi_width, scale_down_factor, scale_up_factor and scale_up_limit</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |

