---
title: "OPT-59: tune_shift_with_amplitude NAFF tune windows are disabled for fractional tunes above 0.5"
hide:
  - toc
---

# OPT-59 — tune_shift_with_amplitude NAFF tune windows are disabled for fractional tunes above 0.5

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`computeTuneShiftWithAmplitude` window limits, src/twiss.cc:3640–3651](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L3640-L3651)<br>[`adjustTuneHalfPlane` calls, src/twiss.cc:4254–4257](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L4254-L4257)<br>[`computeTunesFromTracking` NAFF calls, src/twiss.cc:4188–4244](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L4188-L4244)<br>[`computeTunesFromHistory` NAFF calls, src/twiss.cc:4290–4341](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L4290-L4341)<br>[`PerformNAFF` frequency filter, fftpack/naff.c:197–206](https://github.com/rtsoliday/SDDS/blob/49c8c828c60ed4ca5ff80848a8c944c052b7619f/fftpack/naff.c#L197-L206)<br>[`nux_roi_width` and `nuy_roi_width`, doc/elegant.tex:8763–8768](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8763-L8768) |

In tracking mode, Elegant's `tune_shift_with_amplitude` reflects NAFF tune-window limits above 0.5 as 1 − limit without swapping the bounds. Because the folded lower bound exceeds the upper bound, `PerformNAFF` ignores the window when the fractional betatron tune ν exceeds 0.5 plus half the width. On a linear six-cell FODO ring with a skew quadrupole at default width 0.02, a ring with νₓ = 0.7058 and νᵧ = 0.1423 jumps to νᵧ and 1 − νᵧ, producing a horizontal tune spread of 0.7155 (exact zero) and cutting the largest vertical amplitude in coefficient mode from 299.0 µm to 3.821 µm. A control at νₓ = 0.4380 holds 3.705×10⁻⁹.

Run `python OPT-59.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-59.py"

    [Download OPT-59.py](OPT-59.py)

    ```python
    """OPT-59: tune_shift_with_amplitude NAFF tune windows are disabled for fractional tunes above 0.5

    In tracking mode, Elegant's `tune_shift_with_amplitude` reflects NAFF tune-window limits above 0.5
    as 1 − limit without swapping the bounds. Because the folded lower bound exceeds the upper bound,
    `PerformNAFF` ignores the window when the fractional betatron tune ν exceeds 0.5 plus half the
    width. On a linear six-cell FODO ring with a skew quadrupole at default width 0.02, a ring with
    νₓ = 0.7058 and νᵧ = 0.1423 jumps to νᵧ and 1 − νᵧ, producing a horizontal tune spread of 0.7155
    (exact zero) and cutting the largest vertical amplitude in coefficient mode from 299.0 µm to
    3.821 µm. A control at νₓ = 0.4380 holds 3.705×10⁻⁹.

    The script runs `tune_shift_with_amplitude` in serial Elegant (and with `--mpi`, 3-rank Pelegant) on
    two strictly linear six-cell FODO rings with a weak skew quadrupole (`default_order=1`), computing
    the exact normal-mode tunes from the eigenvalues of the 4×4 one-turn matrix. It checks the below-0.5
    control (`νₓ = 0.4380`) and the above-0.5 ring (`νₓ = 0.7058`) at the default window width 0.02 in
    `spread_only=1` and `spread_only=0` modes, and runs an uncoupled narrow-window (`10⁻¹⁰`) probe that
    fails horizontal NAFF below 0.5 but reports zero horizontal failures above 0.5.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, run, verdict

    QUAD_L, DRIFT_L = 0.25, 1.0
    SKEW_L, SKEW_K1 = 0.05, 0.25
    NCELLS = 6
    TURNS, GRID = 512, 6
    X0, Y0, X1, Y1 = 1e-6, 1e-6, 3e-4, 3e-4
    BELOW = (1.35, -1.25)  # fractional nux ~ 0.4380 (< 0.5), nuy ~ 0.2729
    ABOVE = (2.00, -1.60)  # fractional nux ~ 0.7058 (> 0.5), nuy ~ 0.1423


    def quad2(k1: float, length: float) -> np.ndarray:
        if abs(k1) < 1e-15:
            return np.array([[1.0, length], [0.0, 1.0]])
        w = math.sqrt(abs(k1))
        if k1 > 0:
            c, s = math.cos(w * length), math.sin(w * length)
            return np.array([[c, s / w], [-w * s, c]])
        c, s = math.cosh(w * length), math.sinh(w * length)
        return np.array([[c, s / w], [w * s, c]])


    def block4(mx: np.ndarray, my: np.ndarray) -> np.ndarray:
        m = np.zeros((4, 4))
        m[:2, :2] = mx
        m[2:, 2:] = my
        return m


    def skew_quad4(k1: float, length: float) -> np.ndarray:
        c = s = math.sqrt(0.5)
        rot = np.array([[c, 0, s, 0], [0, c, 0, s], [-s, 0, c, 0], [0, -s, 0, c]])
        return rot.T @ block4(quad2(k1, length), quad2(-k1, length)) @ rot


    def exact_tunes(kqf: float, kqd: float, skew_k1: float = SKEW_K1) -> tuple[float, float]:
        """Exact fractional normal-mode tunes (nu_x, nu_y) from the 4x4 linear one-turn matrix."""
        drift = block4(quad2(0.0, DRIFT_L), quad2(0.0, DRIFT_L))
        qf = block4(quad2(kqf, QUAD_L), quad2(-kqf, QUAD_L))
        qd = block4(quad2(kqd, QUAD_L), quad2(-kqd, QUAD_L))
        cell = drift @ qd @ drift @ qf
        # Uncoupled phase advance gives the half-plane (above or below 0.5) of each mode.
        nux0 = (NCELLS * math.acos(np.trace(cell[:2, :2]) / 2) / (2 * math.pi)) % 1.0
        nuy0 = (NCELLS * math.acos(np.trace(cell[2:, 2:]) / 2) / (2 * math.pi)) % 1.0
        one_turn = skew_quad4(skew_k1, SKEW_L) @ np.linalg.matrix_power(cell, NCELLS)
        eigvals = np.linalg.eigvals(one_turn)
        folded = [abs(np.angle(ev)) / (2 * math.pi) for ev in eigvals if ev.imag > 0]
        if len(folded) != 2:
            sys.exit("Expected two complex conjugate eigenpairs for the stable linear ring: invalid.")
        # Match each folded eigenfrequency to the closer uncoupled folded tune, then restore half-plane.
        f0x, f0y = min(nux0, 1.0 - nux0), min(nuy0, 1.0 - nuy0)
        if abs(folded[0] - f0x) + abs(folded[1] - f0y) <= abs(folded[1] - f0x) + abs(folded[0] - f0y):
            fx, fy = folded[0], folded[1]
        else:
            fx, fy = folded[1], folded[0]
        nux = 1.0 - fx if nux0 > 0.5 else fx
        nuy = 1.0 - fy if nuy0 > 0.5 else fy
        return nux, nuy


    def run_tswa(
        kqf: float,
        kqd: float,
        mode: str,
        *,
        skew_k1: float = SKEW_K1,
        roi: float = 0.02,
        spread_only: int = 1,
    ) -> dict:
        skew_line = (
            f"QS: QUAD,L={SKEW_L},K1={skew_k1},TILT={math.pi / 4:.16g}\n"
            if skew_k1 != 0.0
            else "QS: MARK\n"
        )
        lattice = (
            f"QF: QUAD,L={QUAD_L},K1={kqf}\n"
            f"QD: QUAD,L={QUAD_L},K1={kqd}\n"
            f"D: DRIF,L={DRIFT_L}\n"
            f"{skew_line}"
            "CELL: LINE=(QF,D,QD,D)\n"
            f"RING: LINE=({NCELLS}*CELL,QS)\n"
        )
        commands = (
            "&run_setup lattice=lattice.lte, use_beamline=RING, p_central=1000, default_order=1 &end\n"
            "&run_control &end\n"
            f"&tune_shift_with_amplitude turns={TURNS}, grid_size={GRID}, order=1, lines_only=1,"
            f" x0={X0}, y0={Y0}, x1={X1}, y1={Y1}, nux_roi_width={roi}, nuy_roi_width={roi},"
            f" spread_only={spread_only}, tune_output=tunes.sdds &end\n"
            "&twiss_output filename=twiss.sdds, matched=1, output_at_each_step=1 &end\n"
            "&bunched_beam &end\n&track &end\n"
        )
        res = run(
            {"lattice.lte": lattice, "run.ele": commands}, mode, outputs=("twiss.sdds", "tunes.sdds")
        )
        tw, tn = res["twiss.sdds"], res["tunes.sdds"]
        nux_lo = float(tw["nuxTswaLower"][0])
        nux_hi = float(tw["nuxTswaUpper"][0])
        log = res["log"]
        return {
            "spread_x": nux_hi - nux_lo,
            "nux": np.asarray(tn[0, "nux"], float),
            "nuy": np.asarray(tn[0, "nuy"], float),
            "y_max": float(np.max(np.asarray(tn[0, "y"], float))),
            "x_naff_fails": log.count("*** Warning: NAFF failed for tune analysis from tracking (x)."),
            "y_naff_fails": log.count("*** Warning: NAFF failed for tune analysis from tracking (y)."),
        }


    expected_below = exact_tunes(*BELOW)
    expected_above = exact_tunes(*ABOVE)
    print(
        f"4x4 eigen-tunes: below-0.5 (nux, nuy)=({expected_below[0]:.6f}, {expected_below[1]:.6f}); "
        f"above-0.5 (nux, nuy)=({expected_above[0]:.6f}, {expected_above[1]:.6f})"
    )

    defect = True
    for mode in modes():
        # Control 1: fractional nux < 0.5 with default window width 0.02 stays locked on nux.
        ctrl = run_tswa(*BELOW, mode, roi=0.02, spread_only=1)
        ctrl_err = float(np.max(np.abs(ctrl["nux"] - expected_below[0])))
        print(
            f"{mode} control nux<0.5 (roi=0.02, spread_only=1): "
            f"observed spread={ctrl['spread_x']:.4g}, max |nux - exact|={ctrl_err:.4g} "
            "expected=0 (atol=1e-5)"
        )
        if ctrl["spread_x"] > 1e-5 or ctrl_err > 1e-5:
            sys.exit(f"{mode} below-0.5 coupled control failed: invalid.")

        # Defect 1: fractional nux > 0.5 with default window width 0.02 jumps to nuy / 1 - nuy.
        above = run_tswa(*ABOVE, mode, roi=0.02, spread_only=1)
        max_err = float(np.max(np.abs(above["nux"] - expected_above[0])))
        print(
            f"{mode} nux>0.5 (roi=0.02, spread_only=1): "
            f"observed spread={above['spread_x']:.6g}, max |nux - exact|={max_err:.6g}, "
            f"nux={np.round(above['nux'][:6], 6).tolist()} expected=0"
        )

        # Defect 2: coefficient mode (spread_only=0) silently shrinks y1 when nux jumps.
        coeff = run_tswa(*ABOVE, mode, roi=0.02, spread_only=0)
        expected_ymax = math.hypot(Y1 - Y0, Y0)
        print(
            f"{mode} nux>0.5 (roi=0.02, spread_only=0): "
            f"observed max_y={coeff['y_max']:.6e} m expected={expected_ymax:.6e} m"
        )

        # Direct window-disable probe: narrow 1e-10 window on uncoupled rings (no FFT line inside).
        # Below 0.5 fails x NAFF on all 2*(GRID - 1) = 10 grid points after (x0, y0);
        # above 0.5 disables the x window (0 x failures) while y < 0.5 still fails all 10 points.
        n_after = 2 * (GRID - 1)
        narrow_below = run_tswa(*BELOW, mode, skew_k1=0.0, roi=1e-10, spread_only=1)
        narrow_above = run_tswa(*ABOVE, mode, skew_k1=0.0, roi=1e-10, spread_only=1)
        print(
            f"{mode} control uncoupled nux<0.5 (roi=1e-10): "
            f"observed x_naff_fails={narrow_below['x_naff_fails']} expected={n_after}"
        )
        if narrow_below["x_naff_fails"] != n_after:
            sys.exit(f"{mode} narrow-window below-0.5 control failed: invalid.")
        print(
            f"{mode} uncoupled nux>0.5 (roi=1e-10): "
            f"observed x_naff_fails={narrow_above['x_naff_fails']}, "
            f"y_naff_fails={narrow_above['y_naff_fails']} expected x_naff_fails={n_after}"
        )
        if narrow_above["y_naff_fails"] != n_after:
            sys.exit(f"{mode} narrow-window y<0.5 control failed: invalid.")

        mode_defect = (
            above["spread_x"] > 0.1
            and coeff["y_max"] < 0.1 * expected_ymax
            and narrow_above["x_naff_fails"] == 0
        )
        defect &= mode_defect

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

