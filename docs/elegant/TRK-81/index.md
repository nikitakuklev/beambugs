---
title: "TRK-81: Kick-method RFCA backtracking ignores STANDING_WAVE and omits TW1 body focusing"
hide:
  - toc
---

# TRK-81 — Kick-method RFCA backtracking ignores STANDING_WAVE and omits TW1 body focusing

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/simple_rfca.c:1272–1283](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1272-L1283)<br>[1304–1308](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1304-L1308)<br>[src/simple_rfca.c:1388–1498](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1388-L1498)<br>[src/simple_rfca.c:1414–1418](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1414-L1418)<br>[src/simple_rfca.c:1480–1486](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1480-L1486)<br>[src/simple_rfca.c:1810–1816](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1810-L1816)<br>[1918–1925](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1918-L1925)<br>[`identifyRfcaBodyFocusModel`, src/simple_rfca.c:1937–1997](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1937-L1997)<br>[doc/elegant.tex:7565–7569](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7565-L7569)<br>[src/track_data.c:610–611](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L610-L611)<br>[doc/rfca.tex:16–22](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/rfca.tex#L16-L22) |

The kick-method backtracking loop of RFCA and RFCW unconditionally adds the traveling-wave delay and omits the radial kick of BODY_FOCUS_MODEL="TW1". Forward-then-backward tracking must recover entrance energy and transverse state, as traveling-wave and no-body-focus controls confirm. In a half-wavelength standing-wave cell (2856 MHz, 1 MV, 64 kicks, momentum p = 200 mₑc), backtracking leaves residuals of −314.7 keV at PHASE=60, −363.3 keV at PHASE=90, and −181.6 keV at PHASE=150 (each −57.07% of forward gain, matching the missing 2/π transit-time factor), while matrix standing-wave backtracking closes within 2×10⁻⁸ eV. In a 1 m, 10 MV, 30-kick traveling-wave cavity with TW1 at 20 mₑc, a ray at x = 1 mm returns with Δx = −3.339 µm and Δx′ = +10.39 µrad.

Run `python TRK-81.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-81.py"

    [Download TRK-81.py](TRK-81.py)

    ```python
    """TRK-81: Kick-method RFCA backtracking ignores STANDING_WAVE and omits TW1 body focusing

    The kick-method backtracking loop of RFCA and RFCW unconditionally adds the traveling-wave delay and omits the radial kick of BODY_FOCUS_MODEL="TW1". Forward-then-backward tracking must recover entrance energy and transverse state, as traveling-wave and no-body-focus controls confirm. In a half-wavelength standing-wave cell (2856 MHz, 1 MV, 64 kicks, momentum p = 200 mₑc), backtracking leaves residuals of −314.7 keV at PHASE=60, −363.3 keV at PHASE=90, and −181.6 keV at PHASE=150 (each −57.07% of forward gain, matching the missing 2/π transit-time factor), while matrix standing-wave backtracking closes within 2×10⁻⁸ eV. In a 1 m, 10 MV, 30-kick traveling-wave cavity with TW1 at 20 mₑc, a ray at x = 1 mm returns with Δx = −3.339 µm and Δx′ = +10.39 µrad.

    The script runs forward-then-backward round trips (RFCA and RFCW) on a half-wavelength standing-wave cell at PHASE = 60, 90, and 150 with 64 kicks and compares the energy residual against exact inversion (zero) and against the analytic missing-transit-time-factor prediction (2/π − 1)V sin(PHASE). It also runs a 1 mm off-axis ray through a 1 m, 10 MV, 30-kick traveling-wave cavity with BODY_FOCUS_MODEL = "TW1" at p = 20 and 200 mₑc to measure transverse closure. Controls are matrix-method standing-wave backtracking, 64-kick traveling-wave backtracking, and TW1-disabled backtracking of the 1 mm ray.
    """

    from __future__ import annotations

    import math

    import numpy as np
    from _elegant import modes, particles, run, verdict

    # SDDS constants.h, as Elegant uses them.
    C, ME_MEV = 299792458.0, 0.51099906
    FREQ = 2856e6  # Hz
    L_HALF = C / (2.0 * FREQ)  # half-wavelength cell, m


    def roundtrip(
        mode: str,
        elem: str,
        length: float,
        volt: float,
        phase: float,
        p0: float,
        kicks: int,
        *,
        sw: int,
        bfm: str = "None",
        x0: float = 0.0,
    ) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
        extra = ",CELL_LENGTH=0.05,ZWAKE=0,TRWAKE=0" if elem == "RFCW" else ""
        bfm_str = f',BODY_FOCUS_MODEL="{bfm}"' if bfm != "None" else ""
        lat = (
            f"R: {elem},L={length!r},VOLT={volt!r},FREQ={FREQ!r},PHASE={phase!r},"
            f"N_KICKS={kicks},STANDING_WAVE={sw},END1_FOCUS=0,END2_FOCUS=0,"
            f"CHANGE_P0=0{bfm_str}{extra}\n"
            "BL: LINE=(R)\n"
        )
        beam_in = {
            "x": np.full(4, x0),
            "xp": np.zeros(4),
            "y": np.zeros(4),
            "yp": np.zeros(4),
            "t": np.zeros(4),
            "p": np.full(4, p0),
            "particleID": np.arange(1, 5),
        }
        ele_fwd = (
            f"&run_setup lattice=lat.lte,use_beamline=BL,p_central={p0!r},output=out.sdds,default_order=1 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        mid = particles(run({"lat.lte": lat, "run.ele": ele_fwd}, mode, {"beam.sdds": beam_in})["out.sdds"])
        if len(mid["p"]) != 4:
            raise SystemExit(f"{mode} {elem}: forward particles lost")
        p_exit = float(mid["p"][0])
        ele_bwd = (
            f"&run_setup lattice=lat.lte,use_beamline=BL,p_central={p_exit!r},output=out.sdds,"
            "default_order=1,back_tracking=1 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        back = particles(run({"lat.lte": lat, "run.ele": ele_bwd}, mode, {"beam.sdds": mid})["out.sdds"])
        if len(back["p"]) != 4:
            raise SystemExit(f"{mode} {elem}: backtracked particles lost")
        return mid, back


    def main() -> None:
        defect = False
        sw_volt = 1e6
        sw_p0 = 200.0
        sw_g0 = math.hypot(sw_p0, 1.0)
        # Discrete 64-kick transit-time factor across a half-wave cell at beta ~ 1: 1 / (N sin(pi/(2N))) ~ 2/pi.
        n_sw = 64
        ttf_64 = 1.0 / (n_sw * math.sin(math.pi / (2.0 * n_sw)))

        for mode in modes():
            # Standing-wave controls: matrix method closes to rounding; traveling-wave 64-kick has <50 eV residual.
            _, back_m = roundtrip(mode, "RFCA", L_HALF, sw_volt, 60.0, sw_p0, 0, sw=1)
            res_m = (float(np.hypot(back_m["p"][0], 1.0)) - sw_g0) * ME_MEV * 1e6
            print(f"{mode} control SW matrix (N=0, PHASE=60): residual={res_m:+.3e} eV (expected 0)")
            if abs(res_m) > 1e-4:
                raise SystemExit(f"{mode} control SW matrix failed: {res_m} eV")

            _, back_tw = roundtrip(mode, "RFCA", L_HALF, sw_volt, 60.0, sw_p0, n_sw, sw=0)
            res_tw = (float(np.hypot(back_tw["p"][0], 1.0)) - sw_g0) * ME_MEV * 1e6
            print(f"{mode} control TW kicks (N=64, PHASE=60): residual={res_tw:+.4f} eV (expected ~0)")
            if abs(res_tw) > 100.0:
                raise SystemExit(f"{mode} control TW 64-kick residual unexpectedly large: {res_tw} eV")

            # Standing-wave defect cases: RFCA at PHASE=60, 90, 150 and RFCW at PHASE=60.
            for elem, phase in (("RFCA", 60.0), ("RFCA", 90.0), ("RFCA", 150.0), ("RFCW", 60.0)):
                mid, back = roundtrip(mode, elem, L_HALF, sw_volt, phase, sw_p0, n_sw, sw=1)
                gain = (float(np.hypot(mid["p"][0], 1.0)) - sw_g0) * ME_MEV * 1e6
                res = (float(np.hypot(back["p"][0], 1.0)) - sw_g0) * ME_MEV * 1e6
                # Ignoring STANDING_WAVE in backtracking subtracts V*sin(phase) instead of ttf*V*sin(phase).
                analytic_res = (ttf_64 - 1.0) * sw_volt * math.sin(math.radians(phase))
                print(
                    f"{mode} {elem} SW N={n_sw} PHASE={phase:g}: gain={gain / 1e3:.4f} keV, "
                    f"observed residual={res / 1e3:+.4f} keV ({100.0 * res / gain:+.4g}%), "
                    f"expected=0; missing-TTF prediction={analytic_res / 1e3:+.4f} keV"
                )
                defect |= abs(res) > 1e3

            # TW1 control: without TW1 body focusing, an axis-parallel ray at x = 1 mm stays at (1 mm, 0).
            x0 = 1e-3
            _, back_no_tw = roundtrip(mode, "RFCA", 1.0, 10e6, 60.0, 20.0, 30, sw=0, bfm="None", x0=x0)
            dx_c = float(back_no_tw["x"][0]) - x0
            dxp_c = float(back_no_tw["xp"][0])
            print(
                f"{mode} control no-TW1 (p=20, x0=1 mm): observed (dx={dx_c:.3e} m, dxp={dxp_c:.3e}), expected (0, 0)"
            )
            if abs(dx_c) > 1e-12 or abs(dxp_c) > 1e-12:
                raise SystemExit(f"{mode} control no-TW1 failed: dx={dx_c}, dxp={dxp_c}")

            # TW1 defect cases: RFCA at p=20 and p=200, RFCW at p=20.
            for elem, p0 in (("RFCA", 20.0), ("RFCW", 20.0), ("RFCA", 200.0)):
                mid_t, back_t = roundtrip(mode, elem, 1.0, 10e6, 60.0, p0, 30, sw=0, bfm="TW1", x0=x0)
                dx_fwd = float(mid_t["x"][0]) - x0
                dxp_fwd = float(mid_t["xp"][0])
                dx_rt = float(back_t["x"][0]) - x0
                dxp_rt = float(back_t["xp"][0])
                print(
                    f"{mode} {elem} TW1 (p={p0:g}, x0=1 mm): forward=(dx={dx_fwd * 1e6:+.4f} um, xp={dxp_fwd * 1e6:+.4f} urad), "
                    f"observed round-trip=(dx={dx_rt * 1e6:+.4f} um, dxp={dxp_rt * 1e6:+.4f} urad), expected=(0, 0)"
                )
                if p0 == 20.0 and (abs(dx_rt) > 1e-7 or abs(dxp_rt) > 1e-7):
                    defect = True

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

