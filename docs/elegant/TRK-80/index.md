---
title: "TRK-80: RFCA/RFCW backtracking does not follow the forward phase-reference convention, so it does not invert forward kick tracking"
hide:
  - toc
---

# TRK-80 — RFCA/RFCW backtracking does not follow the forward phase-reference convention, so it does not invert forward kick tracking

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Source | [src/simple_rfca.c:1010–1015](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1010-L1015)<br>[src/simple_rfca.c:1045–1046](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1045-L1046)<br>[src/simple_rfca.c:1122–1123](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1122-L1123)<br>[src/simple_rfca.c:1047–1066](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1047-L1066)<br>[src/simple_rfca.c:1414–1418](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1414-L1418)<br>[src/get_beamline.c:2209–2218](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L2209-L2218)<br>[src/simple_rfca.c:1040–1042](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1040-L1042)<br>[src/simple_rfca.c:1110–1121](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1110-L1121)<br>[doc/elegant.tex:7565–7569](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7565-L7569)<br>[src/track_data.c:4177](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4177)<br>[4251](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4251)<br>[doc/rfca.tex:257](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/rfca.tex#L257) |

Forward RFCA and RFCW kick tracking refers PHASE and fiducial time to the cavity center (or entrance for PHASE_AT_CENTER=0), while backtracking keeps a first-kick walk. In a 1 m, 10 MV, 2856 MHz traveling-wave cavity at PHASE=60 (30 kicks), forward-then-backward tracking fails to close: explicit center T_REFERENCE leaves +12.47 MeV (144.0% of the 8.660 MeV gain) at momentum p = 200 and 20 000 mₑc, and automatic fiducialization leaves −1.732 keV at 200 mₑc and −272.3 keV (−3.155%) at 12 mₑc, persisting at 300 kicks. Matrix backtracking misses with PHASE_AT_CENTER=0 (+3.449 keV automatic; +18.03 MeV with T_REFERENCE=0 at 200 mₑc) and with explicit T_REFERENCE under PHASE_AT_CENTER=1 (+176.8 keV at 12 mₑc). Default automatic matrix backtracking closes within 3.5×10⁻⁸ eV.

Run `python TRK-80.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-80.py"

    [Download TRK-80.py](TRK-80.py)

    ```python
    """TRK-80: RFCA/RFCW backtracking does not follow the forward phase-reference convention, so it does not invert forward kick tracking

    Forward RFCA and RFCW kick tracking refers PHASE and fiducial time to the cavity center (or entrance for PHASE_AT_CENTER=0), while backtracking keeps a first-kick walk. In a 1 m, 10 MV, 2856 MHz traveling-wave cavity at PHASE=60 (30 kicks), forward-then-backward tracking fails to close: explicit center T_REFERENCE leaves +12.47 MeV (144.0% of the 8.660 MeV gain) at momentum p = 200 and 20 000 mₑc, and automatic fiducialization leaves −1.732 keV at 200 mₑc and −272.3 keV (−3.155%) at 12 mₑc, persisting at 300 kicks. Matrix backtracking misses with PHASE_AT_CENTER=0 (+3.449 keV automatic; +18.03 MeV with T_REFERENCE=0 at 200 mₑc) and with explicit T_REFERENCE under PHASE_AT_CENTER=1 (+176.8 keV at 12 mₑc). Default automatic matrix backtracking closes within 3.5×10⁻⁸ eV.

    The script tracks four identical electrons forward through a 1 m, 10 MV, 2856 MHz traveling-wave RFCA or RFCW at PHASE = 60 and then backtracks the exit beam with back_tracking = 1 and p_central set to the exit momentum. It measures the round-trip energy residual against exact inversion (zero residual) for kick tracking (30 and 300 kicks, automatic and explicit T_REFERENCE), matrix tracking with PHASE_AT_CENTER = 0, and matrix tracking with explicit T_REFERENCE under PHASE_AT_CENTER = 1. Default automatic matrix backtracking at p = 200 and 12 mₑc serves as the closing control.
    """

    from __future__ import annotations

    import math

    import numpy as np
    from _elegant import modes, particles, run, verdict

    # SDDS constants.h, as Elegant uses them.
    C, ME_MEV = 299792458.0, 0.51099906
    LENGTH, VOLT, FREQ, PHASE = 1.0, 10e6, 2856e6, 60.0  # m, V, Hz, deg
    CTRL_TOL_EV = 1e-4  # eV, control round-trip closure tolerance
    DEFECT_TOL_EV = 1.0  # eV, threshold for non-closing round-trip


    def center_tref(p0: float) -> float:
        beta0 = p0 / math.hypot(p0, 1.0)
        return LENGTH / (2.0 * beta0 * C)


    def roundtrip(
        mode: str, elem: str, p0: float, kicks: int, pac: int, tref: float | None
    ) -> tuple[float, float]:
        """Return (forward energy gain in eV, round-trip energy residual in eV)."""
        extra = ",CELL_LENGTH=0.05,ZWAKE=0,TRWAKE=0" if elem == "RFCW" else ""
        tref_str = f",T_REFERENCE={tref!r}" if tref is not None else ""
        lat = (
            f"R: {elem},L={LENGTH!r},VOLT={VOLT!r},FREQ={FREQ!r},PHASE={PHASE!r},"
            f"N_KICKS={kicks},PHASE_AT_CENTER={pac},END1_FOCUS=0,END2_FOCUS=0,"
            f"CHANGE_P0=0{tref_str}{extra}\n"
            "BL: LINE=(R)\n"
        )
        beam_in = {"p": np.full(4, p0), "particleID": np.arange(1, 5)}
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
        g0 = math.hypot(p0, 1.0)
        g_mid = float(np.hypot(mid["p"][0], 1.0))
        g_back = float(np.hypot(back["p"][0], 1.0))
        return (g_mid - g0) * ME_MEV * 1e6, (g_back - g0) * ME_MEV * 1e6


    def main() -> None:
        defect = False
        # Analytic residual for relativistic (beta ~ 1) explicit center T_REFERENCE with 30 kicks:
        # forward has center phase phi, backward lacks kickShift = +omega*(L - L/N)/(2c), so its
        # phase shifts by -omega*(L - L/N)/(2c).
        dphi_shift = -2.0 * math.pi * FREQ * (LENGTH - LENGTH / 30.0) / (2.0 * C)
        phi_rad = math.radians(PHASE)
        analytic_tref_res = VOLT * (math.sin(phi_rad) - math.sin(phi_rad + dphi_shift))

        for mode in modes():
            # Control: default matrix method (N_KICKS=0, PHASE_AT_CENTER=1) with automatic fiducial.
            for p0 in (200.0, 12.0):
                gain, res = roundtrip(mode, "RFCA", p0, kicks=0, pac=1, tref=None)
                print(
                    f"{mode} control matrix PAC=1 auto, p={p0:g}: gain={gain / 1e6:.6f} MeV, "
                    f"residual={res:+.3e} eV (expected 0)"
                )
                if abs(res) > CTRL_TOL_EV:
                    raise SystemExit(f"{mode} control p={p0:g} failed to close: {res} eV")

            # Defect cases: (label, elem, p0, kicks, pac, tref)
            cases: list[tuple[str, str, float, int, int, float | None]] = [
                ("kicks=30 PAC=1 T_REF=center, p=20000", "RFCA", 20000.0, 30, 1, center_tref(20000.0)),
                ("kicks=30 PAC=1 T_REF=center, p=200", "RFCA", 200.0, 30, 1, center_tref(200.0)),
                ("kicks=30 PAC=1 T_REF=center, p=200", "RFCW", 200.0, 30, 1, center_tref(200.0)),
                ("kicks=30 PAC=1 auto, p=200", "RFCA", 200.0, 30, 1, None),
                ("kicks=30 PAC=1 auto, p=200", "RFCW", 200.0, 30, 1, None),
                ("kicks=300 PAC=1 auto, p=200", "RFCA", 200.0, 300, 1, None),
                ("kicks=30 PAC=1 auto, p=20", "RFCA", 20.0, 30, 1, None),
                ("kicks=30 PAC=1 auto, p=12", "RFCA", 12.0, 30, 1, None),
                ("kicks=30 PAC=0 auto, p=200", "RFCA", 200.0, 30, 0, None),
                ("matrix PAC=0 auto, p=200", "RFCA", 200.0, 0, 0, None),
                ("matrix PAC=0 auto, p=200", "RFCW", 200.0, 0, 0, None),
                ("matrix PAC=0 auto, p=20", "RFCA", 20.0, 0, 0, None),
                ("matrix PAC=0 T_REF=0, p=200", "RFCA", 200.0, 0, 0, 0.0),
                ("matrix PAC=1 T_REF=center, p=200", "RFCA", 200.0, 0, 1, center_tref(200.0)),
                ("matrix PAC=1 T_REF=center, p=20", "RFCA", 20.0, 0, 1, center_tref(20.0)),
                ("matrix PAC=1 T_REF=center, p=12", "RFCA", 12.0, 0, 1, center_tref(12.0)),
                ("matrix PAC=1 T_REF=center, p=12", "RFCW", 12.0, 0, 1, center_tref(12.0)),
            ]
            for label, elem, p0, kicks, pac, tref in cases:
                gain, res = roundtrip(mode, elem, p0, kicks, pac, tref)
                pct = 100.0 * res / gain
                extra = (
                    f"; analytic missing-shift residual {analytic_tref_res / 1e6:+.4f} MeV"
                    if "p=20000" in label
                    else ""
                )
                print(
                    f"{mode} {elem} {label}: gain={gain / 1e6:.6f} MeV, "
                    f"observed residual={res:+.6g} eV ({pct:+.4g}%), expected=0{extra}"
                )
                defect |= abs(res) > DEFECT_TOL_EV

        print(f"comparison: round-trip tolerance {DEFECT_TOL_EV:g} eV (control {CTRL_TOL_EV:g} eV)")
        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">kick-method backtracking and matrix explicit T_REFERENCE</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Found<br><small class="bb-scope">kick-method and matrix PHASE_AT_CENTER=0 backtracking</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Found<br><small class="bb-scope">kick-method and matrix PHASE_AT_CENTER=0 backtracking</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

