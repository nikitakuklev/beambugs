---
title: "TRK-84: RFCA/RFCW with BODY_FOCUS_MODEL=SRS assigns the whole transit to the entrance speed"
hide:
  - toc
---

# TRK-84 — RFCA/RFCW with BODY_FOCUS_MODEL=SRS assigns the whole transit to the entrance speed

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`trackRfCavityWithWakes`, src/simple_rfca.c:1583–1672](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1583-L1672)<br>[src/simple_rfca.c:1591](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1591)<br>[src/simple_rfca.c:1626–1637](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1626-L1637)<br>[src/simple_rfca.c:1650–1658](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1650-L1658)<br>[src/simple_rfca.c:1670](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1670)<br>[doc/elegant.tex:542–560](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L542-L560)<br>[src/simple_rfca.c:1918–1925](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1918-L1925)<br>[doc/rfca.tex:11–15](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/rfca.tex#L11-L15)<br>[182–183](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/rfca.tex#L182-L183) |

An RFCA or RFCW with BODY_FOCUS_MODEL="SRS" and N_KICKS=0 rescales the longitudinal coordinate by β₂/β₁ after both half-paths, timing the whole transit at entrance speed β₁c (with β₁, β₂ entrance and exit speeds over c) despite accelerating under a uniform-gradient matrix. For a uniform on-axis gradient, exact transit time is (L/c)(γ₁+γ₂)/(p₁+p₂), with length L, Lorentz factor γ, and momentum p in mₑc. At FREQ=0, PHASE=90, SRS arrives late by 28.05 ps at p=2.3 mₑc (0.75 m, 160 kV), 0.3797 ps at 10 mₑc, and 13.25 ps at 10 mₑc (1 m, 20 MV), matching L/(β₁c); at 1.3 GHz (1 m, 20 MV, 10 mₑc), N_KICKS=0 lags 400 slices by 13.23 ps (6.193°). Default BODY_FOCUS_MODEL="None" matches exact transit time.

Run `python TRK-84.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-84.py"

    [Download TRK-84.py](TRK-84.py)

    ```python
    """TRK-84: RFCA/RFCW with BODY_FOCUS_MODEL=SRS assigns the whole transit to the entrance speed

    An RFCA or RFCW with BODY_FOCUS_MODEL="SRS" and N_KICKS=0 rescales the longitudinal coordinate by β₂/β₁ after both half-paths, timing the whole transit at entrance speed β₁c (with β₁, β₂ entrance and exit speeds over c) despite accelerating under a uniform-gradient matrix. For a uniform on-axis gradient, exact transit time is (L/c)(γ₁+γ₂)/(p₁+p₂), with length L, Lorentz factor γ, and momentum p in mₑc. At FREQ=0, PHASE=90, SRS arrives late by 28.05 ps at p=2.3 mₑc (0.75 m, 160 kV), 0.3797 ps at 10 mₑc, and 13.25 ps at 10 mₑc (1 m, 20 MV), matching L/(β₁c); at 1.3 GHz (1 m, 20 MV, 10 mₑc), N_KICKS=0 lags 400 slices by 13.23 ps (6.193°). Default BODY_FOCUS_MODEL="None" matches exact transit time.

    The script sends on-axis electrons through RFCA and RFCW cavities with BODY_FOCUS_MODEL = "SRS" at FREQ = 0 across momenta 2.3 to 100 mₑc (160 kV and 20 MV) and at 1.3 GHz (1 m, 20 MV, p = 10 mₑc), comparing the exit arrival time with the exact uniform-gradient integral (L/c)(γ₁ + γ₂)/(p₁ + p₂) and the entrance-speed time L/(β₁c). Controls are zero voltage (exact drift), default BODY_FOCUS_MODEL = "None", and SRS sliced with N_KICKS = 100 (or 400 for 1.3 GHz), which converges toward the exact transit time.
    """

    from __future__ import annotations

    import math

    import numpy as np
    from _elegant import modes, particles, run, verdict

    # SDDS constants.h, as Elegant uses them.
    C, ME_MEV = 299792458.0, 0.51099906


    def track_time(
        mode: str, elem: str, p0: float, length: float, volt: float, freq: float, bfm: str, kicks: int
    ) -> tuple[float, float]:
        """Return (exit arrival time in s, exit momentum in m_e c) of an on-axis electron."""
        extra = ",CELL_LENGTH=0.05,ZWAKE=0,TRWAKE=0" if elem == "RFCW" else ""
        lat = (
            f'R: {elem},L={length!r},VOLT={volt!r},FREQ={freq!r},PHASE=90,STANDING_WAVE=1,'
            f'BODY_FOCUS_MODEL="{bfm}",N_KICKS={kicks},END1_FOCUS=0,END2_FOCUS=0,CHANGE_P0=0{extra}\n'
            "BL: LINE=(R)\n"
        )
        ele = (
            f"&run_setup lattice=lat.lte,use_beamline=BL,p_central={p0!r},output=out.sdds,default_order=1 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        beam = {"p": np.full(4, p0), "particleID": np.arange(1, 5)}
        out = particles(run({"lat.lte": lat, "run.ele": ele}, mode, {"beam.sdds": beam})["out.sdds"])
        if len(out["p"]) != 4:
            raise SystemExit(f"{mode} {elem}: particles lost")
        return float(out["t"][0]), float(out["p"][0])


    def exact_uniform_time(p_in: float, length: float, volt: float) -> tuple[float, float, float]:
        """Return (exact uniform-gradient time, entrance-speed time, exit-speed time) in s."""
        g_in = math.hypot(p_in, 1.0)
        dg = volt / (1e6 * ME_MEV)
        g_out = g_in + dg
        p_out = math.sqrt(g_out * g_out - 1.0)
        # Uniform energy gradient d(gamma)/dz = dg/L integrates dt/dz = gamma/(c*p) to (L/c)*(g_in+g_out)/(p_in+p_out).
        t_exact = (length / C) * (g_in + g_out) / (p_in + p_out)
        t_ent = length * g_in / (p_in * C)
        t_exit = length * g_out / (p_out * C)
        return t_exact, t_ent, t_exit


    STATIC_CASES = (
        (2.3, 0.75, 160e3, ("RFCA", "RFCW")),
        (10.0, 0.75, 160e3, ("RFCA", "RFCW")),
        (100.0, 0.75, 160e3, ("RFCA",)),
        (10.0, 1.0, 20e6, ("RFCA",)),
        (20.0, 1.0, 20e6, ("RFCA",)),
    )


    def main() -> None:
        defect = False

        for mode in modes():
            # Control 1: zero-voltage drift matches L/(beta_in * c).
            t_zero, _ = track_time(mode, "RFCA", 2.3, 0.75, 0.0, 0.0, "SRS", 0)
            t_drift = 0.75 * math.hypot(2.3, 1.0) / (2.3 * C)
            print(f"{mode} control zero-voltage SRS (p=2.3): observed={t_zero:.15e} s expected={t_drift:.15e} s")
            if abs(t_zero - t_drift) > 1e-18:
                raise SystemExit(f"{mode} zero-voltage control failed")

            # Control 2: default model (BODY_FOCUS_MODEL="None") matches exact uniform-gradient time.
            for p0, length, volt in ((2.3, 0.75, 160e3), (10.0, 1.0, 20e6)):
                t_none, _ = track_time(mode, "RFCA", p0, length, volt, 0.0, "None", 0)
                t_ex, _, _ = exact_uniform_time(p0, length, volt)
                print(
                    f"{mode} control default model (p={p0:g}, V={volt:g}): "
                    f"error={(t_none - t_ex) * 1e12:+.3e} ps (expected 0)"
                )
                if abs(t_none - t_ex) > 1e-18:
                    raise SystemExit(f"{mode} default model control failed")

            # Static-field SRS defect cases + 100-slice convergence controls.
            for p0, length, volt, elems in STATIC_CASES:
                t_ex, t_ent, _ = exact_uniform_time(p0, length, volt)
                ent_excess = t_ent - t_ex
                if p0 in (2.3, 10.0) and (volt == 160e3 or p0 == 10.0):
                    t_100, _ = track_time(mode, "RFCA", p0, length, volt, 0.0, "SRS", 100)
                    err_100 = t_100 - t_ex
                    print(
                        f"{mode} control SRS 100 slices (p={p0:g}, L={length:g}, V={volt:g}): "
                        f"observed-exact={err_100 * 1e12:+.5f} ps ({100.0 * err_100 / ent_excess:.2f}% of entrance excess)"
                    )
                    if abs(err_100) > 0.03 * ent_excess:
                        raise SystemExit(f"{mode} 100-slice SRS control did not converge toward exact time")

                for elem in elems:
                    t_obs, p_obs = track_time(mode, elem, p0, length, volt, 0.0, "SRS", 0)
                    g_check = math.hypot(p_obs, 1.0) - math.hypot(p0, 1.0) - volt / (1e6 * ME_MEV)
                    if abs(g_check) > 1e-11:
                        raise SystemExit(f"{mode} {elem} static energy gain mismatch: {g_check}")
                    err = t_obs - t_ex
                    print(
                        f"{mode} {elem} SRS N_KICKS=0 (p={p0:g}, L={length:g}, V={volt:g}): "
                        f"observed={t_obs * 1e9:.6f} ns expected(exact)={t_ex * 1e9:.6f} ns "
                        f"(error={err * 1e12:+.5f} ps; L/(beta1*c)-exact={ent_excess * 1e12:+.5f} ps)"
                    )
                    defect |= abs(err) > 0.05 * ent_excess

            # RF-on standing-wave case: 1.3 GHz, 1 m, 20 MV, p=10; compare N_KICKS=0 against 400 slices.
            t_rf0, _ = track_time(mode, "RFCA", 10.0, 1.0, 20e6, 1.3e9, "SRS", 0)
            t_rf400, _ = track_time(mode, "RFCA", 10.0, 1.0, 20e6, 1.3e9, "SRS", 400)
            rf_diff = t_rf0 - t_rf400
            rf_deg = rf_diff * 1.3e9 * 360.0
            print(
                f"{mode} RFCA SRS 1.3 GHz (p=10, L=1, V=20 MV): "
                f"N_KICKS=0 minus 400 slices={rf_diff * 1e12:+.5f} ps ({rf_deg:+.3f} deg RF)"
            )
            defect |= abs(rf_diff) > 1e-12

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

