---
title: "TRK-115: Corrector synchrotron radiation ignores CALIBRATION, HCALIBRATION and VCALIBRATION"
hide:
  - toc
---

# TRK-115 — Corrector synchrotron radiation ignores CALIBRATION, HCALIBRATION and VCALIBRATION

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`addCorrectorRadiationKick`, src/csbend.c:6969–7081](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L6969-L7081)<br>[`do_tracking`, src/do_tracking.c:3193–3209](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/do_tracking.c#L3193-L3209)<br>[`trackThroughExactCorrector`, src/exactCorrector.c:303–304](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/exactCorrector.c#L303-L304)<br>[`determineRadiationMatrix1`, src/analyze.c:2320–2327](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L2320-L2327)<br>[`compute_matrix` H/V correctors, src/compute_matrices.c:1585–1594](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L1585-L1594)<br>[`compute_matrix` `KICKER`, src/compute_matrices.c:1783–1785](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L1783-L1785)<br>[`hvcorrector_matrix`, src/bend_matrix.c:293–294](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/bend_matrix.c#L293-L294)<br>[`corrector_matrix`, src/bend_matrix.c:333](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/bend_matrix.c#L333)<br>[exact-corrector calibrated kicks, src/exactCorrector.c:104–167](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/exactCorrector.c#L104-L167)<br>[early drift return, src/exactCorrector.c:200–204](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/exactCorrector.c#L200-L204)<br>[`HKICK`/`VKICK`, src/track_data.c:570–586](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L570-L586)<br>[`KICKER`, src/track_data.c:1338–1339](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1338-L1339)<br>[`EHKICK`/`EVKICK`/`EKICKER`, src/track_data.c:3556–3600](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3556-L3600)<br>[`EHKICK`, doc/ehkick.tex:5](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ehkick.tex#L5) |

In `HKICK`, `VKICK`, `KICKER`, `EHKICK`, `EVKICK`, and `EKICKER` with `SYNCH_RAD=1`, Elegant computes synchrotron radiation from the uncalibrated kick parameters while applying the calibrated deflection to the beam. In `addCorrectorRadiationKick`, all six element branches read raw `kick` (or `xkick` and `ykick`) without multiplying by `CALIBRATION`, `HCALIBRATION`, or `VCALIBRATION`, scaling classical energy loss by c⁻² and quantum diffusion by |c|⁻³ for calibration factor c. At reference momentum p₀ = 20000 mₑc in a 0.5000 m corrector with `KICK=0.04` and `CALIBRATION=0.5` (0.02000 rad deflection), classical loss is 4.809×10⁻⁵ against the analytic 1.202×10⁻⁵ (4.000×), tracking ISR variance and `moments_output` diffusion D₆₆ are 8.00× larger, and `HKICK` with `CALIBRATION=0` radiates 4.809×10⁻⁵ at zero deflection. Unit-calibration and `CSBEND` controls match analytic integrals.

Run `python TRK-115.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-115.py"

    [Download TRK-115.py](TRK-115.py)

    ```python
    """TRK-115: Corrector synchrotron radiation ignores CALIBRATION, HCALIBRATION and VCALIBRATION

    In `HKICK`, `VKICK`, `KICKER`, `EHKICK`, `EVKICK`, and `EKICKER` with `SYNCH_RAD=1`, Elegant computes synchrotron radiation from the uncalibrated kick parameters while applying the calibrated deflection to the beam. In `addCorrectorRadiationKick`, all six element branches read raw `kick` (or `xkick` and `ykick`) without multiplying by `CALIBRATION`, `HCALIBRATION`, or `VCALIBRATION`, scaling classical energy loss by c⁻² and quantum diffusion by |c|⁻³ for calibration factor c. At reference momentum p₀ = 20000 mₑc in a 0.5000 m corrector with `KICK=0.04` and `CALIBRATION=0.5` (0.02000 rad deflection), classical loss is 4.809×10⁻⁵ against the analytic 1.202×10⁻⁵ (4.000×), tracking ISR variance and `moments_output` diffusion D₆₆ are 8.00× larger, and `HKICK` with `CALIBRATION=0` radiates 4.809×10⁻⁵ at zero deflection. Unit-calibration and `CSBEND` controls match analytic integrals.

    The script tracks six-particle beams at p₀ = 20000 mₑc through all six corrector types (`HKICK`, `VKICK`, `KICKER`, `EHKICK`, `EVKICK`, `EKICKER`) with `CALIBRATION` (or `HCALIBRATION`/`VCALIBRATION`) set to 1 (control), 0.5, 2, 0 (and 10⁻⁶ on `EHKICK`, which returns early as a drift at zero calibrated kick), asymmetric (0.5, 1.5), and `L=0` with `LERAD=0.5`, reading particle 1 so exact correctors are unaffected by the last-particle radiation skip. It compares classical loss against the uniform-field Liénard formula for the actual deflection and a `CSBEND` control, checks `moments_output` C₆ and D₆₆ on `HKICK`, `VKICK`, and `KICKER` against Sands's formula, and checks 20000-particle tracking ISR variance ratios in serial.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    # SDDS constants.h (matching csbend.c:7060-7061)
    C_MKS = 299792458.0
    E_MKS = 1.60217733e-19
    ME_MKS = 9.1093897e-31
    EPS0 = 8.854187817e-12
    RE_MKS = E_MKS * E_MKS / (4.0 * math.pi * EPS0 * ME_MKS * C_MKS * C_MKS)
    ALPHA_INV = 137.0359895

    P0 = 20000.0  # reference momentum, units of m_e c (10.22 GeV)
    LENGTH = 0.5  # m
    RAD_COEF = E_MKS * E_MKS * P0**3 / (6.0 * math.pi * EPS0 * C_MKS * C_MKS * ME_MKS)
    ISR_COEF = RE_MKS * math.sqrt(55.0 / (24.0 * math.sqrt(3.0)) * P0**5 * ALPHA_INV)
    N_TRACK = 6  # >= 3 per worker rank in 3-rank MPI so particleID=1 is never last on any rank
    N_ISR = 20000
    CONTROL_RTOL = 2.0e-3
    DEFECT_RTOL = 0.05


    def analytic_loss(kick_eff: float, length: float = LENGTH) -> float:
        """Uniform-field fractional classical momentum loss (2/3)*r_e*gamma^3*theta^2/L."""
        return RAD_COEF * (kick_eff / length) ** 2 * length


    def analytic_d66(kick_eff: float, length: float = LENGTH) -> float:
        """Uniform-field Sands quantum diffusion D66 = (55/(24*sqrt(3)))*r_e*lambda_c*gamma^5*|theta|^3/L^2."""
        f2 = (kick_eff / length) ** 2
        return (ISR_COEF**2) * (f2**1.5) * length


    def run_case(
        mode: str,
        elem_def: str,
        *,
        n_part: int = N_TRACK,
        do_moments: bool = False,
    ) -> tuple[dict[str, np.ndarray], tuple[float, float] | None]:
        """Track particles (and optionally compute moments_output) through one element."""
        lattice = f"M0: MARK\nK: {elem_def}\nBL: LINE=(M0,K)\n"
        mom_cmd = (
            '&moments_output filename="mom.sdds",matched=0,equilibrium=0,radiation=1,'
            "beta_x=1,beta_y=1,emit_x=1e-12,emit_y=1e-12,beta_z=1,emit_z=1e-14 &end\n"
            if do_moments
            else ""
        )
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            "&change_particle name=electron &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},"
            "output=out.sdds,random_number_seed=987654321 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            f"{mom_cmd}"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        beam = {
            "x": np.zeros(n_part),
            "xp": np.zeros(n_part),
            "y": np.zeros(n_part),
            "yp": np.zeros(n_part),
            "t": np.zeros(n_part),
            "p": np.full(n_part, P0),
            "particleID": np.arange(1, n_part + 1, dtype=np.int32),
        }
        outputs = ("out.sdds", "mom.sdds") if do_moments else ("out.sdds",)
        res = run({"lattice.lte": lattice, "run.ele": commands}, mode, {"beam.sdds": beam}, outputs=outputs)
        out = particles(res["out.sdds"])
        if len(out["p"]) != n_part:
            sys.exit(f"{mode} {elem_def}: particles were lost")
        mom = None
        if do_moments:
            m = res["mom.sdds"]
            c6 = float(m[0, "c6"][-1]) - float(m[0, "c6"][0])
            d66 = float(m[0, "s6"][-1]) ** 2 - float(m[0, "s6"][0]) ** 2
            mom = (c6, d66)
        return out, mom


    def check_control(
        mode: str,
        label: str,
        elem_def: str,
        expected_bend: float,
        *,
        check_defl: bool = True,
    ) -> None:
        out, _ = run_case(mode, elem_def)
        defl = math.hypot(float(out["xp"][0]), float(out["yp"][0]))
        loss = (P0 - float(out["p"][0])) / P0
        exp_loss = analytic_loss(expected_bend)
        defl_bad = check_defl and abs(defl - expected_bend) > 1e-3 * expected_bend
        if defl_bad or abs(loss - exp_loss) > CONTROL_RTOL * exp_loss:
            sys.exit(
                f"{mode} control {label} failed: defl={defl!r} (exp {expected_bend!r}), "
                f"loss={loss!r} (exp {exp_loss!r})"
            )
        defl_str = f"defl={defl:.6g} rad, " if check_defl else ""
        print(
            f"{mode} control {label}: {defl_str}"
            f"observed loss={loss:.6e}, expected={exp_loss:.6e}"
        )


    def main() -> None:
        defect = False
        for mode in modes():
            # Controls: CSBEND and all six corrector types at unit calibration (effective kick 0.02 rad).
            check_control(
                mode,
                "CSBEND ANGLE=0.02",
                f"CSBEND,L={LENGTH!r},ANGLE=0.02,N_SLICES=16,SYNCH_RAD=1,ISR=0",
                0.02,
                check_defl=False,
            )
            for etype, params in (
                ("HKICK", f"L={LENGTH!r},KICK=0.02,CALIBRATION=1,SYNCH_RAD=1,ISR=0"),
                ("VKICK", f"L={LENGTH!r},KICK=0.02,CALIBRATION=1,SYNCH_RAD=1,ISR=0"),
                ("KICKER", f"L={LENGTH!r},HKICK=0.02,VKICK=0,HCALIBRATION=1,VCALIBRATION=1,SYNCH_RAD=1,ISR=0"),
                ("EHKICK", f"L={LENGTH!r},KICK=0.02,CALIBRATION=1,SYNCH_RAD=1,ISR=0"),
                ("EVKICK", f"L={LENGTH!r},KICK=0.02,CALIBRATION=1,SYNCH_RAD=1,ISR=0"),
                ("EKICKER", f"L={LENGTH!r},HKICK=0.02,VKICK=0,HCALIBRATION=1,VCALIBRATION=1,SYNCH_RAD=1,ISR=0"),
            ):
                check_control(mode, f"{etype} cal=1", f"{etype},{params}", 0.02)

            # Classical tracking loss with non-unit calibration across all six corrector types,
            # plus LERAD, CALIBRATION=2, CALIBRATION=0, and asymmetric H/V calibration.
            cases = (
                ("HKICK cal=0.5", f"HKICK,L={LENGTH!r},KICK=0.04,CALIBRATION=0.5,SYNCH_RAD=1,ISR=0", 0.02),
                ("VKICK cal=0.5", f"VKICK,L={LENGTH!r},KICK=0.04,CALIBRATION=0.5,SYNCH_RAD=1,ISR=0", 0.02),
                ("KICKER hcal=0.5", f"KICKER,L={LENGTH!r},HKICK=0.04,VKICK=0,HCALIBRATION=0.5,VCALIBRATION=1,SYNCH_RAD=1,ISR=0", 0.02),
                ("EHKICK cal=0.5", f"EHKICK,L={LENGTH!r},KICK=0.04,CALIBRATION=0.5,SYNCH_RAD=1,ISR=0", 0.02),
                ("EVKICK cal=0.5", f"EVKICK,L={LENGTH!r},KICK=0.04,CALIBRATION=0.5,SYNCH_RAD=1,ISR=0", 0.02),
                ("EKICKER hcal=0.5", f"EKICKER,L={LENGTH!r},HKICK=0.04,VKICK=0,HCALIBRATION=0.5,VCALIBRATION=1,SYNCH_RAD=1,ISR=0", 0.02),
                ("HKICK cal=2.0", f"HKICK,L={LENGTH!r},KICK=0.01,CALIBRATION=2.0,SYNCH_RAD=1,ISR=0", 0.02),
                ("EHKICK cal=2.0", f"EHKICK,L={LENGTH!r},KICK=0.01,CALIBRATION=2.0,SYNCH_RAD=1,ISR=0", 0.02),
                ("HKICK cal=0.0", f"HKICK,L={LENGTH!r},KICK=0.04,CALIBRATION=0.0,SYNCH_RAD=1,ISR=0", 0.0),
                ("EHKICK cal=1e-6", f"EHKICK,L={LENGTH!r},KICK=0.04,CALIBRATION=1e-6,SYNCH_RAD=1,ISR=0", 4.0e-8),
                ("HKICK L=0 LERAD=0.5 cal=0.5", f"HKICK,L=0,LERAD={LENGTH!r},KICK=0.04,CALIBRATION=0.5,SYNCH_RAD=1,ISR=0", 0.02),
                ("EHKICK L=0 LERAD=0.5 cal=0.5", f"EHKICK,L=0,LERAD={LENGTH!r},KICK=0.04,CALIBRATION=0.5,SYNCH_RAD=1,ISR=0", 0.02),
                ("KICKER hcal=0.5 vcal=1.5", f"KICKER,L={LENGTH!r},HKICK=0.03,VKICK=0.02,HCALIBRATION=0.5,VCALIBRATION=1.5,SYNCH_RAD=1,ISR=0", math.hypot(0.015, 0.03)),
                ("EKICKER hcal=0.5 vcal=1.5", f"EKICKER,L={LENGTH!r},HKICK=0.03,VKICK=0.02,HCALIBRATION=0.5,VCALIBRATION=1.5,SYNCH_RAD=1,ISR=0", math.hypot(0.015, 0.03)),
            )
            for label, elem_def, exp_defl in cases:
                out, _ = run_case(mode, elem_def)
                defl = math.hypot(float(out["xp"][0]), float(out["yp"][0]))
                if abs(defl - exp_defl) > max(1e-12, 1e-3 * exp_defl):
                    sys.exit(f"{mode} {label}: deflection {defl!r} disagrees with {exp_defl!r}")
                loss = (P0 - float(out["p"][0])) / P0
                exp_loss = analytic_loss(exp_defl)
                ratio_str = (
                    f"{loss / exp_loss:.4g}"
                    if exp_loss > 0
                    else ("inf" if abs(loss) > 0 else "n/a")
                )
                print(
                    f"{mode} {label}: defl={defl:.6g} rad, observed loss={loss:.6e}, "
                    f"expected={exp_loss:.6e} (ratio={ratio_str})"
                )
                if exp_loss == 0.0:
                    if abs(loss) > 1e-9:
                        defect = True
                elif abs(loss - exp_loss) > DEFECT_RTOL * exp_loss:
                    defect = True

            # moments_output C6 and D66 for matrix correctors (exact correctors are separately omitted
            # from IS_RADIATOR in moments_output).
            exp_c6 = -analytic_loss(0.02)
            exp_d66 = analytic_d66(0.02)
            for etype, params in (
                ("HKICK", f"L={LENGTH!r},KICK=0.04,CALIBRATION=0.5,SYNCH_RAD=1,ISR=1"),
                ("VKICK", f"L={LENGTH!r},KICK=0.04,CALIBRATION=0.5,SYNCH_RAD=1,ISR=1"),
                ("KICKER", f"L={LENGTH!r},HKICK=0.04,VKICK=0,HCALIBRATION=0.5,VCALIBRATION=1,SYNCH_RAD=1,ISR=1"),
            ):
                _, mom = run_case(mode, f"{etype},{params}", do_moments=True)
                assert mom is not None
                c6, d66 = mom
                print(
                    f"{mode} moments {etype} cal=0.5: observed C6={c6:.6e} (expected {exp_c6:.6e}, "
                    f"ratio={c6 / exp_c6:.4f}), observed D66={d66:.6e} (expected {exp_d66:.6e}, "
                    f"ratio={d66 / exp_d66:.4f})"
                )
                if abs(c6 - exp_c6) > DEFECT_RTOL * abs(exp_c6) or abs(d66 - exp_d66) > DEFECT_RTOL * exp_d66:
                    defect = True

        # Serial tracking ISR variance check (20,000 particles): ratio of cal=0.5 at kick=0.04 to
        # cal=1.0 at kick=0.02 (both deflect by 0.02 rad; Gaussian 3-sigma truncation cancels in ratio).
        for etype in ("HKICK", "EHKICK"):
            out_ref, _ = run_case(
                "serial",
                f"{etype},L={LENGTH!r},KICK=0.02,CALIBRATION=1.0,SYNCH_RAD=1,ISR=1",
                n_part=N_ISR,
            )
            out_cal, _ = run_case(
                "serial",
                f"{etype},L={LENGTH!r},KICK=0.04,CALIBRATION=0.5,SYNCH_RAD=1,ISR=1",
                n_part=N_ISR,
            )
            # Drop the last particle so exact correctors are unaffected by the last-particle radiation skip.
            var_ref = float(np.var((out_ref["p"][:-1] - P0) / P0, ddof=1))
            var_cal = float(np.var((out_cal["p"][:-1] - P0) / P0, ddof=1))
            var_ratio = var_cal / var_ref
            print(
                f"serial ISR variance {etype} (N={N_ISR - 1}): cal=0.5 var={var_cal:.6e}, "
                f"cal=1.0 control var={var_ref:.6e}, observed ratio={var_ratio:.4f}, expected=1.0000"
            )
            if abs(var_ratio - 1.0) > 0.15:
                defect = True

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">HKICK and EHKICK</small> | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, double, serial |
| Confirmed<br><small class="bb-scope">all six corrector types, LERAD, ISR and moments_output</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, double, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, double, serial and 3-rank Pelegant |

