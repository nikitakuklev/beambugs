---
title: "SCT-32: ibsEmittance equilibrium energy spread and bunch length depend on -deltaInput"
hide:
  - toc
---

# SCT-32 — ibsEmittance equilibrium energy spread and bunch length depend on -deltaInput

| | |
|---|---|
| Code | [Elegant](../index.md) · Scattering and pressure |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`sigmaz0` from input spread, ibsEmittance.c:749–758](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibsEmittance.c#L749-L758)<br>[objective rescaling, ibsEmittance.c:1071](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibsEmittance.c#L1071)<br>[final rescaling, ibsEmittance.c:879](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibsEmittance.c#L879)<br>[`IBSIntegrate` longitudinal setup, ibsEmittance.c:1126–1128](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibsEmittance.c#L1126-L1128)<br>[step recovery, ibsEmittance.c:1165–1166](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibsEmittance.c#L1165-L1166)<br>[usage text, ibsEmittance.c:173–175](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibsEmittance.c#L173-L175)<br>[`-length` ratio contract, ibsEmittance.c:183–184](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibsEmittance.c#L183-L184)<br>[manual `-deltaInput`, elegant.tex:9805–9809](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L9805-L9809) |

In ibsEmittance, supplying the documented initial-condition option -deltaInput alters equilibrium bunch length and integrated equilibrium energy spread. With -rf, the zero-current reference bunch length is computed from -deltaInput (σδ,in) rather than the natural energy spread σδ₀ and rescaled by σδ/σδ₀ for equilibrium spread σδ, biasing bunch length and intrabeam-scattering (IBS) rates by σδ,in/σδ₀. In -integrate mode, the equilibrium longitudinal emittance pairs σδ₀ with the initial bunch length, so energy spread relaxes to √(σδ₀·σδ,in) instead of σδ₀. In a 2 GeV ring (σδ₀ = 6.753×10⁻⁴, zero-current length 35.28 mm), setting -deltaInput = 0.5σδ₀ yields 17.64 mm at equilibrium (doubling the 5 nC longitudinal IBS rate) and 0.7071σδ₀ under -integrate.

Run `python SCT-32.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: SCT-32.py"

    [Download SCT-32.py](SCT-32.py)

    ```python
    """SCT-32: ibsEmittance equilibrium energy spread and bunch length depend on -deltaInput

    In ibsEmittance, supplying the documented initial-condition option -deltaInput alters equilibrium
    bunch length and integrated equilibrium energy spread. With -rf, the zero-current reference bunch
    length is computed from -deltaInput (σδ,in) rather than the natural energy spread σδ₀ and rescaled
    by σδ/σδ₀ for equilibrium spread σδ, biasing bunch length and intrabeam-scattering (IBS) rates by
    σδ,in/σδ₀. In -integrate mode, the equilibrium longitudinal emittance pairs σδ₀ with the initial
    bunch length, so energy spread relaxes to √(σδ₀·σδ,in) instead of σδ₀. In a 2 GeV ring
    (σδ₀ = 6.753×10⁻⁴, zero-current length 35.28 mm), setting -deltaInput = 0.5σδ₀ yields 17.64 mm at
    equilibrium (doubling the 5 nC longitudinal IBS rate) and 0.7071σδ₀ under -integrate.

    Setup: the `ibsEmittance` program of the Elegant build on `PATH`; the script runs it on the ring's
    Twiss output.

    The script builds a 2 GeV, 124.8 m electron ring of 24 FODO cells (with bend gradient K1 = −0.02 m⁻²
    so Jx > 1), writes its Twiss parameters and radiation integrals with elegant, and runs ibsEmittance
    with `-deltaInput` omitted (control) and set to 0.5 and 2 times the natural energy spread σδ₀. It
    checks equilibrium mode with `-rf=voltage=1,harmonic=200` at 10⁻¹² nC and 5 nC against the analytic
    zero-current bunch length, and `-integrate` over 20 longitudinal damping times with both `-length=5`
    and `-rf` at 10⁻¹² nC against the natural spread σδ₀.
    """

    from __future__ import annotations

    import math
    import os
    import shutil
    import subprocess
    import sys
    import tempfile
    from pathlib import Path

    import pysdds
    from _elegant import TIMEOUT, RunFailure, verdict

    CELLS = 24
    E_MEV = 2000.0
    RF_V_MV = 1.0
    RF_H = 200
    C = 299792458.0


    def ring_lattice() -> str:
        # 24 FODO cells of 5.2 m (circumference 124.8 m), total bend 2*pi; bend K1 = -0.02 gives Jx > 1.
        return (
            "D: DRIF,L=0.6\n"
            "QF: QUAD,L=0.3,K1=1.1\n"
            "QD: QUAD,L=0.3,K1=-1.1\n"
            f"B: SBEN,L=1.1,ANGLE={2.0 * math.pi / (2 * CELLS)!r},K1=-0.02\n"
            "CELL: LINE=(QF,D,B,D,QD,D,B,D)\n"
            f"RING: LINE=({CELLS}*CELL)\n"
        )


    TWISS_ELE = (
        f'&run_setup lattice="ring.lte",use_beamline=RING,p_central_mev={E_MEV!r},default_order=2 &end\n'
        '&twiss_output filename="ring.twi",matched=1,radiation_integrals=1 &end\n'
    )


    def run_ibs(work: Path, env: dict[str, str], out_name: str, extra_args: list[str]) -> dict[str, float]:
        argv = ["ibsEmittance", "ring.twi", out_name, *extra_args]
        done = subprocess.run(argv, cwd=work, env=env, capture_output=True, text=True, timeout=TIMEOUT, check=False)
        if done.returncode:
            raise RunFailure("ibsEmittance", done.returncode, done.stdout + done.stderr)
        sdds = pysdds.read(work / out_name)
        return {p.name: p.data[0] for p in sdds.parameters}


    def main() -> None:
        if "RPN_DEFNS" not in os.environ:
            sys.exit("Set RPN_DEFNS to the defns.rpn file of SDDS (see the elegant installation).")
        for prog in ("elegant", "ibsEmittance"):
            if shutil.which(prog) is None:
                sys.exit(f"{prog} must be on PATH.")
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")

        defect = False
        with tempfile.TemporaryDirectory(prefix="elegant-repro-") as tmp:
            work = Path(tmp)
            (work / "ring.lte").write_text(ring_lattice())
            (work / "twiss.ele").write_text(TWISS_ELE)
            done = subprocess.run(
                ["elegant", "twiss.ele"], cwd=work, env=env, capture_output=True, text=True, timeout=TIMEOUT, check=False
            )
            if done.returncode:
                raise RunFailure("elegant", done.returncode, done.stdout + done.stderr)

            twi = pysdds.read(work / "ring.twi")
            sd0 = float(twi["Sdelta0"].data[0])
            alphac = float(twi["alphac"].data[0])
            u0 = float(twi["U0"].data[0])  # MeV
            taudelta = float(twi["taudelta"].data[0])  # s
            p0 = float(twi["pCentral"].data[0])
            e_mev = math.hypot(p0, 1.0) * 0.51099895000
            circ = float(twi[0, "s"][-1])
            beta = p0 / math.hypot(p0, 1.0)
            t_rev = circ / (beta * C)
            # Analytic zero-current bunch length from synchrotron tune:
            # sigma_z0 = C * sigma_delta0 * sqrt(alpha_c * E / (2*pi*h*sqrt(V^2 - U0^2)))
            sz0_analytic = circ * sd0 * math.sqrt(alphac * e_mev / (2.0 * math.pi * RF_H * math.sqrt(RF_V_MV**2 - u0**2)))

            print(
                f"ring: C={circ:g} m, E={e_mev:.6g} MeV, U0={u0:.6g} MeV, "
                f"Sdelta0={sd0:.8g}, analytic zero-current sigmaz0={sz0_analytic * 1e3:.6g} mm"
            )

            # --- Part 1: Equilibrium mode with -rf at 1e-12 nC and 5 nC ---
            rf_arg = f"-rf=voltage={RF_V_MV!r},harmonic={RF_H}"
            base_eq = run_ibs(work, env, "eq_base.ibs", ["-charge=1e-12", "-coupling=0.05", rf_arg])
            if not math.isclose(float(base_eq["sigmaz"]), sz0_analytic, rel_tol=1e-5) or not math.isclose(
                float(base_eq["sigmaDelta"]), sd0, rel_tol=1e-6
            ):
                sys.exit(
                    f"equilibrium control failed: sigmaz={base_eq['sigmaz']} vs {sz0_analytic}, "
                    f"sigmaDelta={base_eq['sigmaDelta']} vs {sd0}"
                )
            print(
                f"equilibrium -rf default (control, 1e-12 nC): "
                f"sigmaDelta={float(base_eq['sigmaDelta']):.8g} expected={sd0:.8g}, "
                f"sigmaz={float(base_eq['sigmaz']) * 1e3:.6g} mm expected={sz0_analytic * 1e3:.6g} mm"
            )

            base_5nc = run_ibs(work, env, "eq_5nc_base.ibs", ["-charge=5", "-coupling=0.05", rf_arg])
            gz_base_5nc = float(base_5nc["zGrowthRate"])
            sz_base_5nc = float(base_5nc["sigmaz"])

            for mult in (0.5, 2.0):
                p_low = run_ibs(
                    work,
                    env,
                    f"eq_low_{mult}.ibs",
                    ["-charge=1e-12", "-coupling=0.05", rf_arg, f"-deltaInput={mult * sd0!r}"],
                )
                sz_obs = float(p_low["sigmaz"])
                sd_obs = float(p_low["sigmaDelta"])
                p_5nc = run_ibs(
                    work,
                    env,
                    f"eq_5nc_{mult}.ibs",
                    ["-charge=5", "-coupling=0.05", rf_arg, f"-deltaInput={mult * sd0!r}"],
                )
                gz_5nc = float(p_5nc["zGrowthRate"])
                print(
                    f"equilibrium -rf -deltaInput={mult:g}*Sdelta0: "
                    f"1e-12 nC sigmaz observed={sz_obs * 1e3:.6g} mm expected={sz0_analytic * 1e3:.6g} mm "
                    f"(ratio={sz_obs / sz0_analytic:.6g}), sigmaDelta={sd_obs:.8g}; "
                    f"5 nC zGrowthRate observed={gz_5nc:.6g} /s expected={gz_base_5nc:.6g} /s "
                    f"(sigmaz={float(p_5nc['sigmaz']) * 1e3:.6g} vs {sz_base_5nc * 1e3:.6g} mm)"
                )
                defect |= abs(sz_obs / sz0_analytic - 1.0) > 1e-3

            # --- Part 2: -integrate over ~20 longitudinal damping times (turns a multiple of stepSize) ---
            step = 100
            # 20 longitudinal amplitude damping times (emittance damping rate is 2/taudelta -> 40 e-foldings).
            turns = math.ceil(20.0 * taudelta / t_rev / step) * step
            integ_arg = f"-integrate=turns={turns},stepSize={step}"

            for mode_label, length_arg in (("-length=5", "-length=5"), ("-rf", rf_arg)):
                p_ctrl = run_ibs(work, env, f"int_ctrl_{mode_label}.ibs", ["-charge=1e-12", "-coupling=0.05", length_arg, integ_arg])
                sd_ctrl = float(p_ctrl["sigmaDelta"])
                if not math.isclose(sd_ctrl, sd0, rel_tol=1e-5):
                    sys.exit(f"integrate {mode_label} control failed: sigmaDelta={sd_ctrl} vs {sd0}")
                print(
                    f"integrate {mode_label} default (control, {turns} turns): "
                    f"final sigmaDelta={sd_ctrl:.8g} expected={sd0:.8g}"
                )
                for mult in (0.5, 2.0):
                    p_m = run_ibs(
                        work,
                        env,
                        f"int_{mode_label}_{mult}.ibs",
                        ["-charge=1e-12", "-coupling=0.05", length_arg, integ_arg, f"-deltaInput={mult * sd0!r}"],
                    )
                    sd_m = float(p_m["sigmaDelta"])
                    sz_m = float(p_m["sigmaz"])
                    print(
                        f"integrate {mode_label} -deltaInput={mult:g}*Sdelta0: "
                        f"final sigmaDelta/Sdelta0 observed={sd_m / sd0:.6g} expected=1 "
                        f"(sqrt(mult)={math.sqrt(mult):.6g}), final sigmaz={sz_m * 1e3:.6g} mm"
                    )
                    defect |= abs(sd_m / sd0 - 1.0) > 1e-3

        print("comparison: controls rtol=1e-5; defect if equilibrium sigmaz or integrated sigmaDelta shifts by >0.1%")
        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |

