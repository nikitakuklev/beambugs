---
title: "IO-25: elegantto -sdds and -cosy and run_setup profile ignore field-selected KSEXT and KOCT strengths"
hide:
  - toc
---

# IO-25 — elegantto -sdds and -cosy and run_setup profile ignore field-selected KSEXT and KOCT strengths

| | |
|---|---|
| Code | [Elegant](../index.md) · Lattices, particles and I/O |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/track_data.c:1158–1159](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1158-L1159)<br>[src/track_data.c:1200–1201](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1200-L1201)<br>[src/multipole.c:976–980](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L976-L980)<br>[src/multipole.c:1023–1027](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1023-L1027)<br>[src/track_data.c:4478–4496](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4478-L4496)<br>[src/sdds_strength_output.c:66–73](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_strength_output.c#L66-L73)<br>[src/convert_to_cosy.c:129–136](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/convert_to_cosy.c#L129-L136)<br>[src/output_magnets.c:395–401](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/output_magnets.c#L395-L401)<br>[src/sdds_strength_output.c:117–123](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_strength_output.c#L117-L123)<br>[src/convert_to_cosy.c:183–190](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/convert_to_cosy.c#L183-L190)<br>[src/output_magnets.c:424–430](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/output_magnets.c#L424-L430)<br>[src/output_magnets.c:503–507](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/output_magnets.c#L503-L507)<br>[doc/elegant.tex:7496–7498](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7496-L7498)<br>[doc/elegant.tex:9933–9948](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L9933-L9948) |

When a `KSEXT` or `KOCT` is specified by pole-tip field B and nonzero bore radius `BORE`, `elegantto -sdds`, `elegantto -cosy`, and `run_setup profile` read the inactive stored normalized strength K₂ or K₃ instead of resolving B and `BORE` at the reference momentum. With default zeros all three write zero; with stale nonzero values they write the stale values. At 1.000 GeV/c and `BORE` = 0.02000 m, B = 0.05000 T gives K₂ = 74.95 m⁻³ and B = 0.01000 T gives K₃ = 2248 m⁻⁴, yet those outputs report zero or the stale values. Native tracking, explicit-strength controls, field-selected `KQUAD`, and MAD8 export agree with magnetic rigidity.

Run `python IO-25.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: IO-25.py"

    [Download IO-25.py](IO-25.py)

    ```python
    """IO-25: elegantto -sdds and -cosy and run_setup profile ignore field-selected KSEXT and KOCT strengths

    When a `KSEXT` or `KOCT` is specified by pole-tip field B and nonzero bore radius `BORE`, `elegantto -sdds`, `elegantto -cosy`, and `run_setup profile` read the inactive stored normalized strength K₂ or K₃ instead of resolving B and `BORE` at the reference momentum. With default zeros all three write zero; with stale nonzero values they write the stale values. At 1.000 GeV/c and `BORE` = 0.02000 m, B = 0.05000 T gives K₂ = 74.95 m⁻³ and B = 0.01000 T gives K₃ = 2248 m⁻⁴, yet those outputs report zero or the stale values. Native tracking, explicit-strength controls, field-selected `KQUAD`, and MAD8 export agree with magnetic rigidity.

    Setup: `elegantto` of the Elegant build on `PATH`; the script exports lattices with it.

    The script constructs field-selected KSEXT and KOCT magnets (both with default zero stored strength and stale negative stored values) together with explicit-strength and field-selected KQUAD controls at 1 GeV/c. It verifies active field selection in native Elegant tracking against analytic thick-lens kicks and in MAD8 export, then checks elegantto -sdds, elegantto -cosy, and run_setup profile against exact magnetic rigidity K₂ = 2B/(BORE²Bρ) and K₃ = 6B/(BORE³Bρ).
    """

    from __future__ import annotations

    import math
    import re
    import shutil
    import subprocess
    import sys
    import tempfile
    from pathlib import Path

    import numpy as np
    import pysdds
    from _elegant import TIMEOUT, particles, run, verdict

    C_MKS = 299792458.0
    ME_MEV = 0.51099906
    P_MEV = 1000.0
    P0 = P_MEV / ME_MEV
    BRHO = (P_MEV * 1e6) / C_MKS  # T*m

    LENGTH = 0.2
    BORE_S = 0.02
    B_SEXT = 0.05
    K2_EXP = 2.0 * B_SEXT / (BORE_S**2 * BRHO)
    B_OCT = 0.01
    K3_EXP = 6.0 * B_OCT / (BORE_S**3 * BRHO)
    BORE_Q = 0.012
    B_QUAD = 0.09
    K1_EXP = B_QUAD / (BORE_Q * BRHO)
    COSY_SEXT_R = 0.020  # 20 mm
    COSY_QUAD_R = 0.012  # 12 mm

    LATTICE = f"""\
    KQB: KQUAD, L={LENGTH}, B={B_QUAD}, BORE={BORE_Q}, N_SLICES=64, INTEGRATION_ORDER=6, SYNCH_RAD=0, ISR=0
    KSB: KSEXT, L={LENGTH}, B={B_SEXT}, BORE={BORE_S}, N_SLICES=64, INTEGRATION_ORDER=6, SYNCH_RAD=0, ISR=0
    KSB_STALE: KSEXT, L={LENGTH}, B={B_SEXT}, BORE={BORE_S}, K2=-5.0, N_SLICES=64, INTEGRATION_ORDER=6, SYNCH_RAD=0, ISR=0
    KS_EXP: KSEXT, L={LENGTH}, K2={K2_EXP:.17g}, N_SLICES=64, INTEGRATION_ORDER=6, SYNCH_RAD=0, ISR=0
    KOB: KOCT, L={LENGTH}, B={B_OCT}, BORE={BORE_S}, N_SLICES=64, INTEGRATION_ORDER=6, SYNCH_RAD=0, ISR=0
    KOB_STALE: KOCT, L={LENGTH}, B={B_OCT}, BORE={BORE_S}, K3=-100.0, N_SLICES=64, INTEGRATION_ORDER=6, SYNCH_RAD=0, ISR=0
    KO_EXP: KOCT, L={LENGTH}, K3={K3_EXP:.17g}, N_SLICES=64, INTEGRATION_ORDER=6, SYNCH_RAD=0, ISR=0
    BL: LINE=(KQB, KSB, KSB_STALE, KS_EXP, KOB, KOB_STALE, KO_EXP)
    USE, BL
    """


    def run_elegantto(switch: str, *, sdds: bool = False):
        if shutil.which("elegantto") is None:
            sys.exit("elegantto must be on PATH.")
        with tempfile.TemporaryDirectory(prefix="elegant-io25-") as tmp:
            work = Path(tmp)
            (work / "line.lte").write_text(LATTICE)
            out_path = work / ("out.sdds" if sdds else "out.txt")
            done = subprocess.run(
                ["elegantto", "line.lte", out_path.name, switch],
                cwd=work,
                capture_output=True,
                text=True,
                timeout=TIMEOUT,
                check=False,
            )
            if done.returncode != 0:
                raise RuntimeError(f"elegantto {switch} failed:\n{done.stdout}{done.stderr}")
            if sdds:
                return pysdds.read(out_path)
            return out_path.read_text()


    def check_native_tracking() -> None:
        """Confirm native tracking resolves B/BORE identically to explicit K2/K3 and ignores stale values."""
        deck = (
            f"&run_setup lattice=line.lte, use_beamline=ONE, p_central_mev={P_MEV}, "
            "output=out.sdds, random_number_seed=12345 &end\n"
            "&run_control n_steps=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        # Sextupole kick: x' = -(K2*L/2)*x^2*(1 - K2*x*L^2/6) at small x = 1e-4 m.
        x_s = 1e-4
        exp_s_xp = -0.5 * K2_EXP * LENGTH * (x_s**2) * (1.0 - K2_EXP * x_s * (LENGTH**2) / 6.0)
        s_kicks = {}
        for elem in ("KSB", "KSB_STALE", "KS_EXP"):
            lat = LATTICE.replace("USE, BL\n", "") + f"ONE: LINE=({elem})\n"
            beam = {"x": np.array([x_s]), "p": np.array([P0]), "particleID": np.array([1], dtype=np.int32)}
            res = run({"line.lte": lat, "run.ele": deck}, beams={"beam.sdds": beam}, outputs=("out.sdds",))
            s_kicks[elem] = float(particles(res["out.sdds"])["xp"][0])
            if not math.isclose(s_kicks[elem], exp_s_xp, rel_tol=1e-6):
                raise RuntimeError(f"Native tracking {elem} failed: {s_kicks[elem]} vs {exp_s_xp}")
        if not (
            math.isclose(s_kicks["KSB"], s_kicks["KS_EXP"], rel_tol=1e-8)
            and math.isclose(s_kicks["KSB_STALE"], s_kicks["KS_EXP"], rel_tol=1e-8)
        ):
            raise RuntimeError(f"Native KSEXT field/explicit mismatch: {s_kicks}")
        print(
            f"native tracking KSEXT (control): KSB={s_kicks['KSB']:.10g} "
            f"KSB_STALE={s_kicks['KSB_STALE']:.10g} KS_EXP={s_kicks['KS_EXP']:.10g} "
            f"expected={exp_s_xp:.10g} rad (thick sextupole kick)"
        )

        # Octupole kick: x' = -(K3*L/6)*x^3*(1 - K3*x^2*L^2/12) at x = 1e-3 m.
        x_o = 1e-3
        exp_o_xp = -(K3_EXP * LENGTH / 6.0) * (x_o**3) * (1.0 - K3_EXP * (x_o**2) * (LENGTH**2) / 12.0)
        o_kicks = {}
        for elem in ("KOB", "KOB_STALE", "KO_EXP"):
            lat = LATTICE.replace("USE, BL\n", "") + f"ONE: LINE=({elem})\n"
            beam = {"x": np.array([x_o]), "p": np.array([P0]), "particleID": np.array([1], dtype=np.int32)}
            res = run({"line.lte": lat, "run.ele": deck}, beams={"beam.sdds": beam}, outputs=("out.sdds",))
            o_kicks[elem] = float(particles(res["out.sdds"])["xp"][0])
            if not math.isclose(o_kicks[elem], exp_o_xp, rel_tol=1e-5):
                raise RuntimeError(f"Native tracking {elem} failed: {o_kicks[elem]} vs {exp_o_xp}")
        if not (
            math.isclose(o_kicks["KOB"], o_kicks["KO_EXP"], rel_tol=1e-8)
            and math.isclose(o_kicks["KOB_STALE"], o_kicks["KO_EXP"], rel_tol=1e-8)
        ):
            raise RuntimeError(f"Native KOCT field/explicit mismatch: {o_kicks}")
        print(
            f"native tracking KOCT (control): KOB={o_kicks['KOB']:.10g} "
            f"KOB_STALE={o_kicks['KOB_STALE']:.10g} KO_EXP={o_kicks['KO_EXP']:.10g} "
            f"expected={exp_o_xp:.10g} rad (thick octupole kick)"
        )


    def main() -> None:
        check_native_tracking()
        defect = False

        # 1. MAD8 control.
        mad_text = run_elegantto("-mad8=1")
        for elem in ("KSB", "KSB_STALE", "KS_EXP"):
            m = re.search(rf"^{elem}:\s*SEXT,.*?\bK2=([^,\s]+)", mad_text, re.MULTILINE)
            if m is None:
                raise RuntimeError(f"Missing {elem} in -mad8=1 output")
            val = float(m[1])
            if not math.isclose(val, K2_EXP, rel_tol=1e-8):
                raise RuntimeError(f"-mad8=1 control {elem} failed: {val} vs {K2_EXP}")
        print(f"-mad8=1 KSEXT (control): KSB/KSB_STALE/KS_EXP all K2={K2_EXP:.10g} m^-3")

        # 2. elegantto -sdds (default 1 GeV/c omits explicit =p scaling).
        sdds_tbl = run_elegantto("-sdds", sdds=True)
        sdds_rows = {
            str(sdds_tbl[0, "ElementName"][i]): (
                float(sdds_tbl[0, "Kn"][i]),
                float(sdds_tbl[0, "KnL"][i]),
            )
            for i in range(len(sdds_tbl[0, "ElementName"]))
        }
        for elem, exp_kn, control in (
            ("KQB", K1_EXP, True),
            ("KS_EXP", K2_EXP, True),
            ("KSB", K2_EXP, False),
            ("KSB_STALE", K2_EXP, False),
        ):
            obs_kn, obs_knl = sdds_rows[elem]
            ok = math.isclose(obs_kn, exp_kn, rel_tol=1e-8) and math.isclose(
                obs_knl, exp_kn * LENGTH, rel_tol=1e-8
            )
            print(
                f"-sdds {elem}{' (control)' if control else ''}: "
                f"observed (Kn={obs_kn:.10g}, KnL={obs_knl:.10g}) "
                f"expected ({exp_kn:.10g}, {exp_kn * LENGTH:.10g}) (B/BORE rigidity)"
            )
            if control and not ok:
                raise RuntimeError(f"-sdds control {elem} failed")
            if not control:
                defect |= not ok

        # 3. elegantto -cosy=12,20,1000,3 (1000 MeV/c).
        cosy_text = run_elegantto("-cosy=12,20,1000,3")
        for elem, kind, exp_k, bore_r, sign, control in (
            ("KQB", "MQ", K1_EXP, COSY_QUAD_R, -1.0, True),
            ("KS_EXP", "MSK", K2_EXP, COSY_SEXT_R, 1.0, True),
            ("KSB", "MSK", K2_EXP, COSY_SEXT_R, 1.0, False),
            ("KSB_STALE", "MSK", K2_EXP, COSY_SEXT_R, 1.0, False),
        ):
            pat = (
                rf"PROCEDURE\s+{elem}\s*;\s*\{{[^}}]*K[12]\s*=\s*(\S+),[^}}]*\}}\s*"
                rf"{kind}\s+\S+\s+(\S+)\s+\S+\s*;"
            )
            m = re.search(pat, cosy_text, re.DOTALL)
            if m is None:
                raise RuntimeError(f"Could not parse COSY procedure {elem}:\n{cosy_text}")
            obs_k = float(m[1])
            obs_b = float(m[2])
            exp_b = sign * exp_k * BRHO * bore_r
            ok = math.isclose(obs_k, exp_k, rel_tol=1e-5) and math.isclose(obs_b, exp_b, rel_tol=1e-5)
            print(
                f"-cosy {elem}{' (control)' if control else ''}: "
                f"observed (K={obs_k:.10g}, {kind}_field={obs_b:.10g}) "
                f"expected ({exp_k:.10g}, {exp_b:.10g}) (B/BORE rigidity)"
            )
            if control and not ok:
                raise RuntimeError(f"-cosy control {elem} failed")
            if not control:
                defect |= not ok

        # 4. run_setup profile=out.pro.
        deck = (
            f"&run_setup lattice=line.lte, use_beamline=BL, p_central_mev={P_MEV}, "
            "profile=out.pro &end\n"
            "&run_control n_steps=1 &end\n"
        )
        prof_res = run(
            {"line.lte": LATTICE.replace("USE, BL\n", ""), "run.ele": deck},
            outputs=("out.pro",),
        )
        prof = prof_res["out.pro"]
        prof_names = [str(x) for x in prof[0, "ElementName"]]
        # profile writes two rows (entrance and exit) per element; check first row of each element.
        first_idx = {}
        for i, name in enumerate(prof_names):
            first_idx.setdefault(name, i)
        for elem, col_k, col_kl, exp_k, control in (
            ("KQB", "K1", "K1L", K1_EXP, True),
            ("KS_EXP", "K2", "K2L", K2_EXP, True),
            ("KO_EXP", "K3", "K3L", K3_EXP, True),
            ("KSB", "K2", "K2L", K2_EXP, False),
            ("KSB_STALE", "K2", "K2L", K2_EXP, False),
            ("KOB", "K3", "K3L", K3_EXP, False),
            ("KOB_STALE", "K3", "K3L", K3_EXP, False),
        ):
            idx = first_idx[elem]
            obs_k = float(prof[0, col_k][idx])
            obs_kl = float(prof[0, col_kl][idx])
            ok = math.isclose(obs_k, exp_k, rel_tol=1e-8) and math.isclose(
                obs_kl, exp_k * LENGTH, rel_tol=1e-8
            )
            print(
                f"profile {elem}{' (control)' if control else ''}: "
                f"observed ({col_k}={obs_k:.10g}, {col_kl}={obs_kl:.10g}) "
                f"expected ({exp_k:.10g}, {exp_k * LENGTH:.10g}) (B/BORE rigidity)"
            )
            if control and not ok:
                raise RuntimeError(f"profile control {elem} failed")
            if not control:
                defect |= not ok

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial (SDDS 49c8c828c60e) |

