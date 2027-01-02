---
title: "IO-23: elegantto -sdds treats QUAD default LEFFECTIVE = −1 as a length"
hide:
  - toc
---

# IO-23 — elegantto -sdds treats QUAD default LEFFECTIVE = −1 as a length

| | |
|---|---|
| Code | [Elegant](../index.md) · Lattices, particles and I/O |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/sdds_strength_output.c:58–73](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_strength_output.c#L58-L73)<br>[src/sdds_strength_output.c:134–139](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_strength_output.c#L134-L139)<br>[src/track_data.c:388](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L388)<br>[src/track_data.c:1291](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1291)<br>[doc/quad.tex:6–10](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/quad.tex#L6-L10)<br>[doc/kquad.tex:78–82](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/kquad.tex#L78-L82)<br>[src/track_data.c:4456–4463](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4456-L4463) |

Exporting a lattice with `elegantto -sdds` checks `QUAD` and `KQUAD` `LEFFECTIVE` only for zero, though `QUAD` defaults `LEFFECTIVE` to −1 and both elements document non-positive values as ignored. For any default `QUAD` with normalized gradient K₁, the SDDS strength table writes `IdealLength` = −1 m, integrated strength `KnL` = −K₁, `KnLToParameterFactor` = −1, and normalized strength `Kn` = 1.798×10³⁰⁸ (the maximum double). For a 0.4000 m `QUAD` with K₁ = 1.500 m⁻², it writes −1 m, −1.500 m⁻¹, and 1.798×10³⁰⁸ m⁻² instead of 0.4000 m, 0.6000 m⁻¹, and 1.500 m⁻². Explicit negative `LEFFECTIVE` on `QUAD` or `KQUAD` fails identically; positive `LEFFECTIVE`, `LEFFECTIVE = 0`, default `KQUAD`, and native tracking use the physical length.

Run `python IO-23.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: IO-23.py"

    [Download IO-23.py](IO-23.py)

    ```python
    """IO-23: elegantto -sdds treats QUAD default LEFFECTIVE = −1 as a length

    Exporting a lattice with `elegantto -sdds` checks `QUAD` and `KQUAD` `LEFFECTIVE` only for zero, though `QUAD` defaults `LEFFECTIVE` to −1 and both elements document non-positive values as ignored. For any default `QUAD` with normalized gradient K₁, the SDDS strength table writes `IdealLength` = −1 m, integrated strength `KnL` = −K₁, `KnLToParameterFactor` = −1, and normalized strength `Kn` = 1.798×10³⁰⁸ (the maximum double). For a 0.4000 m `QUAD` with K₁ = 1.500 m⁻², it writes −1 m, −1.500 m⁻¹, and 1.798×10³⁰⁸ m⁻² instead of 0.4000 m, 0.6000 m⁻¹, and 1.500 m⁻². Explicit negative `LEFFECTIVE` on `QUAD` or `KQUAD` fails identically; positive `LEFFECTIVE`, `LEFFECTIVE = 0`, default `KQUAD`, and native tracking use the physical length.

    Setup: `elegantto` of the Elegant build on `PATH`; the script exports lattices with it.

    The script exports a lattice containing default-LEFFECTIVE and negative-LEFFECTIVE QUAD and KQUAD elements alongside LEFFECTIVE = 0, positive-LEFFECTIVE, and default-KQUAD controls using elegantto -sdds. It compares IdealLength, KnL, Kn, and KnLToParameterFactor against the exact geometric relations KnL = K₁L_eff and factor = 1/L_eff, and checks native QUAD tracking at default LEFFECTIVE = −1 against the thick-lens quadrupole map.
    """

    from __future__ import annotations

    import math
    import shutil
    import subprocess
    import sys
    import tempfile
    from pathlib import Path

    import numpy as np
    import pysdds
    from _elegant import TIMEOUT, particles, run, verdict

    LATTICE = """\
    QDEF: QUAD, L=0.4, K1=1.5
    QNEG: QUAD, L=0.4, K1=-2.0, LEFFECTIVE=-0.5
    KQNEG: KQUAD, L=0.4, K1=1.5, LEFFECTIVE=-0.2
    QPOS: QUAD, L=0.4, K1=1.5, LEFFECTIVE=0.5
    QZERO: QUAD, L=0.4, K1=1.5, LEFFECTIVE=0
    KQDEF: KQUAD, L=0.4, K1=1.5
    BL: LINE=(QDEF, QNEG, KQNEG, QPOS, QZERO, KQDEF)
    USE, BL
    """


    def export_sdds(lattice: str) -> dict[str, dict[str, float]]:
        if shutil.which("elegantto") is None:
            sys.exit("elegantto must be on PATH.")
        with tempfile.TemporaryDirectory(prefix="elegant-io23-") as tmp:
            work = Path(tmp)
            (work / "line.lte").write_text(lattice)
            done = subprocess.run(
                ["elegantto", "line.lte", "strengths.sdds", "-sdds"],
                cwd=work,
                capture_output=True,
                text=True,
                timeout=TIMEOUT,
                check=False,
            )
            if done.returncode != 0:
                raise RuntimeError(f"elegantto -sdds failed:\n{done.stdout}{done.stderr}")
            sdds = pysdds.read(work / "strengths.sdds")
            names = [str(x) for x in sdds[0, "ElementName"]]
            cols = ("IdealLength", "KnL", "Kn", "KnLToParameterFactor")
            return {
                name: {c: float(sdds[0, c][i]) for c in cols}
                for i, name in enumerate(names)
            }


    def check_native_quad_control() -> None:
        """Confirm native tracking treats QUAD default LEFFECTIVE = -1 identically to LEFFECTIVE = 0."""
        beam = {
            "x": np.array([1e-5]),
            "xp": np.zeros(1),
            "y": np.zeros(1),
            "yp": np.zeros(1),
            "t": np.zeros(1),
            "p": np.array([1000.0]),
            "particleID": np.array([1], dtype=np.int32),
        }
        deck = (
            "&run_setup lattice=line.lte, use_beamline=BL, p_central=1000, "
            "output=out.sdds, default_order=1 &end\n"
            "&run_control n_steps=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        k1, length = 1.5, 0.4
        expected_r21 = -math.sqrt(k1) * math.sin(math.sqrt(k1) * length)
        for label, extra in (("QUAD default LEFFECTIVE=-1", ""), ("QUAD LEFFECTIVE=0", ", LEFFECTIVE=0")):
            lat = f"Q: QUAD, L={length}, K1={k1}{extra}\nBL: LINE=(Q)\n"
            res = run({"line.lte": lat, "run.ele": deck}, beams={"beam.sdds": beam}, outputs=("out.sdds",))
            data = particles(res["out.sdds"])
            r21 = float(data["xp"][0] / 1e-5)
            if not math.isclose(r21, expected_r21, rel_tol=1e-12, abs_tol=1e-15):
                raise RuntimeError(f"Native tracking control {label} failed: {r21} vs {expected_r21}")
            print(
                f"native control {label}: observed R21={r21:.12g} expected={expected_r21:.12g} "
                "(-sqrt(K1)*sin(sqrt(K1)*L) for L=0.4 m)"
            )


    def main() -> None:
        check_native_quad_control()
        rows = export_sdds(LATTICE)

        # (name, label, expected IdealLength, expected K1, control?)
        cases = (
            ("QDEF", "QUAD default LEFFECTIVE=-1", 0.4, 1.5, False),
            ("QNEG", "QUAD explicit LEFFECTIVE=-0.5", 0.4, -2.0, False),
            ("KQNEG", "KQUAD explicit LEFFECTIVE=-0.2", 0.4, 1.5, False),
            ("QPOS", "QUAD LEFFECTIVE=0.5 (control)", 0.5, 1.5, True),
            ("QZERO", "QUAD LEFFECTIVE=0 (control)", 0.4, 1.5, True),
            ("KQDEF", "KQUAD default LEFFECTIVE=0 (control)", 0.4, 1.5, True),
        )

        defect = False
        for name, label, exp_l, exp_k1, control in cases:
            obs = rows[name]
            exp_knl = exp_k1 * exp_l
            exp_fac = 1.0 / exp_l
            ok = (
                math.isclose(obs["IdealLength"], exp_l, rel_tol=1e-12, abs_tol=1e-15)
                and math.isclose(obs["KnL"], exp_knl, rel_tol=1e-12, abs_tol=1e-15)
                and math.isclose(obs["Kn"], exp_k1, rel_tol=1e-12, abs_tol=1e-15)
                and math.isclose(obs["KnLToParameterFactor"], exp_fac, rel_tol=1e-12, abs_tol=1e-15)
            )
            print(
                f"-sdds {label}: observed (IdealLength={obs['IdealLength']:.12g}, "
                f"KnL={obs['KnL']:.12g}, Kn={obs['Kn']:.12g}, factor={obs['KnLToParameterFactor']:.12g}) "
                f"expected ({exp_l:g}, {exp_knl:g}, {exp_k1:g}, {exp_fac:g}) "
                "(non-positive LEFFECTIVE ignored -> L_eff=L)"
            )
            if control and not ok:
                raise RuntimeError(f"{label}: control failed")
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

