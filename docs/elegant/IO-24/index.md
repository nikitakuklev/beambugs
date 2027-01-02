---
title: "IO-24: elegantto scales reference momentum by the wrong power of ten for -sdds=p, -transport and -parmela"
hide:
  - toc
---

# IO-24 — elegantto scales reference momentum by the wrong power of ten for -sdds=p, -transport and -parmela

| | |
|---|---|
| Code | [Elegant](../index.md) · Lattices, particles and I/O |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/elegantto.c:91](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/elegantto.c#L91)<br>[src/elegantto.c:247–280](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/elegantto.c#L247-L280)<br>[src/elegantto.c:21–24](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/elegantto.c#L21-L24)<br>[doc/elegant.tex:9910–9916](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L9910-L9916)<br>[doc/elegant.tex:9948](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L9948)<br>[src/elegantto.c:143–147](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/elegantto.c#L143-L147)<br>[src/sdds_strength_output.c:66–73](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_strength_output.c#L66-L73)<br>[src/elegantto.c:203–226](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/elegantto.c#L203-L226)<br>[src/elegantto.c:108–120](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/elegantto.c#L108-L120)<br>[src/elegantto.c:250–251](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/elegantto.c#L250-L251)<br>[src/convert_to_transport.c:20–24](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/convert_to_transport.c#L20-L24)<br>[src/convert_to_transport.c:49–84](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/convert_to_transport.c#L49-L84)<br>[src/convert_to_transport.c:144–146](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/convert_to_transport.c#L144-L146)<br>[src/convert_to_transport.c:212–215](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/convert_to_transport.c#L212-L215)<br>[src/elegantto.c:122–136](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/elegantto.c#L122-L136)<br>[doc/elegant.tex:9912](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L9912)<br>[doc/elegant.tex:9945–9947](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L9945-L9947)<br>[src/elegantto.c:271–272](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/elegantto.c#L271-L272)<br>[src/convert_to_parmela.c:19–24](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/convert_to_parmela.c#L19-L24)<br>[src/convert_to_parmela.c:48–60](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/convert_to_parmela.c#L48-L60) |

In `elegantto`, the internal reference momentum is stored in eV/c, but three output options apply the wrong decimal scale when parsing or forwarding it. Passing an explicit momentum with `-sdds=p` multiplies GeV/c by 10³ instead of 10⁹, inflating field-selected `KQUAD` normalized gradients K₁ by 10⁶: at 3.000 GeV/c with pole-tip field B = 0.09000 T and bore radius `BORE` = 0.01200 m, K₁ is written as 7.495×10⁵ m⁻² instead of 0.7495 m⁻². For `-transport` and `-parmela`, both default and explicit-momentum exports pass a momentum 10⁹ times too large to their writers, scaling exported beam momenta, kinetic energies, and magnetic fields by 10⁹. Default `-sdds` (omitting `=p`) and `-mad8=p` agree with magnetic rigidity.

Run `python IO-24.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: IO-24.py"

    [Download IO-24.py](IO-24.py)

    ```python
    """IO-24: elegantto scales reference momentum by the wrong power of ten for -sdds=p, -transport and -parmela

    In `elegantto`, the internal reference momentum is stored in eV/c, but three output options apply the wrong decimal scale when parsing or forwarding it. Passing an explicit momentum with `-sdds=p` multiplies GeV/c by 10³ instead of 10⁹, inflating field-selected `KQUAD` normalized gradients K₁ by 10⁶: at 3.000 GeV/c with pole-tip field B = 0.09000 T and bore radius `BORE` = 0.01200 m, K₁ is written as 7.495×10⁵ m⁻² instead of 0.7495 m⁻². For `-transport` and `-parmela`, both default and explicit-momentum exports pass a momentum 10⁹ times too large to their writers, scaling exported beam momenta, kinetic energies, and magnetic fields by 10⁹. Default `-sdds` (omitting `=p`) and `-mad8=p` agree with magnetic rigidity.

    Setup: `elegantto` of the Elegant build on `PATH`; the script exports lattices with it.

    The script runs elegantto on a test lattice with a field-selected KQUAD and normalized QUAD, SBEN, and SEXT elements for -sdds, -sdds=1, -sdds=3, -mad8=3, -transport, -transport=50,50,2.5, -parmela, and -parmela=50,50,2500. It compares the exported K₁, beam momentum, kinetic energy, and magnetic fields against SI magnetic rigidity Bρ = P/(ec). Default -sdds (1 GeV/c) and -mad8=3 are the controls.
    """

    from __future__ import annotations

    import math
    import re
    import shutil
    import subprocess
    import sys
    import tempfile
    from pathlib import Path

    import pysdds
    from _elegant import TIMEOUT, verdict

    C_MKS = 299792458.0
    ME_MEV = 0.51099906  # electron rest energy, MeV

    LATTICE_KQUAD = """\
    KQ: KQUAD, L=0.4, B=0.09, BORE=0.012
    BL: LINE=(KQ)
    USE, BL
    """

    LATTICE_MAGNETS = """\
    Q: QUAD, L=0.4, K1=1.5
    B: SBEN, L=1.0, ANGLE=0.1
    S: SEXT, L=0.2, K2=30.0
    BL: LINE=(Q, B, S)
    USE, BL
    """


    def run_elegantto(lattice: str, switch: str, *, sdds: bool = False):
        if shutil.which("elegantto") is None:
            sys.exit("elegantto must be on PATH.")
        with tempfile.TemporaryDirectory(prefix="elegant-io24-") as tmp:
            work = Path(tmp)
            (work / "line.lte").write_text(lattice)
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


    def main() -> None:
        defect = False

        # 1. -sdds / -sdds=p vs -mad8=p on field-selected KQUAD.
        bore, field = 0.012, 0.09
        sdds_cases = (
            ("-sdds (default 1 GeV/c, control)", "-sdds", 1.0, True),
            ("-sdds=1", "-sdds=1", 1.0, False),
            ("-sdds=3", "-sdds=3", 3.0, False),
        )
        for label, switch, p_gev, control in sdds_cases:
            brho = p_gev * 1e9 / C_MKS
            exp_k1 = (field / bore) / brho
            tbl = run_elegantto(LATTICE_KQUAD, switch, sdds=True)
            obs_k1 = float(tbl[0, "Kn"][0])
            ok = math.isclose(obs_k1, exp_k1, rel_tol=1e-8, abs_tol=0.0)
            print(
                f"{label}: observed K1={obs_k1:.8g} expected={exp_k1:.8g} m^-2 "
                f"(ratio={obs_k1 / exp_k1:.6g}; K1=(B/BORE)/(P/ec))"
            )
            if control and not ok:
                raise RuntimeError(f"{label}: control failed")
            if not control:
                defect |= not ok

        # -mad8=3 control.
        mad_text = run_elegantto(LATTICE_KQUAD, "-mad8=3")
        m = re.search(r"\bK1=([^,\s)]+)", mad_text)
        if m is None:
            raise RuntimeError(f"Missing K1 in -mad8=3 output:\n{mad_text}")
        obs_mad_k1 = float(m[1])
        exp_mad_k1 = (field / bore) / (3.0 * 1e9 / C_MKS)
        if not math.isclose(obs_mad_k1, exp_mad_k1, rel_tol=1e-8, abs_tol=0.0):
            raise RuntimeError(f"-mad8=3 control failed: {obs_mad_k1} vs {exp_mad_k1}")
        print(
            f"-mad8=3 (control): observed K1={obs_mad_k1:.8g} expected={exp_mad_k1:.8g} m^-2 "
            "(K1=(B/BORE)/(P/ec))"
        )

        # 2. -transport and -transport=50,50,2.5.
        for label, switch, p_gev in (
            ("-transport (default 1 GeV/c)", "-transport", 1.0),
            ("-transport=50,50,2.5", "-transport=50,50,2.5", 2.5),
        ):
            text = run_elegantto(LATTICE_MAGNETS, switch)
            # B*rho in kG*m: 1 T*m = 10 kG*m.
            brho_kgm = 10.0 * (p_gev * 1e9 / C_MKS)
            a_m = 0.05  # 50 mm aperture
            exp_beam_pc = p_gev
            exp_bq = -1.5 * a_m * brho_kgm
            exp_bb = (0.1 / 1.0) * brho_kgm
            exp_bs = 0.5 * 30.0 * (a_m**2) * brho_kgm

            m_beam = re.search(r"^1\.\s+(?:\S+\s+){6}(\S+)\s*;", text, re.MULTILINE)
            m_quad = re.search(r"'Q'\s+5\s+\S+\s+(\S+)\s+\S+\s*;", text)
            m_bend = re.search(r"'B'\s+4\s+\S+\s+(\S+)\s+\S+\s*;", text)
            m_sext = re.search(r"'S'\s+18\s+\S+\s+(\S+)\s+\S+\s*;", text)
            if not (m_beam and m_quad and m_bend and m_sext):
                raise RuntimeError(f"Could not parse TRANSPORT output for {switch}:\n{text}")
            obs_pc = float(m_beam[1])
            obs_bq = float(m_quad[1])
            obs_bb = float(m_bend[1])
            obs_bs = float(m_sext[1])
            ok = (
                math.isclose(obs_pc, exp_beam_pc, rel_tol=1e-5)
                and math.isclose(obs_bq, exp_bq, rel_tol=1e-5)
                and math.isclose(obs_bb, exp_bb, rel_tol=1e-5)
                and math.isclose(obs_bs, exp_bs, rel_tol=1e-5)
            )
            print(
                f"{label}: observed (pc={obs_pc:.6g} GeV/c, B_Q={obs_bq:.6g} kG, "
                f"B_B={obs_bb:.6g} kG, B_S={obs_bs:.6g} kG) "
                f"expected ({exp_beam_pc:.6g}, {exp_bq:.6g}, {exp_bb:.6g}, {exp_bs:.6g}) "
                f"(ratio={obs_bq / exp_bq:.6g}; B_rho=10*P/ec kG*m)"
            )
            defect |= not ok

        # 3. -parmela and -parmela=50,50,2500.
        for label, switch, p_mev in (
            ("-parmela (default 1000 MeV/c)", "-parmela", 1000.0),
            ("-parmela=50,50,2500", "-parmela=50,50,2500", 2500.0),
        ):
            text = run_elegantto(LATTICE_MAGNETS, switch)
            exp_kcen = ME_MEV * (math.sqrt((p_mev / ME_MEV) ** 2 + 1.0) - 1.0)
            # B' [G/cm] = K1 [m^-2] * B*rho [T*m] * (1e4 G/T) / (100 cm/m) = 100 * K1 * B*rho.
            exp_grad = 100.0 * 1.5 * (p_mev * 1e6 / C_MKS)

            m_run = re.search(r"^run\s+0\s+\S+\s+0\s+(\S+)", text, re.MULTILINE)
            m_quad = re.search(r"^quad\s+\S+\s+\S+\s+0\s+(\S+)", text, re.MULTILINE)
            if not (m_run and m_quad):
                raise RuntimeError(f"Could not parse PARMELA output for {switch}:\n{text}")
            obs_kcen = float(m_run[1])
            obs_grad = float(m_quad[1])
            ok = math.isclose(obs_kcen, exp_kcen, rel_tol=1e-4) and math.isclose(
                obs_grad, exp_grad, rel_tol=1e-4
            )
            print(
                f"{label}: observed (K_cen={obs_kcen:.6g} MeV, grad={obs_grad:.6g} G/cm) "
                f"expected ({exp_kcen:.6g} MeV, {exp_grad:.6g} G/cm) "
                f"(ratio={obs_grad / exp_grad:.6g}; B'=100*K1*P/ec G/cm)"
            )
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

