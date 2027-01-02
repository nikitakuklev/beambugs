---
title: "DOC-16: Manual says CCBEND error displacements act in the tilted frame; DX and DY act in the lab frame"
hide:
  - toc
---

# DOC-16 — Manual says CCBEND error displacements act in the tilted frame; DX and DY act in the lab frame

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P4 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`malign_method_bends.tex`, doc/malign_method_bends.tex:22–23](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/malign_method_bends.tex#L22-L23)<br>[`CSBEND` manual, doc/csbend.tex:142](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/csbend.tex#L142)<br>[2023.1 release notes, doc/elegant.tex:12197–12201](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L12197-L12201)<br>[`DX`/`DY` pre-rotation, src/ccbend.c:585–599](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L585-L599)<br>[entrance alignment calls, src/ccbend.c:610–622](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L610-L622)<br>[exit alignment calls, src/ccbend.c:730–748](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L730-L748) |

The bend alignment manual (`malign_method_bends.tex`) states that `CCBEND` is an exception where error displacements and rotations act in the tilted frame. In `track_through_ccbend`, Elegant rotates `DX` and `DY` by +`TILT` before applying them inside the magnet frame, so both displacements act in the laboratory frame while `EPITCH` and `EYAW` remain in the tilted frame. For an on-axis electron at momentum p₀ = 2000 mₑc in a 0.5000 m, 0.05000 rad `CCBEND` with gradient K₁ = 2.000 m⁻² and `TILT = π/2`, `DX = 1.000 mm` shifts the exit beam in x (x = −2.578×10⁻⁴ m, slope x′ = −1.073 mrad) across all five `MALIGN_METHOD` values, matching laboratory displacement to 10⁻¹⁸ against a 1.073×10⁻³ tilted-frame discrepancy.

Run `python DOC-16.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: DOC-16.py"

    [Download DOC-16.py](DOC-16.py)

    ```python
    """DOC-16: Manual says CCBEND error displacements act in the tilted frame; DX and DY act in the lab frame

    The bend alignment manual (`malign_method_bends.tex`) states that `CCBEND` is an exception where error displacements and rotations act in the tilted frame. In `track_through_ccbend`, Elegant rotates `DX` and `DY` by +`TILT` before applying them inside the magnet frame, so both displacements act in the laboratory frame while `EPITCH` and `EYAW` remain in the tilted frame. For an on-axis electron at momentum p₀ = 2000 mₑc in a 0.5000 m, 0.05000 rad `CCBEND` with gradient K₁ = 2.000 m⁻² and `TILT = π/2`, `DX = 1.000 mm` shifts the exit beam in x (x = −2.578×10⁻⁴ m, slope x′ = −1.073 mrad) across all five `MALIGN_METHOD` values, matching laboratory displacement to 10⁻¹⁸ against a 1.073×10⁻³ tilted-frame discrepancy.

    Setup: `ELEGANT_SOURCE` set to a clone of rtsoliday/elegant; the script reads
    `doc/malign_method_bends.tex` from it.

    The script checks the `CCBEND` tilted-frame exception in `doc/malign_method_bends.tex`, then tracks six identical on-axis electrons through a `CCBEND` with `TILT = π/2` (for `MALIGN_METHOD = 0` to `4`) and `TILT = π/4` (`MALIGN_METHOD = 4`) with `DX = 1 mm` or `DY = 1 mm`. It compares each output against the manual's tilted-frame expectation (`ROTATE(+TILT), CCBEND(TILT=0, DX/DY), ROTATE(−TILT)`) and against the laboratory-frame expectation (the same `ROTATE` sandwich with `DX` and `DY` rotated into the magnet frame, plus a direct laboratory beam shift for `DX` at `TILT = π/2`). Controls with `TILT = 0` and with `EPITCH = 1 mrad` and `EYAW = 1 mrad` at `TILT = π/2` verify that `EPITCH` and `EYAW` do act in the tilted frame.
    """

    from __future__ import annotations

    import math
    import os
    import re
    import sys
    from pathlib import Path

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 2000.0  # reference momentum, units of m_e c (1.022 GeV)
    OFFSET = 1.0e-3  # m, DX or DY displacement
    ANGLE_ERR = 1.0e-3  # rad, EPITCH or EYAW control
    COPIES = 6

    MATCH_TOL = 1.0e-14
    DIFF_TOL = 1.0e-5


    def inspect_manual() -> tuple[bool, int]:
        """Read doc/malign_method_bends.tex and check for the CCBEND tilted-frame statement."""
        source = os.environ.get("ELEGANT_SOURCE")
        if not source:
            sys.exit("ELEGANT_SOURCE must name the Elegant source checkout.")
        tex_path = Path(source) / "doc" / "malign_method_bends.tex"
        if not tex_path.is_file():
            sys.exit(f"missing manual file: {tex_path}")
        text = tex_path.read_text(errors="replace")
        m = re.search(
            r"An exception is the \\verb\|CCBEND\|,\s*where error displacements and rotations are "
            r"performed in the tilted frame\.",
            text,
        )
        if m is None:
            return False, 0
        line = text.count("\n", 0, m.start()) + 1
        return True, line


    def track_ccbend(
        mode: str,
        tilt: float,
        *,
        wrapped: bool = False,
        x0: float = 0.0,
        y0: float = 0.0,
        params: dict[str, float] | None = None,
    ) -> np.ndarray:
        """Track COPIES identical electrons through CCBEND (directly tilted or ROTATE-wrapped)."""
        extra = "".join(f",{k}={v!r}" for k, v in (params or {}).items())
        base = f"CCBEND,L=0.5,ANGLE=0.05,K1=2.0,N_SLICES=20,EDGE_ORDER=0{extra}"
        if wrapped:
            lattice = (
                f"R1: ROTATE,TILT={tilt!r}\n"
                f"R2: ROTATE,TILT={-tilt!r}\n"
                f"B: {base},TILT=0\n"
                "BL: LINE=(R1,B,R2)\n"
            )
        else:
            lattice = f"B: {base},TILT={tilt!r}\nBL: LINE=(B)\n"
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            "&change_particle name=electron &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},output=out.sdds &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        beam = {
            "x": np.full(COPIES, x0),
            "xp": np.zeros(COPIES),
            "y": np.full(COPIES, y0),
            "yp": np.zeros(COPIES),
            "t": np.zeros(COPIES),
            "p": np.full(COPIES, P0),
            "particleID": np.arange(1, COPIES + 1, dtype=np.int32),
        }
        out = particles(run({"lattice.lte": lattice, "run.ele": commands}, mode, {"beam.sdds": beam})["out.sdds"])
        if len(out["p"]) != COPIES:
            sys.exit(f"{mode}: particles were lost")
        return np.array([float(out["x"][0]), float(out["xp"][0]), float(out["y"][0]), float(out["yp"][0])])


    def main() -> None:
        manual_claims_tilted, line = inspect_manual()
        print(
            f"manual doc/malign_method_bends.tex:{line}: "
            f"claims CCBEND error displacements act in tilted frame={manual_claims_tilted}"
        )

        defect = False
        half_pi = math.pi / 2.0
        quarter_pi = math.pi / 4.0

        for mode in modes():
            # Control 1: TILT = 0, where laboratory and tilted frames coincide.
            c0_dir = track_ccbend(mode, 0.0, params={"DX": OFFSET, "MALIGN_METHOD": 4})
            c0_wrap = track_ccbend(mode, 0.0, wrapped=True, params={"DX": OFFSET, "MALIGN_METHOD": 4})
            if float(np.max(np.abs(c0_dir - c0_wrap))) > MATCH_TOL:
                sys.exit(f"{mode}: TILT=0 control failed")
            print(
                f"{mode} control TILT=0 DX=1mm: max|direct - wrapped|="
                f"{float(np.max(np.abs(c0_dir - c0_wrap))):.3e}"
            )

            # Control 2: EPITCH and EYAW at TILT = pi/2 act in the tilted frame, as documented.
            for name in ("EPITCH", "EYAW"):
                rot_obs = track_ccbend(mode, half_pi, params={"MALIGN_METHOD": 4, name: ANGLE_ERR})
                rot_tilted = track_ccbend(
                    mode, half_pi, wrapped=True, params={"MALIGN_METHOD": 4, name: ANGLE_ERR}
                )
                rot_err = float(np.max(np.abs(rot_obs - rot_tilted)))
                if rot_err > MATCH_TOL:
                    sys.exit(f"{mode}: {name} tilted-frame control failed ({rot_err!r})")
                print(
                    f"{mode} control TILT=pi/2 {name}=1mrad: max|obs - tilted_frame|={rot_err:.3e}"
                )

            # Direct lab-shift verification for DX = 1 mm at TILT = pi/2 (non-bend plane of vertical bend).
            shift_x = track_ccbend(mode, half_pi, x0=-OFFSET, params={"MALIGN_METHOD": 4}) + np.array(
                [OFFSET, 0.0, 0.0, 0.0]
            )

            # Defect checks: DX and DY at TILT = pi/2 across all five MALIGN_METHOD values, plus TILT = pi/4.
            methods = (0, 1, 2, 3, 4) if mode == "serial" else (0, 4)
            for method in methods:
                for disp_name, dx_val, dy_val in (("DX", OFFSET, 0.0), ("DY", 0.0, OFFSET)):
                    obs = track_ccbend(
                        mode, half_pi, params={"DX": dx_val, "DY": dy_val, "MALIGN_METHOD": method}
                    )
                    # Manual's tilted-frame model: apply (DX, DY) inside the ROTATE(+tilt) frame.
                    tilted_exp = track_ccbend(
                        mode,
                        half_pi,
                        wrapped=True,
                        params={"DX": dx_val, "DY": dy_val, "MALIGN_METHOD": method},
                    )
                    # Code's laboratory-frame model: pre-rotate (DX, DY) by +tilt into the magnet frame.
                    dx_t = dx_val * math.cos(half_pi) + dy_val * math.sin(half_pi)
                    dy_t = -dx_val * math.sin(half_pi) + dy_val * math.cos(half_pi)
                    lab_exp = track_ccbend(
                        mode,
                        half_pi,
                        wrapped=True,
                        params={"DX": dx_t, "DY": dy_t, "MALIGN_METHOD": method},
                    )
                    err_lab = float(np.max(np.abs(obs - lab_exp)))
                    err_tilted = float(np.max(np.abs(obs - tilted_exp)))
                    extra_s = ""
                    if disp_name == "DX" and method == 4:
                        extra_s = f", vs lab_shift={float(np.max(np.abs(obs - shift_x))):.3e}"
                    print(
                        f"{mode} TILT=pi/2 MALIGN_METHOD={method} {disp_name}=1mm: "
                        f"obs=(x={obs[0]:+.6e}, xp={obs[1]:+.6e}, y={obs[2]:+.6e}, yp={obs[3]:+.6e}), "
                        f"vs lab_frame={err_lab:.3e}{extra_s}, vs manual_tilted={err_tilted:.3e}"
                    )
                    if err_lab <= MATCH_TOL and err_tilted > DIFF_TOL:
                        if manual_claims_tilted:
                            defect = True
                    elif err_tilted <= MATCH_TOL:
                        # Code matches tilted frame; defect would not be reproduced for this case.
                        pass
                    else:
                        sys.exit(
                            f"{mode} TILT=pi/2 method={method} {disp_name}: matches neither lab nor tilted frame"
                        )

            # Oblique tilt check: TILT = pi/4, DX = 1 mm, MALIGN_METHOD = 4.
            obs4 = track_ccbend(mode, quarter_pi, params={"DX": OFFSET, "MALIGN_METHOD": 4})
            tilted4 = track_ccbend(
                mode, quarter_pi, wrapped=True, params={"DX": OFFSET, "MALIGN_METHOD": 4}
            )
            lab4 = track_ccbend(
                mode,
                quarter_pi,
                wrapped=True,
                params={
                    "DX": OFFSET * math.cos(quarter_pi),
                    "DY": -OFFSET * math.sin(quarter_pi),
                    "MALIGN_METHOD": 4,
                },
            )
            err4_lab = float(np.max(np.abs(obs4 - lab4)))
            err4_tilted = float(np.max(np.abs(obs4 - tilted4)))
            print(
                f"{mode} TILT=pi/4 MALIGN_METHOD=4 DX=1mm: "
                f"obs=(x={obs4[0]:+.6e}, y={obs4[2]:+.6e}), "
                f"vs lab_frame={err4_lab:.3e}, vs manual_tilted={err4_tilted:.3e}"
            )
            if err4_lab <= MATCH_TOL and err4_tilted > DIFF_TOL and manual_claims_tilted:
                defect = True

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, double, serial and 3-rank Pelegant |

