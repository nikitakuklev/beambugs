---
title: "IO-22: divide_elements, ignore_elements and transmute_elements clear leaves a negative specification count, silently dropping new specifications or crashing"
hide:
  - toc
---

# IO-22 — divide_elements, ignore_elements and transmute_elements clear leaves a negative specification count, silently dropping new specifications or crashing

| | |
|---|---|
| Code | [Elegant](../index.md) · Lattices, particles and I/O |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/divideElements.c:64–83](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/divideElements.c#L64-L83)<br>[src/divideElements.c:121–125](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/divideElements.c#L121-L125)<br>[src/ignoreElements.c:51–62](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ignoreElements.c#L51-L62)<br>[src/ignoreElements.c:90–94](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ignoreElements.c#L90-L94)<br>[src/transmuteElements.c:44–55](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/transmuteElements.c#L44-L55)<br>[src/transmuteElements.c:84–88](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/transmuteElements.c#L84-L88)<br>[src/divideElements.c:27–62](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/divideElements.c#L27-L62)<br>[src/ignoreElements.c:32–49](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ignoreElements.c#L32-L49)<br>[src/transmuteElements.c:24–42](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/transmuteElements.c#L24-L42)<br>[src/get_beamline.c:2412–2426](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L2412-L2426)<br>[doc/elegant.tex:3237–3258](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L3237-L3258)<br>[doc/elegant.tex:4472–4486](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L4472-L4486)<br>[doc/elegant.tex:8148–8162](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8148-L8162)<br>[src/divideElements.nl:11](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/divideElements.nl#L11)<br>[src/ignoreElements.nl:9](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ignoreElements.nl#L9)<br>[src/transmuteElements.nl:9](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/transmuteElements.nl#L9) |

Clearing prior specifications in `divide_elements` (`clear = 1`), `ignore_elements` (`clear_all = 1`), or `transmute_elements` (`clear_all = 1`) decrements the specification count to −1 instead of 0. The next specification writes one slot before the allocated array and raises the count to 0: on a fresh run Elegant exits with status 0 and no warning while dropping the new specification, and Valgrind reports an 8-byte invalid write. Following a prior specification, the same heap corruption aborts with a memory error. In a 2.300 m quadrupole doublet, a fresh clear with `ignore_elements` or `transmute_elements` leaves the horizontal focusing term R₂₁ at −0.2759 m⁻¹ instead of +0.6243 m⁻¹; runs without clear match the thick-lens matrix.

Run `python IO-22.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: IO-22.py"

    [Download IO-22.py](IO-22.py)

    ```python
    """IO-22: divide_elements, ignore_elements and transmute_elements clear leaves a negative specification count, silently dropping new specifications or crashing

    Clearing prior specifications in `divide_elements` (`clear = 1`), `ignore_elements` (`clear_all = 1`), or `transmute_elements` (`clear_all = 1`) decrements the specification count to −1 instead of 0. The next specification writes one slot before the allocated array and raises the count to 0: on a fresh run Elegant exits with status 0 and no warning while dropping the new specification, and Valgrind reports an 8-byte invalid write. Following a prior specification, the same heap corruption aborts with a memory error. In a 2.300 m quadrupole doublet, a fresh clear with `ignore_elements` or `transmute_elements` leaves the horizontal focusing term R₂₁ at −0.2759 m⁻¹ instead of +0.6243 m⁻¹; runs without clear match the thick-lens matrix.

    Setup: `valgrind` on `PATH`; the script runs serial Elegant natively and under Memcheck.

    The script runs a five-element quadrupole doublet (D1, Q1, D1, Q2, D1) with divide_elements, ignore_elements, and transmute_elements in serial Elegant natively and under Valgrind Memcheck. For each command it compares a fresh clear-with-selector run and a prior-specification-then-clear run against the exact thick-lens 2×2 transfer matrix and Twiss element table. Runs without clear are the controls.
    """

    from __future__ import annotations

    import math
    import os
    import re
    import shutil
    import subprocess
    import sys
    import tempfile
    from pathlib import Path

    import numpy as np
    import pysdds
    from _elegant import TIMEOUT, verdict

    L_DRIFT = 0.5
    L_QUAD = 0.4
    K1_Q1 = 1.5
    K1_Q2 = -1.5
    LATTICE = (
        f"D1: DRIF, L={L_DRIFT}\n"
        f"Q1: QUAD, L={L_QUAD}, K1={K1_Q1}\n"
        f"Q2: QUAD, L={L_QUAD}, K1={K1_Q2}\n"
        "BL: LINE=(D1, Q1, D1, Q2, D1)\n"
    )
    INVALID_MEM = re.compile(r"Invalid (?:write|read) of size \d+\n((?:==\d+==\s+(?:at|by) .*\n)+)")


    def drift_mat(length: float) -> np.ndarray:
        return np.array([[1.0, length], [0.0, 1.0]])


    def quad_mat(length: float, k1: float) -> np.ndarray:
        if k1 > 0:
            w = math.sqrt(k1)
            return np.array([[math.cos(w * length), math.sin(w * length) / w],
                             [-w * math.sin(w * length), math.cos(w * length)]])
        w = math.sqrt(-k1)
        return np.array([[math.cosh(w * length), math.sinh(w * length) / w],
                         [w * math.sinh(w * length), math.cosh(w * length)]])


    def line_r12_r21(q1_mode: str) -> tuple[float, float]:
        d = drift_mat(L_DRIFT)
        q2 = quad_mat(L_QUAD, K1_Q2)
        if q1_mode == "quad":
            m = d @ q2 @ d @ quad_mat(L_QUAD, K1_Q1) @ d
        elif q1_mode == "ignore":
            m = d @ q2 @ d @ d
        elif q1_mode == "drift":
            m = d @ q2 @ d @ drift_mat(L_QUAD) @ d
        else:
            raise ValueError(q1_mode)
        return float(m[0, 1]), float(m[1, 0])


    def run_case(commands: str, *, use_valgrind: bool = False) -> dict:
        if "RPN_DEFNS" not in os.environ:
            sys.exit("Set RPN_DEFNS to the defns.rpn file of SDDS (see the elegant installation).")
        if shutil.which("elegant") is None:
            sys.exit("elegant must be on PATH.")
        if use_valgrind and shutil.which("valgrind") is None:
            sys.exit("valgrind must be on PATH.")

        deck = (
            "&global_settings echo_namelists=0 &end\n"
            f"{commands}\n"
            "&run_setup lattice=line.lte, use_beamline=BL, p_central=1000, default_order=1 &end\n"
            "&twiss_output filename=twi.sdds, matched=0, beta_x=1, beta_y=1, output_at_each_step=0 &end\n"
            "&matrix_output SDDS_output=mat.sdds, output_at_each_step=0 &end\n"
            "&run_control n_steps=1 &end\n"
        )
        argv = (
            ["valgrind", "-q", "--error-limit=no", "elegant", "run.ele"]
            if use_valgrind
            else ["elegant", "run.ele"]
        )
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        with tempfile.TemporaryDirectory(prefix="elegant-io22-") as tmp:
            work = Path(tmp)
            (work / "line.lte").write_text(LATTICE)
            (work / "run.ele").write_text(deck)
            done = subprocess.run(
                argv, cwd=work, env=env, capture_output=True, text=True, timeout=TIMEOUT, check=False
            )
            log = done.stdout + done.stderr
            invalid_frames = [
                block.splitlines()[0].split(": ", 1)[1].strip()
                for block in INVALID_MEM.findall(log)
            ]
            result: dict = {
                "status": done.returncode,
                "log": log,
                "invalid_frames": invalid_frames,
                "q1_types": None,
                "q2_types": None,
                "r12": None,
                "r21": None,
            }
            twi_path = work / "twi.sdds"
            mat_path = work / "mat.sdds"
            if done.returncode == 0 and twi_path.is_file() and mat_path.is_file():
                twi = pysdds.read(twi_path)
                names = [str(x) for x in twi[0, "ElementName"]]
                types = [str(x) for x in twi[0, "ElementType"]]
                result["q1_types"] = [t for n, t in zip(names, types, strict=True) if n == "Q1"]
                result["q2_types"] = [t for n, t in zip(names, types, strict=True) if n == "Q2"]
                mat = pysdds.read(mat_path)
                result["r12"] = float(mat[0, "R12"][-1])
                result["r21"] = float(mat[0, "R21"][-1])
        return result


    def failure_summary(status: int, log: str) -> str:
        for line in reversed(log.splitlines()):
            text = line.strip()
            if text and not text.startswith("=="):
                return f"exit {status} ({text})"
        return f"exit {status}"


    def main() -> None:
        base_r12, base_r21 = line_r12_r21("quad")
        ign_r12, ign_r21 = line_r12_r21("ignore")
        tr_r12, tr_r21 = line_r12_r21("drift")

        # (label, commands, expected Q1 types, expected Q2 types, expected R12, expected R21, valgrind?, control?)
        cases = (
            (
                "divide_elements control",
                "&divide_elements name=Q1, divisions=4 &end",
                ["QUAD"] * 4,
                ["QUAD"],
                base_r12,
                base_r21,
                True,
                True,
            ),
            (
                "divide_elements fresh clear=1",
                "&divide_elements clear=1, name=Q1, divisions=4 &end",
                ["QUAD"] * 4,
                ["QUAD"],
                base_r12,
                base_r21,
                True,
                False,
            ),
            (
                "divide_elements prior Q2 then clear=1 Q1",
                (
                    "&divide_elements name=Q2, divisions=2 &end\n"
                    "&divide_elements clear=1, name=Q1, divisions=4 &end"
                ),
                ["QUAD"] * 4,
                ["QUAD"],
                base_r12,
                base_r21,
                False,
                False,
            ),
            (
                "ignore_elements control",
                "&ignore_elements name=Q1, completely=1 &end",
                [],
                ["QUAD"],
                ign_r12,
                ign_r21,
                True,
                True,
            ),
            (
                "ignore_elements fresh clear_all=1",
                "&ignore_elements clear_all=1, name=Q1, completely=1 &end",
                [],
                ["QUAD"],
                ign_r12,
                ign_r21,
                True,
                False,
            ),
            (
                "ignore_elements prior Q2 then clear_all=1 Q1",
                (
                    "&ignore_elements name=Q2, completely=1 &end\n"
                    "&ignore_elements clear_all=1, name=Q1, completely=1 &end"
                ),
                [],
                ["QUAD"],
                ign_r12,
                ign_r21,
                False,
                False,
            ),
            (
                "transmute_elements control",
                "&transmute_elements name=Q1, new_type=DRIF &end",
                ["DRIF"],
                ["QUAD"],
                tr_r12,
                tr_r21,
                True,
                True,
            ),
            (
                "transmute_elements fresh clear_all=1",
                "&transmute_elements clear_all=1, name=Q1, new_type=DRIF &end",
                ["DRIF"],
                ["QUAD"],
                tr_r12,
                tr_r21,
                True,
                False,
            ),
            (
                "transmute_elements prior Q2 then clear_all=1 Q1",
                (
                    "&transmute_elements name=Q2, new_type=DRIF &end\n"
                    "&transmute_elements clear_all=1, name=Q1, new_type=DRIF &end"
                ),
                ["DRIF"],
                ["QUAD"],
                tr_r12,
                tr_r21,
                False,
                False,
            ),
        )

        defect = False
        for label, cmds, exp_q1, exp_q2, exp_r12, exp_r21, check_vg, control in cases:
            nat = run_case(cmds, use_valgrind=False)
            nat_ok = (
                nat["status"] == 0
                and nat["q1_types"] == exp_q1
                and nat["q2_types"] == exp_q2
                and nat["r12"] is not None
                and math.isclose(nat["r12"], exp_r12, rel_tol=1e-12, abs_tol=1e-14)
                and math.isclose(nat["r21"], exp_r21, rel_tol=1e-12, abs_tol=1e-14)
            )
            if nat["status"] != 0:
                nat_desc = failure_summary(nat["status"], nat["log"])
            else:
                nat_desc = (
                    f"exit 0, Q1={nat['q1_types']}, Q2={nat['q2_types']}, "
                    f"R12={nat['r12']:.8g}, R21={nat['r21']:.8g}"
                )

            vg_ok = True
            vg_desc = ""
            if check_vg:
                vg = run_case(cmds, use_valgrind=True)
                vg_ok = vg["status"] == 0 and len(vg["invalid_frames"]) == 0
                first_frame = vg["invalid_frames"][0] if vg["invalid_frames"] else "none"
                vg_desc = f"; Memcheck invalid={len(vg['invalid_frames'])} ({first_frame})"

            print(
                f"{label}: observed=({nat_desc}{vg_desc}) "
                f"expected=(exit 0, Q1={exp_q1}, Q2={exp_q2}, R12={exp_r12:.8g}, R21={exp_r21:.8g}"
                f"{', Memcheck invalid=0' if check_vg else ''}) (thick-lens 2x2 matrix)"
            )
            ok = nat_ok and vg_ok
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
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and Valgrind (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial, Valgrind, and 3-rank Pelegant (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and Valgrind (SDDS 49c8c828c60e) |

