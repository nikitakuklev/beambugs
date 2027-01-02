---
title: "OPT-65: MARK fitpoint etayp is never stored and always reads 0"
hide:
  - toc
---

# OPT-65 — MARK fitpoint etayp is never stored and always reads 0

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/twiss.cc:4857–4886](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L4857-L4886)<br>[src/twiss.cc:4900–4906](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L4900-L4906)<br>[doc/mark.tex:24–28](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/mark.tex#L24-L28)<br>[src/optimize.c:2399–2401](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/optimize.c#L2399-L2401) |

When a `MARK` element has `FITPOINT=1` under `twiss_output` (`output_at_each_step=1`), Elegant creates the documented vertical dispersion-slope alias `<name>#<occ>.etayp` alongside `etapy`, but stores `etapy` into its own RPN slot twice and leaves the `etayp` slot unwritten. Consequently, `<name>#<occ>.etayp` always evaluates to 0 during optimization in serial Elegant and Pelegant. In a drift–quadrupole line with initial vertical dispersion ηᵧ = 0.2000 m and slope ηᵧ′ = 0.07000, entrance and exit fitpoints report `etayp` = 0 against analytic values 0.07000 and 0.1691. `<name>#<occ>.etapy`, the horizontal pair `<name>#<occ>.etapx` and `<name>#<occ>.etaxp`, and end-of-beamline `etayp` match the analytic transfer matrix.

Run `python OPT-65.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-65.py"

    [Download OPT-65.py](OPT-65.py)

    ```python
    """OPT-65: MARK fitpoint etayp is never stored and always reads 0

    When a `MARK` element has `FITPOINT=1` under `twiss_output` (`output_at_each_step=1`), Elegant creates the documented vertical dispersion-slope alias `<name>#<occ>.etayp` alongside `etapy`, but stores `etapy` into its own RPN slot twice and leaves the `etayp` slot unwritten. Consequently, `<name>#<occ>.etayp` always evaluates to 0 during optimization in serial Elegant and Pelegant. In a drift–quadrupole line with initial vertical dispersion ηᵧ = 0.2000 m and slope ηᵧ′ = 0.07000, entrance and exit fitpoints report `etayp` = 0 against analytic values 0.07000 and 0.1691. `<name>#<occ>.etapy`, the horizontal pair `<name>#<occ>.etapx` and `<name>#<occ>.etaxp`, and end-of-beamline `etayp` match the analytic transfer matrix.

    The script builds an open drift–quadrupole beamline bracketed by two `MARK` elements with `FITPOINT=1`, propagates nonzero initial horizontal and vertical dispersion analytically through the thick-quadrupole transfer matrix, and evaluates all fitpoint dispersion-slope aliases inside `optimization_setup`. It compares `<name>#1.etayp` against `<name>#1.etapy`, the horizontal pair `<name>#1.etapx` and `<name>#1.etaxp`, end-of-beamline `etayp`, and the `twiss_output` file column in serial Elegant and, with `--mpi`, three-rank Pelegant.
    """

    from __future__ import annotations

    import math
    import re

    import numpy as np
    from _elegant import modes, run, verdict

    L_DRIFT = 1.5
    L_QUAD = 0.5
    K1_QUAD = 0.6
    ETA_X0 = 0.1
    ETAP_X0 = 0.03
    ETA_Y0 = 0.2
    ETAP_Y0 = 0.07

    LATTICE = f"""\
    M1: MARK, FITPOINT=1
    D1: DRIF, L={L_DRIFT}
    Q1: QUAD, L={L_QUAD}, K1={K1_QUAD}
    M2: MARK, FITPOINT=1
    S0: SEXT, L=0.0, K2=0.0
    BL: LINE=(M1, D1, Q1, M2, S0)
    """

    TERMS = (
        "M1#1.etapy",
        "M1#1.etayp",
        "M1#1.etapx",
        "M1#1.etaxp",
        "M2#1.etapy",
        "M2#1.etayp",
        "M2#1.etapx",
        "M2#1.etaxp",
        "etapy",
        "etayp",
    )


    def analytic_slopes() -> dict[str, float]:
        """Exact thick-quadrupole dispersion slopes after D1 (drift) and Q1 (focusing x, defocusing y)."""
        k = math.sqrt(K1_QUAD)
        eta_x1 = ETA_X0 + L_DRIFT * ETAP_X0
        eta_y1 = ETA_Y0 + L_DRIFT * ETAP_Y0
        etap_x2 = -k * math.sin(k * L_QUAD) * eta_x1 + math.cos(k * L_QUAD) * ETAP_X0
        etap_y2 = k * math.sinh(k * L_QUAD) * eta_y1 + math.cosh(k * L_QUAD) * ETAP_Y0
        return {
            "M1_x": ETAP_X0,
            "M1_y": ETAP_Y0,
            "M2_x": etap_x2,
            "M2_y": etap_y2,
        }


    def make_deck(twiss_file: str | None) -> str:
        fn = f'filename="{twiss_file}", ' if twiss_file else ""
        term_lines = "\n".join(f'&optimization_term term="{t}" &end' for t in TERMS)
        return (
            "&run_setup lattice=line.lte, use_beamline=BL, p_central=2000, default_order=1, "
            "random_number_seed=12345 &end\n"
            "&run_control n_steps=1 &end\n"
            f"&twiss_output {fn}matched=0, beta_x=5.0, alpha_x=0.0, "
            f"eta_x={ETA_X0}, etap_x={ETAP_X0}, beta_y=4.0, alpha_y=0.0, "
            f"eta_y={ETA_Y0}, etap_y={ETAP_Y0}, output_at_each_step=1 &end\n"
            '&optimization_setup mode="minimize", method="simplex", n_evaluations=1, '
            "n_passes=1, n_restarts=0, verbose=1 &end\n"
            f"{term_lines}\n"
            "&optimization_variable name=S0, item=K2, lower_limit=-1.0, upper_limit=1.0, "
            "step_size=1e-3 &end\n"
            "&bunched_beam n_particles_per_bunch=6 &end\n"
            "&optimize &end\n"
        )


    def parse_terms(log: str) -> dict[str, float]:
        match = re.search(r"Terms of equation:\s*\n((?:1\*\([^\n]*\n)+)", log)
        if match is None:
            raise RuntimeError(f"Missing optimization term printout in log:\n{log[-2000:]}")
        out: dict[str, float] = {}
        for item in re.finditer(r"1\*\(\s*([^\s)]+)\):\s*([+-]?[0-9.eE+-]+)", match.group(1)):
            out[item.group(1)] = float(item.group(2))
        return out


    def main() -> None:
        exp = analytic_slopes()
        defect = False

        # Baseline twiss_output check (serial): confirms twiss.sdds column etayp holds exact analytic values.
        base_ele = (
            "&run_setup lattice=line.lte, use_beamline=BL, p_central=2000, default_order=1 &end\n"
            "&run_control n_steps=1 &end\n"
            f'&twiss_output filename="twiss.sdds", matched=0, beta_x=5.0, alpha_x=0.0, '
            f"eta_x={ETA_X0}, etap_x={ETAP_X0}, beta_y=4.0, alpha_y=0.0, "
            f"eta_y={ETA_Y0}, etap_y={ETAP_Y0} &end\n"
        )
        tw = run({"line.lte": LATTICE, "run.ele": base_ele}, mode="serial", outputs=("twiss.sdds",))["twiss.sdds"]
        names = np.asarray(tw[0, "ElementName"])
        etayp_col = np.asarray(tw[0, "etayp"], dtype=float)
        (i1,) = np.flatnonzero(names == "M1")
        (i2,) = np.flatnonzero(names == "M2")
        np.testing.assert_allclose(
            [etayp_col[i1], etayp_col[i2]],
            [exp["M1_y"], exp["M2_y"]],
            rtol=1e-12,
            atol=1e-14,
        )
        print(
            f"twiss.sdds column control: M1.etayp={etayp_col[i1]:.6g} (analytic {exp['M1_y']:.6g}), "
            f"M2.etayp={etayp_col[i2]:.6g} (analytic {exp['M2_y']:.6g})"
        )

        for mode in modes():
            for label, twiss_file in (("with_file", "twiss.sdds"), ("no_file", None)):
                res = run(
                    {"line.lte": LATTICE, "run.ele": make_deck(twiss_file)},
                    mode=mode,
                    outputs=(),
                )
                terms = parse_terms(res["log"])

                # Controls: fitpoint etapy, etapx, etaxp, and end-of-beamline etapy/etayp match analytic values.
                controls = (
                    ("M1#1.etapy", exp["M1_y"]),
                    ("M1#1.etapx", exp["M1_x"]),
                    ("M1#1.etaxp", exp["M1_x"]),
                    ("M2#1.etapy", exp["M2_y"]),
                    ("M2#1.etapx", exp["M2_x"]),
                    ("M2#1.etaxp", exp["M2_x"]),
                    ("etapy", exp["M2_y"]),
                    ("etayp", exp["M2_y"]),
                )
                for sym, val in controls:
                    np.testing.assert_allclose(terms[sym], val, rtol=1e-12, atol=1e-14)
                print(
                    f"{mode} {label:9s} controls: "
                    f"M1#1.etapy={terms['M1#1.etapy']:.6g}, M2#1.etapy={terms['M2#1.etapy']:.6g}, "
                    f"M2#1.etaxp={terms['M2#1.etaxp']:.6g}, end etayp={terms['etayp']:.6g} "
                    f"(analytic M1_y={exp['M1_y']:.6g}, M2_y={exp['M2_y']:.6g}, M2_x={exp['M2_x']:.6g})"
                )

                # Defect: M1#1.etayp and M2#1.etayp read 0 instead of analytic vertical dispersion slope.
                for sym, val in (("M1#1.etayp", exp["M1_y"]), ("M2#1.etayp", exp["M2_y"])):
                    obs = terms[sym]
                    print(
                        f"{mode} {label:9s} {sym}: "
                        f"observed={obs:.6g}, expected={val:.6g} (analytic drift-quadrupole transfer matrix)"
                    )
                    defect |= obs == 0.0 and abs(val) > 1e-3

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

