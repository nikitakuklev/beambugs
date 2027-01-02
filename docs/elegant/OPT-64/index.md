---
title: "OPT-64: Optimizer radiation-integral symbols I3pos, I3neg, tauP, Peq and PstLimit are never created in RPN memory"
hide:
  - toc
---

# OPT-64 — Optimizer radiation-integral symbols I3pos, I3neg, tauP, Peq and PstLimit are never created in RPN memory

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/optimize.c:1961–2002](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/optimize.c#L1961-L2002)<br>[src/optimize.c:2500–2504](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/optimize.c#L2500-L2504)<br>[src/optimize.c:2525–2529](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/optimize.c#L2525-L2529)<br>[src/optimize.c:2534–2537](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/optimize.c#L2534-L2537)<br>[rpns/code/memory.c:94–102](https://github.com/rtsoliday/SDDS/blob/49c8c828c60ed4ca5ff80848a8c944c052b7619f/rpns/code/memory.c#L94-L102)<br>[src/twiss.cc:1746–1757](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L1746-L1757)<br>[SDDSlib/SDDS_output.c:1635–1638](https://github.com/rtsoliday/SDDS/blob/49c8c828c60ed4ca5ff80848a8c944c052b7619f/SDDSlib/SDDS_output.c#L1635-L1638)<br>[src/optimize.c:2757](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/optimize.c#L2757)<br>[doc/elegant.tex:8396–8419](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8396-L8419)<br>[doc/elegant.tex:6467–6471](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L6467-L6471) |

In `optimization_setup`, the RPN memory loop for `twiss_output` radiation integrals creates only 14 of 19 entries, leaving `I3pos`, `I3neg`, `tauP`, `Peq` and `PstLimit` at index −1 so `rpn_store` discards them. With `twiss_output` `filename` set, SDDS parameter setup creates zero-valued RPN memories, making all five read 0 in serial runs and multi-particle Pelegant; without `filename`, or in one-particle Pelegant, optimization aborts with `unknown token`. In an eight-cell planar ring at reference momentum p₀ = 6000 mₑc with positive and negative bends, all five read 0 against analytic `I3pos` = 1.388 m⁻², `I3neg` = 0.1280 m⁻², `tauP` = 9.127 s, `Peq` = 0.7678 and `PstLimit` = 0.9238. Symbols `ex0` through `I5` work in all modes.

Run `python OPT-64.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-64.py"

    [Download OPT-64.py](OPT-64.py)

    ```python
    """OPT-64: Optimizer radiation-integral symbols I3pos, I3neg, tauP, Peq and PstLimit are never created in RPN memory

    In `optimization_setup`, the RPN memory loop for `twiss_output` radiation integrals creates only 14 of 19 entries, leaving `I3pos`, `I3neg`, `tauP`, `Peq` and `PstLimit` at index −1 so `rpn_store` discards them. With `twiss_output` `filename` set, SDDS parameter setup creates zero-valued RPN memories, making all five read 0 in serial runs and multi-particle Pelegant; without `filename`, or in one-particle Pelegant, optimization aborts with `unknown token`. In an eight-cell planar ring at reference momentum p₀ = 6000 mₑc with positive and negative bends, all five read 0 against analytic `I3pos` = 1.388 m⁻², `I3neg` = 0.1280 m⁻², `tauP` = 9.127 s, `Peq` = 0.7678 and `PstLimit` = 0.9238. Symbols `ex0` through `I5` work in all modes.

    The script builds an eight-cell planar FODO ring containing both positive and negative sector bends so every polarization symbol is strictly nonzero, and verifies `twiss_output` SDDS parameters against analytic radiation-integral and Sokolov–Ternov formulas. It evaluates all five polarization symbols plus control symbols `I3` and `taux` inside `optimization_setup` with and without a `twiss_output` filename and with six-particle and one-particle beams in serial Elegant and, with `--mpi`, three-rank Pelegant.
    """

    from __future__ import annotations

    import math
    import re

    import numpy as np
    from _elegant import RunFailure, modes, run, verdict

    P0 = 6000.0
    N_CELLS = 8
    L_POS = 2.0
    L_NEG = 0.25
    THETA_POS = math.pi / 4.0 + 0.1
    THETA_NEG = -0.1
    CELL_LENGTH = 0.25 + 0.5 + L_POS + 0.5 + 0.25 + 0.5 + L_NEG + 0.5

    # CODATA 2022 electron constants for independent analytic Sokolov-Ternov tau_p.
    R_E = 2.8179403205e-15
    HBAR = 1.054571817e-34
    M_E = 9.1093837139e-31

    POL_SYMS = ("I3pos", "I3neg", "tauP", "Peq", "PstLimit")
    CTRL_SYMS = ("I3", "taux")

    LATTICE = f"""\
    BP: SBEN, L={L_POS}, ANGLE={THETA_POS:.16f}
    BN: SBEN, L={L_NEG}, ANGLE={THETA_NEG:.16f}
    QF: QUAD, L=0.25, K1=1.2
    QD: QUAD, L=0.25, K1=-1.1
    S0: SEXT, L=0.0, K2=0.0
    D1: DRIF, L=0.5
    D2: DRIF, L=0.5
    D3: DRIF, L=0.5
    CELL: LINE=(QF, D1, BP, D2, QD, D3, BN, D1)
    RING: LINE=(S0, {N_CELLS}*CELL)
    """


    def analytic_polarization() -> dict[str, float]:
        """Analytic I3, I3pos, I3neg, PstLimit, Peq and tauP for the eight-cell ring."""
        gamma = math.hypot(P0, 1.0)
        circumference = N_CELLS * CELL_LENGTH
        i3pos = N_CELLS * abs(THETA_POS) ** 3 / L_POS**2
        i3neg = N_CELLS * abs(THETA_NEG) ** 3 / L_NEG**2
        i3 = i3pos + i3neg
        pst_limit = 8.0 / (5.0 * math.sqrt(3.0))
        peq = pst_limit * (i3pos - i3neg) / i3
        inv_tau_p = (5.0 * math.sqrt(3.0) / 8.0) * R_E * HBAR * gamma**5 * i3 / (M_E * circumference)
        return {
            "I3": i3,
            "I3pos": i3pos,
            "I3neg": i3neg,
            "tauP": 1.0 / inv_tau_p,
            "Peq": peq,
            "PstLimit": pst_limit,
        }


    def opt_deck(twiss_file: str | None, terms: tuple[str, ...], n_particles: int) -> str:
        fn = f'filename="{twiss_file}", ' if twiss_file else ""
        term_lines = "\n".join(f'&optimization_term term="{sym}" &end' for sym in terms)
        # Vary a zero-length sextupole so linear Twiss and radiation integrals stay exact across steps.
        return (
            f"&run_setup lattice=line.lte, use_beamline=RING, p_central={P0}, default_order=1, "
            "random_number_seed=12345 &end\n"
            "&run_control n_steps=1 &end\n"
            f"&twiss_output {fn}matched=1, radiation_integrals=1, output_at_each_step=1 &end\n"
            '&optimization_setup mode="minimize", method="simplex", n_evaluations=1, '
            "n_passes=1, n_restarts=0, verbose=1 &end\n"
            f"{term_lines}\n"
            "&optimization_variable name=S0, item=K2, lower_limit=-1.0, upper_limit=1.0, "
            "step_size=1e-3 &end\n"
            f"&bunched_beam n_particles_per_bunch={n_particles} &end\n"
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


    def twiss_params(sdds) -> dict[str, float]:
        return {
            p.name: float(p.data[0])
            for p in sdds.parameters
            if isinstance(p.data[0], (int, float, np.number))
        }


    def main() -> None:
        expected = analytic_polarization()
        defect = False

        # Baseline twiss_output check (serial): confirms SDDS output itself holds exact analytic values.
        base_ele = (
            f"&run_setup lattice=line.lte, use_beamline=RING, p_central={P0}, default_order=1 &end\n"
            "&run_control n_steps=1 &end\n"
            '&twiss_output filename="twiss.sdds", matched=1, radiation_integrals=1 &end\n'
        )
        tw_base = twiss_params(run({"line.lte": LATTICE, "run.ele": base_ele}, mode="serial", outputs=("twiss.sdds",))["twiss.sdds"])
        for name in ("I3", "I3pos", "I3neg", "Peq", "PstLimit"):
            np.testing.assert_allclose(tw_base[name], expected[name], rtol=1e-12, atol=1e-15)
        # Elegant's constants.h uses older CODATA m_e/r_e (~3.6e-7 relative difference in tauP).
        np.testing.assert_allclose(tw_base["tauP"], expected["tauP"], rtol=1e-5, atol=0.0)
        taux_ref = tw_base["taux"]
        print(
            "twiss.sdds analytic control: "
            f"I3pos={tw_base['I3pos']:.4g} (analytic {expected['I3pos']:.4g}), "
            f"I3neg={tw_base['I3neg']:.4g} (analytic {expected['I3neg']:.4g}), "
            f"tauP={tw_base['tauP']:.4g} s (analytic {expected['tauP']:.4g} s), "
            f"Peq={tw_base['Peq']:.4g} (analytic {expected['Peq']:.4g}), "
            f"PstLimit={tw_base['PstLimit']:.4g} (analytic {expected['PstLimit']:.4g})"
        )

        for mode in modes():
            # Case 1: twiss_output filename set, 6-particle beam -> silent 0 for all five, controls exact.
            res = run(
                {"line.lte": LATTICE, "run.ele": opt_deck("twiss.sdds", POL_SYMS + CTRL_SYMS, 6)},
                mode=mode,
                outputs=("twiss.sdds",),
            )
            terms = parse_terms(res["log"])
            np.testing.assert_allclose(terms["I3"], expected["I3"], rtol=1e-12, atol=1e-15)
            np.testing.assert_allclose(terms["taux"], taux_ref, rtol=1e-12, atol=1e-15)
            print(
                f"{mode} with_file 6-particle control: "
                f"I3={terms['I3']:.6g} (expected {expected['I3']:.6g}), "
                f"taux={terms['taux']:.6g} s (expected {taux_ref:.6g} s)"
            )
            all_zero = True
            for sym in POL_SYMS:
                obs = terms[sym]
                exp = expected[sym]
                print(
                    f"{mode} with_file 6-particle {sym:8s}: "
                    f"observed={obs:.6g}, expected={exp:.6g} (analytic Sokolov-Ternov / I3)"
                )
                all_zero &= obs == 0.0
            defect |= all_zero

            # Case 2: twiss_output filename omitted, 6-particle beam -> aborts with unknown token.
            try:
                run(
                    {"line.lte": LATTICE, "run.ele": opt_deck(None, POL_SYMS, 6)},
                    mode=mode,
                    outputs=(),
                )
            except RunFailure as exc:
                missing = [s for s in POL_SYMS if f"unknown token: {s}" in exc.log]
                has_rpn_err = "RPN expression errors prevent optimization" in exc.log
                print(
                    f"{mode} no_file 6-particle polarization terms: "
                    f"observed=exit {exc.status} unknown_tokens={missing} rpn_abort={has_rpn_err}, "
                    "expected=exit 0 with analytic polarization values"
                )
                defect |= len(missing) == len(POL_SYMS) and has_rpn_err
            else:
                print(f"{mode} no_file 6-particle polarization terms: observed=exit 0 (unexpected)")

            # Case 3 (control): twiss_output filename omitted, earlier symbols I3 and taux still work.
            res_ctrl = run(
                {"line.lte": LATTICE, "run.ele": opt_deck(None, CTRL_SYMS, 6)},
                mode=mode,
                outputs=(),
            )
            ctrl_terms = parse_terms(res_ctrl["log"])
            np.testing.assert_allclose(ctrl_terms["I3"], expected["I3"], rtol=1e-12, atol=1e-15)
            np.testing.assert_allclose(ctrl_terms["taux"], taux_ref, rtol=1e-12, atol=1e-15)
            print(
                f"{mode} no_file 6-particle control (I3, taux): "
                f"observed=({ctrl_terms['I3']:.6g}, {ctrl_terms['taux']:.6g}), "
                f"expected=({expected['I3']:.6g}, {taux_ref:.6g})"
            )

            # Case 4: 1-particle beam with twiss_output filename set (serial silent 0; Pelegant aborts on worker).
            try:
                res_1p = run(
                    {"line.lte": LATTICE, "run.ele": opt_deck("twiss.sdds", POL_SYMS + CTRL_SYMS, 1)},
                    mode=mode,
                    outputs=("twiss.sdds",),
                )
            except RunFailure as exc:
                has_unk = any(f"unknown token: {s}" in exc.log for s in POL_SYMS)
                print(
                    f"{mode} with_file 1-particle polarization terms: "
                    f"observed=exit {exc.status} worker_unknown_token={has_unk}, "
                    "expected=exit 0 with analytic polarization values"
                )
                if mode == "mpi":
                    defect |= has_unk
                else:
                    raise RuntimeError(f"Unexpected serial failure for 1-particle with_file: {exc}") from exc
            else:
                t1 = parse_terms(res_1p["log"])
                obs_vals = [t1[s] for s in POL_SYMS]
                print(
                    f"{mode} with_file 1-particle polarization terms: "
                    f"observed={obs_vals}, expected={[round(expected[s], 4) for s in POL_SYMS]} (analytic)"
                )
                if mode == "serial":
                    defect |= all(v == 0.0 for v in obs_vals)
                else:
                    raise RuntimeError("Expected 1-particle Pelegant worker rank to abort on unknown token")

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source reading of src/optimize.c |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 2-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 2-to-4-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

