---
title: "OPT-68: twiss_analysis etayp statistics return the horizontal dispersion slope"
hide:
  - toc
---

# OPT-68 — twiss_analysis etayp statistics return the horizontal dispersion slope

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [quantity name and offset tables, src/twiss.cc:92–102](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L92-L102)<br>[`TWISS` definition, src/track.h:381–383](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track.h#L381-L383)<br>[RPN memory creation, src/twiss.cc:4989–4995](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L4989-L4995)<br>[offset lookup, src/twiss.cc:5046](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L5046)<br>[statistic store, src/twiss.cc:5075–5080](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L5075-L5080)<br>[`twiss_analysis` `tag`, doc/elegant.tex:8308–8313](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8308-L8313) |

In `twiss_analysis`, the offset table maps the documented vertical dispersion-slope quantity `etayp` (`<tag>.{ave,min,max}.etayp`) to `offsetof(TWISS, etapx)` instead of `etapy`, and no `etapy` alias exists. Every `etayp` statistic therefore silently returns the horizontal dispersion slope ηₓ′ instead of the vertical slope ηᵧ′ in serial Elegant and Pelegant, while the other seven `twiss_analysis` quantities and the `twiss_output` file `etayp` column remain accurate. In a drift–quadrupole line with initial dispersion (ηₓ, ηₓ′) = (0.1000 m, 0.03000) and (ηᵧ, ηᵧ′) = (0.2000 m, 0.07000), marker statistics report `etayp` (ave, min, max) = (0.01973, −0.01025, 0.03943) against analytic vertical values (0.05713, −0.05697, 0.1584). Optimizing a quadrupole to zero exit `etayp` instead zeroes ηₓ′ and leaves ηᵧ′ = 0.1116.

Run `python OPT-68.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-68.py"

    [Download OPT-68.py](OPT-68.py)

    ```python
    """OPT-68: twiss_analysis etayp statistics return the horizontal dispersion slope

    In `twiss_analysis`, the offset table maps the documented vertical dispersion-slope quantity `etayp` (`<tag>.{ave,min,max}.etayp`) to `offsetof(TWISS, etapx)` instead of `etapy`, and no `etapy` alias exists. Every `etayp` statistic therefore silently returns the horizontal dispersion slope ηₓ′ instead of the vertical slope ηᵧ′ in serial Elegant and Pelegant, while the other seven `twiss_analysis` quantities and the `twiss_output` file `etayp` column remain accurate. In a drift–quadrupole line with initial dispersion (ηₓ, ηₓ′) = (0.1000 m, 0.03000) and (ηᵧ, ηᵧ′) = (0.2000 m, 0.07000), marker statistics report `etayp` (ave, min, max) = (0.01973, −0.01025, 0.03943) against analytic vertical values (0.05713, −0.05697, 0.1584). Optimizing a quadrupole to zero exit `etayp` instead zeroes ηₓ′ and leaves ηᵧ′ = 0.1116.

    The script builds an open drift–quadrupole beamline with three markers and computes all eight Twiss quantities analytically via exact thick-quadrupole transfer matrices. It evaluates all 24 `<tag>.{ave,min,max}.<qty>` symbols across `match_name`, `start_name`/`end_name`, and `s_start`/`s_end` selections, confirms `<tag>.ave.etapy` fails as an unknown token, and runs a quadrupole optimization minimizing exit `etayp` against a fitpoint `etapy` control in serial Elegant and, with `--mpi`, three-rank Pelegant.
    """

    from __future__ import annotations

    import math
    import re

    import numpy as np
    from _elegant import RunFailure, modes, run, verdict

    ELEMS = (
        ("M1", "MARK", 0.0, 0.0),
        ("D1", "DRIF", 1.0, 0.0),
        ("Q1", "QUAD", 0.5, 0.6),
        ("M2", "MARK", 0.0, 0.0),
        ("D2", "DRIF", 1.2, 0.0),
        ("Q2", "QUAD", 0.5, -0.8),
        ("M3", "MARK", 0.0, 0.0),
    )

    INIT_TWISS = {
        "betax": 5.0,
        "alphax": 0.0,
        "etax": 0.10,
        "etaxp": 0.03,
        "betay": 4.0,
        "alphay": 0.0,
        "etay": 0.20,
        "etayp": 0.07,
    }

    LATTICE = """\
    M1: MARK
    D1: DRIF, L=1.0
    Q1: QUAD, L=0.5, K1=0.6
    M2: MARK
    D2: DRIF, L=1.2
    Q2: QUAD, L=0.5, K1=-0.8
    M3: MARK, FITPOINT=1
    D3: DRIF, L=0.5
    S0: SEXT, L=0.0, K2=0.0
    BL: LINE=(M1, D1, Q1, M2, D2, Q2, M3, D3, S0)
    """

    QUANTITIES = ("betax", "betay", "etax", "etay", "alphax", "alphay", "etaxp", "etayp")
    STATS = ("ave", "min", "max")


    def quad_matrix(length: float, k1: float) -> tuple[tuple[float, float], tuple[float, float]]:
        """Exact 2x2 transfer matrix for a drift (k1=0) or thick quadrupole (k1>0 focusing, k1<0 defocusing)."""
        if length == 0.0:
            return ((1.0, 0.0), (0.0, 1.0))
        if k1 == 0.0:
            return ((1.0, length), (0.0, 1.0))
        k = math.sqrt(abs(k1))
        if k1 > 0.0:
            c, s = math.cos(k * length), math.sin(k * length)
            return ((c, s / k), (-k * s, c))
        c, s = math.cosh(k * length), math.sinh(k * length)
        return ((c, s / k), (k * s, c))


    def propagate_twiss(
        m: tuple[tuple[float, float], tuple[float, float]],
        beta: float,
        alpha: float,
        eta: float,
        etap: float,
    ) -> tuple[float, float, float, float]:
        (c, s), (cp, sp) = m
        gamma = (1.0 + alpha * alpha) / beta
        beta1 = c * c * beta - 2.0 * c * s * alpha + s * s * gamma
        alpha1 = -c * cp * beta + (c * sp + s * cp) * alpha - s * sp * gamma
        eta1 = c * eta + s * etap
        etap1 = cp * eta + sp * etap
        return beta1, alpha1, eta1, etap1


    def analytic_elements(q2_k1: float = -0.8) -> list[dict[str, float | str]]:
        """Exact exit Twiss functions at every element of BL up to M3."""
        bx, ax, ex, exp = INIT_TWISS["betax"], INIT_TWISS["alphax"], INIT_TWISS["etax"], INIT_TWISS["etaxp"]
        by, ay, ey, eyp = INIT_TWISS["betay"], INIT_TWISS["alphay"], INIT_TWISS["etay"], INIT_TWISS["etayp"]
        s_pos = 0.0
        rows: list[dict[str, float | str]] = []
        for name, _etype, length, k1 in ELEMS:
            if name == "Q2":
                k1 = q2_k1
            bx, ax, ex, exp = propagate_twiss(quad_matrix(length, k1), bx, ax, ex, exp)
            by, ay, ey, eyp = propagate_twiss(quad_matrix(length, -k1), by, ay, ey, eyp)
            s_pos += length
            rows.append(
                {
                    "name": name,
                    "s": s_pos,
                    "betax": bx,
                    "betay": by,
                    "etax": ex,
                    "etay": ey,
                    "alphax": ax,
                    "alphay": ay,
                    "etaxp": exp,
                    "etayp": eyp,
                }
            )
        return rows


    def analytic_stats(rows: list[dict[str, float | str]]) -> dict[tuple[str, str], float]:
        out: dict[tuple[str, str], float] = {}
        for qty in QUANTITIES:
            vals = [float(r[qty]) for r in rows]
            out[("ave", qty)] = float(np.mean(vals))
            out[("min", qty)] = float(np.min(vals))
            out[("max", qty)] = float(np.max(vals))
        return out


    def analytic_zero_k1(plane: str) -> tuple[float, float, float]:
        """Solve for Q2.K1 in [-2, 0] that zeroes etaxp or etayp at M3."""
        key = "etaxp" if plane == "x" else "etayp"
        lo, hi = -2.0, 0.0
        flo = float(analytic_elements(lo)[-1][key])
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            fmid = float(analytic_elements(mid)[-1][key])
            if flo * fmid <= 0.0:
                hi = mid
            else:
                lo, flo = mid, fmid
        k1 = 0.5 * (lo + hi)
        end = analytic_elements(k1)[-1]
        return k1, float(end["etaxp"]), float(end["etayp"])


    def twiss_cmd(filename: str | None = "twiss.sdds", *, each_step: int = 1) -> str:
        fn = f'filename="{filename}", ' if filename else ""
        return (
            f"&twiss_output {fn}matched=0, "
            f"beta_x={INIT_TWISS['betax']}, alpha_x={INIT_TWISS['alphax']}, "
            f"eta_x={INIT_TWISS['etax']}, etap_x={INIT_TWISS['etaxp']}, "
            f"beta_y={INIT_TWISS['betay']}, alpha_y={INIT_TWISS['alphay']}, "
            f"eta_y={INIT_TWISS['etay']}, etap_y={INIT_TWISS['etayp']}, "
            f"output_at_each_step={each_step} &end\n"
        )


    def make_eval_deck() -> str:
        tags = ("mk", "rg", "sp")
        terms = [f"{tag}.{st}.{qty}" for tag in tags for st in STATS for qty in QUANTITIES]
        term_lines = "\n".join(f'&optimization_term term="{t}" &end' for t in terms)
        return (
            "&run_setup lattice=line.lte, use_beamline=BL, p_central=2000, default_order=1, "
            "random_number_seed=12345 &end\n"
            "&run_control n_steps=1 &end\n"
            '&twiss_analysis match_name="M*", tag="mk" &end\n'
            '&twiss_analysis start_name="M1", end_name="M3", tag="rg" &end\n'
            '&twiss_analysis s_start=1.1, s_end=3.2, tag="sp" &end\n'
            f"{twiss_cmd(None, each_step=1)}"
            '&optimization_setup mode="minimize", method="simplex", n_evaluations=1, '
            "n_passes=1, n_restarts=0, verbose=1 &end\n"
            f"{term_lines}\n"
            "&optimization_variable name=S0, item=K2, lower_limit=-1.0, upper_limit=1.0, "
            "step_size=1e-3 &end\n"
            "&bunched_beam n_particles_per_bunch=6 &end\n"
            "&optimize &end\n"
            "&run_setup lattice=line.lte, use_beamline=BL, p_central=2000, default_order=1 &end\n"
            f"{twiss_cmd('twiss.sdds', each_step=0)}"
        )


    def make_alias_deck() -> str:
        return (
            "&run_setup lattice=line.lte, use_beamline=BL, p_central=2000, default_order=1, "
            "random_number_seed=12345 &end\n"
            "&run_control n_steps=1 &end\n"
            '&twiss_analysis match_name="M*", tag="mk" &end\n'
            f"{twiss_cmd(None, each_step=1)}"
            '&optimization_setup mode="minimize", method="simplex", n_evaluations=1, '
            "n_passes=1, n_restarts=0, verbose=1 &end\n"
            '&optimization_term term="mk.ave.etapy" &end\n'
            "&optimization_variable name=S0, item=K2, lower_limit=-1.0, upper_limit=1.0, "
            "step_size=1e-3 &end\n"
            "&bunched_beam n_particles_per_bunch=6 &end\n"
            "&optimize &end\n"
        )


    def make_opt_deck(term: str) -> str:
        return (
            "&run_setup lattice=line.lte, use_beamline=BL, p_central=2000, default_order=1, "
            "random_number_seed=12345 &end\n"
            "&run_control n_steps=1 &end\n"
            '&twiss_analysis match_name="M3", tag="ex" &end\n'
            f"{twiss_cmd(None, each_step=1)}"
            '&optimization_setup mode="minimize", method="simplex", tolerance=1e-16, '
            "n_evaluations=200, n_passes=3, n_restarts=2, verbose=0 &end\n"
            f'&optimization_term term="{term}" &end\n'
            "&optimization_variable name=Q2, item=K1, lower_limit=-2.0, upper_limit=0.0, "
            "step_size=0.05 &end\n"
            "&bunched_beam n_particles_per_bunch=6 &end\n"
            "&optimize &end\n"
            '&save_lattice filename="opt.lte" &end\n'
            "&run_setup lattice=opt.lte, use_beamline=BL, p_central=2000, default_order=1 &end\n"
            f"{twiss_cmd('twiss.sdds', each_step=0)}"
        )


    def parse_terms(log: str) -> dict[str, float]:
        match = re.search(r"Terms of equation:\s*\n((?:1\*\([^\n]*\n)+)", log)
        if match is None:
            raise RuntimeError(f"Missing optimization term printout in log:\n{log[-2000:]}")
        out: dict[str, float] = {}
        for item in re.finditer(r"1\*\(\s*([^\s)]+)\):\s*([+-]?[0-9.eE+-]+)", match.group(1)):
            out[item.group(1)] = float(item.group(2))
        return out


    def read_final_q2_and_m3(res: dict) -> tuple[float, float, float]:
        match = re.search(r"Q2\.K1:\s*([+-]?[0-9.eE+-]+)", res["log"])
        if match is None:
            raise RuntimeError(f"Missing final Q2.K1 in optimization log:\n{res['log'][-2000:]}")
        k1 = float(match.group(1))

        tw = res["twiss.sdds"]
        pg = tw.n_pages - 1
        tnames = np.asarray(tw[pg, "ElementName"])
        (im3,) = np.flatnonzero(tnames == "M3")
        etaxp = float(np.asarray(tw[pg, "etaxp"], dtype=float)[im3])
        etayp = float(np.asarray(tw[pg, "etayp"], dtype=float)[im3])
        return k1, etaxp, etayp


    def main() -> None:
        all_rows = analytic_elements()
        selections = {
            "mk": ("match_name=M*", [r for r in all_rows if str(r["name"]).startswith("M")]),
            "rg": ("start_name=M1..M3", all_rows),
            "sp": ("s_start=1.1..3.2", [r for r in all_rows if 1.1 <= float(r["s"]) <= 3.2]),
        }
        expected = {tag: analytic_stats(rows) for tag, (_desc, rows) in selections.items()}
        kx_zero, _, ey_at_kx = analytic_zero_k1("x")
        ky_zero, ex_at_ky, _ = analytic_zero_k1("y")
        defect = False

        # Verify that twiss_analysis has no etapy alias (unknown token).
        try:
            run({"line.lte": LATTICE, "run.ele": make_alias_deck()}, mode="serial", outputs=())
        except RunFailure as exc:
            if "unknown token: mk.ave.etapy" not in exc.log:
                raise RuntimeError(f"Unexpected alias-check failure:\n{exc.log[-1000:]}") from exc
            print("serial alias check mk.ave.etapy: rejected with unknown token (no etapy alias exists)")
        else:
            raise RuntimeError("Expected mk.ave.etapy to fail with unknown token")

        for mode in modes():
            res = run(
                {"line.lte": LATTICE, "run.ele": make_eval_deck()},
                mode=mode,
                outputs=("twiss.sdds",),
            )
            terms = parse_terms(res["log"])
            tw = res["twiss.sdds"]
            tnames = np.asarray(tw[0, "ElementName"])
            tw_etayp = np.asarray(tw[0, "etayp"], dtype=float)

            # Control: twiss.sdds etayp column matches analytic propagation at all three markers.
            m_idx = [int(np.flatnonzero(tnames == m)[0]) for m in ("M1", "M2", "M3")]
            m_analytic = [float(r["etayp"]) for r in selections["mk"][1]]
            np.testing.assert_allclose(tw_etayp[m_idx], m_analytic, rtol=1e-12, atol=1e-14)
            print(
                f"{mode} twiss.sdds etayp column control at M1..M3: "
                f"{[round(float(v), 6) for v in tw_etayp[m_idx]]} "
                f"(analytic {[round(v, 6) for v in m_analytic]})"
            )

            # Control: all 7 non-etayp quantities across all 3 tags and 3 stats match exact analytic Twiss.
            max_ctrl_err = 0.0
            for tag in selections:
                for st in STATS:
                    for qty in QUANTITIES[:-1]:
                        obs = terms[f"{tag}.{st}.{qty}"]
                        exp = expected[tag][(st, qty)]
                        np.testing.assert_allclose(obs, exp, rtol=1e-11, atol=1e-13)
                        max_ctrl_err = max(max_ctrl_err, abs(obs - exp))
            print(f"{mode} 63 non-etayp twiss_analysis controls: max |obs - analytic|={max_ctrl_err:.3e}")

            # Defect: all 9 etayp statistics equal etaxp instead of analytic etayp.
            for tag, (desc, _rows) in selections.items():
                obs_y = [terms[f"{tag}.{st}.etayp"] for st in STATS]
                obs_x = [terms[f"{tag}.{st}.etaxp"] for st in STATS]
                exp_y = [expected[tag][(st, "etayp")] for st in STATS]
                print(
                    f"{mode} {tag} ({desc}) etayp (ave,min,max): "
                    f"observed=({obs_y[0]:.6g}, {obs_y[1]:.6g}, {obs_y[2]:.6g}), "
                    f"etaxp=({obs_x[0]:.6g}, {obs_x[1]:.6g}, {obs_x[2]:.6g}), "
                    f"expected=({exp_y[0]:.6g}, {exp_y[1]:.6g}, {exp_y[2]:.6g}) "
                    "(analytic thick-quadrupole Twiss)"
                )
                defect |= all(
                    math.isclose(oy, ox, rel_tol=1e-12, abs_tol=1e-15) and abs(oy - ey) > 1e-2
                    for oy, ox, ey in zip(obs_y, obs_x, exp_y, strict=True)
                )

            # Optimization control: minimizing abs(M3#1.etapy) zeroes etayp(M3) at analytic K1.
            res_ctrl = run(
                {"line.lte": LATTICE, "run.ele": make_opt_deck("M3#1.etapy abs")},
                mode=mode,
                outputs=("twiss.sdds",),
            )
            k1_c, ex_c, ey_c = read_final_q2_and_m3(res_ctrl)
            np.testing.assert_allclose(k1_c, ky_zero, rtol=1e-6, atol=1e-6)
            np.testing.assert_allclose(ey_c, 0.0, atol=1e-7)
            np.testing.assert_allclose(ex_c, ex_at_ky, rtol=1e-6, atol=1e-7)
            print(
                f"{mode} optimize M3#1.etapy control: Q2.K1={k1_c:.6g} m^-2 "
                f"(analytic {ky_zero:.6g}), etaxp={ex_c:.6g}, etayp={ey_c:.3e} (expected 0)"
            )

            # Optimization defect: minimizing abs(ex.ave.etayp) zeroes etaxp(M3) and leaves etayp(M3) nonzero.
            res_bug = run(
                {"line.lte": LATTICE, "run.ele": make_opt_deck("ex.ave.etayp abs")},
                mode=mode,
                outputs=("twiss.sdds",),
            )
            k1_b, ex_b, ey_b = read_final_q2_and_m3(res_bug)
            print(
                f"{mode} optimize ex.ave.etayp: Q2.K1={k1_b:.6g} m^-2 "
                f"(expected {ky_zero:.6g}; etaxp-zero K1={kx_zero:.6g}), "
                f"etaxp={ex_b:.3e}, etayp={ey_b:.6g} "
                f"(expected 0; analytic etayp at etaxp-zero K1={ey_at_kx:.6g})"
            )
            defect |= (
                math.isclose(k1_b, kx_zero, rel_tol=1e-5, abs_tol=1e-5)
                and abs(ex_b) < 1e-6
                and math.isclose(ey_b, ey_at_kx, rel_tol=1e-5)
            )

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

