---
title: "TRK-86: MODRF with Q and nonzero length loses every particle on the first pass"
hide:
  - toc
---

# TRK-86 — MODRF with Q and nonzero length loses every particle on the first pass

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [center fiducial, src/mod_rfca.c:175–176](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mod_rfca.c#L175-L176)<br>[`tAve` and `dt`, src/mod_rfca.c:205–240](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mod_rfca.c#L205-L240)<br>[unclipped fill factor, src/mod_rfca.c:309–310](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mod_rfca.c#L309-L310)<br>[energy kick, src/mod_rfca.c:331–336](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mod_rfca.c#L331-L336)<br>[`add_to_particle_energy`, src/simple_rfca.c:1718–1737](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1718-L1737)<br>[`RFCA` clipping, src/simple_rfca.c:1269–1270](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1269-L1270)<br>[`MODRF` manual, doc/modrf.tex:1–7](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/modrf.tex#L1-L7)<br>[`MODRF` parameter table, src/track_data.c:2353–2357](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2353-L2357) |

A finite-length `MODRF` cavity with nonzero quality factor `Q` silently loses every particle on the first pass. `MODRF` fiducializes at the cavity center (`L/2` past the entrance) but measures the fill clock `Δt = t_ave − t₀` at the entrance arrival time `t_ave`, giving `Δt = −L/(2βc) < 0` on pass 1, where `βc` is the particle speed. Evaluating `√(1 − exp(−Δt/τ))` with `τ = Q/ω₀` (angular RF frequency `ω₀`) produces `NaN` voltage and momenta, dropping every particle with exit status 0 and no warning. In a 0.3000 m, 1.000 MV, 500.0 MHz cavity (`Q = 1.000×10⁴`, 100.0 MeV/c), all six electrons vanish on pass 1; zero-length `MODRF`, `Q = 0` `MODRF` and finite-length `RFCA` with `Q` keep all particles.

Run `python TRK-86.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-86.py"

    [Download TRK-86.py](TRK-86.py)

    ```python
    """TRK-86: MODRF with Q and nonzero length loses every particle on the first pass

    A finite-length `MODRF` cavity with nonzero quality factor `Q` silently loses every particle on the first pass. `MODRF` fiducializes at the cavity center (`L/2` past the entrance) but measures the fill clock `Δt = t_ave − t₀` at the entrance arrival time `t_ave`, giving `Δt = −L/(2βc) < 0` on pass 1, where `βc` is the particle speed. Evaluating `√(1 − exp(−Δt/τ))` with `τ = Q/ω₀` (angular RF frequency `ω₀`) produces `NaN` voltage and momenta, dropping every particle with exit status 0 and no warning. In a 0.3000 m, 1.000 MV, 500.0 MHz cavity (`Q = 1.000×10⁴`, 100.0 MeV/c), all six electrons vanish on pass 1; zero-length `MODRF`, `Q = 0` `MODRF` and finite-length `RFCA` with `Q` keep all particles.

    The script tracks six 100 MeV/c electrons over three passes through a 1 m drift and a 0.3 m, 1 MV, 500 MHz MODRF cavity with Q = 10⁴. It checks survivor counts at a post-cavity WATCH point and in the final beam output against the requirement that a finite nonnegative cavity voltage preserves all particles. Zero-Q MODRF, zero-length MODRF with Q, and finite-length RFCA with Q serve as controls.
    """

    from __future__ import annotations

    import math
    import re

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P_MEV = 100.0
    ME_MEV = 0.51099906
    P0 = P_MEV / ME_MEV
    C = 299792458.0
    FREQ = 500e6
    VOLT = 1e6
    Q_VAL = 1e4
    L_DRIFT = 1.0
    L_CAV = 0.3
    N_PASSES = 3
    XP = np.array([0.0, 1e-5, -1e-5, 2e-5, -2e-5, 3e-5], dtype=float)
    PIDS = np.arange(1, len(XP) + 1, dtype=np.int32)


    def make_beam() -> dict[str, np.ndarray]:
        n = len(XP)
        return {
            "x": np.zeros(n),
            "xp": XP.copy(),
            "y": np.zeros(n),
            "yp": np.zeros(n),
            "t": np.zeros(n),
            "p": np.full(n, P0),
            "particleID": PIDS.copy(),
        }


    def run_case(mode: str, cavity: str) -> tuple[list[int], int, float, str]:
        """Return (WATCH survivor counts per pass, final output count, final energy gain MeV, log)."""
        lattice = (
            f"D: DRIFT, L={L_DRIFT}\n"
            f"C: {cavity}\n"
            'W: WATCH, filename="w.sdds", mode="coordinates"\n'
            "BL: LINE=(D, C, W)\n"
        )
        deck = (
            f"&run_setup lattice=line.lte, use_beamline=BL, p_central={P0:.17g}, "
            "output=out.sdds, final=fin.sdds, random_number_seed=12345 &end\n"
            f"&run_control n_steps=1, n_passes={N_PASSES} &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        res = run(
            {"line.lte": lattice, "run.ele": deck},
            mode=mode,
            beams={"beam.sdds": make_beam()},
            outputs=("out.sdds", "w.sdds", "fin.sdds"),
        )
        watch = res["w.sdds"]
        watch_counts = [len(watch[p, "p"]) for p in range(watch.n_pages)]
        out_sdds = res["out.sdds"]
        final_count = len(out_sdds[0, "p"])
        fin_particles = int(res["fin.sdds"].parameter_dict["Particles"].data[0])
        if fin_particles != final_count:
            raise RuntimeError(f"fin.sdds Particles={fin_particles} != out.sdds count={final_count}")
        gain_mev = float("nan")
        if final_count > 0:
            out = particles(out_sdds)
            p_out = float(out["p"][0])
            gain_mev = (math.sqrt(p_out**2 + 1.0) - math.sqrt(P0**2 + 1.0)) * ME_MEV
        return watch_counts, final_count, gain_mev, res["log"]


    def main() -> None:
        defect = False
        n_in = len(PIDS)
        beta = P0 / math.sqrt(P0**2 + 1.0)
        dt_first = -L_CAV / (2.0 * beta * C)
        tau = Q_VAL / (2.0 * math.pi * FREQ)
        radicand = 1.0 - math.exp(-dt_first / tau)

        for mode in modes():
            # Controls: all 6 particles must survive every pass with finite coordinates and energy.
            controls = (
                ("MODRF L=0.3 Q=0 (control)", f"MODRF, L={L_CAV}, VOLT={VOLT}, FREQ={FREQ}, PHASE=90, Q=0"),
                ("MODRF L=0 Q=1e4 (control)", f"MODRF, L=0, VOLT={VOLT}, FREQ={FREQ}, PHASE=90, Q={Q_VAL}"),
                (
                    "RFCA L=0.3 Q=1e4 N_KICKS=1 (control)",
                    f"RFCA, L={L_CAV}, VOLT={VOLT}, FREQ={FREQ}, PHASE=90, Q={Q_VAL}, N_KICKS=1, END1_FOCUS=0, END2_FOCUS=0",
                ),
            )
            for label, cav in controls:
                w_counts, f_count, gain_mev, _ = run_case(mode, cav)
                print(
                    f"{mode} {label}: watch_counts={w_counts} final_count={f_count} "
                    f"expected_count={n_in} total_gain={gain_mev:.6g} MeV (finite fill factor preserves beam)"
                )
                if f_count != n_in or any(c != n_in for c in w_counts) or not math.isfinite(gain_mev):
                    raise RuntimeError(f"Control failed: {mode} {label}")

            # Defect cases: MODRF with L > 0 and Q > 0 under default (tmean) and light fiducials.
            for fid in ("tmean", "light"):
                cav = f'MODRF, L={L_CAV}, VOLT={VOLT}, FREQ={FREQ}, PHASE=90, Q={Q_VAL}, FIDUCIAL="{fid}"'
                w_counts, f_count, gain_mev, log = run_case(mode, cav)
                has_warn = bool(re.search(r"\b(warning|nan)\b", log, re.IGNORECASE))
                print(
                    f"{mode} MODRF L={L_CAV} Q={Q_VAL:g} FIDUCIAL={fid}: watch_counts={w_counts} "
                    f"final_count={f_count} expected_count={n_in} warning_in_log={has_warn} "
                    f"(pass-1 dt={dt_first:.4e} s, 1-exp(-dt/tau)={radicand:.4e})"
                )
                defect |= f_count != n_in or any(c != n_in for c in w_counts)

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |

