---
title: "SCT-30: Material SCRAPER leaves stopped particles in the beam with zero momentum"
hide:
  - toc
---

# SCT-30 — Material SCRAPER leaves stopped particles in the beam with zero momentum

| | |
|---|---|
| Code | [Elegant](../index.md) · Scattering and pressure |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`track_through_matter` loss handling, matter.c:277–285](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/matter.c#L277-L285)<br>[two-sided branch, limit_amplitudes.c:711–718](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/limit_amplitudes.c#L711-L718)<br>[one-sided branch and return, limit_amplitudes.c:720–739](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/limit_amplitudes.c#L720-L739)<br>[SCRAPER, scraper.tex:1](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/scraper.tex#L1) |

When an electron stops inside a finite-length material SCRAPER (nonzero L with XO or Z), the routine sets fractional momentum deviation δ = −1 and retains the particle in the surviving beam instead of moving it to the loss file. Because the material routine already overwrote longitudinal coordinate s with the loss position, the retained particle has momentum p = 0 and infinite arrival time t. For 200 electrons at 1000 mₑc crossing a 20-radiation-length scraper intercepting 100 particles, 200 exit (100 with p = 0 and nonfinite t) and 0 enter the loss file, whereas an identical MATTER removes all 200. Stopped particles traverse a downstream drift and are recorded as losses at a following quadrupole.

Run `python SCT-30.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: SCT-30.py"

    [Download SCT-30.py](SCT-30.py)

    ```python
    """SCT-30: Material SCRAPER leaves stopped particles in the beam with zero momentum

    When an electron stops inside a finite-length material SCRAPER (nonzero L with XO or Z), the
    routine sets fractional momentum deviation δ = −1 and retains the particle in the surviving beam
    instead of moving it to the loss file. Because the material routine already overwrote longitudinal
    coordinate s with the loss position, the retained particle has momentum p = 0 and infinite arrival
    time t. For 200 electrons at 1000 mₑc crossing a 20-radiation-length scraper intercepting 100
    particles, 200 exit (100 with p = 0 and nonfinite t) and 0 enter the loss file, whereas an
    identical MATTER removes all 200. Stopped particles traverse a downstream drift and are recorded as
    losses at a following quadrupole.

    The script tracks 200 electrons at momentum 1000 mₑc (100 at x = −1 mm and 100 at x = +5 mm)
    through a 0.07 m target of 20 radiation lengths (`XO=0.0035, ENERGY_DECAY=1`) in serial Elegant
    and three-rank Pelegant (`--mpi`). It compares a `MATTER` element (control, which removes all 200
    stopped electrons into the loss file) against one-sided (`INSERT_FROM="+x", POSITION=0`) and
    two-sided (`INSERT_FROM="x", POSITION=0.002`) material `SCRAPER` elements, and checks a scraper
    followed by a 1 m drift and a `KQUAD` to verify that stopped particles survive the drift and are
    misattributed to the downstream quadrupole.
    """

    from __future__ import annotations

    import sys

    import numpy as np
    from _elegant import modes, run, verdict

    P0 = 1000.0
    N_MISS = 100
    N_HIT = 100
    N_TOTAL = N_MISS + N_HIT


    def make_beam() -> dict[str, np.ndarray]:
        # 100 electrons at x = -1 mm (clear both +x at 0 and two-sided at 2 mm),
        # 100 electrons at x = +5 mm (hit both scrapers and stop in 20 radiation lengths).
        x = np.concatenate([np.full(N_MISS, -1e-3), np.full(N_HIT, 5e-3)])
        return {"x": x, "p": np.full(N_TOTAL, P0)}


    def read_beam_raw(sdds) -> tuple[np.ndarray, np.ndarray]:
        """Read p and t columns without rejecting nonfinite t (t = inf is part of the defect)."""
        p = np.asarray(sdds[0, "p"], dtype=float)
        t = np.asarray(sdds[0, "t"], dtype=float)
        return p, t


    def read_losses(sdds) -> tuple[int, np.ndarray, np.ndarray]:
        if sdds.n_pages == 0 or len(sdds[0, "particleID"]) == 0:
            return 0, np.array([], dtype=float), np.array([], dtype=float)
        p = np.asarray(sdds[0, "p"], dtype=float)
        s = np.asarray(sdds[0, "s"], dtype=float)
        return len(p), p, s


    def run_case(mode: str, beam: dict[str, np.ndarray], lte: str, extra_outputs: tuple[str, ...] = ()):
        ele = (
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},"
            'output=out.sdds,losses=lost.sdds,random_number_seed=3001 &end\n'
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        res = run(
            {"lattice.lte": lte, "run.ele": ele},
            mode,
            {"beam.sdds": beam},
            outputs=("out.sdds", "lost.sdds", *extra_outputs),
        )
        return res


    def main() -> None:
        beam = make_beam()
        defect = False
        mat = "L=0.07,XO=0.0035,ENERGY_DECAY=1"  # 20 X0: gamma*exp(-20) < 1, every hit stops

        for mode in modes():
            # Control: MATTER with the exact same material stops and removes all 200 electrons.
            res_m = run_case(mode, beam, f"M: MATTER,{mat}\nBL: LINE=(M)\n")
            p_m, _ = read_beam_raw(res_m["out.sdds"])
            n_lost_m, p_lost_m, s_lost_m = read_losses(res_m["lost.sdds"])
            if len(p_m) != 0 or n_lost_m != N_TOTAL or not np.all(p_lost_m == 0) or np.any(s_lost_m > 0.2):
                sys.exit(f"{mode} MATTER control failed: surv={len(p_m)}, lost={n_lost_m}")
            print(
                f"{mode} MATTER control (20 X0): observed=0 surviving, {n_lost_m} lost in M (p=0) "
                f"expected=0 surviving, {N_TOTAL} lost in M"
            )

            # One-sided and two-sided material SCRAPER.
            for label, sdef in (
                ('one-sided SCRAPER (+x, POSITION=0)', f'S: SCRAPER,{mat},INSERT_FROM="+x",POSITION=0'),
                ('two-sided SCRAPER (x, POSITION=0.002)', f'S: SCRAPER,{mat},INSERT_FROM="x",POSITION=0.002'),
            ):
                res_s = run_case(mode, beam, f"{sdef}\nBL: LINE=(S)\n")
                p_s, t_s = read_beam_raw(res_s["out.sdds"])
                n_lost_s, _, _ = read_losses(res_s["lost.sdds"])
                n_zero_p = int(np.sum(p_s == 0.0))
                n_nonfin_t = int(np.sum(~np.isfinite(t_s)))
                print(
                    f"{mode} {label}: observed={len(p_s)} surviving ({n_zero_p} with p=0, "
                    f"{n_nonfin_t} with nonfinite t), {n_lost_s} in loss file "
                    f"expected={N_MISS} surviving (0 with p=0, finite t), {N_HIT} lost in S"
                )
                defect |= len(p_s) != N_MISS or n_zero_p > 0 or n_nonfin_t > 0 or n_lost_s != N_HIT

            # Downstream DRIF (s in [0.07, 1.07] m) + KQUAD (starts at s = 1.07 m).
            lte_dq = (
                f'S: SCRAPER,{mat},INSERT_FROM="+x",POSITION=0\n'
                "D: DRIF,L=1\n"
                'W: WATCH,FILENAME="after_drift.sdds",MODE="coordinates"\n'
                "Q: KQUAD,L=0.2,K1=1\n"
                "BL: LINE=(S,D,W,Q)\n"
            )
            res_dq = run_case(mode, beam, lte_dq, extra_outputs=("after_drift.sdds",))
            p_d, t_d = read_beam_raw(res_dq["after_drift.sdds"])
            p_q, t_q = read_beam_raw(res_dq["out.sdds"])
            n_lost_q, _, s_lost_q = read_losses(res_dq["lost.sdds"])
            at_s = int(np.sum(s_lost_q <= 0.2))
            at_q = int(np.sum(s_lost_q >= 1.0))
            print(
                f"{mode} SCRAPER -> DRIF -> KQUAD: "
                f"after DRIF observed={len(p_d)} surviving ({int(np.sum(p_d == 0))} with p=0, "
                f"{int(np.sum(~np.isfinite(t_d)))} nonfinite t); "
                f"after KQUAD observed={len(p_q)} surviving, {n_lost_q} lost "
                f"(in S [s<=0.2 m]={at_s}, at KQUAD [s>=1.0 m]={at_q}, s={s_lost_q[0] if n_lost_q else float('nan'):g} m) "
                f"expected={N_MISS} surviving, {N_HIT} lost in S (at KQUAD=0)"
            )
            if not np.all(np.isfinite(t_q)):
                sys.exit(f"{mode}: surviving particles after KQUAD still have nonfinite t")
            defect |= len(p_d) != N_MISS or at_q > 0 or at_s != N_HIT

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

