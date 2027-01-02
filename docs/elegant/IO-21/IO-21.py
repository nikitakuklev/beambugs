"""IO-21: Fully closed two-sided SCRAPER writes p₀δ as the loss momentum

When a two-sided `SCRAPER` (`INSERT_FROM = "x"` or `"y"`) is fully closed with `POSITION ≤ 0`, including the default `POSITION = 0`, every lost particle is written to the loss file with momentum p₀δ instead of p₀(1 + δ), where p₀ is the reference dimensionless momentum β₀γ₀ and δ = (p − p₀)/p₀ is the fractional momentum deviation. For six particles at p₀ = 1000 spanning δ from −0.003000 to +0.005000 (true momenta 997.0 to 1005 mₑc), the loss file reports −3.000 to +5.000 mₑc, including negative and zero values. Slightly open two-sided scrapers (`POSITION > 0`) and one-sided scrapers record the exact total momentum p₀(1 + δ) in both serial and parallel runs.

The script tracks six particles spanning δ = −0.003 to +0.005 at p₀ = 1000 through a 1 m exact drift into a SCRAPER in serial and, with --mpi, three-rank Pelegant. It checks fully closed two-sided x and y scrapers at POSITION = 0 and −10⁻⁴ m against the conserved drift momentum p = p₀(1 + δ). A slightly open two-sided scraper (POSITION = 1 µm) and a one-sided scraper that intercept all six particles are the controls.
"""

from __future__ import annotations

import numpy as np
from _elegant import modes, particles, run, verdict

P0 = 1000.0
DRIFT_L = 1.0
DELTAS = np.array([-3e-3, -1e-3, 0.0, 1e-3, 2e-3, 5e-3], dtype=float)
EXPECTED_P = P0 * (1.0 + DELTAS)
PIDS = np.arange(1, len(DELTAS) + 1, dtype=np.int32)
RTOL = 1e-13
ATOL = 1e-12


def make_beam() -> dict[str, np.ndarray]:
    n = len(DELTAS)
    return {
        "x": np.full(n, 2e-3),
        "xp": np.zeros(n),
        "y": np.full(n, 2e-3),
        "yp": np.zeros(n),
        "t": np.zeros(n),
        "p": EXPECTED_P.copy(),
        "particleID": PIDS.copy(),
    }


def main() -> None:
    defect = False
    cases = (
        ("two-sided x, default POSITION=0, L=0.1", 'INSERT_FROM="x", L=0.1', False),
        ("two-sided y, POSITION=0, L=0", 'INSERT_FROM="y", POSITION=0, L=0', False),
        ("two-sided x, POSITION=-1e-4, L=0.1", 'INSERT_FROM="x", POSITION=-1e-4, L=0.1', False),
        ("two-sided x, POSITION=1e-6 (control)", 'INSERT_FROM="x", POSITION=1e-6, L=0.1', True),
        ("one-sided +x, POSITION=-1e-3 (control)", 'INSERT_FROM="+x", POSITION=-1e-3, L=0.1', True),
    )

    deck = (
        f"&run_setup lattice=line.lte, use_beamline=BL, p_central={P0}, "
        "output=out.sdds, losses=lost.sdds, random_number_seed=12345 &end\n"
        "&run_control n_steps=1 &end\n"
        "&sdds_beam input=beam.sdds &end\n"
        "&track soft_failure=0 &end\n"
    )

    for mode in modes():
        for label, params, control in cases:
            lattice = f"D: EDRIFT, L={DRIFT_L}\nS: SCRAPER, {params}\nBL: LINE=(D, S)\n"
            res = run(
                {"line.lte": lattice, "run.ele": deck},
                mode=mode,
                beams={"beam.sdds": make_beam()},
                outputs=("out.sdds", "lost.sdds"),
            )
            out = particles(res["out.sdds"])
            if len(out["p"]) != 0:
                raise RuntimeError(f"{mode} {label}: expected 0 survivors, got {len(out['p'])}")
            lost = particles(res["lost.sdds"])
            if not np.array_equal(lost["particleID"], PIDS):
                raise RuntimeError(f"{mode} {label}: unexpected lost particleIDs")
            if not np.allclose(lost["s"], DRIFT_L, rtol=0, atol=1e-14):
                raise RuntimeError(f"{mode} {label}: unexpected loss s={lost['s']}")
            obs_p = lost["p"]
            ok = bool(np.allclose(obs_p, EXPECTED_P, rtol=RTOL, atol=ATOL))
            print(
                f"{mode} {label}: observed p={np.round(obs_p, 6).tolist()} "
                f"expected p={EXPECTED_P.tolist()} (p = p0*(1 + delta), p0={P0:g})"
            )
            if control and not ok:
                raise RuntimeError(f"{mode} {label}: control failed")
            if not control:
                defect |= not ok

    verdict(defect)


if __name__ == "__main__":
    main()
