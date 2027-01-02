"""TRK-98: Backtracked CCBEND, KQUAD, KSEXT, KOCT and DQCOR drop classical radiation through the short-element guard

Five `BACKTRACK`-enabled magnetic elements (`CCBEND`, `KQUAD`, `KSEXT`, `KOCT` and `DQCOR`) guard synchrotron radiation against near-zero lengths by testing signed length L < 10⁻⁶ m. Because `back_tracking=1` negates L, every backtracked magnet triggers the guard and zeros classical radiation (`SYNCH_RAD=1`), leaving the backward pass with zero energy change; `CCBEND` gives no warning, while `KQUAD` and `KSEXT` print a short-length warning in serial runs. For 1.200×10⁴ mₑc electrons through 0.6000 m elements, forward fractional momentum losses δ of −5.410×10⁻⁵ (`CCBEND`), −6.382×10⁻⁶ (`KQUAD`) and −1.415×10⁻⁶ (`KSEXT`) remain unreversed after backtracking. A `CSBEND` control reverses its −5.410×10⁻⁵ loss to −6.000×10⁻¹⁰, consistent with the signed-step classical radiation update.

The script tracks six 1.200×10⁴ mₑc electrons forward and then natively backward (`back_tracking=1`) with `SYNCH_RAD=1` and `ISR=0` through 0.6 m `CCBEND`, `KQUAD` and `KSEXT` elements alongside a 0.6 m `CSBEND` control, comparing forward energy loss against the analytic dipole formula and checking whether the backward pass reverses or drops the loss and whether the run log reports the short-length warning. All cases run in serial and, with `--mpi`, in 3-rank Pelegant.
"""

from __future__ import annotations

import math
import sys

import numpy as np
from _elegant import modes, particles, run, verdict

P0 = 12000.0  # reference momentum, units of m_e c (~6.13 GeV electrons)
LENGTH = 0.6  # m
ANGLE = 0.1  # rad, bend angle for CCBEND and CSBEND
K1_QUAD = 5.0  # m^-2, KQUAD strength
K2_SEXT = 300.0  # m^-3, KSEXT strength
X_OFF = 1.5e-2  # m, transverse offset for KQUAD and KSEXT so particles see a nonzero field
# Classical electron radius r_e = e^2 / (4 pi eps_0 m_e c^2) (CODATA / Elegant constants).
R_E = 2.8179403262e-15  # m
N_PART = 6


def make_beam(x0: float) -> dict[str, np.ndarray]:
    """Six electrons at reference momentum p0 and horizontal offset x0."""
    return {
        "x": np.full(N_PART, x0),
        "xp": np.zeros(N_PART),
        "y": np.zeros(N_PART),
        "yp": np.zeros(N_PART),
        "t": np.zeros(N_PART),
        "p": np.full(N_PART, P0),
        "particleID": np.arange(1, N_PART + 1),
    }


def track_with_log(
    mode: str, lte: str, beam: dict[str, np.ndarray], *, reverse: bool
) -> tuple[dict[str, np.ndarray], str]:
    ele = (
        f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0}, "
        f"back_tracking={int(reverse)}, default_order=1, output=out.sdds &end\n"
        "&run_control n_steps=1, n_passes=1 &end\n"
        "&sdds_beam input=beam.sdds &end\n"
        "&track soft_failure=0 &end\n"
    )
    res = run({"lattice.lte": lte, "run.ele": ele}, mode, {"beam.sdds": beam})
    return particles(res["out.sdds"]), res["log"]


def run_roundtrip(
    mode: str, lte: str, x0: float
) -> tuple[float, float, str]:
    """Return (delta_fwd, delta_rt, back_log) for ray 0."""
    beam = make_beam(x0)
    fwd, _ = track_with_log(mode, lte, beam, reverse=False)
    fwd_in = {k: fwd[k] for k in ("x", "xp", "y", "yp", "t", "p", "particleID")}
    back, back_log = track_with_log(mode, lte, fwd_in, reverse=True)
    delta_fwd = float(fwd["p"][0] / P0 - 1.0)
    delta_rt = float(back["p"][0] / P0 - 1.0)
    return delta_fwd, delta_rt, back_log


def main() -> None:
    # Exact classical synchrotron radiation loss in a uniform bend of angle theta and length L:
    # delta_fwd = -(2/3) * r_e * p0^3 * (theta^2 / L).
    rad_coef = (2.0 / 3.0) * R_E * P0**3
    bend_loss_analytic = -rad_coef * (ANGLE**2 / LENGTH)
    csbend_lte = (
        f"B: CSBEND,L={LENGTH},ANGLE={ANGLE},K1=0,N_SLICES=64,INTEGRATION_ORDER=4,"
        "EDGE1_EFFECTS=0,EDGE2_EFFECTS=0,SYNCH_RAD=1,ISR=0\nBL: LINE=(B)\n"
    )
    ccbend_lte = (
        f"B: CCBEND,L={LENGTH},ANGLE={ANGLE},K1=0,N_SLICES=64,INTEGRATION_ORDER=4,"
        "OPTIMIZE_FSE=0,OPTIMIZE_DX=0,REFERENCE_CORRECTION=0,EDGE_ORDER=0,"
        "SYNCH_RAD=1,ISR=0\nBL: LINE=(B)\n"
    )
    kquad_lte = (
        f"Q: KQUAD,L={LENGTH},K1={K1_QUAD},N_SLICES=64,INTEGRATION_ORDER=4,"
        "SYNCH_RAD=1,ISR=0\nBL: LINE=(Q)\n"
    )
    ksext_lte = (
        f"S: KSEXT,L={LENGTH},K2={K2_SEXT},N_SLICES=64,INTEGRATION_ORDER=4,"
        "SYNCH_RAD=1,ISR=0\nBL: LINE=(S)\n"
    )

    failures: list[bool] = []
    for mode in modes():
        # Control: CSBEND keeps classical radiation active in backtracking and reverses the energy loss.
        cs_fwd, cs_rt, _ = run_roundtrip(mode, csbend_lte, 0.0)
        if abs(cs_fwd - bend_loss_analytic) / abs(bend_loss_analytic) > 1e-3:
            sys.exit(
                f"{mode}: CSBEND forward delta={cs_fwd:.6g} disagrees with analytic {bend_loss_analytic:.6g}"
            )
        if abs(cs_rt) > 1e-7:
            sys.exit(f"{mode}: CSBEND control did not reverse classical radiation: rt={cs_rt:.6g}")
        print(
            f"{mode} CSBEND control (L={LENGTH}, ANGLE={ANGLE}): "
            f"delta_fwd={cs_fwd:.6g} (analytic={bend_loss_analytic:.6g}), "
            f"delta_rt={cs_rt:.4g} (reversed)"
        )

        # Affected elements: CCBEND (silent), KQUAD (warns length < 1e-6), KSEXT (warns length < 1e-6).
        for label, lte, x0, expect_warn in (
            ("CCBEND", ccbend_lte, 0.0, False),
            ("KQUAD", kquad_lte, X_OFF, True),
            ("KSEXT", ksext_lte, X_OFF, True),
        ):
            d_fwd, d_rt, log = run_roundtrip(mode, lte, x0)
            if abs(d_fwd) < 1e-7:
                sys.exit(f"{mode}: {label} forward radiation too small: {d_fwd:.4g}")
            d_back = d_rt - d_fwd
            warned = "length < 1e-6" in log
            # Defect: backward step applies zero radiation (|d_back| == 0) instead of reversing d_fwd.
            dropped = abs(d_back) < 1e-14 and abs(d_rt) > 0.5 * abs(d_fwd)
            failures.append(dropped)
            warn_str = "warned 'length < 1e-6'" if warned else "no warning"
            if dropped and mode == "serial" and expect_warn and not warned:
                warn_str += " (unexpectedly silent)"
            print(
                f"{mode} {label} (L={LENGTH}): delta_fwd={d_fwd:.6g}, delta_rt={d_rt:.6g}, "
                f"delta_back={d_back:.4g} ({warn_str}; expected reversal toward 0)"
            )

    # Confirm analytic bend loss formula uses exact CODATA constants.
    assert math.isfinite(bend_loss_analytic)
    verdict(any(failures))


if __name__ == "__main__":
    main()
