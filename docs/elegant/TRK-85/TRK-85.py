"""TRK-85: Default RFCA/RFCW/MODRF analytic matrices and the SRS model lose R12 to endpoint-logarithm cancellation at very low voltage

At very low nonzero RF voltage, the default analytic transfer matrix for `RFCA`, `RFCW` and `MODRF` and the `SRS` body-focus matrix and tracker evaluate transverse transport `R₁₂` and `R₃₄` by subtracting endpoint logarithms and dividing by the tiny energy gain, losing accuracy to cancellation. For a 0.4000 m, 500.0 MHz crest cavity at 3.000 GeV/c, where 70-digit quadrature gives `R₁₂ = 0.4000 m`, serial runs at 10⁻⁸ V return `R₁₂ = 0` for default analytic matrices and `SRS` matrices and tracking, while Pelegant returns `6.309 m` for default analytic matrices. At 1.000 mV the serial relative error is `+5.859×10⁻³` for default matrices and `−1.331×10⁻⁴` for `SRS`. Zero voltage, 1.000 MV cavities and default `RFCA` matrix-method tracking preserve `R₁₂`.

The script computes analytic R12 and tracked transverse displacement for a 0.4 m, 500 MHz, 3 GeV/c cavity on crest at voltages from 10⁻⁸ V to 1 MV. It compares default RFCA, RFCW and MODRF analytic matrices and SRS matrix and tracking outputs against 70-digit energy-profile quadrature and the exact SRS crest solution. Zero-voltage drift, 1 MV ordinary-voltage cavities and default RFCA matrix-method tracking at 10⁻⁸ V and 1 mV serve as controls.
"""

from __future__ import annotations

import math

import mpmath as mp
import numpy as np
from _elegant import modes, particles, run, verdict

mp.mp.dps = 70
ME_MEV = 0.51099906
C = 299792458.0
P_MEV = 3000.0
P0 = P_MEV / ME_MEV
LENGTH = 0.4
FREQ = 500e6
PHASE = 90.0
SLOPE = 1e-4
XP = np.array([0.0, SLOPE, -SLOPE, 0.5 * SLOPE, -0.5 * SLOPE, 2.0 * SLOPE], dtype=float)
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


def mp_sinc(u: mp.mpf) -> mp.mpf:
    return mp.mpf(1) if u == 0 else mp.sin(u) / u


def expected_default_r12(voltage: float) -> mp.mpf:
    """70-digit R12 for the linear-energy-gain traveling-wave model on crest (PHASE_AT_CENTER=1)."""
    if voltage == 0.0:
        return mp.mpf(LENGTH)
    p0 = mp.mpf(P0)
    g0 = mp.sqrt(1 + p0 * p0)
    dg_max = mp.mpf(voltage) / (mp.mpf(ME_MEV) * 1e6)
    k = 2 * mp.pi * mp.mpf(FREQ) / mp.mpf(C)
    L = mp.mpf(LENGTH)
    # Solve the documented slip equation kappa = k*((g0+g1)/(p0+p1) - 1) at center phase pi/2.
    kap = k * (g0 / p0 - 1)
    for _ in range(20):
        u = kap * L / 2
        g1 = g0 + dg_max * mp_sinc(u)
        p1 = mp.sqrt(g1 * g1 - 1)
        kap_new = k * ((g0 + g1) / (p0 + p1) - 1)
        if abs(kap_new - kap) < mp.mpf("1e-60"):
            kap = kap_new
            break
        kap = kap_new
    dg = dg_max * mp_sinc(kap * L / 2)
    return mp.quad(lambda s: L * p0 / mp.sqrt((g0 + dg * s) ** 2 - 1), [0, 1])


def expected_srs_r12(voltage: float) -> mp.mpf:
    """70-digit SRS crest R12 solving x_tt + x/8 = 0 with t = log1p(dgamma / gamma0)."""
    if voltage == 0.0:
        return mp.mpf(LENGTH)
    p0 = mp.mpf(P0)
    g0 = mp.sqrt(1 + p0 * p0)
    dg = mp.mpf(voltage) / (mp.mpf(ME_MEV) * 1e6)
    t = mp.log1p(dg / g0)
    s8 = mp.sqrt(8)
    return mp.mpf(LENGTH) * g0 / dg * s8 * mp.sin(t / s8)


def element_def(kind: str, voltage: float, *, srs: bool = False) -> str:
    if kind == "MODRF":
        return f"E: MODRF, L={LENGTH}, VOLT={voltage:.17g}, FREQ={FREQ:.17g}, PHASE={PHASE}"
    extra = f", CELL_LENGTH={LENGTH}, LSC=0" if kind == "RFCW" else ""
    model = "SRS" if srs else "None"
    sw = 1 if srs else 0
    return (
        f"E: {kind}, L={LENGTH}, VOLT={voltage:.17g}, FREQ={FREQ:.17g}, PHASE={PHASE}, "
        f'END1_FOCUS=0, END2_FOCUS=0, CHANGE_P0=0, N_KICKS=0, BODY_FOCUS_MODEL="{model}", '
        f"STANDING_WAVE={sw}{extra}"
    )


def run_case(mode: str, kind: str, voltage: float, *, srs: bool = False) -> tuple[float, float, float]:
    """Return (analytic R12, analytic R34, tracked x / xp for the +100 urad ray)."""
    lattice = element_def(kind, voltage, srs=srs) + "\nBL: LINE=(E)\n"
    deck = (
        f"&run_setup lattice=line.lte, use_beamline=BL, p_central={P0:.17g}, "
        "output=out.sdds, default_order=1, random_number_seed=12345 &end\n"
        "&matrix_output SDDS_output=mat.sdds, individual_matrices=1 &end\n"
        "&run_control n_steps=1, n_passes=1 &end\n"
        "&sdds_beam input=beam.sdds &end\n"
        "&track soft_failure=0 &end\n"
    )
    res = run(
        {"line.lte": lattice, "run.ele": deck},
        mode=mode,
        beams={"beam.sdds": make_beam()},
        outputs=("out.sdds", "mat.sdds"),
    )
    mat = res["mat.sdds"]
    row = list(mat[0, "ElementName"]).index("E")
    r12 = float(mat[0, "R12"][row])
    r34 = float(mat[0, "R34"][row])
    if not (math.isfinite(r12) and math.isfinite(r34)):
        raise RuntimeError(f"Nonfinite analytic matrix for {kind} V={voltage}")
    out = particles(res["out.sdds"])
    if not np.array_equal(out["particleID"], PIDS):
        raise RuntimeError("Unexpected output particleIDs")
    r12_track = float(out["x"][1]) / SLOPE
    if not math.isclose(float(out["x"][2]), -float(out["x"][1]), rel_tol=0.0, abs_tol=1e-16):
        raise RuntimeError("Antisymmetry check failed")
    return r12, r34, r12_track


def main() -> None:
    defect = False
    control_tol = 1e-10
    defect_tol = 1e-8

    for mode in modes():
        # Controls: zero voltage, ordinary 1 MV voltage, and default matrix-method tracking at ultralow voltage.
        for label, kind, volt, srs, check_mat, check_trk in (
            ("RFCA default V=0 (control)", "RFCA", 0.0, False, True, True),
            ("RFCA default V=1e6 (control)", "RFCA", 1e6, False, True, True),
            ("RFCA SRS V=1e6 (control)", "RFCA", 1e6, True, True, True),
            ("RFCA default tracking V=1e-8 (control)", "RFCA", 1e-8, False, False, True),
            ("RFCA default tracking V=1e-3 (control)", "RFCA", 1e-3, False, False, True),
        ):
            r12, r34, r12_trk = run_case(mode, kind, volt, srs=srs)
            exp = float(expected_srs_r12(volt) if srs else expected_default_r12(volt))
            method = "70-digit SRS crest solution" if srs else "70-digit energy-profile quadrature"
            if check_mat:
                err_m = r12 - exp
                print(f"{mode} {label} matrix: R12={r12:.12g} R34={r34:.12g} expected={exp:.12g} m err={err_m:+.3e} ({method})")
                if abs(err_m) > control_tol or abs(r34 - r12) > 1e-15:
                    raise RuntimeError(f"Control failed: {mode} {label} matrix")
            if check_trk:
                err_t = r12_trk - exp
                print(f"{mode} {label} tracking: x/xp={r12_trk:.12g} expected={exp:.12g} m err={err_t:+.3e} ({method})")
                if abs(err_t) > control_tol:
                    raise RuntimeError(f"Control failed: {mode} {label} tracking")

        # Defect cases: default analytic matrix (RFCA, RFCW, MODRF) and SRS matrix + tracking.
        for kind in ("RFCA", "RFCW", "MODRF"):
            for volt in (1e-8, 1e-5, 1e-3):
                r12, r34, _ = run_case(mode, kind, volt, srs=False)
                exp = float(expected_default_r12(volt))
                err = r12 - exp
                rel = err / exp
                print(
                    f"{mode} {kind} default matrix V={volt:.0e}: R12={r12:.12g} R34={r34:.12g} "
                    f"expected={exp:.12g} m err={err:+.4e} rel={rel:+.4e} (70-digit energy-profile quadrature)"
                )
                if abs(r34 - r12) > 1e-15:
                    raise RuntimeError(f"R34 != R12 for {kind} V={volt}")
                defect |= abs(err) > defect_tol

        for kind, volts in (("RFCA", (1e-8, 1e-5, 1e-3)), ("RFCW", (1e-8, 1e-3))):
            for volt in volts:
                r12, r34, r12_trk = run_case(mode, kind, volt, srs=True)
                exp = float(expected_srs_r12(volt))
                err_m = r12 - exp
                err_t = r12_trk - exp
                print(
                    f"{mode} {kind} SRS V={volt:.0e}: matrix R12={r12:.12g} (rel={err_m / exp:+.4e}) "
                    f"tracking x/xp={r12_trk:.12g} (rel={err_t / exp:+.4e}) "
                    f"expected={exp:.12g} m (70-digit SRS crest solution)"
                )
                if abs(r34 - r12) > 1e-15:
                    raise RuntimeError(f"SRS R34 != R12 for {kind} V={volt}")
                defect |= abs(err_m) > defect_tol or abs(err_t) > defect_tol

    verdict(defect)


if __name__ == "__main__":
    main()
