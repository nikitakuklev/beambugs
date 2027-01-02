"""COL-62: REVERSE_TIME_ORDER mirrors arrival times after the binning grid start is fixed in IMPEDANCE and ZLONGIT

With `REVERSE_TIME_ORDER = 1`, `IMPEDANCE` and `ZLONGIT` mirror arrival times about the bunch mean (`t → 2⟨t⟩ − t`) after fixing the bin-centred grid start and MPI reduction window from the unmirrored minimum time. For an asymmetric bunch whose mirrored tail moves ahead of the original head, particles below the grid start get zero kick in `IMPEDANCE` (silently) and `BIN_CENTERED = 1` `ZLONGIT` (with a warning). Default `ZLONGIT` is exact in serial, whereas Pelegant omits shifted bins from its MPI reduction. For a 300-electron asymmetric bunch against the externally mirrored beam, 35 particles are dropped with a 10.83% peak-normalized error in `IMPEDANCE` and `BIN_CENTERED = 1` `ZLONGIT`, and 6.923% in three-rank Pelegant default `ZLONGIT`.

The script tracks a 300-electron asymmetric bunch (240 particles in bins 0..3 and a 60-particle tail over bins 4..15) through IMPEDANCE, ZLONGIT with BIN_CENTERED = 1, and default ZLONGIT with REVERSE_TIME_ORDER = 1 in serial Elegant and, with --mpi, 3-rank Pelegant. Each run is compared against tracking the externally mirrored bunch t' = 2*t_mean - t with REVERSE_TIME_ORDER = 0 and against a direct causal pair sum on t'. A mirror-symmetric bunch with REVERSE_TIME_ORDER = 1 is the control.
"""

from __future__ import annotations

import sys

import numpy as np
from _elegant import modes, particles, run, verdict

ME_EV = 510999.06  # SDDS constants.h
P0 = 200.0  # beta * gamma
CHARGE = 1.0e-9  # C
NB = 64
DT = 10e-12  # s
TOL = 1e-11  # relative tolerance against external-mirror tracking and pair sum

# Causal finite-support exponential longitudinal wake W_L(d*DT) for d = 0..15.
_LAGS = np.arange(NB)
W_LONG = np.where(_LAGS == 0, 1.0e13, np.where(_LAGS <= 15, 2.0e13 * np.exp(-_LAGS / 4.0), 0.0))
_FREQS = np.arange(NB // 2 + 1) / (NB * DT)
_ZL = np.fft.rfft(W_LONG) * DT
_ZL_R = _ZL.real.copy()
_ZL_I = _ZL.imag.copy()
_ZL_R[0] /= 2.0
_ZL_R[-1] /= 2.0

IMP_TABLE = (
    "SDDS1\n"
    "&column name=f, units=Hz, type=double &end\n"
    "&column name=ZLReal, units=Ohms, type=double &end\n"
    "&column name=ZLImag, units=Ohms, type=double &end\n"
    f"&data mode=ascii &end\n! page number 1\n{len(_FREQS)}\n"
    + "".join(
        f"{f!r} {r!r} {i!r}\n"
        for f, r, i in zip(_FREQS.tolist(), _ZL_R.tolist(), _ZL_I.tolist(), strict=True)
    )
)

# Asymmetric 300-particle bunch on exact bin centres: 60 particles in each of bins 0..3
# and 5 in each of bins 4..15. t_mean = 3.1*DT, so mirroring maps bin 15 to -8.8*DT.
_ASYM_BINS = np.concatenate([np.repeat(np.arange(4), 60), np.repeat(np.arange(4, 16), 5)])
# Symmetric 300-particle control bunch: 50 particles in each of bins 0..5 (integer span 5*DT).
_SYM_BINS = np.repeat(np.arange(6), 50)
_PERM = np.random.default_rng(20270101).permutation(len(_ASYM_BINS))


def make_beam(times: np.ndarray) -> dict[str, np.ndarray]:
    n = len(times)
    ids = np.arange(1, n + 1, dtype=np.int32)
    return {
        "t": times[_PERM],
        "p": np.full(n, P0),
        "particleID": ids[_PERM],
    }


def pair_sum_losses(times: np.ndarray, *, bin_centered: bool) -> np.ndarray:
    """Direct causal pair-sum energy loss (m_e c^2) on the binned arrival times."""
    n = len(times)
    if bin_centered:
        tmin = float(times.min()) - DT
        ib = np.floor((times - tmin) / DT + 0.5).astype(int)
    else:
        tmin = float(times.mean()) - DT * NB / 2.0
        ib = np.floor((times - tmin) / DT).astype(int)
    d = ib[:, None] - ib[None, :]
    wmat = np.where((d >= 0) & (d < NB), W_LONG[np.clip(d, 0, NB - 1)], 0.0)
    return (CHARGE / n) * np.sum(wmat, axis=1) / ME_EV


def track(mode: str, element: str, times: np.ndarray) -> tuple[np.ndarray, str]:
    beam = make_beam(times)
    lattice = f"Q: CHARGE,TOTAL={CHARGE!r}\n{element}\nBL: LINE=(Q,W)\n"
    commands = (
        "&global_settings echo_namelists=0 &end\n"
        f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},output=out.sdds,"
        "load_balancing_on=0 &end\n"
        "&run_control n_steps=1,n_passes=1 &end\n"
        "&sdds_beam input=beam.sdds &end\n"
        "&track &end\n"
    )
    res = run(
        {"lattice.lte": lattice, "run.ele": commands, "imp.sdds": IMP_TABLE},
        mode,
        {"beam.sdds": beam},
    )
    out = particles(res["out.sdds"])
    if len(out["p"]) != len(times):
        sys.exit(f"{mode}: particles lost")
    return np.hypot(1.0, P0) - np.hypot(1.0, out["p"]), res["log"]


ELEMENTS = (
    (
        "IMPEDANCE",
        (
            'W: IMPEDANCE,INPUTFILE="imp.sdds",FREQCOLUMN="f",ZL_REAL="ZLReal",ZL_IMAG="ZLImag",'
            "SMOOTHING=0,INTERPOLATE=0,REVERSE_TIME_ORDER={rev}"
        ),
        True,
    ),
    (
        "ZLONGIT BIN_CENTERED=1",
        (
            'W: ZLONGIT,ZREAL="imp.sdds=f+ZLReal",ZIMAG="imp.sdds=f+ZLImag",BIN_CENTERED=1,'
            "SMOOTHING=0,INTERPOLATE=0,REVERSE_TIME_ORDER={rev}"
        ),
        True,
    ),
    (
        "ZLONGIT default",
        (
            'W: ZLONGIT,ZREAL="imp.sdds=f+ZLReal",ZIMAG="imp.sdds=f+ZLImag",'
            "SMOOTHING=0,INTERPOLATE=0,REVERSE_TIME_ORDER={rev}"
        ),
        False,
    ),
)

T_ASYM = _ASYM_BINS * DT
T_ASYM_MIR = 2.0 * float(T_ASYM.mean()) - T_ASYM
T_SYM = _SYM_BINS * DT
T_SYM_MIR = 2.0 * float(T_SYM.mean()) - T_SYM

defect = False
for mode in modes():
    for label, template, bin_centered in ELEMENTS:
        # Control 1: externally mirrored asymmetric beam with REVERSE_TIME_ORDER=0 vs pair sum
        ref, _ = track(mode, template.format(rev=0), T_ASYM_MIR)
        ps = pair_sum_losses(T_ASYM_MIR, bin_centered=bin_centered)
        peak = float(np.max(np.abs(ref)))
        ps_err = float(np.max(np.abs(ref - ps)) / peak)
        if ps_err > TOL:
            sys.exit(f"{mode} {label}: external-mirror reference disagrees with pair sum ({ps_err:.3e})")

        # Control 2: symmetric bunch with REVERSE_TIME_ORDER=1 vs 0
        sym_ref, _ = track(mode, template.format(rev=0), T_SYM_MIR)
        sym_obs, _ = track(mode, template.format(rev=1), T_SYM)
        sym_err = float(np.max(np.abs(sym_obs - sym_ref)) / np.max(np.abs(sym_ref)))
        print(
            f"{mode} {label} symmetric control: max|err|/peak={sym_err:.3e} (expected 0)"
        )
        if sym_err > TOL:
            sys.exit(f"{mode} {label}: symmetric bunch control failed ({sym_err:.3e})")

        # Test: asymmetric bunch with REVERSE_TIME_ORDER=1 vs externally mirrored reference
        obs, log = track(mode, template.format(rev=1), T_ASYM)
        rel_err = float(np.max(np.abs(obs - ref)) / peak)
        zero_kicks = int(np.sum(obs == 0.0))
        warned = "Not all particles binned" in log
        print(
            f"{mode} {label} asymmetric REVERSE_TIME_ORDER=1: zero-kick particles={zero_kicks}/{len(T_ASYM)}, "
            f"max|err|/peak={rel_err:.6e}, warning={warned} "
            "(expected 0 dropped, err=0 vs externally mirrored beam)"
        )
        if mode == "serial" and not bin_centered:
            # Default ZLONGIT in serial uses tmean - nb*dt/2, which is symmetric about tmean.
            if rel_err > TOL:
                sys.exit(f"serial {label} control failed ({rel_err:.3e})")
        elif rel_err > TOL:
            defect = True

verdict(defect)
