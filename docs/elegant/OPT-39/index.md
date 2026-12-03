---
title: "OPT-39: quantumLifetime's default two-dimensional lifetime is NaN at zero dispersion and infinite at small dispersion"
hide:
  - toc
---

# OPT-39 — quantumLifetime's default two-dimensional lifetime is NaN at zero dispersion and infinite at small dispersion

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-28 on Elegant commit [`5643c5b`](https://github.com/rtsoliday/elegant/commit/5643c5b1344e), committed 2026-11-16 |
| Source | [elegantTools/quantumLifetime.c:236–240](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/elegantTools/quantumLifetime.c#L236-L240)<br>[:286–306](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/elegantTools/quantumLifetime.c#L286-L306)<br>[:311–312](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/elegantTools/quantumLifetime.c#L311-L312)<br>[:317–325](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/elegantTools/quantumLifetime.c#L317-L325)<br>[mdbmth/gaussQuad.c:65–117](https://github.com/rtsoliday/SDDS/blob/b756d7609e191b4fa2a649e5f9d6bc1e9c5b0100/mdbmth/gaussQuad.c#L65-L117)<br>[doc/elegant.tex:9683–9703](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/doc/elegant.tex#L9683-L9703)<br>[9730–9733](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/doc/elegant.tex#L9730-L9733)<br>[doc/elegant.tex:9760–9763](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/doc/elegant.tex#L9760-L9763) |

`quantumLifetime`'s default two-dimensional calculation writes NaN at every scanned aperture of a location without dispersion, as in any vertical scan of a planar ring, and exits normally without a warning; with small nonzero dispersion it writes an infinite lifetime and stops the scan. The manual's integral is finite: without dispersion it equals τ exp(n²/2)/n², with n the aperture in rms beam sizes and τ the plane's damping time, and quadrature, which the program matches at large dispersion, gives it otherwise. In a 3.000 GeV/c ring, vertical apertures of n = 5.500, 6.000 and 6.500 should last 6.132 min, 1.522 h and 29.52 h; rolling one dipole by 0.1000 mrad, for 46.01 µm vertical dispersion, makes the first infinite instead of 6.116 min.

Run `python OPT-39.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-39.py"

    [Download OPT-39.py](OPT-39.py)

    ```python
    """OPT-39: quantumLifetime's default two-dimensional lifetime is NaN at zero dispersion and infinite at small dispersion

    `quantumLifetime`'s default two-dimensional calculation writes NaN at every scanned aperture of a location without dispersion, as in any vertical scan of a planar ring, and exits normally without a warning; with small nonzero dispersion it writes an infinite lifetime and stops the scan. The manual's integral is finite: without dispersion it equals τ exp(n²/2)/n², with n the aperture in rms beam sizes and τ the plane's damping time, and quadrature, which the program matches at large dispersion, gives it otherwise. In a 3.000 GeV/c ring, vertical apertures of n = 5.500, 6.000 and 6.500 should last 6.132 min, 1.522 h and 29.52 h; rolling one dipole by 0.1000 mrad, for 46.01 µm vertical dispersion, makes the first infinite instead of 6.116 min.

    Setup: the `quantumLifetime` program of the Elegant build on `PATH`; the script runs it on the
    ring's Twiss output.

    The script builds a 3 GeV/c ring of 16 FODO cells, writes its matched Twiss parameters and
    radiation integrals with elegant, and scans the aperture at the ring's first marker from 5.5 to
    6.5 rms beam sizes with quantumLifetime's default calculation. It scans the vertical plane of
    the planar ring, without dispersion, and of the same ring with one dipole rolled by 0.1 mrad,
    and compares each lifetime with the manual's integral evaluated by Gauss–Legendre quadrature
    and, without dispersion, in closed form. The horizontal scan at the same marker, where the
    dispersion is large, is the control.
    """

    import math
    import os
    import shutil
    import subprocess
    import sys
    import tempfile
    from pathlib import Path

    import numpy as np
    import pysdds
    from _elegant import TIMEOUT, RunFailure, verdict

    RATIO = 0.01  # -emittanceRatio, kappa = eps_y/eps_x
    ROLL = 1e-4  # rad, TILT of one dipole for the small-dispersion case
    SIGMAS = (5.5, 6.0, 6.5)  # scanned half-apertures in rms beam sizes sigma_T
    RTOL = 1e-3  # control agreement; the program's quadrature tolerance is 1e-4 per panel


    def lattice(roll):
        # 16 FODO cells of 8.8 m with two 1.5 m sector bends each (2 pi in total); `roll` rotates the
        # first bend of the first cell about the beam axis, which adds vertical dispersion.
        angle = 2 * math.pi / 32
        return (
            "OBS: MARK\n"
            "D: DRIF,L=1.2\n"
            f"B: SBEN,L=1.5,ANGLE={angle!r}\n"
            f"BR: SBEN,L=1.5,ANGLE={angle!r},TILT={roll!r}\n"
            "QF: QUAD,L=0.25,K1=0.7\n"
            "QD: QUAD,L=0.5,K1=-0.7\n"
            "CELL: LINE=(OBS,QF,D,B,D,QD,D,B,D,QF)\n"
            "FIRST: LINE=(OBS,QF,D,BR,D,QD,D,B,D,QF)\n"
            "RING: LINE=(FIRST,15*CELL)\n"
        )


    TWISS = (
        '&run_setup lattice="ring.lte",use_beamline=RING,p_central_mev=3000 &end\n'
        '&twiss_output filename="ring.twi",matched=1,radiation_integrals=1 &end\n'
    )


    def scan(roll, plane, sigmas):
        """Twiss values at the first OBS, the scan output and quantumLifetime's stderr.

        The aperture range is set from the rms beam size sigma_T at OBS that the manual defines, so
        elegant runs first; quantumLifetime then runs with its default (two-dimensional) calculation
        and default lifetime limit of 7 days.
        """
        if "RPN_DEFNS" not in os.environ:
            sys.exit("Set RPN_DEFNS to the defns.rpn file of SDDS (see the elegant installation).")
        for program in ("elegant", "quantumLifetime"):
            if shutil.which(program) is None:
                sys.exit(f"{program} must be on PATH.")
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        with tempfile.TemporaryDirectory(prefix="elegant-repro-") as tmp:
            work = Path(tmp)
            (work / "ring.lte").write_text(lattice(roll))
            (work / "twiss.ele").write_text(TWISS)

            def native(argv):
                done = subprocess.run(
                    argv,
                    cwd=work,
                    env=env,
                    capture_output=True,
                    text=True,
                    timeout=TIMEOUT,
                    check=False,
                )
                if done.returncode:
                    raise RunFailure(argv[0], done.returncode, done.stdout + done.stderr)
                return done

            native(["elegant", "twiss.ele"])
            twi = pysdds.read(work / "ring.twi")
            par = {p.name: float(p.data[0]) for p in twi.parameters if p.name in PARAMETERS}
            row = list(twi.col("ElementName").data[0]).index("OBS")  # the program uses the first
            optics = {
                "beta": float(twi.col(f"beta{plane}").data[0][row]),
                "eta": float(twi.col(f"eta{plane}").data[0][row]),
                **par,
            }
            sigma = sizes(optics, plane)
            begin, end = (s * sigma["sigma_T"] for s in (sigmas[0], sigmas[-1]))
            done = native(
                [
                    "quantumLifetime",
                    "ring.twi",
                    "ring.ql",
                    f"-plane={plane}",
                    f"-emittanceRatio={RATIO!r}",
                    f"-scanAperture=location=OBS,begin={begin!r},end={end!r},points={len(sigmas)}",
                ]
            )
            out = pysdds.read(work / "ring.ql")
        written = {p.name: p.data[0] for p in out.parameters}
        for ours, theirs in (("sigma_M", "SigmaM"), ("sigma_T", "SigmaT")):
            if not math.isclose(sigma[ours], float(written[theirs]), rel_tol=1e-12):
                sys.exit(f"{plane}: {theirs} differs from the manual's beam size; inputs differ")
        apertures = np.asarray(out.col("aperture").data[0], dtype=float)
        lifetimes = np.asarray(out.col("quantumLifetime").data[0], dtype=float)
        return optics, sigma, apertures, lifetimes, done.stderr.strip()


    PARAMETERS = ("ex0", "Sdelta0", "taux", "tauy", "taudelta")


    def sizes(o, plane):
        """Emittance partition and beam sizes of the manual."""
        # eps_x = ex0/(1 + kappa taux/tauy), eps_y = kappa eps_x; sigma_M = sqrt(eps beta),
        # sigma_T = sqrt(sigma_M^2 + (eta sigma_delta)^2).
        eps_x = o["ex0"] / (1 + RATIO * o["taux"] / o["tauy"])
        eps = eps_x if plane == "x" else RATIO * eps_x
        sigma_m = math.sqrt(eps * o["beta"])
        return {"sigma_M": sigma_m, "sigma_T": math.hypot(sigma_m, o["eta"] * o["Sdelta0"])}


    def expected(o, plane, aperture):
        """Two-dimensional lifetime of the manual (Chao, PAC 1977) by Gauss-Legendre quadrature.

        1/tau_q = n^4 exp(-n^2/2) int_{-x/y}^{1/(xy)} (u + x/y)(1/y - x u)
                  ((a_b + a_d x^2)/y + (a_d - a_b) x u) exp(-(n u y)^2/2) du,
        n = A/sigma_T, x = |eta| sigma_delta/sigma_M, y = sqrt(1 + x^2), a_b = 1/tau_plane,
        a_d = 1/taudelta. With z = n y u the Gaussian has unit width; the integrand is below
        exp(-450) beyond |z| = 30, so the range is cut there and split into unit panels.
        """
        sigma = sizes(o, plane)
        tau = o["taux"] if plane == "x" else o["tauy"]
        a_b, a_d = 1 / tau, 1 / o["taudelta"]
        n = aperture / sigma["sigma_T"]
        x = abs(o["eta"]) * o["Sdelta0"] / sigma["sigma_M"]
        y = math.hypot(1, x)
        lo, hi = max(-n * x, -30.0), (min(n / x, 30.0) if x else 30.0)
        edges = np.linspace(lo, hi, math.ceil(hi - lo) + 1)
        nodes, weights = np.polynomial.legendre.leggauss(32)
        half = np.diff(edges)[:, None] / 2
        z = (edges[:-1, None] + half + half * nodes).ravel()
        u = z / (n * y)
        f = (u + x / y) * (1 / y - x * u) * ((a_b + a_d * x * x) / y + (a_d - a_b) * x * u)
        integral = float(np.sum((half * weights).ravel() * f * np.exp(-(z**2) / 2))) / (n * y)
        lifetime = 1 / (n**4 * math.exp(-(n**2) / 2) * integral)
        if x == 0:
            # x -> 0: y -> 1 and the integrand tends to a_b u exp(-n^2 u^2/2) on [0, inf), whose
            # integral is a_b/n^2, so tau_q = tau exp(n^2/2)/n^2.
            closed = tau * math.exp(n**2 / 2) / n**2
            if not math.isclose(lifetime, closed, rel_tol=1e-12):
                sys.exit("quadrature misses the zero-dispersion closed form")
        return lifetime, n, x


    def report(label, roll, plane):
        o, sigma, apertures, lifetimes, stderr = scan(roll, plane, SIGMAS)
        print(
            f"{label}: {plane}-plane at OBS, ex0={o['ex0']:.6g} m, Sdelta0={o['Sdelta0']:.6g}, "
            f"tau{plane}={o[f'tau{plane}']:.6g} s, taudelta={o['taudelta']:.6g} s, beta={o['beta']:.6g} m, "
            f"eta={o['eta']:.6g} m, sigma_T={sigma['sigma_T'] * 1e6:.4f} um; "
            f"{len(lifetimes)} of {len(SIGMAS)} points written; stderr={stderr!r}"
        )
        results = []
        for aperture, observed in zip(apertures, lifetimes, strict=True):
            value, n, x = expected(o, plane, aperture)
            how = "closed form tau exp(n^2/2)/n^2" if x == 0 else "Gauss-Legendre quadrature"
            error = f"; relative error={observed / value - 1:+.2e}" if math.isfinite(observed) else ""
            print(
                f"  A={aperture * 1e3:.6f} mm (n={n:.4f}, x={x:.4g}): lifetime observed={observed:.7g} s "
                f"expected={value:.7g} s ({how} of the manual's integral){error}"
            )
            results.append((observed, value))
        return results, stderr


    control, _ = report("planar ring (control)", 0.0, "x")
    if len(control) != len(SIGMAS) or not all(
        math.isclose(obs, exp, rel_tol=RTOL) for obs, exp in control
    ):
        sys.exit(
            "control: the two-dimensional lifetime misses the quadrature; the comparison is invalid"
        )
    flat, _ = report("planar ring", 0.0, "y")
    rolled, warning = report(f"one dipole rolled by {ROLL * 1e3:g} mrad", ROLL, "y")
    print(
        f"comparison: control within rtol={RTOL:g}; defect: every planar vertical point NaN and the "
        "rolled ring's first point infinite, each against a finite expectation"
    )
    verdict(
        len(flat) == len(SIGMAS)
        and all(math.isnan(obs) and math.isfinite(exp) for obs, exp in flat)
        and math.isinf(rolled[0][0])
        and math.isfinite(rolled[0][1])
    )

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial |

