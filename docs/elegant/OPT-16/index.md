---
title: "OPT-16: CCBEND and LGBEND radiation integral I4 omit the rectangular-edge terms"
hide:
  - toc
---

# OPT-16 — CCBEND and LGBEND radiation integral I4 omit the rectangular-edge terms

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`addCcbendRadiationIntegrals`, slice sum, src/ccbend.c:1863–1903](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L1863-L1903)<br>[`addLgbendRadiationIntegrals`, slice sum, src/lgbend.c:924–931](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L924-L931)<br>[`incrementRadIntegrals`, CCBEND branch, src/twiss.cc:3095–3106](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L3095-L3106)<br>[LGBEND branch, src/twiss.cc:3107–3127](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L3107-L3127)<br>[`etaK1_rhoAve`, src/twiss.cc:3286](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L3286)<br>[small-kl branch, src/twiss.cc:3303](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L3303)<br>[`I4 = I2/rho*etaAve - 2*length*etaK1_rhoAve`, src/twiss.cc:3337](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L3337)<br>[CCBEND description, doc/ccbend.tex:1–4](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ccbend.tex#L1-L4)<br>[LGBEND description, doc/lgbend.tex:1–5](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/lgbend.tex#L1-L5)<br>[src/ccbend.c:528, 533, 625, 727](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L625)<br>[`In` is the nth radiation integral, doc/elegant.tex:8556](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8556) |

Across all fringe models (`FRINGEMODEL` = −1, 0 and 1), Elegant's `twiss_output` omits the rectangular-face contributions to CCBEND and LGBEND radiation integral I₄. For a uniform bend with curvature h, bend angle θ, yaw angle ψ and face dispersions η₁ and η₂, the face terms are −h²[η₁ tan(θ/2 − ψ) + η₂ tan(θ/2 + ψ)]. A 1.3 m, 0.12 rad unyawed CCBEND or uniform LGBEND entered with η = 0.4 m and η′ = 0.03 gives 4.562×10⁻⁴ m⁻¹ instead of −1.331×10⁻⁵ m⁻¹. In a 73.60 m, 3 GeV CCBEND ring, the horizontal damping partition is 0.8707 instead of 1.003 and the natural emittance is 441.7 nm instead of 383.2 nm, 15.26% high.

Run `python OPT-16.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-16.py"

    [Download OPT-16.py](OPT-16.py)

    ```python
    """OPT-16: CCBEND and LGBEND radiation integral I4 omit the rectangular-edge terms

    Across all fringe models (`FRINGEMODEL` = −1, 0 and 1), Elegant's `twiss_output` omits the
    rectangular-face contributions to CCBEND and LGBEND radiation integral I₄. For a uniform bend with
    curvature h, bend angle θ, yaw angle ψ and face dispersions η₁ and η₂, the face terms are
    −h²[η₁ tan(θ/2 − ψ) + η₂ tan(θ/2 + ψ)]. A 1.3 m, 0.12 rad unyawed CCBEND or uniform LGBEND entered
    with η = 0.4 m and η′ = 0.03 gives 4.562×10⁻⁴ m⁻¹ instead of −1.331×10⁻⁵ m⁻¹. In a 73.60 m, 3 GeV
    CCBEND ring, the horizontal damping partition is 0.8707 instead of 1.003 and the natural emittance
    is 441.7 nm instead of 383.2 nm, 15.26% high.

    The script runs serial Elegant `twiss_output` with radiation integrals on one constant-field CCBEND,
    one uniform single-segment LGBEND, and the equivalent rectangular CSBEND (edge angles of half the
    bend angle), whose I4 is Elegant's analytic sector-bend formula including the edge terms; a fourth
    case moves the CSBEND's entrance-edge dispersion kick into the starting dispersion slope, which
    keeps the body's dispersion and removes both edge terms. It then compares the horizontal damping
    partition and natural emittance of a ring of CCBENDs with those of the same ring built from the
    equivalent CSBENDs. The horizontal tune, I2 and the single-magnet exit dispersion are controls
    showing that the magnets have the same linear optics.
    """

    import sys

    import numpy as np
    from _elegant import run, verdict

    P_MEV = 3000.0  # reference momentum, MeV/c

    # Single magnet: 1.3 m long, bending 0.12 rad, entered with fixed optics and dispersion.
    L1, THETA1 = 1.3, 0.12
    START = "beta_x=3.2, alpha_x=0.3, beta_y=2.8, alpha_y=-0.1"
    ETA0, ETAP0 = 0.4, 0.03  # entrance dispersion (m) and slope

    # Ring: 16 FODO cells with two 1 m bends each, 2*pi/32 per bend, at 3 GeV.
    N_BENDS = 32
    L_RING, THETA_RING = 1.0, 2 * np.pi / N_BENDS


    def ccbend(length, angle):
        return f"B: CCBEND,L={length!r},ANGLE={angle!r},N_SLICES=128"


    def csbend(length, angle, e1, e2):
        # Rectangular magnet: each pole face is rotated by half the bend angle relative to the sector.
        return (
            f"B: CSBEND,L={length!r},ANGLE={angle!r},E1={e1!r},E2={e2!r},N_SLICES=128,"
            "EXPAND_HAMILTONIAN=0"
        )


    def lgbend_config(length, angle):
        """Single-segment uniform rectangular LGBEND configuration in ASCII SDDS."""
        rho = length / angle
        chord = 2 * rho * np.sin(angle / 2)
        half = angle / 2
        params = {
            "LONGIT_L": chord,
            "ANGLE": angle,
            "ENTRY_X": 0.0,
            "ENTRY_ANGLE": half,
            "EXIT_X": 0.0,
            "EXIT_ANGLE": -half,
            "K1": 0.0,
            "K2": 0.0,
            "PREDRIFT": 0.0,
            "POSTDRIFT": 0.0,
            "ZEntry": 0.0,
            "XEntry": 0.0,
            "ZExit": chord,
            "XExit": 0.0,
            "ZVertex": chord / 2,
            "XVertex": chord / 2 * np.tan(half),
        }
        body = f"{len(params)}\n" + "".join(f"{k} {v:.17g}\n" for k, v in params.items())
        return (
            "SDDS1\n&column name=ParameterName,type=string &end\n"
            "&column name=ParameterValue,type=double &end\n&data mode=ascii &end\n" + body
        )


    def twiss(bend, line, start, extra_files=None):
        """Twiss parameters and columns of one run; `start` is empty for a periodic solution."""
        if start:
            lattice = f"{bend}\nBL: LINE=(B)\n"
            matched = f"matched=0, {start}"
        else:
            lattice = (
                "F: QUAD,L=0.3,K1=2.4\nG: QUAD,L=0.3,K1=-2.4\nD: DRIF,L=0.5\nE: DRIF,L=0.5\n"
                f"{bend}\nC: LINE=(F,D,B,E,G,D,B,E)\nBL: LINE=({N_BENDS // 2}*C)\n"
            )
            matched = "matched=1"
        commands = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central_mev={P_MEV!r} &end\n"
            f"&twiss_output filename=twiss.sdds, {matched}, radiation_integrals=1 &end\n"
        )
        files = {"lattice.lte": lattice, "run.ele": commands, **(extra_files or {})}
        return run(files, outputs=("twiss.sdds",))["twiss.sdds"]


    def par(table, name):
        return float(table[name][0])


    def fmt(values):
        return "[" + ", ".join(f"{v:.10g}" for v in np.atleast_1d(values)) + "]"


    defect = False
    h = THETA1 / L1
    start = f"{START}, eta_x={ETA0!r}, etap_x={ETAP0!r}"
    cc = twiss(ccbend(L1, THETA1), "BL", start)
    lg = twiss(
        'B: LGBEND,CONFIGURATION="bend.sdds",N_SLICES=64,OPTIMIZE_FSE=0',
        "BL",
        start,
        {"bend.sdds": lgbend_config(L1, THETA1)},
    )
    cs = twiss(csbend(L1, THETA1, THETA1 / 2, THETA1 / 2), "BL", start)
    # Body only: the entrance edge kicks the dispersion slope by eta0*h*tan(E1); starting a sector
    # body with that slope gives the same body dispersion without either edge term of I4.
    body_start = f"{START}, eta_x={ETA0!r}, etap_x={float(ETAP0 + ETA0 * h * np.tan(THETA1 / 2))!r}"
    body = twiss(csbend(L1, THETA1, 0.0, 0.0), "BL", body_start)

    eta_cc = float(cc[0, "etax"][-1])
    eta_lg = float(lg[0, "etax"][-1])
    eta_cs = float(cs[0, "etax"][-1])
    print(
        f"single magnet control, exit dispersion (m): CCBEND={eta_cc:.12g}"
        f" LGBEND={eta_lg:.12g} CSBEND={eta_cs:.12g}"
    )
    if abs(eta_cc - eta_cs) > 1e-9 or abs(eta_lg - eta_cs) > 1e-9:
        sys.exit("The CCBEND/LGBEND and rectangular CSBEND differ in linear optics: invalid comparison.")
    # The edge terms of I4 (CSBEND formula in twiss.cc): -h^2 (eta_1 tan E1 + eta_2 tan E2), with
    # eta_1, eta_2 the dispersion at the entrance and exit faces and E1 = E2 = theta/2 here.
    edge = -(h**2) * np.tan(THETA1 / 2) * (ETA0 + eta_cs)
    print(
        f"single magnet CSBEND edge terms: with edges - body only = {par(cs, 'I4') - par(body, 'I4'):.10g}"
        f" 1/m, formula -h^2 tan(theta/2) (eta1 + eta2) = {edge:.10g} 1/m"
    )
    # For K1 = K2 = 0 the CCBEND and LGBEND slice sums give I4 = h^2 I1: the body term alone.
    print(
        f"single magnet CCBEND: I4={par(cc, 'I4'):.10g} 1/m, h^2*I1={h**2 * par(cc, 'I1'):.10g} 1/m,"
        f" CSBEND body only={par(body, 'I4'):.10g} 1/m"
    )
    print(
        f"single magnet CCBEND I4 (1/m): observed={par(cc, 'I4'):.10g} expected={par(cs, 'I4'):.10g}"
    )
    print(
        f"single magnet LGBEND I4 (1/m): observed={par(lg, 'I4'):.10g} expected={par(cs, 'I4'):.10g}"
    )
    # The CCBEND/LGBEND body sum has a persistent chord-measure/frame bias, plus finite-slice
    # endpoint terms. Its uniform-field limit is the sector-body value times L/chord.
    # Here the body bias is about 6e-4 relative; adding the faces alone leaves about
    # 2.06% error in the small net I4. The missing-face contribution is much larger.
    defect |= abs(par(cc, "I4") - par(cs, "I4")) > 0.5 * abs(edge)
    defect |= abs(par(lg, "I4") - par(cs, "I4")) > 0.5 * abs(edge)

    ring_cc = twiss(ccbend(L_RING, THETA_RING), "BL", "")
    ring_cs = twiss(csbend(L_RING, THETA_RING, THETA_RING / 2, THETA_RING / 2), "BL", "")
    controls = ["nux", "I2"]
    print(
        f"ring control nux, I2: CCBEND={fmt([par(ring_cc, k) for k in controls])}"
        f" CSBEND={fmt([par(ring_cs, k) for k in controls])}"
    )
    if abs(par(ring_cc, "nux") - par(ring_cs, "nux")) > 1e-8:
        sys.exit("The CCBEND and CSBEND rings differ in horizontal tune: invalid comparison.")
    names = ["I4", "Jx", "ex0"]
    observed = [par(ring_cc, k) for k in names]
    expected = [par(ring_cs, k) for k in names]
    print(f"ring I4 (1/m), Jx, ex0 (m): observed={fmt(observed)} expected={fmt(expected)}")
    print(f"ring ex0 observed/expected = {observed[2] / expected[2]:.6g}")
    defect |= abs(observed[1] - expected[1]) > 0.01
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |
| Confirmed<br><small class="bb-scope">LGBEND face terms and FRINGEMODEL/YAW</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed<br><small class="bb-scope">LGBEND face terms</small> | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |

