---
title: "OPT-17: CCBEND radiation integral I4 subtracts the sextupole-centering offset twice"
hide:
  - toc
---

# OPT-17 — CCBEND radiation integral I4 subtracts the sextupole-centering offset twice

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [shifts the particles by `dxOffset`, src/ccbend.c:623–624](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L623-L624)<br>[saves that x as `lastX`, src/ccbend.c:1294–1297](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L1294-L1297)<br>[`lastX` is flipped to the lab sign, src/ccbend.c:787–791](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L787-L791)<br>[`addCcbendRadiationIntegrals`, src/ccbend.c:1892–1893](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L1892-L1893)<br>[CCBEND multipole terms are defined in Cartesian coordinates, doc/ccbend.tex:3](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ccbend.tex#L3)<br>[`In` is the nth radiation integral, doc/elegant.tex:8556](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8556)<br>[`OPTIMIZE_DX` defaults to 1, src/track_data.c:3853](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3853) |

With sextupole component K₂ and default `OPTIMIZE_DX=1`, Elegant's `twiss_output` evaluates CCBEND radiation integral I₄ with gradient K₁ + K₂(x − Δx) (K₁ is quadrupole gradient), although x is already measured from the axis shifted by Δx, and reverses Δx for negative bends. Both a bend and its mirror image (opposite angle and K₂) get wrong, unequal I₄. In a 73.60 m, 3 GeV ring of 32 one-meter CCBENDs with K₂ = 3 m⁻³ (Δx = 12.26 mm), Elegant writes horizontal damping partitions Jₓ = 1.035 and 0.5606 and emittances 351.5 and 648.8 nm, against Jₓ = 0.9251 and 393.2 nm (with rectangular faces). Their I₄ differ by 0.5850 m⁻¹ (4K₂ΔxI₁ = 0.5859 m⁻¹).

Run `python OPT-17.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-17.py"

    [Download OPT-17.py](OPT-17.py)

    ```python
    """OPT-17: CCBEND radiation integral I4 subtracts the sextupole-centering offset twice

    With sextupole component K₂ and default `OPTIMIZE_DX=1`, Elegant's `twiss_output` evaluates CCBEND
    radiation integral I₄ with gradient K₁ + K₂(x − Δx) (K₁ is quadrupole gradient), although x is
    already measured from the axis shifted by Δx, and reverses Δx for negative bends. Both a bend and
    its mirror image (opposite angle and K₂) get wrong, unequal I₄. In a 73.60 m, 3 GeV ring of 32
    one-meter CCBENDs with K₂ = 3 m⁻³ (Δx = 12.26 mm), Elegant writes horizontal damping partitions
    Jₓ = 1.035 and 0.5606 and emittances 351.5 and 648.8 nm, against Jₓ = 0.9251 and 393.2 nm (with
    rectangular faces). Their I₄ differ by 0.5850 m⁻¹ (4K₂ΔxI₁ = 0.5859 m⁻¹).

    The script runs serial Elegant `twiss_output` with radiation integrals on a CCBEND with K2 and on
    its mirror image (negative angle and K2, mirrored entrance dispersion), then on a ring of such
    CCBENDs and the mirrored ring. A mirrored magnet with mirrored dispersion has the same radiation
    integrals; the other integrals, the tunes and the optimized offset printed with VERBOSE=1 are equal
    in each pair and serve as controls. Because a mirror-symmetric wrong subtraction could satisfy
    mirror equality while keeping both signs wrong, the script also checks each single-magnet I4 against
    classical synchrotron-radiation loss tracked along the dispersion orbit, using a tolerance of
    0.25·(2K₂ΔxI₁) above the separate rectangular-face contribution. With OPTIMIZE_DX=0, which sets the
    offset to zero, the single-magnet pair agrees.
    """

    import re
    import sys

    import numpy as np
    from _elegant import particles, run, verdict

    P_MEV = 3000.0  # reference momentum, MeV/c
    P0 = P_MEV / 0.51099906  # reference momentum, units of m_e c
    OFFSETS = np.linspace(-2e-3, 2e-3, 5)  # momentum offsets of the tracked dispersion orbit
    RTOL = 1e-10

    # Single magnet: entered with fixed optics; mirroring flips the sign of eta and eta'.
    SINGLE = {"L": 1.3, "ANGLE": 0.12, "K1": 0.05, "K2": 4.0}
    START = "beta_x=3.2, alpha_x=0.3, beta_y=2.8, alpha_y=-0.1"
    ETA0, ETAP0 = 0.4, 0.03

    # Ring: 16 FODO cells with two 1 m CCBENDs each, 2*pi/32 per bend, K2 = 3 m^-3, at 3 GeV.
    N_BENDS = 32
    RING = {"L": 1.0, "ANGLE": 2 * np.pi / N_BENDS, "K1": 0.0, "K2": 3.0}


    def bend(p, sign, optimize_dx):
        # Mirror image in x: the dipole field and the sextupole term change sign, K1 does not.
        return (
            f"B: CCBEND,L={p['L']!r},ANGLE={sign * p['ANGLE']!r},K1={p['K1']!r},"
            f"K2={sign * p['K2']!r},N_SLICES=256,OPTIMIZE_DX={optimize_dx},VERBOSE=1"
        )


    def twiss(p, sign, optimize_dx, ring):
        """Twiss parameters and the optimized offset dx of the (first) CCBEND."""
        if ring:
            lattice = (
                "F: QUAD,L=0.3,K1=2.4\nG: QUAD,L=0.3,K1=-2.4\nD: DRIF,L=0.5\nE: DRIF,L=0.5\n"
                f"{bend(p, sign, optimize_dx)}\nC: LINE=(F,D,B,E,G,D,B,E)\n"
                f"BL: LINE=({N_BENDS // 2}*C)\n"
            )
            matched = "matched=1"
        else:
            lattice = f"{bend(p, sign, optimize_dx)}\nBL: LINE=(B)\n"
            matched = f"matched=0, {START}, eta_x={sign * ETA0!r}, etap_x={sign * ETAP0!r}"
        commands = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central_mev={P_MEV!r} &end\n"
            f"&twiss_output filename=twiss.sdds, {matched}, radiation_integrals=1 &end\n"
        )
        result = run({"lattice.lte": lattice, "run.ele": commands}, outputs=("twiss.sdds",))
        found = re.findall(r"optimized: FSE=\S+, dx=(\S+),", result["log"])
        dx = float(found[0]) if found else 0.0
        table = result["twiss.sdds"]
        names = ["I1", "I2", "I3", "I4", "I5", "nux", "Jx", "ex0"]
        return {k: float(table[k][0]) for k in names}, dx


    def tracked_i4(p, sign, i2):
        """I4 from classical synchrotron-radiation loss tracked along the dispersion orbit.

        A particle launched at (eta, eta') * delta loses momentum proportional to (1 + delta)^2 times
        the integral of h^2 along its trajectory, whose logarithmic derivative is I4 / I2. Hence
        I4 = I2 * (d ln(loss) / d delta - 2), independent of the Twiss radiation-integral routine.
        """
        lattice = f"{bend(p, sign, 1)},SYNCH_RAD=1\nBL: LINE=(B)\n"
        commands = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central_mev={P_MEV!r},"
            " output=out.sdds &end\n&run_control &end\n&sdds_beam input=beam.sdds &end\n&track &end\n"
        )
        beam = {
            "x": sign * ETA0 * OFFSETS,
            "xp": sign * ETAP0 * OFFSETS,
            "p": P0 * (1 + OFFSETS),
            "particleID": np.arange(1, len(OFFSETS) + 1),
        }
        out = particles(
            run({"lattice.lte": lattice, "run.ele": commands}, beams={"beam.sdds": beam})["out.sdds"]
        )
        loss = 1 + OFFSETS - out["p"] / P0
        slope = np.polynomial.polynomial.polyfit(
            OFFSETS, np.log(loss / loss[len(OFFSETS) // 2]), 4
        )[1]
        return float(i2 * (slope - 2))


    def fmt(values):
        return "[" + ", ".join(f"{v:.10g}" for v in values) + "]"


    defect = False
    controls = ["I1", "I2", "I3", "I5", "nux"]
    for label, p, ring in (("single magnet", SINGLE, False), ("ring", RING, True)):
        pos, dx_pos = twiss(p, 1, 1, ring)
        neg, dx_neg = twiss(p, -1, 1, ring)
        print(f"{label} optimized offset dx (m): bend={dx_pos:.12g} mirror={dx_neg:.12g}")
        print(
            f"{label} control I1, I2, I3, I5, nux: bend={fmt([pos[k] for k in controls])}"
            f" mirror={fmt([neg[k] for k in controls])}"
        )
        same = all(np.isclose(pos[k], neg[k], rtol=RTOL, atol=1e-15) for k in controls)
        if not same or not np.isclose(dx_pos, dx_neg, rtol=RTOL) or dx_pos == 0:
            sys.exit(
                f"{label}: the mirror pair differs in geometry or linear optics: invalid comparison."
            )
        # The mirror image has the same I4; the doubled subtraction gives the positive bend
        # K1 + K2 (x - dx) and the mirror K1 + K2 (x + dx), so the I4 pair differs by
        # 4 K2 dx sum(ds eta h cos(atan x')) ~ 4 K2 dx I1 (cos(atan x') is within 0.2% of 1 here).
        print(f"{label} I4 (1/m): bend={pos['I4']:.12g} mirror={neg['I4']:.12g}")
        print(f"{label} I4 mirror - bend: observed={neg['I4'] - pos['I4']:.10g} expected=0")
        print(f"{label} 4*K2*dx*I1 = {4 * p['K2'] * dx_pos * pos['I1']:.10g} 1/m")
        defect |= not np.isclose(pos["I4"], neg["I4"], rtol=RTOL, atol=1e-15)
        if ring:
            print(f"{label} Jx: bend={pos['Jx']:.10g} mirror={neg['Jx']:.10g}")
            print(f"{label} ex0 (m): bend={pos['ex0']:.10g} mirror={neg['ex0']:.10g}")
        else:
            # Mirror equality alone also holds if both signs subtract dxOffset, so compare each
            # single-magnet I4 with tracked classical radiation loss. The tolerance, 0.25 * (2 K2 dx I1),
            # exceeds the separate missing rectangular-face term (4.7e-4 1/m here).
            tol = 0.25 * 2 * p["K2"] * dx_pos * pos["I1"]
            for name, sign, value in (("bend", 1, pos), ("mirror", -1, neg)):
                wanted = tracked_i4(p, sign, value["I2"])
                print(
                    f"{label} {name} I4 (1/m): observed={value['I4']:.10g}"
                    f" tracked loss={wanted:.10g} tolerance={tol:.3g}"
                )
                defect |= abs(value["I4"] - wanted) > tol
            # Control: OPTIMIZE_DX=0 leaves dx = 0, and the mirror pair agrees again.
            pos0, _ = twiss(p, 1, 0, ring)
            neg0, _ = twiss(p, -1, 0, ring)
            print(
                f"{label} control OPTIMIZE_DX=0 I4 (1/m): bend={pos0['I4']:.12g}"
                f" mirror={neg0['I4']:.12g}"
            )
            if not np.isclose(pos0["I4"], neg0["I4"], rtol=RTOL, atol=1e-15):
                sys.exit("The OPTIMIZE_DX=0 mirror pair differs: the offset is not the only cause.")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gemini-4-argon-medium`</span> |  | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |

