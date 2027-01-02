---
title: "SCT-23: moments_output IBS rotates the coupled diffusion tensor with transposed eigenvectors"
hide:
  - toc
---

# SCT-23 — moments_output IBS rotates the coupled diffusion tensor with transposed eigenvectors

| | |
|---|---|
| Code | [Elegant](../index.md) · Scattering and pressure |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`diagonalization_matrix_3x3`, moments.c:1227–1335](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/moments.c#L1227-L1335)<br>[moments.c:1536–1540](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/moments.c#L1536-L1540)<br>[moments.c:1603–1607](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/moments.c#L1603-L1607)<br>[moments.c:1612–1636](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/moments.c#L1612-L1636)<br>[`accumulateRadiationMatrices`, compute_matrices.c:418–440](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L418-L440)<br>[`ibs_iterations`, elegant.tex:5894–5901](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L5894-L5901)<br>[elegant.tex:5921–5925](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L5921-L5925) |

With ibs_iterations, moments_output transforms each element's intrabeam-scattering (IBS) diffusion out of the beam-frame momentum covariance principal axes with the transposed eigenvector matrix, mapping a momentum ellipsoid tilted by angle φ to diffusion tilted by −φ. Because a ROTATE pair around a drift is the identity map and Kubo–Oide diffusion transforms covariantly with the beam, equilibrium moments are frame-invariant. In a 524.8 m ring at 1.5 GeV/c with 1 nC, wrapping every drift in ±45° ROTATE pairs shifts IBS mode emittance e₂ from 21.00 to 20.77 pm (−1.086%) and e₁ by +0.1601%. Without rotated frames this weakly coupled ring differs by under 10⁻⁵, and diagonal momentum covariances are unaffected.

Run `python SCT-23.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: SCT-23.py"

    [Download SCT-23.py](SCT-23.py)

    ```python
    """SCT-23: moments_output IBS rotates the coupled diffusion tensor with transposed eigenvectors

    With ibs_iterations, moments_output transforms each element's intrabeam-scattering (IBS) diffusion
    out of the beam-frame momentum covariance principal axes with the transposed eigenvector matrix,
    mapping a momentum ellipsoid tilted by angle φ to diffusion tilted by −φ. Because a ROTATE pair
    around a drift is the identity map and Kubo–Oide diffusion transforms covariantly with the beam,
    equilibrium moments are frame-invariant. In a 524.8 m ring at 1.5 GeV/c with 1 nC, wrapping every
    drift in ±45° ROTATE pairs shifts IBS mode emittance e₂ from 21.00 to 20.77 pm (−1.086%) and e₁ by
    +0.1601%. Without rotated frames this weakly coupled ring differs by under 10⁻⁵, and diagonal
    momentum covariances are unaffected.

    The script runs moments_output with radiation and IBS (automatic Coulomb logarithm, 30 iterations)
    on a 128-cell, 524.8 m FODO ring at 1.5 GeV/c with a 1 nC bunch and a 1 mrad quadrupole roll, in
    three equivalent descriptions: plain, and with every drift wrapped in a ROTATE pair of ±45° and of
    ±90°. Since a ROTATE pair around a drift is the identity map, every description has the plain
    ring's equilibrium mode emittances and rms sizes at the ring end, outside the rotated frames. The
    controls are the radiation-only emittances of all descriptions and the ±90° wrap, which the
    transposition leaves exact because the eigenvectors of a beam turned by 90° are still the
    coordinate axes.
    """

    import numpy as np
    from _elegant import run, verdict

    P_MEV, CHARGE, VOLT, CELLS = 1500.0, 1e-9, 1e6, 128  # MeV/c, C, V, FODO cells
    ITERATIONS = 30  # IBS iterations; 60 change the IBS emittances by less than 2e-7 relative


    def lattice(phase, wrap):
        """128 FODO cells (QF rolled by 1 mrad), two SBENDs per cell closing 2 pi; with `wrap` (rad)
        every drift is DW = (ROTATE +wrap, drift, ROTATE -wrap), which leaves the optics unchanged."""
        drift = "D"
        rotate = ""
        if wrap is not None:
            drift = "DW"
            rotate = f"RP: ROTATE,TILT={wrap!r}\nRM: ROTATE,TILT={-wrap!r}\nDW: LINE=(RP,D,RM)\n"
        return (
            f"Q: CHARGE,TOTAL={CHARGE!r}\n"
            "D: DRIF,L=0.4\n"
            "QF: QUAD,L=0.25,K1=0.8,TILT=0.001\n"
            "QD: QUAD,L=0.25,K1=-0.7\n"
            f"B: SBEN,L=1,ANGLE={np.pi / CELLS!r}\n"
            f"RF: RFCA,VOLT={VOLT!r},FREQ=500e6,PHASE={phase!r}\n"
            f"{rotate}"
            f"CELL: LINE=(QF,{drift},B,{drift},QD,{drift},B,{drift})\n"
            f"RING: LINE=(Q,{CELLS}*CELL,RF)\n"
        )


    def moments(phase, wrap, iterations):
        """Mode emittances (e1, e2, e3) and rms sizes (x, y, s, delta) at the end of the ring, outside
        every ROTATE pair, from the last moments_output page, and the twiss parameters."""
        commands = (
            f'&run_setup lattice="ring.lte", use_beamline="RING", p_central_mev={P_MEV!r}, '
            "default_order=2 &end\n"
            '&twiss_output filename="ring.twi", matched=1, radiation_integrals=1 &end\n'
            '&moments_output filename="ring.mom", radiation=1, equilibrium=1, '
            f"ibs_iterations={iterations} &end\n"
        )
        out = run(
            {"ring.lte": lattice(phase, wrap), "run.ele": commands}, outputs=("ring.mom", "ring.twi")
        )
        mom, twi = out["ring.mom"], out["ring.twi"]
        par = {p.name: p.data for p in mom.parameters}
        e = np.array([par[f"e{i}"][-1] for i in (1, 2, 3)], dtype=float)
        last = mom.n_pages - 1
        sizes = np.array([mom[last, f"s{i}"][-1] for i in (1, 3, 5, 6)], dtype=float)
        return e, sizes, {p.name: p.data[0] for p in twi.parameters}


    # The RF phase balancing the radiation loss U0 above transition is 180 deg - asin(U0/V).
    _, _, tw = moments(180.0, None, 0)
    u0 = float(tw["U0"]) * 1e6  # eV per turn
    phase = float(180 - np.degrees(np.arcsin(u0 / VOLT)))
    print(f"ring: U0={u0 / 1e3:.6f} keV/turn, RF phase {phase:.10f} deg")

    cases = {
        "plain": None,
        "drifts wrapped in +-45 deg": np.pi / 4,
        "drifts wrapped in +-90 deg": np.pi / 2,
    }
    radiation, ibs, sizes = {}, {}, {}
    for name, wrap in cases.items():
        radiation[name] = moments(phase, wrap, 0)[0]
        ibs[name], sizes[name], _ = moments(phase, wrap, ITERATIONS)
        print(
            f"{name}: radiation-only (e1, e2, e3) = {np.array2string(radiation[name], precision=10)} m"
        )
        print(f"  IBS (e1, e2, e3) = {np.array2string(ibs[name], precision=10)} m; rms (x, y, s, delta) "
              f"at the ring end = {np.array2string(sizes[name], precision=10)}")  # fmt: skip

    # A ROTATE pair around a drift is the identity map, and the Kubo-Oide diffusion of a Gaussian beam
    # is covariant under a rotation R of the coordinates (K(R F R^T) = R K(F) R^T for the beam-frame
    # momentum covariance F), so every description has the plain ring's equilibrium moments.
    plain = ibs["plain"]
    for name in cases:
        if not np.allclose(radiation[name], radiation["plain"], rtol=1e-6, atol=0):
            raise SystemExit(
                f"control: radiation-only emittances of '{name}' differ from the plain ring's"
            )
    if not np.all(plain > radiation["plain"]):
        raise SystemExit("control: IBS does not increase the plain ring's emittances")
    control = ibs["drifts wrapped in +-90 deg"]
    if not (
        np.allclose(control, plain, rtol=1e-6, atol=0)
        and np.allclose(sizes["drifts wrapped in +-90 deg"], sizes["plain"], rtol=1e-6, atol=0)
    ):
        raise SystemExit("control: the +-90 deg wrap changes the IBS emittances")
    observed = ibs["drifts wrapped in +-45 deg"]
    rel = (observed / plain - 1) * 100
    for i in range(3):
        print(f"+-45 deg wrap, IBS e{i + 1}: observed={observed[i]:.6e} m expected={plain[i]:.6e} m "
              f"(plain ring, frame invariance; {rel[i]:+.4g}%)")  # fmt: skip
    size_rel = (sizes["drifts wrapped in +-45 deg"] / sizes["plain"] - 1) * 100
    for i, name in enumerate(("x", "y", "s", "delta")):
        print(
            f"+-45 deg wrap, IBS rms {name} at the ring end: observed/expected - 1 = {size_rel[i]:+.4g}%"
        )
    print("comparison: radiation-only emittances and the +-90 deg control rtol=1e-6; defect needs the "
          "+-45 deg IBS e2 and rms y to differ from the plain ring's by more than 0.1%")  # fmt: skip
    verdict(bool(abs(rel[1]) > 0.1 and abs(size_rel[1]) > 0.1))

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-05</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-05</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, serial |

