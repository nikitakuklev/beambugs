---
title: "SCT-14: FORCE_MCS removes MATTER bremsstrahlung and electron recoil"
hide:
  - toc
---

# SCT-14 — FORCE_MCS removes MATTER bremsstrahlung and electron recoil

| | |
|---|---|
| Code | [Elegant](../index.md) · Scattering and pressure |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [branch selection, matter.c:107–141](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/matter.c#L107-L141)<br>[matter.c:185–205](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/matter.c#L185-L205)<br>[event draws, matter.c:238–242](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/matter.c#L238-L242)<br>[writeback, matter.c:250–255](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/matter.c#L250-L255)<br>[GPU fallback, gpu_ports_host.h:2674–2677](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/gpu/gpu_ports_host.h#L2674-L2677)<br>[`FORCE_MCS`, track_data.c:2159](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2159)<br>[forced multiple scattering, matter.tex:40–71](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/matter.tex#L40-L71)<br>[energy loss, matter.tex:73–77](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/matter.tex#L73-L77)<br>[energy options, track_data.c:2143–2144](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2143-L2144)<br>[matter.c:76–77](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/matter.c#L76-L77) |

Setting FORCE_MCS=1 in MATTER stops all bremsstrahlung and electron-recoil energy loss even when NUCLEAR_BREMSSTRAHLUNG and ELECTRON_RECOIL are enabled; the manual describes FORCE_MCS solely as an angular-scattering option with no effect above 0.001 radiation lengths. For 60000 electrons at momentum 2000 mₑc crossing hydrogen of 4×10⁻⁵ radiation lengths, the implemented photon rate predicts 56.92 emitting electrons (probability 1.856×10⁻²⁵ of none), yet 0 emit; with recoil added, all 20000 are expected to lose energy, yet 0 do. In lead of 0.002 radiation lengths, 463.5 of 10000 electrons are expected to emit a photon, yet 0 do. The deterministic ENERGY_DECAY loss is unaffected.

Run `python SCT-14.py` with [_elegant.py](../helpers/_elegant.py) and [_matter_model.py](../helpers/_matter_model.py) in the same directory.

??? example "Reproducer: SCT-14.py"

    [Download SCT-14.py](SCT-14.py)

    ```python
    """SCT-14: FORCE_MCS removes MATTER bremsstrahlung and electron recoil

    Setting FORCE_MCS=1 in MATTER stops all bremsstrahlung and electron-recoil energy loss even when
    NUCLEAR_BREMSSTRAHLUNG and ELECTRON_RECOIL are enabled; the manual describes FORCE_MCS solely as an
    angular-scattering option with no effect above 0.001 radiation lengths. For 60000 electrons at
    momentum 2000 mₑc crossing hydrogen of 4×10⁻⁵ radiation lengths, the implemented photon rate
    predicts 56.92 emitting electrons (probability 1.856×10⁻²⁵ of none), yet 0 emit; with recoil added,
    all 20000 are expected to lose energy, yet 0 do. In lead of 0.002 radiation lengths, 463.5 of 10000
    electrons are expected to emit a photon, yet 0 do. The deterministic ENERGY_DECAY loss is
    unaffected.

    The script tracks on-axis electrons at 2000 mₑc through thin hydrogen (4×10⁻⁵ radiation lengths)
    with bremsstrahlung alone and with bremsstrahlung and recoil, and through lead of 0.002 radiation
    lengths with bremsstrahlung, each with FORCE_MCS=0 and FORCE_MCS=1, and counts the electrons that
    lose energy. The expected counts follow from the source's own event rates and slice count; the
    FORCE_MCS=0 runs serve as the active-rate baseline, and a FORCE_MCS=1 run with ENERGY_DECAY=1 is the
    control showing that forced multiple scattering keeps the deterministic energy loss.
    """

    import numpy as np
    from _elegant import modes, verdict
    from _matter_model import gamma_loss, model, radiation_length, track

    SEED, P0 = 135791, 2000.0  # P0 in m_e c
    THRESHOLD = 1e-10  # gamma loss; a photon takes >= 2e-5 and a recoil >= 1e-8, rounding gives < 3e-13
    RHO_PB = 11350.0  # kg/m^3
    # Densities and lengths that give the radiation depths L/X0 = 4e-5 (thin, below the 1e-3 switch of
    # matter.c:107/133) and 2e-3 (thick, where the manual says FORCE_MCS has no effect).
    RHO_H = float(4e-5 * radiation_length(1, 1.0, 1.0))  # hydrogen, L = 1 m; X0 scales as 1/rho
    L_PB = float(2e-3 * radiation_length(82, 207.2, RHO_PB))

    CASES = (  # label, Z, A, rho, L, count, options
        ("thin H, bremsstrahlung", 1, 1.0, RHO_H, 1.0, 60000, "NUCLEAR_BREMSSTRAHLUNG=1"),
        ("thin H, bremsstrahlung + recoil", 1, 1.0, RHO_H, 1.0, 20000,
         "NUCLEAR_BREMSSTRAHLUNG=1,ELECTRON_RECOIL=1"),
        ("thick Pb, bremsstrahlung", 82, 207.2, RHO_PB, L_PB, 10000, "NUCLEAR_BREMSSTRAHLUNG=1"),
    )  # fmt: skip

    defect = False
    for mode in modes():
        for label, Z, A, rho, length, count, options in CASES:
            rates = model(Z, A, rho, length, P0)
            n = rates.sections
            recoil = rates.recoil if "RECOIL" in options else 0.0
            # The source's slices are independent Bernoulli trials with probabilities brems/n and
            # recoil/n, so P(no energy loss) = (1 - brems/n)^n (1 - recoil/n)^n.
            q0 = (1 - rates.brems / n) ** n * (1 - recoil / n) ** n
            expected, sigma = count * (1 - q0), np.sqrt(count * q0 * (1 - q0))
            # Near-certain loss (recoil case) has sigma ~ 0; allow at least one electron of slack.
            tolerance = 5 * max(sigma, 1.0)
            for force in (0, 1):
                element = (
                    f"L={length!r},Z={Z},A={A!r},RHO={rho!r},ENERGY_DECAY=0,{options},FORCE_MCS={force}"
                )
                out = track(mode, element, P0, SEED, count)
                losing = int(np.sum(gamma_loss(P0, out["p"]) > THRESHOLD))
                print(
                    f"{mode} {label} (L/X0={length / radiation_length(Z, A, rho):.3g}, slices={n}, "
                    f"photons {rates.brems:.6g}, recoils {recoil:.6g} per electron), "
                    f"FORCE_MCS={force}: electrons losing energy observed={losing} "
                    f"expected={expected:.2f}±{sigma:.2f}"
                )
                if force == 0 and abs(losing - expected) > tolerance:
                    raise SystemExit(f"{mode}: the FORCE_MCS=0 run misses the model's own event rate")
                if force == 1:
                    defect |= losing < expected - tolerance
            if "RECOIL" not in options:
                # Probability of no event in the whole ensemble under the model's rates.
                print(f"  P(no electron loses energy) = {q0**count:.4g}")
        # Control: the deterministic exponential loss of ENERGY_DECAY survives FORCE_MCS=1.
        element = f"L=1.0,Z=1,A=1.0,RHO={RHO_H!r},ENERGY_DECAY=1,FORCE_MCS=1"
        out = track(mode, element, P0, SEED, 1000)
        # gamma_out = gamma_in exp(-L/X0) (matter.c:105, 257).
        expected_loss = np.sqrt(1 + P0**2) * -np.expm1(-1.0 / radiation_length(1, 1.0, RHO_H))
        loss = gamma_loss(P0, out["p"])
        print(
            f"{mode} thin H, ENERGY_DECAY=1, FORCE_MCS=1 (control): gamma loss "
            f"observed=[{loss.min():.12g}, {loss.max():.12g}] expected={expected_loss:.12g}"
        )
        if not np.allclose(loss, expected_loss, rtol=1e-9, atol=0):
            raise SystemExit(f"{mode}: the ENERGY_DECAY control misses the exponential law")
    print("comparison: 5 sigma on the counts; control rtol=1e-9")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, serial |
| Found<br><small class="bb-scope">thick-target case</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-04</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, serial |
| Confirmed<br><small class="bb-scope">thick-target case</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |

