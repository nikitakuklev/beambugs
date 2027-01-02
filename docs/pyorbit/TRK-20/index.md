---
title: "TRK-20: syncZ returns 0 when the synchronous energy gain exceeds the RF voltage"
hide:
  - toc
---

# TRK-20 — `syncZ` returns 0 when the synchronous energy gain exceeds the RF voltage

| | |
|---|---|
| Code | [PyORBIT](../index.md) · Tracking |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on PyORBIT commit [`db37736`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/db377365e58e), committed 2026-12-29 |
| Source | [`RFNode.py#L516-L527`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/rf_cavities/RFNode.py#L516-L527)<br>[`RFNode.py#L169-L185`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/rf_cavities/RFNode.py#L169-L185)<br>[`RFNode.py#L202-L223`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/rf_cavities/RFNode.py#L202-L223)<br>[`RFNode.py#L241-L262`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/rf_cavities/RFNode.py#L241-L262)<br>[`Harmonic_Cav.cc#L106-L113`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/src/orbit/RFCavities/Harmonic_Cav.cc#L106-L113) |

`BRhoDep_Harmonic_RFNode` raises the reference energy by the gain ΔEs that its magnetic-rigidity program demands and stores as the synchronous z the position where the cavity kick qV sin φ equals ΔEs, with q the charge number and V the voltage. When |ΔEs| > |qV| no such position exists, and `syncZ` returns z = 0 without a message, a value indistinguishable from a real synchronous position. For a gain of 120 keV per pass with 80 kV at a 30° RF phase, the node stores z = 0, where a proton falls 80 keV behind the reference on each pass; even one at the RF crest falls 40 keV behind. With 200 kV the stored z, −0.9542 m, is the true synchronous position.

Run `python TRK-20.py`.

??? example "Reproducer: TRK-20.py"

    [Download TRK-20.py](TRK-20.py)

    ```python
    """TRK-20: `syncZ` returns 0 when the synchronous energy gain exceeds the RF voltage

    `BRhoDep_Harmonic_RFNode` raises the reference energy by the gain ΔEs that its magnetic-rigidity program demands and stores as the synchronous z the position where the cavity kick qV sin φ equals ΔEs, with q the charge number and V the voltage. When |ΔEs| > |qV| no such position exists, and `syncZ` returns z = 0 without a message, a value indistinguishable from a real synchronous position. For a gain of 120 keV per pass with 80 kV at a 30° RF phase, the node stores z = 0, where a proton falls 80 keV behind the reference on each pass; even one at the RF crest falls 40 keV behind. With 200 kV the stored z, −0.9542 m, is the true synchronous position.

    The script programs a proton rigidity ramp that asks for 120 keV in one pass of `BRhoDep_Harmonic_RFNode` (harmonic 4, ZtoPhi = 2π/200 m⁻¹, 30° RF phase, below transition) and tracks protons placed at the stored synchronous z and at the RF crest. With 80 kV the largest kick is 80 keV, so no synchronous position exists and the node should refuse the program; it stores z = 0 instead and both protons fall behind. With 200 kV (control) the stored z is the analytic root of qV sin φ = ΔEs and the proton there keeps its energy relative to the reference.
    """

    import math
    import os

    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(_v, "1")

    from orbit.core.bunch import Bunch
    from orbit.rf_cavities import BRhoDep_Harmonic_RFNode

    ZTOPHI, H, GT = 2.0 * math.pi / 200.0, 4.0, 4.0  # rad per m of z, harmonic number, gamma_t
    PHASE = 30.0  # RF phase, deg
    KE0, GAIN = 0.5, 120e-6  # reference kinetic energy and programmed gain per pass, GeV
    KEV = 1e-6


    def brho(bunch, ke):
        # Rigidity of a unit-charge particle of kinetic energy ke, T m (pc = 0.299792458 Brho in GeV).
        m = bunch.mass()
        return math.sqrt(ke * (ke + 2.0 * m)) / 0.299792458


    def one_pass(voltage, zs):
        """Build the node at t = 0 (no gain), then track at t = 1, where the program asks for GAIN."""
        b = Bunch()
        b.charge(1.0)
        sync = b.getSyncParticle()
        sync.kinEnergy(KE0)
        sync.time(0.0)
        program = dict(
            gammaTrans=GT,
            RFHNum=H,
            n_tuple=1,
            time=(0.0, 1.0),
            BRho=(brho(b, KE0), brho(b, KE0 + GAIN)),
            RFVoltage=(voltage, voltage),
            RFPhase=(PHASE, PHASE),
        )
        node = BRhoDep_Harmonic_RFNode(ZTOPHI, program, b, 0.0, "rf")
        for z in zs:
            b.addParticle(0.0, 0.0, 0.0, 0.0, z, 0.0)
        sync.time(1.0)
        ke_before = sync.kinEnergy()
        node.trackBunch(b)
        return sync.z(), sync.kinEnergy() - ke_before, [b.dE(i) for i in range(b.getSize())]


    # The cavity kick is dE += q V sin(phi_RF - h ZtoPhi z) - dEs (Harmonic_Cav). A particle keeps its energy relative
    # to the reference where q V sin(phi) = dEs; below transition the stable root is phi = asin(dEs/(qV)), at
    # z = (phi_RF - phi)/(h ZtoPhi). The crest, the largest kick q V, is at phi = pi/2.
    z_crest = (math.radians(PHASE) - math.pi / 2.0) / (H * ZTOPHI)
    reproduced, control_ok = False, False
    for voltage in (200e-6, 80e-6):
        z_stored, gain, _ = one_pass(voltage, [])
        _, _, (de_stored, de_crest) = one_pass(voltage, [z_stored, z_crest])
        if GAIN <= voltage:
            z_root = (math.radians(PHASE) - math.asin(GAIN / voltage)) / (H * ZTOPHI)
            print(
                f"[control, V = {voltage / KEV:.0f} kV, gain {gain / KEV:.3f} keV] stored synchronous z observed {z_stored:+.6f} m, "
                f"expected {z_root:+.6f} m (root of qV sin(phi) = dEs); dE after the pass at the stored z {de_stored / KEV:+.6f} keV, expected 0"
            )
            control_ok = abs(z_stored - z_root) < 1e-9 and abs(de_stored) < 1e-12
        else:
            print(
                f"[V = {voltage / KEV:.0f} kV, gain {gain / KEV:.3f} keV] stored synchronous z observed {z_stored:+.6f} m, "
                f"expected none (largest kick qV = {voltage / KEV:.0f} keV < gain); dE after the pass at the stored z "
                f"{de_stored / KEV:+.6f} keV (qV sin(30 deg) - gain = {(voltage * 0.5 - GAIN) / KEV:+.6f}), at the crest z = {z_crest:+.6f} m "
                f"{de_crest / KEV:+.6f} keV (qV - gain = {(voltage - GAIN) / KEV:+.6f})"
            )
            reproduced = z_stored == 0.0 and abs(gain - GAIN) < 1e-12 and de_crest < -1e-6
    print("DEFECT REPRODUCED" if reproduced and control_ok else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-07</span> | main (`28df66018aeb`), source reading |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-sol`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | main (`1f7fce37f08f`), source, serial, CPU, double |

