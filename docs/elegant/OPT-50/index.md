---
title: "OPT-50: Radiation integrals of a negative-angle multi-segment LGBEND undo the internal π rotation after every segment"
hide:
  - toc
---

# OPT-50 — Radiation integrals of a negative-angle multi-segment LGBEND undo the internal π rotation after every segment

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [negative-angle setup, src/lgbend.c:405–423](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L405-L423)<br>[entrance rotation, src/lgbend.c:453–457](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L453-L457)<br>[partial-integration un-rotation, src/lgbend.c:659–664](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L659-L664)<br>[`determinePartialLgbendLinearMatrix`, src/lgbend.c:730–796](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L730-L796)<br>[`addLgbendRadiationIntegrals`, src/lgbend.c:896–933](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L896-L933)<br>[tilted LGBEND guard, src/lgbend.c:886–887](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L886-L887)<br>[radiation integrals, doc/elegant.tex:8556](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8556) |

For a negative-angle multi-segment LGBEND, twiss_output with radiation_integrals=1 applies the internal π coordinate rotation once at the magnet entrance but undoes it after every segment during partial-slice integration. Slices after the first segment are integrated in the unrotated frame, corrupting radiation integrals I₁–I₅ while tracking and exit dispersion remain mirror-symmetric. For a uniform 1.3 m, −0.12 rad two-segment LGBEND entered with dispersion η = −0.4 m and slope η′ = −0.03, Elegant writes I₁ = −1.849×10⁻³ m and I₅ = 8.343×10⁻⁵ m⁻¹ instead of the mirror-symmetric 5.354×10⁻² m and 9.962×10⁻⁵ m⁻¹; with K₂ = −4.000 m⁻³, I₂ also shifts from 1.117×10⁻² to 1.129×10⁻² m⁻¹. Positive-angle and single-segment negative-angle LGBENDs are unaffected.

Run `python OPT-50.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-50.py"

    [Download OPT-50.py](OPT-50.py)

    ```python
    """OPT-50: Radiation integrals of a negative-angle multi-segment LGBEND undo the internal π rotation after every segment

    For a negative-angle multi-segment LGBEND, twiss_output with radiation_integrals=1 applies the
    internal π coordinate rotation once at the magnet entrance but undoes it after every segment during
    partial-slice integration. Slices after the first segment are integrated in the unrotated frame,
    corrupting radiation integrals I₁–I₅ while tracking and exit dispersion remain mirror-symmetric.
    For a uniform 1.3 m, −0.12 rad two-segment LGBEND entered with dispersion η = −0.4 m and slope
    η′ = −0.03, Elegant writes I₁ = −1.849×10⁻³ m and I₅ = 8.343×10⁻⁵ m⁻¹ instead of the
    mirror-symmetric 5.354×10⁻² m and 9.962×10⁻⁵ m⁻¹; with K₂ = −4.000 m⁻³, I₂ also shifts from
    1.117×10⁻² to 1.129×10⁻² m⁻¹. Positive-angle and single-segment negative-angle LGBENDs are
    unaffected.

    The script runs `twiss_output` (`matched=0`, `radiation_integrals=1`) on a 1.3 m, ±0.12 rad LGBEND
    written as one segment and as two equal segments in serial (and 3-rank Pelegant with `--mpi`), for
    both uniform field (K₂ = 0) and K₂ = ±4 m⁻³. Mirror reflection (x → −x, θ → −θ, K₂ → −K₂, η → −η)
    leaves every radiation integral invariant; the positive-angle two-segment bend, both single-segment
    bends, and exact uniform-bend closed-form values serve as controls.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, run, verdict

    P_MEV = 3000.0
    LENGTH = 1.3
    ANGLE = 0.12
    BETA_X0, ALPHA_X0 = 3.2, 0.3
    BETA_Y0, ALPHA_Y0 = 2.8, -0.1
    ETA0, ETAP0 = 0.4, 0.03
    K2_TEST = 4.0


    def lgbend_config(n_segments: int, sign: int, k2: float) -> str:
        """One- or two-segment rectangular LGBEND configuration in ASCII SDDS."""
        ang = sign * ANGLE
        rho = LENGTH / ang
        chord = 2.0 * rho * math.sin(ang / 2.0)
        half = ang / 2.0
        k2_signed = sign * k2
        if n_segments == 1:
            segs = [
                {
                    "LONGIT_L": chord,
                    "ANGLE": ang,
                    "ENTRY_X": 0.0,
                    "ENTRY_ANGLE": half,
                    "EXIT_X": 0.0,
                    "EXIT_ANGLE": -half,
                    "K1": 0.0,
                    "K2": k2_signed,
                    "PREDRIFT": 0.0,
                    "POSTDRIFT": 0.0,
                    "ZEntry": 0.0,
                    "XEntry": 0.0,
                    "ZExit": chord,
                    "XExit": 0.0,
                    "ZVertex": chord / 2.0,
                    "XVertex": chord / 2.0 * math.tan(half),
                }
            ]
        else:
            segs = [
                {
                    "LONGIT_L": chord / 2.0,
                    "ANGLE": half,
                    "ENTRY_X": 0.0,
                    "ENTRY_ANGLE": half,
                    "EXIT_X": rho * (1.0 - math.cos(half)),
                    "EXIT_ANGLE": 0.0,
                    "K1": 0.0,
                    "K2": k2_signed,
                    "PREDRIFT": 0.0,
                    "ZEntry": 0.0,
                    "XEntry": 0.0,
                    "ZExit": chord,
                    "XExit": 0.0,
                    "ZVertex": chord / 2.0,
                    "XVertex": chord / 2.0 * math.tan(half),
                },
                {
                    "LONGIT_L": chord / 2.0,
                    "ANGLE": half,
                    "EXIT_X": 0.0,
                    "EXIT_ANGLE": -half,
                    "K1": 0.0,
                    "K2": k2_signed,
                    "POSTDRIFT": 0.0,
                },
            ]
        pages = "".join(
            f"{len(seg)}\n" + "".join(f"{k} {v:.17g}\n" for k, v in seg.items()) for seg in segs
        )
        return (
            "SDDS1\n&column name=ParameterName,type=string &end\n"
            "&column name=ParameterValue,type=double &end\n&data mode=ascii &end\n" + pages
        )


    def run_lgbend(mode: str, n_segments: int, sign: int, k2: float) -> dict[str, float]:
        cfg = lgbend_config(n_segments, sign, k2)
        lte = 'B: LGBEND,CONFIGURATION="bend.sdds",N_SLICES=64,OPTIMIZE_FSE=0\nBL: LINE=(B)\n'
        ele = (
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central_mev={P_MEV!r} &end\n"
            f"&twiss_output filename=twiss.sdds,matched=0,beta_x={BETA_X0!r},alpha_x={ALPHA_X0!r},"
            f"beta_y={BETA_Y0!r},alpha_y={ALPHA_Y0!r},eta_x={sign * ETA0!r},etap_x={sign * ETAP0!r},"
            "radiation_integrals=1 &end\n"
        )
        tw = run({"lattice.lte": lte, "run.ele": ele, "bend.sdds": cfg}, mode=mode, outputs=("twiss.sdds",))[
            "twiss.sdds"
        ]
        out = {k: float(tw[k][0]) for k in ("I1", "I2", "I3", "I4", "I5")}
        out["etax_out"] = float(tw[0, "etax"][-1])
        if not all(math.isfinite(v) for v in out.values()):
            sys.exit(f"{mode} nseg={n_segments} sign={sign} k2={k2}: nonfinite output")
        return out


    def analytic_uniform_i1_i2_i3() -> tuple[float, float, float]:
        """Closed-form uniform rectangular-bend I1, I2, I3 (hard-edge entrance slope kick included)."""
        h = ANGLE / LENGTH
        rho = 1.0 / h
        # Rectangular entrance face kicks dispersion slope by +eta0 * h * tan(angle / 2).
        etap_body = ETAP0 + ETA0 * h * math.tan(ANGLE / 2.0)
        # Inside sector body: eta(s) = eta0*cos(h*s) + etap_body*rho*sin(h*s) + rho*(1 - cos(h*s)).
        i1 = (
            ETA0 * math.sin(ANGLE)
            + etap_body * rho * (1.0 - math.cos(ANGLE))
            + rho * (ANGLE - math.sin(ANGLE))
        )
        i2 = LENGTH * h * h
        i3 = LENGTH * abs(h) ** 3
        return i1, i2, i3


    def main() -> None:
        defect = False
        i1_ana, i2_ana, i3_ana = analytic_uniform_i1_i2_i3()
        for mode in modes():
            # Controls: single-segment + and - bends are mirror-identical and match 2-segment + bend.
            s1_pos = run_lgbend(mode, 1, +1, 0.0)
            s1_neg = run_lgbend(mode, 1, -1, 0.0)
            s2_pos = run_lgbend(mode, 2, +1, 0.0)
            s2_neg = run_lgbend(mode, 2, -1, 0.0)

            for k in ("I1", "I2", "I3", "I4", "I5"):
                if not np.isclose(s1_pos[k], s1_neg[k], rtol=1e-12, atol=1e-15):
                    sys.exit(f"{mode} 1-segment mirror control failed on {k}")
            if not (
                np.isclose(s2_pos["I1"], i1_ana, rtol=1e-3)
                and np.isclose(s2_pos["I2"], i2_ana, rtol=1e-9)
                and np.isclose(s2_pos["I3"], i3_ana, rtol=1e-9)
                and np.isclose(s2_pos["I1"], s1_pos["I1"], rtol=1e-4)
                and np.isclose(s2_pos["I5"], s1_pos["I5"], rtol=1e-4)
            ):
                sys.exit(f"{mode} 2-segment positive control disagrees with 1-segment/analytic uniform bend")
            if not np.isclose(s2_neg["etax_out"], -s2_pos["etax_out"], rtol=1e-11):
                sys.exit(f"{mode} 2-segment negative exit dispersion broke mirror symmetry")

            print(
                f"{mode} control 1-seg (+/-) uniform: I1={s1_pos['I1']:.7g} m (analytic={i1_ana:.7g} m), "
                f"I5={s1_pos['I5']:.7g} 1/m"
            )
            print(
                f"{mode} 2-seg uniform negative bend: "
                f"I1 observed={s2_neg['I1']:.7g} m expected={s2_pos['I1']:.7g} m; "
                f"I5 observed={s2_neg['I5']:.7g} 1/m expected={s2_pos['I5']:.7g} 1/m; "
                f"etax_out={s2_neg['etax_out']:.7g} m (mirror of +{s2_pos['etax_out']:.7g} m)"
            )
            defect |= (
                abs(s2_neg["I1"] - s2_pos["I1"]) > 1e-3
                or abs(s2_neg["I5"] - s2_pos["I5"]) / s2_pos["I5"] > 1e-2
            )

            # Combined-function K2 != 0: I2 and I3 also shift for the 2-segment negative bend.
            k2_pos = run_lgbend(mode, 2, +1, K2_TEST)
            k2_neg = run_lgbend(mode, 2, -1, K2_TEST)
            if not np.isclose(k2_neg["etax_out"], -k2_pos["etax_out"], rtol=1e-11):
                sys.exit(f"{mode} 2-segment K2 negative exit dispersion broke mirror symmetry")
            print(
                f"{mode} 2-seg K2=-4 negative bend: "
                f"I1 observed={k2_neg['I1']:.7g} m expected={k2_pos['I1']:.7g} m; "
                f"I2 observed={k2_neg['I2']:.7g} 1/m expected={k2_pos['I2']:.7g} 1/m; "
                f"I3 observed={k2_neg['I3']:.7g} 1/m^2 expected={k2_pos['I3']:.7g} 1/m^2 "
                "(mirror invariance)"
            )
            defect |= (
                abs(k2_neg["I2"] - k2_pos["I2"]) / k2_pos["I2"] > 1e-3
                or abs(k2_neg["I3"] - k2_pos["I3"]) / k2_pos["I3"] > 1e-3
            )

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

