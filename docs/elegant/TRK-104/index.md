---
title: "TRK-104: CCBEND and LGBEND accept USE_RAD_DIST and ADD_OPENING_ANGLE but never apply them"
hide:
  - toc
---

# TRK-104 — CCBEND and LGBEND accept USE_RAD_DIST and ADD_OPENING_ANGLE but never apply them

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">known-limitation</span> [?](../../methodology.md#tags) |
| Source | [CCBEND parameter table, src/track_data.c:3849–3850](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3849-L3850)<br>[LGBEND parameter table, src/track_data.c:4057–4058](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4057-L4058)<br>[CCBEND radiation setup, src/ccbend.c:556–564](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L556-L564)<br>[CCBEND radiation kick, src/ccbend.c:1299–1318](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L1299-L1318)<br>[LGBEND radiation setup, src/lgbend.c:312–320](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L312-L320)<br>[CSBEND radiation setup, src/csbend.c:1346–1356](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L1346-L1356)<br>[parity note, src/gpu/PARITY-VALIDATION.md:573](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/gpu/PARITY-VALIDATION.md#L573)<br>[CCBEND radiation docs, doc/ccbend.tex:80–89](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ccbend.tex#L80-L89)<br>[LGBEND radiation docs, doc/lgbend.tex:25–34](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/lgbend.tex#L25-L34) |

`CCBEND` and `LGBEND` declare and document `USE_RAD_DIST` (stated to override `SYNCH_RAD` and `ISR` with photon-distribution radiation) and `ADD_OPENING_ANGLE`, yet neither element's tracking code reads either field. With `SYNCH_RAD=0` and `ISR=0`, enabling both options yields zero energy loss, zero momentum spread, and zero opening-angle kick; with `SYNCH_RAD=1` and `ISR=1`, output is bit-identical to Gaussian radiation with zero opening-angle spread. For 20 000 electrons at reference momentum p₀ = 10 000 mₑc in a 1.000 m, 0.1000 rad bend, Sands' formulas give mean fractional momentum offset ⟨δ⟩ = −1.879×10⁻⁵ and rms spread σδ = 1.200×10⁻⁵. `CSBEND` gives ⟨δ⟩ = −1.891×10⁻⁵, σδ = 1.210×10⁻⁵, and vertical slope spread σy′ = 5.759×10⁻¹⁰ rad, whereas `CCBEND` and `LGBEND` give zero.

Run `python TRK-104.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-104.py"

    [Download TRK-104.py](TRK-104.py)

    ```python
    """TRK-104: CCBEND and LGBEND accept USE_RAD_DIST and ADD_OPENING_ANGLE but never apply them

    `CCBEND` and `LGBEND` declare and document `USE_RAD_DIST` (stated to override `SYNCH_RAD` and `ISR`
    with photon-distribution radiation) and `ADD_OPENING_ANGLE`, yet neither element's tracking code
    reads either field. With `SYNCH_RAD=0` and `ISR=0`, enabling both options yields zero energy loss,
    zero momentum spread, and zero opening-angle kick; with `SYNCH_RAD=1` and `ISR=1`, output is
    bit-identical to Gaussian radiation with zero opening-angle spread. For 20 000 electrons at
    reference momentum p₀ = 10 000 mₑc in a 1.000 m, 0.1000 rad bend, Sands' formulas give mean
    fractional momentum offset ⟨δ⟩ = −1.879×10⁻⁵ and rms spread σδ = 1.200×10⁻⁵. `CSBEND` gives
    ⟨δ⟩ = −1.891×10⁻⁵, σδ = 1.210×10⁻⁵, and vertical slope spread σy′ = 5.759×10⁻¹⁰ rad, whereas
    `CCBEND` and `LGBEND` give zero.

    The script tracks 20 000 on-axis electrons (fixed seed) through a 1.0 m, 0.1 rad `CSBEND`,
    `CCBEND`, and single-segment `LGBEND` at p₀ = 10 000 mₑc in serial Elegant (and 3-rank Pelegant
    with `--mpi`). It compares ⟨δ⟩, σδ, and σy′ against Sands' radiation integrals for
    `SYNCH_RAD=0, ISR=0, USE_RAD_DIST=1, ADD_OPENING_ANGLE=1` and tests bit-equality between
    `USE_RAD_DIST=1, ADD_OPENING_ANGLE=1` and `0, 0` with Gaussian radiation enabled; `CSBEND` (with
    `ADD_OPENING_ANGLE` on and off) and Gaussian `CCBEND`/`LGBEND` runs serve as controls.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 10000.0
    LENGTH = 1.0
    ANGLE = 0.1
    RHO = LENGTH / ANGLE
    N_PART = 20000
    SEED = 987654321
    RE = 2.8179403205e-15  # classical electron radius (m), CODATA 2022
    LAMBDA_C = 3.8615926744e-13  # reduced Compton wavelength (m), CODATA 2022


    def sands_expected() -> tuple[float, float]:
        """Analytic mean energy loss <delta> and quantum rms spread sigma_delta for a uniform bend."""
        mean_d = -(2.0 / 3.0) * RE * P0**3 * LENGTH / (RHO * RHO)
        sigma_d = math.sqrt((55.0 / (24.0 * math.sqrt(3.0))) * RE * LAMBDA_C * P0**5 * LENGTH / RHO**3)
        return mean_d, sigma_d


    def lgbend_config() -> str:
        """Single-segment uniform rectangular LGBEND configuration in ASCII SDDS."""
        chord = 2.0 * RHO * math.sin(ANGLE / 2.0)
        half = ANGLE / 2.0
        seg = {
            "LONGIT_L": chord,
            "ANGLE": ANGLE,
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
            "ZVertex": chord / 2.0,
            "XVertex": chord / 2.0 * math.tan(half),
        }
        body = f"{len(seg)}\n" + "".join(f"{k} {v:.17g}\n" for k, v in seg.items())
        return (
            "SDDS1\n&column name=ParameterName,type=string &end\n"
            "&column name=ParameterValue,type=double &end\n&data mode=ascii &end\n" + body
        )


    def track_bend(
        mode: str,
        element: str,
        synch_rad: int,
        isr: int,
        use_rad_dist: int,
        add_opening: int,
    ) -> tuple[float, float, float, np.ndarray]:
        """Track N_PART identical on-axis electrons; return (<delta>, sigma_delta, sigma_yp, delta)."""
        common = (
            f"N_SLICES=32,INTEGRATION_ORDER=4,SYNCH_RAD={synch_rad},ISR={isr},"
            f"USE_RAD_DIST={use_rad_dist},ADD_OPENING_ANGLE={add_opening}"
        )
        files: dict[str, str] = {}
        if element == "CSBEND":
            lte = (
                f"B: CSBEND,L={LENGTH!r},ANGLE={ANGLE!r},EDGE1_EFFECTS=0,EDGE2_EFFECTS=0,{common}\n"
                "BL: LINE=(B)\n"
            )
        elif element == "CCBEND":
            lte = (
                f"B: CCBEND,L={LENGTH!r},ANGLE={ANGLE!r},OPTIMIZE_FSE=0,OPTIMIZE_DX=0,"
                f"EDGE_ORDER=0,{common}\nBL: LINE=(B)\n"
            )
        else:
            lte = f'B: LGBEND,CONFIGURATION="bend.sdds",OPTIMIZE_FSE=0,EDGE_ORDER=0,{common}\nBL: LINE=(B)\n'
            files["bend.sdds"] = lgbend_config()

        ele = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},"
            f"random_number_seed={SEED},output=out.sdds &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        beam = {
            "x": np.zeros(N_PART),
            "xp": np.zeros(N_PART),
            "y": np.zeros(N_PART),
            "yp": np.zeros(N_PART),
            "t": np.zeros(N_PART),
            "p": np.full(N_PART, P0),
            "particleID": np.arange(1, N_PART + 1),
        }
        files["lattice.lte"] = lte
        files["run.ele"] = ele
        out = particles(run(files, mode, {"beam.sdds": beam})["out.sdds"])
        if len(out["p"]) != N_PART:
            sys.exit(f"{mode} {element}: particles were lost")
        delta = out["p"] / P0 - 1.0
        yp = out["yp"]
        return float(np.mean(delta)), float(np.std(delta)), float(np.std(yp)), delta


    def main() -> None:
        defect = False
        exp_mean, exp_std = sands_expected()
        print(
            f"p0={P0:g} m_e c, L={LENGTH} m, ANGLE={ANGLE} rad, N={N_PART}; "
            f"Sands expected <delta>={exp_mean:.6e}, sigma_delta={exp_std:.6e}"
        )

        for mode in modes():
            # Controls: CSBEND honours USE_RAD_DIST override (with SYNCH_RAD=0, ISR=0) and ADD_OPENING_ANGLE.
            m_cs1, s_cs1, y_cs1, _ = track_bend(mode, "CSBEND", 0, 0, 1, 1)
            m_cs0, s_cs0, y_cs0, _ = track_bend(mode, "CSBEND", 0, 0, 1, 0)
            print(
                f"{mode} control CSBEND (0,0,1,1): <delta>={m_cs1:.6e} (ratio={m_cs1 / exp_mean:.4f}), "
                f"sigma_delta={s_cs1:.6e} (ratio={s_cs1 / exp_std:.4f}), sigma_yp={y_cs1:.3e}"
            )
            print(
                f"{mode} control CSBEND (0,0,1,0): <delta>={m_cs0:.6e} (ratio={m_cs0 / exp_mean:.4f}), "
                f"sigma_delta={s_cs0:.6e} (ratio={s_cs0 / exp_std:.4f}), sigma_yp={y_cs0:.3e}"
            )
            if (
                abs(m_cs1 / exp_mean - 1.0) > 0.04
                or abs(s_cs1 / exp_std - 1.0) > 0.04
                or y_cs1 <= 1e-10
                or y_cs0 != 0.0
            ):
                sys.exit(f"{mode} CSBEND control failed")

            # Defect cases: CCBEND and LGBEND ignore both USE_RAD_DIST and ADD_OPENING_ANGLE.
            for elem in ("CCBEND", "LGBEND"):
                m_ovr, s_ovr, y_ovr, _ = track_bend(mode, elem, 0, 0, 1, 1)
                _, _, y_on, d_on = track_bend(mode, elem, 1, 1, 1, 1)
                m_off, s_off, y_off, d_off = track_bend(mode, elem, 1, 1, 0, 0)
                max_diff = float(np.max(np.abs(d_on - d_off)))
                print(
                    f"{mode} {elem} (0,0,1,1): <delta>={m_ovr:.6e} sigma_delta={s_ovr:.6e} "
                    f"sigma_yp={y_ovr:.3e} expected ~({exp_mean:.4e}, {exp_std:.4e}, >0)"
                )
                print(
                    f"{mode} {elem} (1,1,1,1) vs (1,1,0,0): max|delta_diff|={max_diff:.3e}, "
                    f"sigma_yp={y_on:.3e} (expected >0 with ADD_OPENING_ANGLE=1); "
                    f"Gaussian control ratios=({m_off / exp_mean:.4f}, {s_off / exp_std:.4f})"
                )
                if abs(m_off / exp_mean - 1.0) > 0.04 or abs(s_off / exp_std - 1.0) > 0.04 or y_off != 0.0:
                    sys.exit(f"{mode} {elem} Gaussian ISR control failed")
                defect |= (
                    abs(m_ovr / exp_mean - 1.0) > 0.5
                    or abs(s_ovr / exp_std - 1.0) > 0.5
                    or y_ovr == 0.0
                    or y_on == 0.0
                    or max_diff == 0.0
                )

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

