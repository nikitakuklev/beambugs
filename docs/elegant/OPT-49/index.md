---
title: "OPT-49: bunched_beam use_moments_output_values=1 generates the beam from the moments at the exit of the first element"
hide:
  - toc
---

# OPT-49 — bunched_beam use_moments_output_values=1 generates the beam from the moments at the exit of the first element

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`runMomentsOutput`, src/moments.c:649–656](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/moments.c#L649-L656)<br>[`getMoments`, src/moments.c:1208–1224](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/moments.c#L1208-L1224)<br>[`generate_bunch`, src/bunched_beam.c:1453–1455](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/bunched_beam.c#L1453-L1455)<br>[`dumpBeamMoments`, src/moments.c:270–275](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/moments.c#L270-L275)<br>[`prepareMomentsArray`, src/moments.c:927–930](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/moments.c#L927-L930)<br>[bunched_beam, doc/elegant.tex:1300–1304](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L1300-L1304)<br>[sdds_beam / bunched_beam, doc/elegant.tex:1507–1511](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L1507-L1511) |

With use_moments_output_values=1, bunched_beam generates the bunch at the beamline entrance from the covariance and centroid at the exit of the first element instead of the entrance equilibrium moments. In a 1500 MeV ring starting with a 1.2 m CSBEND, the generated horizontal rms size σₓ is 4.229 mm and covariance σ₁₂ is 3.937×10⁻⁶ m instead of the entrance equilibrium 3.185 mm and 2.549×10⁻⁶ m established by solving the one-turn Lyapunov equation. Starting with a 0.3 m KQUAD flips σ₁₂ to −4.133×10⁻⁶ m instead of +4.122×10⁻⁶ m, and the moments_output _BEG_ row also writes the first element's exit centroid (c₅ = 1.200 m at s = 0). Starting with a zero-length element such as MARK gives matching entrance moments.

Run `python OPT-49.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-49.py"

    [Download OPT-49.py](OPT-49.py)

    ```python
    """OPT-49: bunched_beam use_moments_output_values=1 generates the beam from the moments at the exit of the first element

    With use_moments_output_values=1, bunched_beam generates the bunch at the beamline entrance from the
    covariance and centroid at the exit of the first element instead of the entrance equilibrium
    moments. In a 1500 MeV ring starting with a 1.2 m CSBEND, the generated horizontal rms size σₓ is
    4.229 mm and covariance σ₁₂ is 3.937×10⁻⁶ m instead of the entrance equilibrium 3.185 mm and
    2.549×10⁻⁶ m established by solving the one-turn Lyapunov equation. Starting with a 0.3 m KQUAD
    flips σ₁₂ to −4.133×10⁻⁶ m instead of +4.122×10⁻⁶ m, and the moments_output _BEG_ row also writes
    the first element's exit centroid (c₅ = 1.200 m at s = 0). Starting with a zero-length element such
    as MARK gives matching entrance moments.

    The script runs `moments_output` (`matched=1`, `equilibrium=1`, `radiation=1`,
    `output_at_each_step=1`, `matrix_output`) followed by `bunched_beam` with
    `use_moments_output_values=1`, `symmetrize=1` and 40,000 particles in a 1500 MeV, 12-cell coupled
    storage ring in serial (and 3-rank Pelegant with `--mpi`). It solves the discrete Lyapunov equation
    Σ = R Σ Rᵀ + D directly from the exported one-turn transfer and diffusion matrices as an independent
    oracle for the entrance equilibrium moments, then compares the generated bunch and the `_BEG_` row
    across three ring starting points: a 1.2 m CSBEND, a 0.3 m KQUAD, and a zero-length MARK control.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P_MEV = 1500.0
    N_PART = 40000
    SEED = 98765


    def build_lattice(start_kind: str) -> str:
        angle = 2.0 * math.pi / 24.0
        base = (
            "QF: KQUAD,L=0.3,K1=1.4,N_KICKS=8,SYNCH_RAD=1,ISR=1\n"
            "QD: KQUAD,L=0.3,K1=-1.35,N_KICKS=8,SYNCH_RAD=1,ISR=1\n"
            "QDR: KQUAD,L=0.3,K1=-1.35,TILT=0.05,N_KICKS=8,SYNCH_RAD=1,ISR=1\n"
            f"B: CSBEND,L=1.2,ANGLE={angle!r},E1={angle / 2!r},E2={angle / 2!r},"
            "N_SLICES=16,SYNCH_RAD=1,ISR=1\n"
            "D: DRIF,L=0.5\n"
            "M0: MARK\n"
            "RF: RFCA,L=0,VOLT=1.5e6,FREQ=500e6,PHASE=170\n"
        )
        if start_kind == "BEND":
            return (
                base
                + "CELL: LINE=(B,D,QF,D,B,D,QD,D)\n"
                + "CELLR: LINE=(B,D,QF,D,B,D,QDR,D)\n"
                + "BL: LINE=(CELLR,11*CELL,RF)\n"
            )
        if start_kind == "MARK":
            return (
                base
                + "CELL: LINE=(B,D,QF,D,B,D,QD,D)\n"
                + "CELLR: LINE=(B,D,QF,D,B,D,QDR,D)\n"
                + "BL: LINE=(M0,CELLR,11*CELL,RF)\n"
            )
        return (
            base
            + "C1: LINE=(QF,D,B,D,QDR,D,B,D)\n"
            + "CQ: LINE=(QF,D,B,D,QD,D,B,D)\n"
            + "BL: LINE=(C1,11*CQ,RF)\n"
        )


    def run_ring(mode: str, start_kind: str) -> dict[str, float]:
        lte = build_lattice(start_kind)
        ele = (
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central_mev={P_MEV!r},"
            f"random_number_seed={SEED} &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&moments_output filename=mom.sdds,matched=1,equilibrium=1,radiation=1,"
            "output_at_each_step=1,matrix_output=mmat.sdds &end\n"
            f"&bunched_beam bunch=bun.sdds,n_particles_per_bunch={N_PART},"
            "distribution_type[0]=gaussian,gaussian,gaussian,"
            "distribution_cutoff[0]=6,6,6,symmetrize=1,"
            "use_moments_output_values=1 &end\n"
            "&track &end\n"
        )
        res = run(
            {"lattice.lte": lte, "run.ele": ele},
            mode=mode,
            outputs=("mom.sdds", "mmat.sdds", "bun.sdds"),
        )
        mom, mmat, bun = res["mom.sdds"], res["mmat.sdds"], res["bun.sdds"]

        # Independent equilibrium covariance at the beamline entrance via the discrete Lyapunov
        # equation Sigma = R Sigma R^T + D, vectorized as (I - R kron R) vec(Sigma) = vec(D).
        r_mat = np.array(
            [[float(mmat[0, f"R{i + 1}{j + 1}"][0]) for j in range(6)] for i in range(6)],
            dtype=float,
        )
        d_mat = np.array(
            [[float(mmat[0, f"D{i + 1}{j + 1}"][0]) for j in range(6)] for i in range(6)],
            dtype=float,
        )
        s_lyap = np.linalg.solve(np.eye(36) - np.kron(r_mat, r_mat), d_mat.reshape(36)).reshape(6, 6)

        p = particles(bun)
        x = p["x"]
        xp = p["xp"]
        y = p["y"]
        out = {
            "bun_sx": float(np.std(x)),
            "bun_sy": float(np.std(y)),
            "bun_s12": float(np.mean((x - np.mean(x)) * (xp - np.mean(xp)))),
            "bun_cx": float(np.mean(x)),
            "beg_sx": float(mom[0, "s1"][0]),
            "beg_sy": float(mom[0, "s3"][0]),
            "beg_s12": float(mom[0, "s12"][0]),
            "beg_c1": float(mom[0, "c1"][0]),
            "beg_c5": float(mom[0, "c5"][0]),
            "row1_sx": float(mom[0, "s1"][1]),
            "row1_sy": float(mom[0, "s3"][1]),
            "row1_s12": float(mom[0, "s12"][1]),
            "row1_c1": float(mom[0, "c1"][1]),
            "row1_c5": float(mom[0, "c5"][1]),
            "lyap_sx": math.sqrt(float(s_lyap[0, 0])),
            "lyap_sy": math.sqrt(float(s_lyap[2, 2])),
            "lyap_s12": float(s_lyap[0, 1]),
        }
        if not all(math.isfinite(v) for v in out.values()):
            sys.exit(f"{mode} {start_kind}: nonfinite moments output")
        # Check that _BEG_ covariance matches our independent Lyapunov equilibrium solution.
        if not (
            np.isclose(out["beg_sx"], out["lyap_sx"], rtol=1e-7)
            and np.isclose(out["beg_sy"], out["lyap_sy"], rtol=1e-7)
            and np.isclose(out["beg_s12"], out["lyap_s12"], rtol=1e-7)
        ):
            sys.exit(f"{mode} {start_kind}: _BEG_ moments disagree with Lyapunov equilibrium oracle")
        return out


    def main() -> None:
        defect = False
        for mode in modes():
            # Control: zero-length MARK first -> entrance and first-element exit coincide.
            m_ctrl = run_ring(mode, "MARK")
            if not (
                np.isclose(m_ctrl["bun_sx"], m_ctrl["lyap_sx"], rtol=1e-6)
                and np.isclose(m_ctrl["bun_s12"], m_ctrl["lyap_s12"], rtol=1e-4)
                and abs(m_ctrl["beg_c5"]) < 1e-12
            ):
                sys.exit(f"{mode} MARK control: generated bunch disagrees with entrance equilibrium")
            print(
                f"{mode} MARK control: bunch sx={m_ctrl['bun_sx']:.7g} m, "
                f"s12={m_ctrl['bun_s12']:.7g} m (expected Lyapunov sx={m_ctrl['lyap_sx']:.7g} m, "
                f"s12={m_ctrl['lyap_s12']:.7g} m); _BEG_ c5={m_ctrl['beg_c5']:.6g} m"
            )

            # Trigger 1: 1.2 m CSBEND first.
            b_res = run_ring(mode, "BEND")
            print(
                f"{mode} CSBEND-first: bunch sx={b_res['bun_sx']:.7g} m "
                f"(expected={b_res['lyap_sx']:.7g} m, row1={b_res['row1_sx']:.7g} m), "
                f"s12={b_res['bun_s12']:.7g} m (expected={b_res['lyap_s12']:.7g} m, "
                f"row1={b_res['row1_s12']:.7g} m), cx={b_res['bun_cx']:.7g} m "
                f"(row1 c1={b_res['row1_c1']:.7g} m); _BEG_ c5={b_res['beg_c5']:.6g} m (expected=0)"
            )
            defect |= (
                abs(b_res["bun_sx"] - b_res["lyap_sx"]) / b_res["lyap_sx"] > 1e-2
                or abs(b_res["bun_s12"] - b_res["lyap_s12"]) / abs(b_res["lyap_s12"]) > 1e-2
                or abs(b_res["beg_c5"]) > 1e-3
            )

            # Trigger 2: 0.3 m KQUAD first (reverses sign of s12).
            q_res = run_ring(mode, "QUAD")
            print(
                f"{mode} KQUAD-first: bunch s12={q_res['bun_s12']:.7g} m "
                f"(expected={q_res['lyap_s12']:.7g} m, row1={q_res['row1_s12']:.7g} m); "
                f"_BEG_ c5={q_res['beg_c5']:.6g} m (expected=0)"
            )
            defect |= (
                abs(q_res["bun_s12"] - q_res["lyap_s12"]) / abs(q_res["lyap_s12"]) > 1e-2
                or abs(q_res["beg_c5"]) > 1e-3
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

