---
title: "COL-68: A disabled insert_sceffects, ignore_elements or transmute_elements command with clear set still deletes prior specifications"
hide:
  - toc
---

# COL-68 — A disabled insert_sceffects, ignore_elements or transmute_elements command with clear set still deletes prior specifications

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Source | [src/insertSCeffects.cc:135–141](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/insertSCeffects.cc#L135-L141)<br>[src/ignoreElements.c:93–99](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ignoreElements.c#L93-L99)<br>[src/transmuteElements.c:84–90](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/transmuteElements.c#L84-L90)<br>[doc/elegant.tex:4723–4724](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L4723-L4724)<br>[doc/elegant.tex:4485–4486](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L4485-L4486)<br>[doc/elegant.tex:8161–8162](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8161-L8162) |

When `insert_sceffects` sets `clear = 1` with `disable = 1`, or `ignore_elements` or `transmute_elements` sets `clear_all = 1` with `disable = 1`, Elegant deletes all earlier specifications even though the manual states that a nonzero `disable` ignores the command. All three setup routines clear before checking `disable`, silently removing prior specifications while exiting with status 0. In a 1.000 m ring with a 0.8000 nC bunch, a disabled `insert_sceffects` with `clear = 1` drops the SCMULT and reduces the peak linear slope kick from 2.379×10⁻⁴ to 0. In a 2.300 m quadrupole doublet, disabled `ignore_elements` or `transmute_elements` with `clear_all = 1` shifts the horizontal focusing term R₂₁ from +0.6243 m⁻¹ to −0.2759 m⁻¹; disabled commands without clear preserve prior specifications.

Run `python COL-68.py` with [_elegant.py](../helpers/_elegant.py) and [_scinsert.py](../helpers/_scinsert.py) in the same directory.

??? example "Reproducer: COL-68.py"

    [Download COL-68.py](COL-68.py)

    ```python
    """COL-68: A disabled insert_sceffects, ignore_elements or transmute_elements command with clear set still deletes prior specifications

    When `insert_sceffects` sets `clear = 1` with `disable = 1`, or `ignore_elements` or `transmute_elements` sets `clear_all = 1` with `disable = 1`, Elegant deletes all earlier specifications even though the manual states that a nonzero `disable` ignores the command. All three setup routines clear before checking `disable`, silently removing prior specifications while exiting with status 0. In a 1.000 m ring with a 0.8000 nC bunch, a disabled `insert_sceffects` with `clear = 1` drops the SCMULT and reduces the peak linear slope kick from 2.379×10⁻⁴ to 0. In a 2.300 m quadrupole doublet, disabled `ignore_elements` or `transmute_elements` with `clear_all = 1` shifts the horizontal focusing term R₂₁ from +0.6243 m⁻¹ to −0.2759 m⁻¹; disabled commands without clear preserve prior specifications.

    The script runs three commands that pair a prior specification with a disabled command carrying
    clear (insert_sceffects) or clear_all (ignore_elements and transmute_elements), both with and
    without a selector: insert_sceffects on a 1 m matched quarter-turn ring checked against the
    manual's linear space-charge kick, and ignore_elements and transmute_elements on a 2.3 m quadrupole
    doublet checked against thick-lens 2x2 transfer matrices and Twiss element tables. For each
    command, a prior specification followed by disable = 1 without clear is the control.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, run, verdict
    from _scinsert import N, linear_kick, spec, track

    SC_EXPECTED = linear_kick()
    SC_PROBE = int(np.argmax(SC_EXPECTED[:, 0]))
    SC_ATOL = 1e-18
    MAT_RTOL = 1e-12
    MAT_ATOL = 1e-14

    L_DRIFT = 0.5
    L_QUAD = 0.4
    K1 = 1.5
    DOUBLET_LATTICE = (
        f"D1: DRIF,L={L_DRIFT!r}\n"
        f"Q1: QUAD,L={L_QUAD!r},K1={K1!r}\n"
        f"Q2: QUAD,L={L_QUAD!r},K1={-K1!r}\n"
        "BL: LINE=(D1,Q1,D1,Q2,D1)\n"
    )


    def drift_mat(length: float) -> np.ndarray:
        return np.array([[1.0, length], [0.0, 1.0]], dtype=float)


    def quad_mat(length: float, k1: float) -> np.ndarray:
        """Exact horizontal 2x2 thick-lens quadrupole transfer matrix."""
        root = math.sqrt(abs(k1))
        phi = root * length
        if k1 > 0.0:
            return np.array([[math.cos(phi), math.sin(phi) / root], [-root * math.sin(phi), math.cos(phi)]])
        return np.array([[math.cosh(phi), math.sinh(phi) / root], [root * math.sinh(phi), math.cosh(phi)]])


    M_D1 = drift_mat(L_DRIFT)
    M_Q1 = quad_mat(L_QUAD, K1)
    M_Q2 = quad_mat(L_QUAD, -K1)
    M_Q1_DRIFT = drift_mat(L_QUAD)

    # Thick-lens 2x2 horizontal transfer matrices for the three lattice states:
    M_FULL = M_D1 @ M_Q2 @ M_D1 @ M_Q1 @ M_D1  # Q1 active (specification deleted)
    M_IGNORED = M_D1 @ M_Q2 @ M_D1 @ M_D1  # Q1 ignored completely
    M_TRANSMUTED = M_D1 @ M_Q2 @ M_D1 @ M_Q1_DRIFT @ M_D1  # Q1 transmuted to DRIF


    def run_doublet(cmds: str, mode: str) -> tuple[list[str], float, float]:
        """Run the doublet with the given setup commands and return (Q1 types, R12, R21)."""
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            + cmds
            + "&run_setup lattice=lattice.lte,use_beamline=BL,p_central=1000,default_order=1 &end\n"
            '&twiss_output filename="twiss.sdds",matched=0,beta_x=1,beta_y=1 &end\n'
            '&matrix_output SDDS_output="mat.sdds",SDDS_output_order=1 &end\n'
        )
        res = run(
            {"lattice.lte": DOUBLET_LATTICE, "run.ele": commands},
            mode,
            outputs=("twiss.sdds", "mat.sdds"),
        )
        twiss = res["twiss.sdds"]
        names = [str(nm) for nm in twiss[0, "ElementName"]]
        types = [str(tp) for tp in twiss[0, "ElementType"]]
        q1_types = [tp for nm, tp in zip(names, types, strict=True) if nm == "Q1"]
        mat = res["mat.sdds"]
        r12 = float(np.asarray(mat[0, "R12"])[-1])
        r21 = float(np.asarray(mat[0, "R21"])[-1])
        return q1_types, r12, r21


    SC_PRIOR = spec(name="R")
    SC_CASES = (
        ("insert_sceffects prior, then disable=1 (control)", SC_PRIOR + spec(name="R", disable=1), True),
        (
            "insert_sceffects prior, then name=R,clear=1,disable=1",
            SC_PRIOR + spec(name="R", clear=1, disable=1),
            False,
        ),
        (
            "insert_sceffects prior, then clear=1,disable=1",
            SC_PRIOR + "&insert_sceffects clear=1,disable=1 &end\n",
            False,
        ),
    )

    IGN_PRIOR = '&ignore_elements name="Q1",completely=1 &end\n'
    TRM_PRIOR = '&transmute_elements name="Q1",new_type="DRIF" &end\n'
    DOUBLET_CASES = (
        (
            "ignore_elements prior, then disable=1 (control)",
            IGN_PRIOR + '&ignore_elements name="Q1",completely=1,disable=1 &end\n',
            [],
            M_IGNORED,
            True,
        ),
        (
            "ignore_elements prior, then name=Q1,clear_all=1,disable=1",
            IGN_PRIOR + '&ignore_elements name="Q1",clear_all=1,disable=1 &end\n',
            [],
            M_IGNORED,
            False,
        ),
        (
            "ignore_elements prior, then clear_all=1,disable=1",
            IGN_PRIOR + "&ignore_elements clear_all=1,disable=1 &end\n",
            [],
            M_IGNORED,
            False,
        ),
        (
            "transmute_elements prior, then disable=1 (control)",
            TRM_PRIOR + '&transmute_elements name="Q1",new_type="DRIF",disable=1 &end\n',
            ["DRIF"],
            M_TRANSMUTED,
            True,
        ),
        (
            "transmute_elements prior, then name=Q1,clear_all=1,disable=1",
            TRM_PRIOR + '&transmute_elements name="Q1",new_type="DRIF",clear_all=1,disable=1 &end\n',
            ["DRIF"],
            M_TRANSMUTED,
            False,
        ),
        (
            "transmute_elements prior, then clear_all=1,disable=1",
            TRM_PRIOR + "&transmute_elements clear_all=1,disable=1 &end\n",
            ["DRIF"],
            M_TRANSMUTED,
            False,
        ),
    )

    defect = False
    for mode in modes():
        for label, cmds, control in SC_CASES:
            res = track(cmds, mode)
            if res["status"]:
                sys.exit(f"{mode} {label}: unexpected exit {res['status']}")
            n_sc = len(res["insertions"])
            kick = res["kick"]
            matches_exp = n_sc == 1 and bool(np.allclose(kick, SC_EXPECTED, rtol=0, atol=SC_ATOL))
            matches_zero = n_sc == 0 and bool(np.allclose(kick, np.zeros((N, 2)), rtol=0, atol=SC_ATOL))
            print(
                f"{mode} {label}: observed=({n_sc} SCMULT, kick={kick[SC_PROBE, 0]:.10g}) "
                f"expected=(1 SCMULT, kick={SC_EXPECTED[SC_PROBE, 0]:.10g}, manual linear kick)"
            )
            if control and not matches_exp:
                sys.exit(f"{mode} {label}: control failed")
            if not control and not matches_exp:
                if not matches_zero:
                    sys.exit(f"{mode} {label}: unexpected intermediate SCMULT state")
                defect = True

        for label, cmds, exp_q1, exp_mat, control in DOUBLET_CASES:
            q1_types, r12, r21 = run_doublet(cmds, mode)
            matches_exp = (
                q1_types == exp_q1
                and math.isclose(r12, float(exp_mat[0, 1]), rel_tol=MAT_RTOL, abs_tol=MAT_ATOL)
                and math.isclose(r21, float(exp_mat[1, 0]), rel_tol=MAT_RTOL, abs_tol=MAT_ATOL)
            )
            matches_full = (
                q1_types == ["QUAD"]
                and math.isclose(r12, float(M_FULL[0, 1]), rel_tol=MAT_RTOL, abs_tol=MAT_ATOL)
                and math.isclose(r21, float(M_FULL[1, 0]), rel_tol=MAT_RTOL, abs_tol=MAT_ATOL)
            )
            print(
                f"{mode} {label}: observed=(Q1={q1_types}, R12={r12:.8f}, R21={r21:.8f}) "
                f"expected=(Q1={exp_q1}, R12={exp_mat[0, 1]:.8f}, R21={exp_mat[1, 0]:.8f}, "
                "thick-lens 2x2 matrix)"
            )
            if control and not matches_exp:
                sys.exit(f"{mode} {label}: control failed")
            if not control and not matches_exp:
                if not matches_full:
                    sys.exit(f"{mode} {label}: output matches neither active nor cleared doublet")
                defect = True

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial, 3-rank Pelegant, and Valgrind (SDDS 49c8c828c60e) |

