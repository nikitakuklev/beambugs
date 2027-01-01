---
title: "OPT-11: twiss{dpder=true} converts header chromaticities at the first saved row instead of the initial pt"
hide:
  - toc
---

# OPT-11 — `twiss{dpder=true}` converts header chromaticities at the first saved row instead of the initial `pt`

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_gphys.mad#L1439-L1447`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L1439-L1447)<br>[`madl_twiss.mad#L845-L846`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L845-L846)<br>[`mad_mod_gphys.rst#L167`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_gphys.rst#L167) |

With `dpder=true`, `twiss` converts the header chromaticities from derivatives per
energy deviation `pt` to derivatives per relative momentum deviation δ, multiplying them by the
particle velocity β over c. The manual specifies the velocity at the start of the line, but the
conversion uses that of the first saved row, which differs when an RF cavity lies before this row.
For 1.1 GeV protons (total energy) crossing a 20 MV cavity and a 2 m drift, with only the end saved,
`dq1` is −0.06199 instead of −0.05925 from the analytic derivative, an error of 4.620 %. With every
row saved it is correct.

Run `python OPT-11.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-11.py"

    [Download OPT-11.py](OPT-11.py)

    ```python
    """OPT-11: `twiss{dpder=true}` converts header chromaticities at the first saved row instead of the initial `pt`

    With `dpder=true`, `twiss` converts the header chromaticities from derivatives per energy deviation
    `pt` to derivatives per relative momentum deviation δ, multiplying them by the particle velocity β
    over c. The manual specifies the velocity at the start of the line, but the conversion uses that of
    the first saved row, which differs when an RF cavity lies before this row. For 1.1 GeV protons
    (total energy) crossing a 20 MV cavity and a 2 m drift, with only the end saved, `dq1` is −0.06199
    instead of −0.05925 from the analytic derivative, an error of 4.620 %. With every row saved it is
    correct.

    The script runs `twiss` for 1.1 GeV protons (total energy) through a thin 20 MV cavity on crest and
    a 2 m drift, once saving every row and once saving only the rows at the end of the drift. The
    expected `dq1` and `dq2` are β₀ times the analytic derivative of the phase advance of the drift, and
    the expected `dq3` is β₀ times the `dq3` given without `dpder`. The controls are the table with
    every row, and the chromaticities per `pt`, which do not depend on the saved rows.
    """

    from __future__ import annotations

    import math
    import sys

    import _madng

    LENGTH, VOLT, BETA = 2.0, 20e-3, 1.0  # drift [m], cavity voltage [GV], initial beta11, beta22 [m]

    SCRIPT = r"""
    local sequence, beam, beta0, twiss in MAD
    local rfcavity, marker in MAD.element
    local printf in MAD.utility
    local bm = beam { particle='proton', energy=1.1 }
    printf("beta0 = %.17g\npc = %.17g\n", bm.beta, bm.pc)
    local seq = sequence { l=2, refer='entry', beam=bm,
      rfcavity 'rf' { at=0, volt=20, freq=100, lag=.25 }, marker 'm' { at=2 } }
    local last = \e,m,w,i -> i == -2 and (not e or e.name == 'm' or e.name == '$end')
    for key,sel in pairs{ all=false, last=last } do
      for tag,dpder in pairs{ pt=false, delta=true } do
        local tw = twiss { sequence=seq, X0=beta0{rank=6, beta33=2}, savesel=sel or nil, dpder=dpder, info=0 }
        for _,k in ipairs{'dq1', 'dq2', 'dq3'} do printf("%s_%s_%s = %.17g\n", key, tag, k, tw[k]) end
        if dpder then printf("%s_first_pt = %.17g\n", key, tw.pt[1]) end
      end
    end
    """


    def dq_dpt(beta0: float, pc: float) -> float:
        """d/dpt at pt = 0 of the phase advance atan(L/(β pz))/2π, the same in both planes.

        The cavity at the entry adds V/P₀c to pt whatever pt, and px is unchanged. The drift then
        advances x by L px/pz with pz = P/P₀ = √(1 + 2pt/β₀ + pt²).
        """
        pt = VOLT / pc
        pz = math.sqrt(1 + 2 * pt / beta0 + pt * pt)
        u = LENGTH / (BETA * pz)
        return -u / (1 + u * u) * (1 / beta0 + pt) / pz**2 / (2 * math.pi)


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        beta0, analytic = o["beta0"], dq_dpt(o["beta0"], o["pc"])
        e = 1 / beta0 + o["last_first_pt"]
        beta1 = math.sqrt(1 - (1 / beta0**2 - 1) / e**2)
        print(f"beta0 = {beta0:.6g}, beta after the cavity = {beta1:.6g}, ratio {beta1 / beta0:.6g}")
        raw = {"dq1": analytic, "dq2": analytic, "dq3": o["all_pt_dq3"]}
        print("Control cases:")
        controls = [
            ("all rows, dq1 per pt", o["all_pt_dq1"], analytic, "analytic"),
            ("all rows, dq2 per pt", o["all_pt_dq2"], analytic, "analytic"),
        ]
        for k, dq in raw.items():
            controls += [
                (f"last rows, {k} per pt", o[f"last_pt_{k}"], o[f"all_pt_{k}"], "table with every row"),
                (f"all rows, {k} per δ", o[f"all_delta_{k}"], beta0 * dq, "β₀ × value per pt"),
            ]
        if _madng.report(controls, rtol=1e-10, atol=0):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("First saved row after the cavity:")
        cases = [
            (f"last rows, {k} per δ", o[f"last_delta_{k}"], beta0 * dq, "β₀ × value per pt")
            for k, dq in raw.items()
        ]
        _madng.verdict(_madng.report(cases, rtol=1e-10, atol=0))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">dq1 with rows selected by savesel</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">dq1 and dq2, with savesel and with observe=1</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

