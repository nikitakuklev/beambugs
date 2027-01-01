---
title: "OPT-09: cofind with rfdf and nturn > 1 applies the per-turn time shift only once"
hide:
  - toc
---

# OPT-09 — `cofind` with `rfdf` and `nturn > 1` applies the per-turn time shift only once

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_cofind.mad#L153-L161`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_cofind.mad#L153-L161)<br>[`madl_cofind.mad#L244-L247`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_cofind.mad#L244-L247)<br>[`madl_cofind.mad#L360`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_cofind.mad#L360)<br>[`madl_twiss.mad#L654-L656`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L654-L656)<br>[`mad_cmd_cofind.rst#L255`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_cofind.rst#L255)<br>[`mad_cmd_cofind.rst#L111-L112`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_cofind.rst#L111-L112) |

`cofind` accepts `rfdf`, a relative shift of all RF frequencies, and in the default
relative time closes the orbit by shifting the time coordinate `t` by a fixed amount per turn. With
`nturn` > 1 it applies the shift of a single turn, so it returns the orbit of a smaller frequency
shift and marks it `stable`. In a 40 m ring for protons of 2 GeV total energy with `rfdf` = 10⁻⁵ and
`nturn` = 2, the energy deviation `pt` is 2.015×10⁻⁵ instead of 4.013×10⁻⁵ and `t` is 3.392×10⁻⁴ m
instead of 0, the values of the particle whose velocity matches the shifted frequency. The search
with `nturn` = 1 is correct.

Run `python OPT-09.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-09.py"

    [Download OPT-09.py](OPT-09.py)

    ```python
    """OPT-09: `cofind` with `rfdf` and `nturn > 1` applies the per-turn time shift only once

    `cofind` accepts `rfdf`, a relative shift of all RF frequencies, and in the default relative time
    closes the orbit by shifting the time coordinate `t` by a fixed amount per turn. With `nturn` > 1 it
    applies the shift of a single turn, so it returns the orbit of a smaller frequency shift and marks
    it `stable`. In a 40 m ring for protons of 2 GeV total energy with `rfdf` = 10⁻⁵ and `nturn` = 2,
    the energy deviation `pt` is 2.015×10⁻⁵ instead of 4.013×10⁻⁵ and `t` is 3.392×10⁻⁴ m instead of 0,
    the values of the particle whose velocity matches the shifted frequency. The search with `nturn` = 1
    is correct.

    The script searches the 6D closed orbit of a 40 m ring of four straight FODO cells with one RF
    cavity, for 2 GeV protons, with `rfdf` = 1e-5 and `nturn` = 1 and 2. The expected `pt` is that of
    the particle whose velocity is higher than the reference by the factor 1 + `rfdf`, and the expected
    `t` is 0, whatever the number of turns. The controls are the one-turn search and the two-turn search
    without frequency shift.
    """

    from __future__ import annotations

    import math
    import sys

    import _madng

    RFDF = 1e-5

    SCRIPT = r"""
    local sequence, beam, cofind in MAD
    local quadrupole, rfcavity in MAD.element
    local printf in MAD.utility
    local bm = beam { particle='proton', energy=2 }
    printf("beta0 = %.17g\n", bm.beta)
    local els = {}
    for i=0,3 do
      els[#els+1] = quadrupole('qf'..i) { at=10*i  , l=1, k1= .3 }
      els[#els+1] = quadrupole('qd'..i) { at=10*i+5, l=1, k1=-.3 }
    end
    els[#els+1] = rfcavity 'rf' { at=40, volt=1, harmon=20, lag=0 }
    local seq = sequence { l=40, refer='entry', beam=bm, els }
    for _,e in ipairs{0, 1e-5} do
      for n=1,2 do
        local _, m = cofind { sequence=seq, nturn=n, X0={ pt=1e-6, rfdf=e }, cotol=1e-12, info=0 }
        assert(m[1].status == 'stable' and m[1].rank == 6)
        local key = (e == 0 and 'nominal' or 'shifted')..n
        printf("%s_pt = %.17g\n%s_t = %.17g\n", key, m[1].pt:get0(), key, m[1].t:get0())
      end
    end
    """


    def synchronous_pt(beta0: float) -> float:
        """pt = (γ₁/γ₀ − 1)/β₀ of the particle of velocity β₁ = β₀(1 + rfdf).

        The path length on axis is the ring length for any momentum, so the particle meets the RF at
        zero phase on every pass when its revolution frequency is scaled by 1 + rfdf.
        """
        beta1 = beta0 * (1 + RFDF)
        return (math.sqrt((1 - beta0**2) / (1 - beta1**2)) - 1) / beta0


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        pt, why = synchronous_pt(o["beta0"]), "velocity β₀(1 + rfdf)"
        print("Control cases:")
        controls = [
            ("rfdf=0, nturn=1, pt", o["nominal1_pt"], 0, "reference orbit"),
            ("rfdf=0, nturn=2, pt", o["nominal2_pt"], 0, "reference orbit"),
            ("rfdf=1e-5, nturn=1, pt", o["shifted1_pt"], pt, why),
            ("rfdf=1e-5, nturn=1, t", o["shifted1_t"], 0, "synchronous particle"),
        ]
        if _madng.report(controls, rtol=1e-8, atol=1e-12):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Two turns:")
        cases = [
            ("rfdf=1e-5, nturn=2, pt", o["shifted2_pt"], pt, why),
            ("rfdf=1e-5, nturn=2, t", o["shifted2_t"], 0, "synchronous particle"),
        ]
        _madng.verdict(_madng.report(cases, rtol=1e-8, atol=1e-12))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">damap search with nturn=2</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">damap and finite-difference searches with nturn=2 and 3; twiss with chrom='6D'</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

