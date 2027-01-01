---
title: "TRK-11: knorm=true multiplies the physical voltage of a crabcavity by the reference momentum"
hide:
  - toc
---

# TRK-11 — `knorm=true` multiplies the physical voltage of a `crabcavity` by the reference momentum

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_etrck.mad#L3360-L3364`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L3360-L3364)<br>[`madl_etrck.mad#L3298-L3302`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L3298-L3302)<br>[`madl_dynmap.mad#L1620-L1637`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L1620-L1637)<br>[`mad_dynmap.cpp#L1511-L1529`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L1511-L1529)<br>[`mad_gen_elements.rst#L522-L523`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L522-L523)<br>[`mad_gen_elements.rst#L543-L544`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L543-L544)<br>[`mad_gen_elements.rst#L560-L572`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L560-L572) |

Setting `knorm=true` on a `crabcavity` multiplies its voltage by the reference momentum
P₀c in GeV for both particles and damaps. The flag declares that the multipole strengths `knl` and
`ksl` are normalized to that momentum, while `volt` stays in MV, but `track` adds the voltage to the
dipole strength before it converts the strengths. A 3.4 MV, 400 MHz crab cavity on crest then kicks
7 TeV protons by 3.4 mrad instead of 0.4857 µrad, the voltage divided by P₀c, even with no multipole
set. An `rfmultipole` with the same dipole strength given as a normalized `knl` is correct.

Run `python TRK-11.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-11.py"

    [Download TRK-11.py](TRK-11.py)

    ```python
    """TRK-11: `knorm=true` multiplies the physical voltage of a `crabcavity` by the reference momentum

    Setting `knorm=true` on a `crabcavity` multiplies its voltage by the reference momentum P₀c in GeV
    for both particles and damaps. The flag declares that the multipole strengths `knl` and `ksl` are
    normalized to that momentum, while `volt` stays in MV, but `track` adds the voltage to the dipole
    strength before it converts the strengths. A 3.4 MV, 400 MHz crab cavity on crest then kicks 7 TeV
    protons by 3.4 mrad instead of 0.4857 µrad, the voltage divided by P₀c, even with no multipole set.
    An `rfmultipole` with the same dipole strength given as a normalized `knl` is correct.

    The script tracks a 7 TeV proton and an order-2 damap through a thin 3.4 MV, 400 MHz crab cavity on
    crest, with and without `knorm=true`. The expected kick is qV/(P₀c), and the damap must also give
    the matching longitudinal coefficient ∂²pt/∂x∂t. The crab cavity without the flag and an
    `rfmultipole` with the normalized strength are the control cases.
    """

    import math
    import sys

    import _madng

    CLIGHT = 299792458.0
    VOLT, FREQ = 3.4e-3, 400e6  # voltage [GV], frequency [Hz]

    SCRIPT = r"""
    local beam, sequence, track in MAD
    local crabcavity, rfmultipole in MAD.element
    local printf in MAD.utility
    local function out (k, v) printf("%s = %.17g\n", k, v) end
    local b = beam { particle='proton', energy=7000 }
    out('pc', b.pc)
    local V, f = 3.4, 400
    local els = {
      plain  = crabcavity  'c' { at=0, volt=V, freq=f, lag=0.25 },
      rfmult = rfmultipole 'c' { at=0, knl={V*1e-3/b.pc}, pnl={0.5}, freq=f, knorm=true },
      knorm  = crabcavity  'c' { at=0, volt=V, freq=f, lag=0.25, knorm=true },
    }
    for name,e in pairs(els) do
      local seq = sequence { l=1, refer='entry', e }
      local _, p = track { sequence=seq, beam=b, X0={}, save=false }
      out(name..'_px', p[1].px)
      local _, m = track { sequence=seq, beam=b, X0={}, mapdef=2, save=false }
      out(name..'_cpp', m[1].px:get0()) out(name..'_ptx', m[1].pt:get{1,0,0,0,1})
    end
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        # Crab at lag = 1/4 on crest: px = (qV/P₀c) sin(2π lag − ωt), and by symplecticity
        # ∂²pt/∂x∂t = ∂²px/∂t² = −(qV/P₀c) ω², ω = 2πf/c.
        kick = VOLT / o["pc"]
        curv = -kick * (2 * math.pi * FREQ / CLIGHT) ** 2
        crest, sympl = "qV/(P₀c)", "−(qV/P₀c) ω²"

        def cases(name, label):
            return [
                (f"{label}, particle, px", o[f"{name}_px"], kick, crest),
                (f"{label}, C++ damap, px", o[f"{name}_cpp"], kick, crest),
                (f"{label}, C++ damap, ∂²pt/∂x∂t [1/m²]", o[f"{name}_ptx"], curv, sympl),
            ]

        print(f"P0c = {o['pc']:.10g} GeV, no knl or ksl on the crab cavities")
        print("Control cases:")
        controls = _madng.report(
            cases("plain", "crabcavity") + cases("rfmult", "rfmultipole with knorm=true"),
            rtol=1e-12,
            atol=0,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Crab cavity with knorm=true:")
        defect = _madng.report(cases("knorm", "crabcavity"), rtol=1e-12, atol=0)
        print(f"observed/expected px = {o['knorm_px'] / kick:.10g}")
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

