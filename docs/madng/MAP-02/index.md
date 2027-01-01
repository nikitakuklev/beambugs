---
title: "MAP-02: Rank-6 nf:dq3(2) returns longitudinal detuning instead of zero"
hide:
  - toc
---

# MAP-02 — Rank-6 `nf:dq3(2)` returns longitudinal detuning instead of zero

| | |
|---|---|
| Code | [MAD-NG](../index.md) · GTPSA, maps and normal forms |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_gphys.mad#L2275-L2312`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L2275-L2312)<br>[`madl_mono.mad#L117`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_mono.mad#L117)<br>[`mad_mono.c#L109-L117`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_mono.c#L109-L117)<br>[`madl_gphys.mad#L689-L695`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L689-L695)<br>[`madl_gphys.mad#L683-L687`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L683-L687)<br>[`madl_gphys.mad#L739-L744`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L739-L744)<br>[`mad_phy_nforms.rst#L38`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_nforms.rst#L38)<br>[`mad_mod_gphys.rst#L94-L98`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_gphys.rst#L94-L98)<br>[`madh_gphys.mad#L244-L250`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/help/madh_gphys.mad#L244-L250) |

On a rank-6 normal form (with RF cavities), `nf:dq3(2)` returns −2 times the
longitudinal amplitude detuning `nf:anht(1)` instead of 0. Because the energy deviation pt
oscillates in 6D, the synchrotron tune q₃ depends on the longitudinal action Jₜ and the normal-form
chromaticities vanish, as the manual specifies. The accessor builds the monomial key `"000012"`
without checking the rank, colliding with the stored conjugate-phasor detuning term carrying a
factor of −2!. For a 2 GeV proton cell with a 0.1 MV RF cavity, `nf:anht(1)` is 1.081 and
`nf:dq3(2)` returns −2.161 instead of 0. First- and third-order `dq3`, transverse chromaticities,
and rank-4 maps are unaffected.

Run `python MAP-02.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: MAP-02.py"

    [Download MAP-02.py](MAP-02.py)

    ```python
    """MAP-02: Rank-6 `nf:dq3(2)` returns longitudinal detuning instead of zero

    On a rank-6 normal form (with RF cavities), `nf:dq3(2)` returns −2 times the longitudinal amplitude
    detuning `nf:anht(1)` instead of 0. Because the energy deviation pt oscillates in 6D, the
    synchrotron tune q₃ depends on the longitudinal action Jₜ and the normal-form chromaticities vanish,
    as the manual specifies. The accessor builds the monomial key `"000012"` without checking the rank,
    colliding with the stored conjugate-phasor detuning term carrying a factor of −2!. For a 2 GeV
    proton cell with a 0.1 MV RF cavity, `nf:anht(1)` is 1.081 and `nf:dq3(2)` returns −2.161 instead of
    0. First- and third-order `dq3`, transverse chromaticities, and rank-4 maps are unaffected.

    The script checks two rank-6 normal forms: an analytic uncoupled rotation map with horizontal
    detuning 0.375 and longitudinal detuning 0.125 (and a control with zero longitudinal detuning), and
    a tracked 2 GeV proton FODO cell with a 0.1 MV RF cavity. For both maps it compares `nf:dq3(2)`
    against 0 and verifies the controls `nf:anht(1)`, `nf:dq3(1)`, `nf:dq3(3)`, `nf:dq1(2)`, and
    `nf:dq2(2)`.
    """

    import sys

    import _madng

    AX = 0.375  # horizontal detuning dQ₁/dJₓ (PTC action J = q² + p²)
    AT = 0.125  # longitudinal detuning dQ₃/dJₜ

    SCRIPT = r"""
    local cos, sin in MAD.gmath
    local quadrupole, rfcavity in MAD.element
    local printf in MAD.utility
    local function out (k, v) printf("%s = %.17g\n", k, v) end

    local twopi = 2*math.pi
    local function rot_nf (ax, at)
      local u = MAD.damap { nv=6, mo=4 }
      local r = u:copy()
      local function rot (i, q, a)
        local qv, pv = u[i], u[i+1]
        local ph = twopi*(q + a*(qv*qv + pv*pv))
        r[i], r[i+1] = cos(ph)*qv + sin(ph)*pv, -sin(ph)*qv + cos(ph)*pv
      end
      rot(1,  0.273,  ax)
      rot(3,  0.164,  0)
      rot(5, -0.041, -at)  -- positive q3 rotates (t, pt) counterclockwise
      r.status = 'Mset'
      return MAD.gphys.normal(r)
    end

    -- Analytic rank-6 control with zero longitudinal detuning
    local nf0 = rot_nf(0.375, 0)
    out('rk0', nf0.rk)
    out('anht0', nf0:anht(1))
    out('dq3_2_0', nf0:dq3(2))

    -- Analytic rank-6 map with known longitudinal detuning AT = 0.125
    local nf1 = rot_nf(0.375, 0.125)
    out('rk1', nf1.rk)
    out('anhx1', nf1:anhx(1))
    out('anht1', nf1:anht(1))
    out('anh1_000012', nf1.anh['000012'])
    out('dq1_2', nf1:dq1(2))
    out('dq2_2', nf1:dq2(2))
    out('dq3_1', nf1:dq3(1))
    out('dq3_2', nf1:dq3(2))
    out('dq3_3', nf1:dq3(3))

    -- Tracked 2 GeV proton FODO cell with a 0.1 MV RF cavity (rank 6)
    local bm = MAD.beam { particle='proton', energy=2 }
    local seq = MAD.sequence {
      l=8, refer='entry', beam=bm,
      rfcavity   'c' { at=0, volt=0.1, harmon=10, lag=0 },
      quadrupole 'f' { at=1, l=0.5, k1= 0.50 },
      quadrupole 'd' { at=5, l=0.5, k1=-0.46 },
    }
    local _, m = MAD.track { sequence=seq, save=false, mapdef=4 }
    local nfr = MAD.gphys.normal(m[1])
    out('rk_rf', nfr.rk)
    out('q3_rf', nfr:q3())
    out('anht_rf', nfr:anht(1))
    out('anh_rf_000012', nfr.anh['000012'])
    out('dq1_2_rf', nfr:dq1(2))
    out('dq2_2_rf', nfr:dq2(2))
    out('dq3_1_rf', nfr:dq3(1))
    out('dq3_2_rf', nfr:dq3(2))
    out('dq3_3_rf', nfr:dq3(3))
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        for key in ("rk0", "rk1", "rk_rf"):
            if o[key] != 6:
                sys.exit(f"expected rank-6 normal form for {key}, got {o[key]:g}")
        print(
            f"analytic map: anht(1) = {o['anht1']:.10g}, anh['000012'] = {o['anh1_000012']:.10g}, "
            f"dq3(2) = {o['dq3_2']:.10g}"
        )
        print(
            f"RF cell: q3 = {o['q3_rf']:.10g}, anht(1) = {o['anht_rf']:.10g}, "
            f"anh['000012'] = {o['anh_rf_000012']:.10g}, dq3(2) = {o['dq3_2_rf']:.10g}"
        )
        print("Control cases:")
        controls = _madng.report(
            [
                ("analytic (aₜ=0) nf:dq3(2)", o["dq3_2_0"], 0.0, "no longitudinal detuning"),
                ("analytic nf:anhx(1)", o["anhx1"], AX, "prescribed dQ₁/dJₓ"),
                ("analytic nf:anht(1)", o["anht1"], AT, "prescribed dQ₃/dJₜ"),
                ("analytic nf:dq1(2)", o["dq1_2"], 0.0, "rank-6 chromaticity vanishes"),
                ("analytic nf:dq2(2)", o["dq2_2"], 0.0, "rank-6 chromaticity vanishes"),
                ("analytic nf:dq3(1)", o["dq3_1"], 0.0, "rank-6 chromaticity vanishes"),
                ("analytic nf:dq3(3)", o["dq3_3"], 0.0, "rank-6 chromaticity vanishes"),
                ("RF cell nf:dq1(2)", o["dq1_2_rf"], 0.0, "rank-6 chromaticity vanishes"),
                ("RF cell nf:dq2(2)", o["dq2_2_rf"], 0.0, "rank-6 chromaticity vanishes"),
                ("RF cell nf:dq3(1)", o["dq3_1_rf"], 0.0, "rank-6 chromaticity vanishes"),
                ("RF cell nf:dq3(3)", o["dq3_3_rf"], 0.0, "rank-6 chromaticity vanishes"),
                (
                    "analytic dq3(2) + 2*anht(1)",
                    o["dq3_2"] + 2 * o["anht1"],
                    0.0,
                    "collides with −2! conjugate entry",
                ),
                (
                    "RF cell dq3(2) + 2*anht(1)",
                    o["dq3_2_rf"] + 2 * o["anht_rf"],
                    0.0,
                    "collides with −2! conjugate entry",
                ),
            ],
            rtol=1e-12,
            atol=1e-12,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Rank-6 nf:dq3(2) checks:")
        defect = _madng.report(
            [
                ("analytic nf:dq3(2)", o["dq3_2"], 0.0, "6D normal-form chromaticity is 0"),
                ("RF cell nf:dq3(2)", o["dq3_2_rf"], 0.0, "6D normal-form chromaticity is 0"),
            ],
            rtol=0,
            atol=1e-12,
        )
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">internal anh["120000"] 2! factor</small> | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Found<br><small class="bb-scope">rank-6 nf:dq3(2) returning -2*anht(1)</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">rank-6 nf:dq3(2) and 8192-turn tracking check of anht(1)</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

