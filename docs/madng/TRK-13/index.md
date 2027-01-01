---
title: "TRK-13: With kill_body=true, straight sextupole through dodecapole fringes scale the local field by lrad/l"
hide:
  - toc
---

# TRK-13 — With `kill_body=true`, straight sextupole through dodecapole fringes scale the local field by `lrad/l`

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_etrck.mad#L2867-L2887`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L2867-L2887)<br>[`madl_etrck.mad#L2889-L2953`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L2889-L2953)<br>[`madl_etrck.mad#L2840-L2842`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L2840-L2842)<br>[`madl_dynmap.mad#L2773-L2795`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L2773-L2795)<br>[`mad_dynmap.cpp#L2129-L2163`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L2129-L2163)<br>[`madl_etrck.mad#L2704-L2728`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L2704-L2728)<br>[`mad_gen_elements.rst#L217-L218`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L217-L218)<br>[`mad_gen_elements.rst#L398-L399`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L398-L399)<br>[`mad_phy_dynmap.rst#L128-L129`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_dynmap.rst#L128-L129)<br>[`mad_gen_elements.rst#L135-L136`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L135-L136) |

With `kill_body=true`, the multipole fringe fields of a straight `sextupole`,
`octupole`, `decapole` or `dodecapole` are wrong when the radiation length `lrad` differs from the
length `l`. `track` integrates the strength over `lrad`, and the fringe map divides it by `l`, so
the field at the edge is scaled by `lrad/l`. For l = 0.5 m, `lrad=0.4` and sextupole strength
k₂ = 100 m⁻³, the entry fringe of a sextupole moves a particle at x = 10 mm by 25 nm. The
first-order hard-edge map gives k₂x⁴/32 = 31.25 nm, a value that does not depend on the length. A
`quadrupole` uses one length for both steps and is correct, as are elements with their body.

Run `python TRK-13.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-13.py"

    [Download TRK-13.py](TRK-13.py)

    ```python
    """TRK-13: With `kill_body=true`, straight sextupole through dodecapole fringes scale the local field by `lrad/l`

    With `kill_body=true`, the multipole fringe fields of a straight `sextupole`, `octupole`, `decapole`
    or `dodecapole` are wrong when the radiation length `lrad` differs from the length `l`. `track`
    integrates the strength over `lrad`, and the fringe map divides it by `l`, so the field at the edge
    is scaled by `lrad/l`. For l = 0.5 m, `lrad=0.4` and sextupole strength k₂ = 100 m⁻³, the entry
    fringe of a sextupole moves a particle at x = 10 mm by 25 nm. The first-order hard-edge map gives
    k₂x⁴/32 = 31.25 nm, a value that does not depend on the length. A `quadrupole` uses one length for
    both steps and is correct, as are elements with their body.

    The script kills the body of a straight quadrupole, sextupole, octupole, decapole and dodecapole of
    0.5 m and tracks x = 10 mm through one fringe, with `lrad` equal to 0.5 m and to 0.4 m, as a
    particle at the entry and as a damap with the C++ maps at the exit. The expected displacement is the
    first-order hard-edge fringe of the local field. The cases with `lrad` equal to the length, and the
    quadrupole, are the control cases.
    """

    import math
    import sys

    import _madng

    X, L, LRAD = 1e-2, 0.5, 0.4  # x [m], length and lrad [m]
    STRENGTH = {
        "quadrupole": 1.0,
        "sextupole": 1e2,
        "octupole": 1e4,
        "decapole": 1e6,
        "dodecapole": 1e8,
    }

    SCRIPT = r"""
    local beam, sequence, track in MAD
    local E, fringe = MAD.element, MAD.dynmap.fringe
    local printf in MAD.utility
    local b = beam { particle='proton', energy=100 }
    local kinds = { 'quadrupole', 'sextupole', 'octupole', 'decapole', 'dodecapole' }
    for j,kind in ipairs(kinds) do
      for _,lrad in ipairs{ 0.5, 0.4 } do
        for face,flow in pairs{ ent='particle', exi='cpp' } do
          local e = E[kind] 'mag' { at=0, l=0.5, lrad=lrad, ['k'..j]=100^(j-1), kill_body=true,
                                    fringe=fringe.mult, frngmax=6, kill_ent_fringe = face == 'exi',
                                    kill_exi_fringe = face == 'ent' }
          local seq = sequence { l=0.5, refer='entry', e }
          local _, m = track { sequence=seq, beam=b, X0={x=1e-2}, mapdef=flow == 'cpp' and 1, save=false }
          local x = flow == 'cpp' and m[1].x:get0() or m[1].x
          printf("%s_%s_%s_%s = %.17g\n", kind, lrad == 0.5 and 'same' or 'short', face, flow, x-1e-2)
        end
      end
    end
    """


    def shift(j: int, strength: float) -> float:
        """Shift of x by the entry fringe at y = px = py = pt = 0; the exit fringe gives the opposite.

        First-order hard-edge fringe (Forest and Milutinović, 1988) of a field K_j = strength:
        Δx = q K_j x^(j+2)/(4 (j+2) j!), which is k1 x³/12 for the quadrupole. The length does not enter.
        """
        return strength * X ** (j + 2) / (4 * (j + 2) * math.factorial(j))


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])

        def cases(kinds, lrad):
            rows = []
            for j, (kind, strength) in enumerate(STRENGTH.items(), 1):
                if kind in kinds:
                    for face, flow, sign, label in (
                        ("ent", "particle", 1, "entry, particle"),
                        ("exi", "cpp", -1, "exit, C++ damap"),
                    ):
                        how = (
                            f"{'−' if sign < 0 else ''}k{j} x^{j + 2}/{4 * (j + 2) * math.factorial(j)}"
                        )
                        observed = o[f"{kind}_{lrad}_{face}_{flow}"]
                        rows.append(
                            (
                                f"{kind}, {label}, Δx [m]",
                                observed,
                                sign * shift(j, strength),
                                how,
                            )
                        )
            return rows

        high = tuple(STRENGTH)[1:]
        # x + Δx − x is rounded to the spacing of doubles at 1e-2 m, 1.7e-18 m.
        print(f"kill_body=true, fringe.mult, l = {L:g} m; control cases:")
        controls = _madng.report(cases(tuple(STRENGTH), "same"), rtol=1e-9, atol=2e-18)
        print("lrad = 0.4 m, control case:")
        controls |= _madng.report(cases(("quadrupole",), "short"), rtol=1e-9, atol=2e-18)
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("lrad = 0.4 m, sextupole and above:")
        defect = _madng.report(cases(high, "short"), rtol=1e-9, atol=2e-18)
        ratio = o["sextupole_short_ent_particle"] / shift(2, STRENGTH["sextupole"])
        print(f"sextupole observed/expected = {ratio:.6f}, lrad/l = {LRAD / L:.6f}")
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

