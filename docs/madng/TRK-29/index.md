---
title: "TRK-29: C++ maps truncate attributes that depend on a damap variable when the map also has parameters"
hide:
  - toc
---

# TRK-29 — C++ maps truncate attributes that depend on a damap variable when the map also has parameters

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_track.mad#L420-L432`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L420-L432)<br>[`madl_etrck.mad#L436-L441`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L436-L441)<br>[`mad_dynmap.cpp#L174-L177`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L174-L177)<br>[`mad_dynmap.cpp#L619-L636`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L619-L636)<br>[`madl_etrck.mad#L425-L430`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L425-L430)<br>[`mad_cmd_track.rst#L225`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_track.rst#L225) |

An element attribute can depend on an extra damap variable k, such as a variable knob.
When the damap also has parameters, the default C++ maps store the attribute and derived
temporaries only to the parameter order, dropping higher powers of k. With one parameter of order
1, ∂px/∂x (px the horizontal momentum) of a 1 m `sbend` with `angle=0.25+k` has a k² coefficient of
−0.9689 instead of −0.9380 m⁻¹ and a k³ coefficient of 0 instead of 0.1641 m⁻¹. The closed-form
matrix, `cmap=false` and a damap without parameters give the correct values. Multipole strengths
linear in k, such as quadrupole `k1 = 0.7 + k` m⁻², are correct.

Run `python TRK-29.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-29.py"

    [Download TRK-29.py](TRK-29.py)

    ```python
    """TRK-29: C++ maps truncate attributes that depend on a damap variable when the map also has parameters

    An element attribute can depend on an extra damap variable k, such as a variable knob. When the
    damap also has parameters, the default C++ maps store the attribute and derived temporaries only to
    the parameter order, dropping higher powers of k. With one parameter of order 1, ∂px/∂x (px the
    horizontal momentum) of a 1 m `sbend` with `angle=0.25+k` has a k² coefficient of −0.9689 instead
    of −0.9380 m⁻¹ and a k³ coefficient of 0 instead of 0.1641 m⁻¹. The closed-form matrix,
    `cmap=false` and a damap without parameters give the correct values. Multipole strengths linear in
    k, such as quadrupole `k1 = 0.7 + k` m⁻², are correct.

    The script tracks damaps with the extra variable k through a rotation, a bend, a thin and a thick
    quadrupole whose attributes depend on k. It compares the coefficients of k⁰ to k³ in the linear map
    with the Taylor coefficients of the closed forms. The Lua maps, a damap without parameters, a
    parameter order of 3, the same knob as a parameter and the thick quadrupole are the control cases.
    """

    import math
    import sys

    import _madng

    L, ANGLE, ROT, K1L = 1.0, 0.25, 0.3, 0.2  # bend [m, rad], rotation [rad], thin quadrupole [1/m]

    SCRIPT = r"""
    local beam, sequence, track, damap in MAD
    local srotation, sbend, multipole, quadrupole in MAD.element
    local printf in MAD.utility
    local b = beam { particle='proton', energy=3 }
    local els = { -- element whose attribute depends on k, index of the variable read in px (1: x, 4: py)
      rot  = { \k -> srotation  { angle=0.3+k }, 4 },
      bend = { \k -> sbend      { l=1, angle=0.25+k, fringe=0 }, 1 },
      mult = { \k -> multipole  { knl={0, 0.2+k^2} }, 1 },
      quad = { \k -> quadrupole { l=1, k1=0.7+k, model='TKT', method=8 }, 1 },
    }
    local function run (key, name, cmap, np, po, par)
      local X = damap { nv=7, mo=4, np=np, po=po, vn={'x','px','y','py','t','pt','k'}, pn={'p'} }
      local e = els[name][1](par and X.p or X.k)
      local _, m = track { sequence=sequence { l=1, refer='entry', e }, beam=b, X0=X, cmap=cmap, save=false }
      for i=0,3 do
        local mono = { 0,0,0,0,0,0, par and 0 or i, np > 0 and (par and i or 0) or nil }
        mono[els[name][2]] = 1
        printf("%s_%s_%d = %.17g\n", name, key, i, m[1].px:get(mono))
      end
    end
    for name in pairs(els) do
      run('lua'   , name, false, 1, 1)
      run('nopar' , name, true , 0, 0)
      run('order3', name, true , 1, 3)
      run('param' , name, true , 1, 3, true)
      run('cpp'   , name, true , 1, 1)
    end
    """


    def taylor(name: str) -> list[float]:
        """Coefficients of k^0..k^3 of ∂px/∂x (∂px/∂py for the rotation) in closed form.

        rot: sin(a + k). bend: −θ sin θ / l, θ = angle + k (sector whose field follows the angle).
        mult: −(k₁l + k²). quad: −κ sin(κl), κ² = 0.7 + k, a function of u = κ² expanded with
        d/du(−√u sin √u) = −(sin κ/κ + cos κ)/2 for l = 1 m and its derivatives.
        """
        if name == "mult":
            return [-K1L, 0.0, -1.0, 0.0]
        a, s, c = ROT, math.sin(ROT), math.cos(ROT)
        if name == "rot":
            return [s, c, -s / 2, -c / 6]
        if name == "bend":
            a, s, c = ANGLE, math.sin(ANGLE), math.cos(ANGLE)
            return [-a * s / L, -(s + a * c) / L, -(2 * c - a * s) / 2 / L, (3 * s + a * c) / 6 / L]
        q = math.sqrt(0.7)
        s, c = math.sin(q), math.cos(q)
        d1 = -(s / q + c) / 2
        d2 = -(c / q**2 - s / q**3 - s / q) / 4
        d3 = -(-s / q**3 - 3 * c / q**4 + 3 * s / q**5 - c / q**2 + s / q**3) / 8
        return [-q * s, d1, d2 / 2, d3 / 6]


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        what = {
            "rot": "srotation, ∂px/∂py",
            "bend": "sbend, ∂px/∂x",
            "mult": "multipole, ∂px/∂x",
            "quad": "quadrupole, ∂px/∂x",
        }

        def cases(name, key, label, powers=(2, 3)):
            ref = taylor(name)
            return [
                (f"{what[name]}, {label}, k^{i}", o[f"{name}_{key}_{i}"], ref[i], "closed form")
                for i in powers
            ]

        print("Control cases:")
        controls = []
        for name in ("rot", "bend", "mult"):
            controls += cases(name, "lua", "k variable, np=1, po=1, Lua")
            controls += cases(name, "nopar", "k variable, np=0, cmap=true")
            controls += cases(name, "order3", "k variable, np=1, po=3, C++")
            controls += cases(name, "param", "k parameter, np=1, po=3, C++")
            controls += cases(name, "cpp", "k variable, np=1, po=1, C++", (0, 1))
        # A strength linear in k fits the order 1 of the parameters.
        controls += cases("quad", "cpp", "k variable, np=1, po=1, C++", (0, 1, 2, 3))
        if _madng.report(controls, rtol=0, atol=1e-13):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Default C++ maps with one parameter of order 1:")
        defect = []
        for name in ("rot", "bend"):
            defect += cases(name, "cpp", "k variable, np=1, po=1, C++")
        defect += cases("mult", "cpp", "k variable, np=1, po=1, C++", (2,))
        _madng.verdict(_madng.report(defect, rtol=0, atol=1e-13))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">thin `multipole` and `yrotation`</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">`srotation`, `sbend` and thin quadrupole; list of attributes</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

