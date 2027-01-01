---
title: "TRK-10: A thick sub-element over a wiggler pole face gives wrong pole fringes, forward and backward"
hide:
  - toc
---

# TRK-10 — A thick sub-element over a `wiggler` pole face gives wrong pole fringes, forward and backward

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_etrck.mad#L3041-L3098`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L3041-L3098)<br>[`mad_gen_elements.rst#L592-L598`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L592-L598)<br>[`mad_gen_elements.rst#L885`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L885) |

A thick sub-element that covers a pole face of a `wiggler` corrupts the fringe fields
between its poles. For 3 GeV electrons and seven 0.2 m poles of 5 mrad, a drift in place of the
fourth pole gives a vertical focusing ∂py/∂y of −9.998×10⁻⁴ m⁻¹, because `track` applies only one of
the two steps of the field. The hard-edge value for the six remaining poles is −7.5×10⁻⁴ m⁻¹, which
the wiggler gives when that pole has zero field. When the sub-element covers a single face, backward
tracking does not undo forward tracking: a particle started at y = 5 mm returns 93.75 nm away.
Sub-elements inside a pole are correct.

Run `python TRK-10.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-10.py"

    [Download TRK-10.py](TRK-10.py)

    ```python
    """TRK-10: A thick sub-element over a `wiggler` pole face gives wrong pole fringes, forward and backward

    A thick sub-element that covers a pole face of a `wiggler` corrupts the fringe fields between its
    poles. For 3 GeV electrons and seven 0.2 m poles of 5 mrad, a drift in place of the fourth pole
    gives a vertical focusing ∂py/∂y of −9.998×10⁻⁴ m⁻¹, because `track` applies only one of the two
    steps of the field. The hard-edge value for the six remaining poles is −7.5×10⁻⁴ m⁻¹, which the
    wiggler gives when that pole has zero field. When the sub-element covers a single face, backward
    tracking does not undo forward tracking: a particle started at y = 5 mm returns 93.75 nm away.
    Sub-elements inside a pole are correct.

    The script computes ∂py/∂y of a seven-pole wiggler whose fourth pole is replaced by a drift
    sub-element, in the Lua and C++ maps, against −6h²/lₚ (h the kick and lₚ the length of a pole). It
    also tracks a particle forward and then backward with a drift sub-element over a pole face. The full
    wiggler, the fourth pole at zero field through `wpole`, a sub-element inside a pole and `fringe=0`
    are the control cases.
    """

    import sys

    import _madng

    POLE, HKICK = 0.2, 5e-3  # pole length [m] and kick per pole [rad]: 0.25 T at 3 GeV

    SCRIPT = r"""
    local beam, sequence, track in MAD
    local wiggler, drift in MAD.element
    local printf in MAD.utility
    local function out (k, v) printf("%s = %.17g\n", k, v) end
    local b = beam { particle='electron', energy=3 }
    local function line (atts, sub)
      local w = wiggler 'w' { at=0, l=1.4, npole=7, hkick=5e-3, wpole={}, sub } -- wpole={}: equal poles
      for k,v in pairs(atts) do w[k] = v end
      return sequence { l=1.4, refer='entry', w }
    end
    -- vertical focusing: M43 = dpy/dy on the axis
    local cover = drift 'gap' { sat=3/7, l=0.2 }     -- exactly the fourth pole
    for name,s in pairs{ full=line({}), zero=line { wpole={1,1,1,0} }, cover=line({}, cover) } do
      for flow,cmap in pairs{ lua=false, cpp=true } do
        local _, m = track { sequence=s, beam=b, X0={}, mapdef=1, cmap=cmap, save=false }
        out(name..'_'..flow..'_M43', m[1].py:get{0,0,1})
      end
    end
    -- forward, then backward from the exit coordinates
    local face, inner = drift 'gap' { sat=0.15/1.4, l=0.1 }, drift 'gap' { sat=0.05/1.4, l=0.1 }
    local trips = { full=line({}), inner=line({}, inner), nofringe=line({fringe=0}, face),
                    face=line({}, face), cover=line({}, cover) }
    for name,s in pairs(trips) do
      local _, f = track { sequence=s, beam=b, X0={y=5e-3}, save=false }
      local p = f[1]
      local _, r = track { sequence=s, beam=b, dir=-1, save=false,
                           X0={x=p.x, px=p.px, y=p.y, py=p.py, t=p.t, pt=p.pt} }
      out(name..'_dy', r[1].y - 5e-3) out(name..'_dpy', r[1].py)
    end
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        # Hard-edge focusing of a wiggler (manual): M43 = -∫k0² ds = -(live poles) h²/lₚ, h the kick
        # and lₚ the length of a pole; the terms of order h⁴ are about 1e-4 relative here.
        pole = -(HKICK**2) / POLE
        flows = (("lua", "Lua damap"), ("cpp", "C++ damap"))
        seven, six = "−7 h²/lₚ", "−6 h²/lₚ"
        print("Control cases, M43 [1/m]:")
        controls = _madng.report(
            [(f"seven poles, {n}", o[f"full_{f}_M43"], 7 * pole, seven) for f, n in flows]
            + [
                (f"fourth pole at zero field, {n}", o[f"zero_{f}_M43"], 6 * pole, six) for f, n in flows
            ],
            rtol=1e-3,
            atol=0,
        )
        back = "dir=-1 inverts dir=1"
        print("Control cases, y after a round trip minus y at the start [m]:")
        controls |= _madng.report(
            [
                ("no sub-element", o["full_dy"], 0, back),
                ("drift inside the first pole", o["inner_dy"], 0, back),
                ("drift over a pole face, fringe=0", o["nofringe_dy"], 0, back),
            ],
            rtol=0,
            atol=1e-16,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Drift sub-element in place of the fourth pole, M43 [1/m]:")
        defect = _madng.report(
            [(n, o[f"cover_{f}_M43"], 6 * pole, six) for f, n in flows], rtol=1e-3, atol=0
        )
        print("Round trip with a drift sub-element over pole faces, change of y [m]:")
        defect |= _madng.report(
            [
                ("drift over the face of poles 1 and 2", o["face_dy"], 0, back),
                ("drift in place of the fourth pole", o["cover_dy"], 0, back),
            ],
            rtol=0,
            atol=1e-16,
        )
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

