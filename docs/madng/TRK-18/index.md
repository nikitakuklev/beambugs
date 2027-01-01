---
title: "TRK-18: A misaligned element with kill_body=true closes its misalignment with its nominal length, displacing everything downstream"
hide:
  - toc
---

# TRK-18 — A misaligned element with `kill_body=true` closes its misalignment with its nominal length, displacing everything downstream

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_etrck.mad#L996-L1008`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L996-L1008)<br>[`madl_esurv.mad#L175-L187`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_esurv.mad#L175-L187)<br>[`madl_geomap.mad#L271-L300`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_geomap.mad#L271-L300)<br>[`madl_dynmap.mad#L477-L490`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L477-L490)<br>[`mad_dynmap.cpp#L336-L345`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L336-L345)<br>[`madl_geomap.mad#L212-L224`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_geomap.mad#L212-L224)<br>[`mad_gen_elements.rst#L217-L218`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L217-L218)<br>[`mad_phy_geomap.rst#L89-L90`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_geomap.rst#L89-L90)<br>[`mad_phy_alignments.rst#L24`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_alignments.rst#L24) |

An element that combines `kill_body=true` with a yaw misalignment (`dtheta`) displaces
everything downstream. Although the body is skipped, `survey` and `track` undo the misalignment at
the exit as if the reference frame had advanced by the element's nominal length. A 2 m `quadrupole`
with `kill_body=true` and `dtheta = 1` mrad shifts the survey exit frame by −2 mm and the tracked
orbit by +2 mm in both particles and C++ damaps. A skipped body leaves the frame at the entry, so
both should stay at zero, as they do without misalignment or for a misaligned field-free element
with its body intact.

Run `python TRK-18.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-18.py"

    [Download TRK-18.py](TRK-18.py)

    ```python
    """TRK-18: A misaligned element with `kill_body=true` closes its misalignment with its nominal length, displacing everything downstream

    An element that combines `kill_body=true` with a yaw misalignment (`dtheta`) displaces everything
    downstream. Although the body is skipped, `survey` and `track` undo the misalignment at the exit as
    if the reference frame had advanced by the element's nominal length. A 2 m `quadrupole` with
    `kill_body=true` and `dtheta = 1` mrad shifts the survey exit frame by −2 mm and the tracked orbit
    by +2 mm in both particles and C++ damaps. A skipped body leaves the frame at the entry, so both
    should stay at zero, as they do without misalignment or for a misaligned field-free element with
    its body intact.

    The script surveys and tracks a killed 2 m `quadrupole` with `dtheta = 1` mrad and fringe fields
    off, as a particle and as an order-1 C++ damap. Without body and fringe the element must be the
    identity, so the exit frame and the reference particle stay at the origin. The aligned killed
    quadrupole, a horizontal shift `dx` that commutes with a straight body, and a misaligned field-free
    element with its body intact are the control cases.
    """

    import sys

    import _madng

    SCRIPT = r"""
    local beam, sequence, survey, track in MAD
    local E = MAD.element
    local printf in MAD.utility
    local b = beam { particle='proton', energy=100 }
    local cases = {
      quad_none   = {},
      quad_dx     = { dx=1e-3 },
      quad_dtheta = { dtheta=1e-3 },
    }
    for name,al in pairs(cases) do
      local seq = sequence { l=2, refer='entry', E.quadrupole 'mag' { at=0, l=2, k1=0.1, kill_body=true, misalign=al } }
      local sv = survey { sequence=seq }
      printf("%s_X = %.17g\n", name, sv.x[#sv])
      for flow,mo in pairs{ particle=false, cpp=1 } do
        local _, m = track { sequence=seq, beam=b, X0={}, fringe=false, mapdef=mo, save=false }
        local val = \v -> mo and v:get0() or v
        printf("%s_%s_x = %.17g\n", name, flow, val(m[1].x))
      end
    end
    -- the misaligned quadrupole with its body and no gradient: a field-free element moves nothing
    local seq = sequence { l=2, refer='entry', E.quadrupole 'mag' { at=0, l=2, misalign={dtheta=1e-3} } }
    local sv = survey { sequence=seq }
    local _, m = track { sequence=seq, beam=b, X0={}, save=false }
    printf("body_X = %.17g\nbody_x = %.17g\n", sv.x[#sv], m[1].x)
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        # Without body and fringe the element is a point at the entry of the nominal frame: the entry
        # misalignment and its exit closure cancel, so the exit frame is at the origin and the reference
        # particle stays on the axis.
        same = "identity"

        def cases(name, label):
            return [
                (f"{label}, survey X [m]", o[f"{name}_X"], 0, same),
                (f"{label}, particle x [m]", o[f"{name}_particle_x"], 0, same),
                (f"{label}, C++ damap x [m]", o[f"{name}_cpp_x"], 0, same),
            ]

        print("Control cases:")
        controls = _madng.report(
            [
                ("field-free with its body, dtheta, survey X [m]", o["body_X"], 0, "no field"),
                ("field-free with its body, dtheta, particle x [m]", o["body_x"], 0, "no field"),
            ]
            + cases("quad_none", "killed quadrupole, aligned")
            + cases("quad_dx", "killed quadrupole, dx = 1 mm"),
            rtol=0,
            atol=1e-15,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Misaligned 2 m quadrupole with kill_body=true:")
        defect = _madng.report(
            cases("quad_dtheta", "killed quadrupole, dtheta = 1 mrad"),
            rtol=0,
            atol=1e-15,
        )
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">also `dphi` and curved elements (`dx`, `dz`, `dtheta`, `dpsi`)</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

