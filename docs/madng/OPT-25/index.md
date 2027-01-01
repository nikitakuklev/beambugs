---
title: "OPT-25: correct rebuilds the beam charge from the particle name, mis-steering beams created with explicit charge or option.nocharge"
hide:
  - toc
---

# OPT-25 — `correct` rebuilds the beam charge from the particle name, mis-steering beams created with explicit `charge` or `option.nocharge`

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_correct.mad#L64-L73`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_correct.mad#L64-L73)<br>[`madl_correct.mad#L498`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_correct.mad#L498)<br>[`madl_beam.mad#L263-L268`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_beam.mad#L263-L268)<br>[`madl_track.mad#L257`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L257)<br>[`mad_cmd_correct.rst#L41`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_correct.rst#L41)<br>[`mad_gen_beam.rst#L167`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_beam.rst#L167)<br>[`mad_gen_beam.rst#L208`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_beam.rst#L208) |

`correct` divides the orbit-corrector strengths by the beam charge, which it rebuilds
from the particle name saved in the model table. An explicit charge, as in
`beam{particle='proton', charge=-1}`, is therefore ignored, and so is `option.nocharge` (which
replaces a particle by an equivalent one of charge 1) if reset after beam creation. In a 60 m ring
of six FODO cells with one 50 µrad corrector error, correcting the orbit for this beam of charge −1
doubles the rms orbit from 0.3300 mm to 0.6601 mm instead of cancelling it to zero. The standard
`proton` and `antiproton` beams are corrected to zero.

Run `python OPT-25.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-25.py"

    [Download OPT-25.py](OPT-25.py)

    ```python
    """OPT-25: `correct` rebuilds the beam charge from the particle name, mis-steering beams created with explicit `charge` or `option.nocharge`

    `correct` divides the orbit-corrector strengths by the beam charge, which it rebuilds from the
    particle name saved in the model table. An explicit charge, as in
    `beam{particle='proton', charge=-1}`, is therefore ignored, and so is `option.nocharge` (which
    replaces a particle by an equivalent one of charge 1) if reset after beam creation. In a 60 m ring
    of six FODO cells with one 50 µrad corrector error, correcting the orbit for this beam of charge −1
    doubles the rms orbit from 0.3300 mm to 0.6601 mm instead of cancelling it to zero. The standard
    `proton` and `antiproton` beams are corrected to zero.

    The script corrects the horizontal orbit of a ring of six FODO cells with one corrector error, for
    beams with the charge of their particle, with an explicit charge, and created with
    `option.nocharge`. The strengths are divided by the charge, so that all rings are the same, and the
    corrected orbit should vanish, since the error is at a corrector. The controls are the beams
    `proton` and `antiproton`, and the `nocharge` beam with the option still set during the correction.
    """

    from __future__ import annotations

    import sys

    import _madng

    SCRIPT = r"""
    local sequence, beam, twiss, correct, option in MAD
    local quadrupole, hkicker, monitor in MAD.element
    local printf in MAD.utility
    -- q: charge seen by the magnets; the strengths are divided by it, so that all rings are the same
    local function run (key, bm, nocharge)
      local q, s = bm.charge, { l=60, refer='entry', beam=bm }
      for i=0,5 do
        s[#s+1] = quadrupole ('qf'..i) { at=10*i  , l=.5, k1= .5/q }
        s[#s+1] = monitor    ('m' ..i) { at=10*i+1 }
        s[#s+1] = hkicker    ('k' ..i) { at=10*i+2 }
        s[#s+1] = quadrupole ('qd'..i) { at=10*i+5, l=.5, k1=-.5/q }
      end
      local seq = sequence (s)
      local function rms (tw)
        local sum = 0 ; for i=0,5 do sum = sum + tw['m'..i].x^2 end
        return math.sqrt(sum/6)
      end
      local model = twiss { sequence=seq, info=0 }
      seq.k2.kick = 5e-5/q                        -- the error to correct
      local orbit = twiss { sequence=seq, info=0 }
      option.nocharge = nocharge
      correct { sequence=seq, model=model, orbit=orbit, plane='x', method='svd', info=0 }
      option.nocharge = false
      local after = twiss { sequence=seq, info=0 }
      printf("%s_charge = %d\n%s_before = %.17g\n%s_after = %.17g\n", key, q, key, rms(orbit), key, rms(after))
    end
    run('proton'    , beam { particle='proton'    , energy=10 }, false)
    run('antiproton', beam { particle='antiproton', energy=10 }, false)
    run('negative'  , beam { particle='proton'    , energy=10, charge=-1 }, false)
    run('double'    , beam { particle='proton'    , energy=10, charge= 2 }, false)
    option.nocharge = true
    local electron = beam { particle='electron', energy=10 } -- equivalent particle of charge +1
    option.nocharge = false
    run('kept' , electron, true )
    run('reset', electron, false)
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        names = {
            "proton": "particle='proton'",
            "antiproton": "particle='antiproton'",
            "kept": "electron, nocharge at creation and in correct",
            "negative": "particle='proton', charge=-1",
            "double": "particle='proton', charge=2",
            "reset": "electron, nocharge at creation only",
        }

        def case(key: str) -> tuple[str, float, float, str]:
            # One corrector per monitor and one error at a corrector: the correction is exact.
            label = f"{names[key]}, rms x after correction [m]"
            return label, o[f"{key}_after"], 0, "corrected orbit"

        before = o["proton_before"]
        print("Control cases:")
        controls: list[tuple[str, float, float, str]] = [
            (f"{name}, rms x before correction [m]", o[f"{key}_before"], before, "same ring")
            for key, name in names.items()
        ]
        controls += [case(key) for key in ("proton", "antiproton", "kept")]
        if _madng.report(controls, rtol=1e-6, atol=1e-9):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Charge different from that of the named particle:")
        bad = ("negative", "double", "reset")
        defect = _madng.report([case(key) for key in bad], rtol=0, atol=1e-9)
        # correct divides the strengths by the charge q₀ of the name, tracking multiplies them by q:
        # the correction is q/q₀ times the right one and leaves |1 − q/q₀| of the orbit.
        for key, q0 in zip(bad, (1, 1, -1), strict=True):
            ratio, factor = o[f"{key}_after"] / o[f"{key}_before"], abs(1 - o[f"{key}_charge"] / q0)
            print(f"{names[key]}: rms after/before = {ratio:.6f}, |1 − q/q₀| = {factor:g}")
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">horizontal plane of a ring, SVD</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">vertical plane of a line, LSQ</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

