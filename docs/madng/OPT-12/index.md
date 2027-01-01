---
title: "OPT-12: correct steers the wrong way for correctors placed between changedir patches"
hide:
  - toc
---

# OPT-12 — `correct` steers the wrong way for correctors placed between `changedir` patches

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_correct.mad#L71-L75`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_correct.mad#L71-L75)<br>[`madl_correct.mad#L342-L351`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_correct.mad#L342-L351)<br>[`madl_correct.mad#L473-L474`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_correct.mad#L473-L474)<br>[`madl_correct.mad#L494-L498`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_correct.mad#L494-L498)<br>[`madl_dynmap.mad#L365-L372`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L365-L372)<br>[`mad_cmd_correct.rst#L41`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_correct.rst#L41)<br>[`mad_gen_elements.rst#L806`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L806) |

Two `changedir` patches reverse the direction of the elements placed between them. For
a corrector in this region, tracking reverses the kick, while `correct` uses one direction for the
whole sequence and computes the strength with the wrong sign. On a 15 m line for 450 GeV protons
with one such corrector and one monitor, the strength is −6.475 µrad instead of 6.475 µrad from the
tracked response, and the orbit at the monitor grows from 49.12 µm to 98.23 µm instead of vanishing.
The table returned by `correct` predicts a corrected orbit, so nothing signals the error. With
markers instead of the patches the correction is exact.

Run `python OPT-12.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-12.py"

    [Download OPT-12.py](OPT-12.py)

    ```python
    """OPT-12: `correct` steers the wrong way for correctors placed between `changedir` patches

    Two `changedir` patches reverse the direction of the elements placed between them. For a corrector
    in this region, tracking reverses the kick, while `correct` uses one direction for the whole
    sequence and computes the strength with the wrong sign. On a 15 m line for 450 GeV protons with one
    such corrector and one monitor, the strength is −6.475 µrad instead of 6.475 µrad from the tracked
    response, and the orbit at the monitor grows from 49.12 µm to 98.23 µm instead of vanishing. The
    table returned by `correct` predicts a corrected orbit, so nothing signals the error. With markers
    instead of the patches the correction is exact.

    The script corrects the horizontal orbit of 450 GeV protons at one monitor of a 15 m line with one
    corrector, for the methods `svd`, `lsq` and `micado`. The expected strength is minus the measured
    orbit divided by the response tracked with a 1 µrad test kick. The control is the same line with
    markers instead of the two `changedir` patches.
    """

    from __future__ import annotations

    import sys

    import _madng

    METHODS = ("svd", "lsq", "micado")

    SCRIPT = r"""
    local sequence, beam, beta0, twiss, track, correct in MAD
    local quadrupole, hkicker, monitor, marker, changedir in MAD.element
    local printf in MAD.utility
    local bm = beam { particle='proton', energy=450 }
    for key,patch in pairs{ plain=marker, patched=changedir } do
      for _,method in ipairs{'svd', 'lsq', 'micado'} do
        local seq = sequence { l=15, refer='entry', beam=bm,
          quadrupole 'q1' { at=0, l=.5, k1=.1 },
          patch 'p1' { at=2 }, hkicker 'k' { at=5 }, patch 'p2' { at=8 },
          quadrupole 'q2' { at=9, l=.5, k1=-.1 }, monitor 'm' { at=12 } }
        local function orbit () return track { sequence=seq, X0={x=1e-4}, observe=0 } end
        local model = twiss { sequence=seq, X0=beta0 { beta11=10, beta22=10 }, info=0 }
        local tag, old = key..'_'..method, orbit()
        seq.k.chkck = 1e-6 ; local test = orbit().m.x ; seq.k.chkck = 0
        local ct = correct { sequence=seq, kind='line', model=model, orbit=old, plane='x',
                             method=method, info=0 }
        printf("%s_old = %.17g\n%s_response = %.17g\n", tag, old.m.x, tag, (test-old.m.x)/1e-6)
        printf("%s_kick = %.17g\n%s_new = %.17g\n", tag, seq.k.chkck, tag, orbit().m.x)
        printf("%s_predicted = %.17g\n", tag, ct.m.x)
      end
    end
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])

        def cases(key: str, name: str) -> list[tuple[str, float, float, str]]:
            out = []
            for method in METHODS:
                tag = f"{key}_{method}"
                kick = -o[f"{tag}_old"] / o[f"{tag}_response"]
                out += [
                    (f"{name}, {method}, kick [rad]", o[f"{tag}_kick"], kick, "−x/tracked response"),
                    (f"{name}, {method}, x at the monitor [m]", o[f"{tag}_new"], 0, "corrected orbit"),
                ]
            return out

        old, response = o["patched_svd_old"], o["patched_svd_response"]
        print(f"with changedir: x before = {old:.6g} m, tracked response = {response:.6g} m/rad")
        print("Control cases:")
        controls = cases("plain", "markers")
        controls += [
            (f"changedir, {m}, x predicted by correct [m]", o[f"patched_{m}_predicted"], 0, "target")
            for m in METHODS
        ]
        # The model is linear: the tracked orbit keeps a cubic remainder far below 1e-10 m.
        if _madng.report(controls, rtol=1e-6, atol=1e-11):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Corrector between changedir patches:")
        _madng.verdict(_madng.report(cases("patched", "changedir"), rtol=1e-6, atol=1e-11))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">horizontal plane of a line</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">both planes of a line, and a ring</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

