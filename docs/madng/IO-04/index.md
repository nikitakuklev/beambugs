---
title: "IO-04: sequence:install of a sub-sequence leaves preceding overlaps undetected"
hide:
  - toc
---

# IO-04 — `sequence:install` of a sub-sequence leaves preceding overlaps undetected

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_sequence.mad#L1575-L1595`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1575-L1595)<br>[`madl_sequence.mad#L120-L129`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L120-L129)<br>[`madl_sequence.mad#L1606-L1619`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1606-L1619)<br>[`madl_sequence.mad#L1822-L1827`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1822-L1827)<br>[`madl_sequence.mad#L143-L168`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L143-L168)<br>[`madl_sequence.mad#L234-L242`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L234-L242)<br>[`mad_gen_sequence.rst#L183-L190`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_sequence.rst#L183-L190)<br>[`mad_gen_sequence.rst#L299-L300`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_sequence.rst#L299-L300) |

Installing a multi-element sub-sequence with `sequence:install` silently accepts overlaps between
the sub-sequence's first element and the element preceding it. After copying the sub-sequence's
elements, `install` checks implicit drifts only around the last inserted element, although the
manual states that implicit drifts are checked after each installation. In a 20 m unpowered line
(`refer='entry'`) with a quadrupole from 2 to 3.5 m, installing a three-element sub-sequence whose
first element starts at 3.3 m succeeds; `track` skips the −0.2 m drift and advances a ray with
normalized horizontal momentum pₓ = 10⁻³ over 20.20 m instead of 20.00 m. Single elements,
single-element sub-sequences and overlaps at the last inserted element raise the negative-drift
error.

Run `python IO-04.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-04.py"

    [Download IO-04.py](IO-04.py)

    ```python
    """IO-04: `sequence:install` of a sub-sequence leaves preceding overlaps undetected

    Installing a multi-element sub-sequence with `sequence:install` silently accepts overlaps between
    the sub-sequence's first element and the element preceding it. After copying the sub-sequence's
    elements, `install` checks implicit drifts only around the last inserted element, although the
    manual states that implicit drifts are checked after each installation. In a 20 m unpowered line
    (`refer='entry'`) with a quadrupole from 2 to 3.5 m, installing a three-element sub-sequence whose
    first element starts at 3.3 m succeeds; `track` skips the −0.2 m drift and advances a ray with
    normalized horizontal momentum pₓ = 10⁻³ over 20.20 m instead of 20.00 m. Single elements,
    single-element sub-sequences and overlaps at the last inserted element raise the negative-drift
    error.

    The script installs a three-element sub-sequence overlapping a preceding quadrupole by 0.2 m and by
    4 m, checks whether `install` raises, runs `check_sequ()`, and tracks an unpowered `px = 1e-3` ray
    against the analytic drift displacement `L * px / sqrt(1 - px^2)`. Controls test a single-element
    sub-sequence, a single quadrupole, an overlap at the sub-sequence's last element, and a
    non-overlapping installation.
    """

    import math
    import sys

    import _madng

    PX = 1e-3
    LINE_L = 20.0

    SCRIPT = r"""
    local sequence, quadrupole in MAD.element
    local beam, track in MAD
    local printf in MAD.utility

    local function out (k, v) printf("%s = %.17g\n", k, v) end
    local function sub3 (pfx)
      return sequence (pfx..'sub') { l=6, refer='entry',
        quadrupole (pfx..'f') { l=1, at=0.5 },
        quadrupole (pfx..'m') { l=1, at=2.5 },
        quadrupole (pfx..'z') { l=1, at=4.5 } }
    end
    local function track_x (s)
      local t = track { sequence=s, beam=beam {}, X0={ px=1e-3 }, observe=0 }
      return t[#t].x
    end

    -- Controls that must reject overlap
    local c_single_sub = sequence 'c1' { l=20, refer='entry', quadrupole 'qa' { l=1.5, at=2 } }
    local sub1 = sequence 'sub1' { l=2, refer='entry', quadrupole 'f1' { l=1, at=0.5 } }
    local ok1 = pcall(function() c_single_sub:install { elements={ sub1 { at=2.8 } } } end)
    out("ctrl_single_sub_ok", ok1 and 1 or 0)

    local c_single_elm = sequence 'c2' { l=20, refer='entry', quadrupole 'qa' { l=1.5, at=2 } }
    local ok2 = pcall(function() c_single_elm:install { elements={ quadrupole 'q1' { l=1, at=3.3 } } } end)
    out("ctrl_single_elm_ok", ok2 and 1 or 0)

    local c_tail = sequence 'c3' { l=20, refer='entry', quadrupole 'qc' { l=1, at=7 } }
    local ok3 = pcall(function() c_tail:install { elements={ sub3('t') { at=2 } } } end)
    out("ctrl_tail_overlap_ok", ok3 and 1 or 0)

    -- Non-overlapping control
    local c_clean = sequence 'c4' { l=20, refer='entry', quadrupole 'qa' { l=1.5, at=2 } }
    local ok4 = pcall(function() c_clean:install { elements={ sub3('ok') { at=4 } } } end)
    out("ctrl_clean_ok", ok4 and 1 or 0)
    out("ctrl_clean_x", track_x(c_clean))

    -- Defect case A: 0.2 m overlap between qa [2, 3.5] and Af [3.3, 4.3]
    local seqA = sequence 'A' { l=20, refer='entry', quadrupole 'qa' { l=1.5, at=2 } }
    local okA = pcall(function() seqA:install { elements={ sub3('A') { at=2.8 } } } end)
    local chkA = pcall(function() seqA:check_sequ() end)
    out("caseA_install_ok", okA and 1 or 0)
    out("caseA_check_ok", chkA and 1 or 0)
    out("caseA_x", okA and track_x(seqA) or -1)

    -- Defect case A2: 4 m overlap between ql [1, 6.5] and Bf [2.5, 3.5]
    local seqB = sequence 'B' { l=20, refer='entry', quadrupole 'ql' { l=5.5, at=1 } }
    local okB = pcall(function() seqB:install { elements={ sub3('B') { at=2 } } } end)
    local chkB = pcall(function() seqB:check_sequ() end)
    out("caseB_install_ok", okB and 1 or 0)
    out("caseB_check_ok", chkB and 1 or 0)
    out("caseB_x", okB and track_x(seqB) or -1)
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        # Exact unpowered drift displacement: x = L * px / sqrt(1 - px^2)
        x_20m = LINE_L * PX / math.sqrt(1.0 - PX * PX)
        pz = math.sqrt(1.0 - PX * PX)

        print("Control cases:")
        controls = [
            (
                "single-element sub-sequence overlap accepted (0=rejected)",
                o["ctrl_single_sub_ok"],
                0.0,
                "manual: negative drift error",
            ),
            (
                "single quadrupole overlap accepted (0=rejected)",
                o["ctrl_single_elm_ok"],
                0.0,
                "manual: negative drift error",
            ),
            (
                "trailing-element overlap accepted (0=rejected)",
                o["ctrl_tail_overlap_ok"],
                0.0,
                "manual: negative drift error",
            ),
            (
                "non-overlapping sub-sequence accepted (1=accepted)",
                o["ctrl_clean_ok"],
                1.0,
                "no overlap",
            ),
            ("non-overlapping exit x [m]", o["ctrl_clean_x"], x_20m, "L*px/sqrt(1-px^2), L=20 m"),
        ]
        if _madng.report(controls, rtol=1e-12, atol=1e-15):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")

        print("Multi-element sub-sequence overlapping preceding element:")
        cases = [
            (
                "0.2 m overlap: install accepted (0=rejected)",
                o["caseA_install_ok"],
                0.0,
                "manual: negative drift error",
            ),
            (
                "0.2 m overlap: tracked effective length [m]",
                o["caseA_x"] * pz / PX,
                LINE_L,
                "sequence l=20 m (check_sequ rejects)",
            ),
            (
                "4.0 m overlap: install accepted (0=rejected)",
                o["caseB_install_ok"],
                0.0,
                "manual: negative drift error",
            ),
            (
                "4.0 m overlap: tracked effective length [m]",
                o["caseB_x"] * pz / PX,
                LINE_L,
                "sequence l=20 m (check_sequ rejects)",
            ),
        ]
        defect = _madng.report(cases, rtol=0, atol=1e-9)
        print(
            f"check_sequ() catches the accepted overlaps: 0.2 m -> rejected={o['caseA_check_ok'] == 0.0}, "
            f"4.0 m -> rejected={o['caseB_check_ok'] == 0.0}"
        )
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

