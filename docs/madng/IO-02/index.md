---
title: "IO-02: sequence:update() collapses shared element placements"
hide:
  - toc
---

# IO-02 — `sequence:update()` collapses shared element placements

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Source | [`madl_madx.mad#L469-L479`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_madx.mad#L469-L479)<br>[`madl_sequence.mad#L1629-L1670`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1629-L1670)<br>[`madl_sequence.mad#L885-L904`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L885-L904)<br>[`madl_sequence.mad#L804-L818`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L804-L818)<br>[`madl_sequence.mad#L1367-L1374`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1367-L1374)<br>[`madl_sequence.mad#L568-L588`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L568-L588)<br>[`madl_sequence.mad#L468-L511`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L468-L511)<br>[`mad_gen_sequence.rst#L216-L217`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_sequence.rst#L216-L217)<br>[`madh_sequence.mad#L116-L118`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/help/madh_sequence.mad#L116-L118)<br>[`mad_gen_sequence.rst#L254-L257`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_sequence.rst#L254-L257)<br>[`mad_gen_sequence.rst#L353-L359`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_sequence.rst#L353-L359) |

Calling `sequence:update()` on a sequence with shared elements, including a flat MAD-X sequence of
predeclared elements, silently packs them from longitudinal position s = 0. Construction places each
shared element from a temporary instance holding `at` and `from`, then replaces it with its parent
element, which carries neither attribute; `update()` then defaults to `from='prev'`. In a 13 m line
(`refer='entry'`) with elements of lengths 0.4, 1.2 and 0.6 m at 1.25, 5 and 10.5 m, `update()`
moves them to 0, 0.4 and 1.6 m and shifts a ray launched at horizontal offset x = 1 mm from −3.234
mm to −0.7107 mm at exit. Inline MAD-X definitions and unshared native instances keep their
positions.

Run `python IO-02.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-02.py"

    [Download IO-02.py](IO-02.py)

    ```python
    """IO-02: `sequence:update()` collapses shared element placements

    Calling `sequence:update()` on a sequence with shared elements, including a flat MAD-X sequence of
    predeclared elements, silently packs them from longitudinal position s = 0. Construction places each
    shared element from a temporary instance holding `at` and `from`, then replaces it with its parent
    element, which carries neither attribute; `update()` then defaults to `from='prev'`. In a 13 m line
    (`refer='entry'`) with elements of lengths 0.4, 1.2 and 0.6 m at 1.25, 5 and 10.5 m, `update()`
    moves them to 0, 0.4 and 1.6 m and shifts a ray launched at horizontal offset x = 1 mm from −3.234
    mm to −0.7107 mm at exit. Inline MAD-X definitions and unshared native instances keep their
    positions.

    The script loads a 13 m MAD-X file containing a sequence of predeclared elements (`pre`) and an
    identical sequence of inline elements (`inl`), builds matching native shared (`shared`) and unshared
    (`native`) sequences, tracks an `x = 1 mm` ray through each, calls `update()`, and repeats the
    position readout and tracking. Expected positions and exit offsets are the unchanged built values,
    which the inline MAD-X and unshared native controls preserve.
    """

    import sys

    import _madng

    MADX_FILE = """\
    fa: quadrupole, l=0.4, k1=0.7;
    ba: sbend, l=1.2, angle=0.05;
    da: quadrupole, l=0.6, k1=-0.5;
    pre: sequence, refer=entry, l=13;
     fa, at=1.25;
     ba, at=5;
     da, at=10.5;
    endsequence;
    inl: sequence, refer=entry, l=13;
     fi: quadrupole, l=0.4, k1=0.7, at=1.25;
     bi: sbend, l=1.2, angle=0.05, at=5;
     di: quadrupole, l=0.6, k1=-0.5, at=10.5;
    endsequence;
    """

    SCRIPT = r"""
    local sequence, quadrupole, sbend in MAD.element
    local beam, track in MAD
    local printf in MAD.utility

    local function out (k, v) printf("%s = %.17g\n", k, v) end

    local env = MADX {}
    env:load("flat.madx")

    local q = quadrupole 'q' { l=0.4, k1=0.7 }
    local b = sbend 'b' { l=1.2, angle=0.05 }
    local shared = sequence 'shared' { l=13, refer='entry',
      q { at=1.25, shared=true }, b { at=5, shared=true }, q { at=10.5, shared=true } }
    local native = sequence 'native' { l=13, refer='entry',
      q 'f' { at=1.25 }, b 'c' { at=5 }, q 'd' { at=10.5 } }

    local function probe (tag, seq)
      local function dump (stage)
        local t = track { sequence=seq, beam=beam {}, X0={ x=1e-3 }, observe=0 }
        for i=2,4 do out(string.format("%s_%s_s%d", tag, stage, i-1), seq:spos(i)) end
        out(string.format("%s_%s_x", tag, stage), t[#t].x)
      end
      dump("before")
      seq:update()
      dump("after")
    end

    probe("pre", env.pre)
    probe("inl", env.inl)
    probe("shared", shared)
    probe("native", native)
    """

    EXPECTED_S = (1.25, 5.0, 10.5)


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT, files={"flat.madx": MADX_FILE})["stdout"])

        print("Control cases:")
        controls: list[tuple[str, float, float, str]] = []
        for tag, label in (("pre", "MAD-X predeclared"), ("inl", "MAD-X inline")):
            for idx, want in enumerate(EXPECTED_S, 1):
                controls.append(
                    (f"{label} before, s{idx}", o[f"{tag}_before_s{idx}"], want, "built at")
                )
        controls.append(
            (
                "MAD-X pre vs inline before, exit x [m]",
                o["pre_before_x"],
                o["inl_before_x"],
                "same lattice",
            )
        )
        for tag, label in (("inl", "MAD-X inline"), ("native", "native unshared")):
            for idx, want in enumerate(EXPECTED_S, 1):
                controls.append(
                    (f"{label} after, s{idx}", o[f"{tag}_after_s{idx}"], want, "unchanged by update()")
                )
            controls.append(
                (
                    f"{label} after, exit x [m]",
                    o[f"{tag}_after_x"],
                    o[f"{tag}_before_x"],
                    "unchanged by update()",
                )
            )
        controls.append(
            (
                "native shared vs unshared before, exit x [m]",
                o["shared_before_x"],
                o["native_before_x"],
                "same lattice",
            )
        )
        if _madng.report(controls, rtol=0, atol=1e-12):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")

        print("Shared placements after update():")
        cases: list[tuple[str, float, float, str]] = []
        for tag, label in (("pre", "MAD-X predeclared"), ("shared", "native shared")):
            for idx, want in enumerate(EXPECTED_S, 1):
                cases.append((f"{label} after, s{idx}", o[f"{tag}_after_s{idx}"], want, "built at"))
            cases.append(
                (
                    f"{label} after, exit x [m]",
                    o[f"{tag}_after_x"],
                    o[f"{tag}_before_x"],
                    "built exit x",
                )
            )
        defect = _madng.report(cases, rtol=0, atol=1e-12)
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

