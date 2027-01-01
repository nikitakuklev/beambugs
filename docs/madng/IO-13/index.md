---
title: "IO-13: Nested pymadng references into a Lua table quote every key, so integer keys read None or a string-keyed entry"
hide:
  - toc
---

# IO-13 — Nested pymadng references into a Lua table quote every key, so integer keys read `None` or a string-keyed entry

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on pymadng release [v1.0.1](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/tree/v1.0.1) (`93b2cd9`) |
| Source | [`madp_pymad.py#L880-L897`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_pymad.py#L880-L897)<br>[`madp_pymad.py#L843-L853`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_pymad.py#L843-L853)<br>[`madl_pymad.mad#L257-L288`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_pymad.mad#L257-L288)<br>[`mad_gen_python.rst#L63-L64`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_python.rst#L63-L64)<br>[`mad_gen_python.rst#L78`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_python.rst#L78) |

Reading a Lua table with both integer and string keys from Python through pymadng gives
broken references to the tables nested under integer keys. pymadng returns a `dict` with the right
keys, but it builds every nested reference with the key in quotes, so the reference under key 1
points to the string key `'1'`. For the Lua table `cfg = {{k=11}, {k=12}, sub={k=13}}`,
`mad.cfg.eval()[1].eval()` returns `None` instead of `{'k': 11}`. If the table also has the string
key `'1'`, the reference silently reads and writes that entry instead. Tables nested under ordinary
string keys or in pure lists are reached correctly.

Run `python IO-13.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-13.py"

    [Download IO-13.py](IO-13.py)

    ```python
    """IO-13: Nested pymadng references into a Lua table quote every key, so integer keys read `None` or a string-keyed entry

    Reading a Lua table with both integer and string keys from Python through pymadng gives broken
    references to the tables nested under integer keys. pymadng returns a `dict` with the right keys,
    but it builds every nested reference with the key in quotes, so the reference under key 1 points to
    the string key `'1'`. For the Lua table `cfg = {{k=11}, {k=12}, sub={k=13}}`,
    `mad.cfg.eval()[1].eval()` returns `None` instead of `{'k': 11}`. If the table also has the string
    key `'1'`, the reference silently reads and writes that entry instead. Tables nested under ordinary
    string keys or in pure lists are reached correctly.

    Setup: Install pymadng in the active Python environment; the script connects it to the MAD-NG
    executable named by MADNG_BIN.

    The script creates tables with nested tables in MAD-NG, receives them with `.eval()` and reads the
    field `k` through the nested references. The expected values are the same fields sent by MAD-NG
    itself, without a reference. A pure list and string keys are the control cases, and a write through
    the reference under key 1 of a table that also has the key '1' shows which entry it reaches.
    """

    import os
    import sys

    import _madng
    import pymadng
    from pymadng import MAD


    def main() -> None:
        for key, val in _madng.THREADS.items():
            os.environ.setdefault(key, val)
        print(f"{_madng.mad_version()}; pymadng {pymadng.__version__}")

        with MAD(mad_path=str(_madng.binary())) as mad:

            def direct(expr: str) -> int:
                """Value of an expression sent by MAD-NG itself, without any reference."""
                mad.send(f"py:send({expr})")
                return int(mad.recv())

            def off(label: str, observed, expected, source: str) -> bool:
                print(
                    f"{label}: observed {observed}, expected {expected} ({source}), "
                    f"{'agrees' if observed == expected else 'off'}"
                )
                return observed != expected

            def nested(ref) -> int | None:
                """Field k of the nested table behind a reference, None when the reference is empty."""
                table = ref.eval()
                return None if table is None else int(table["k"])

            mad.send("lst = { {k=11}, {k=12} }")
            mad.send("cfg = { {k=11}, {k=12}, sub={k=13} }")
            mad.send("two = { {k=1}, ['1']={k=77} }")
            lst, cfg, two = mad.lst.eval(), mad.cfg.eval(), mad.two.eval()

            print("Control cases:")
            controls = [
                off("list lst, item 1, k", nested(lst[0]), direct("lst[1].k"), "MAD lst[1].k"),
                off("dict cfg, key 'sub', k", nested(cfg["sub"]), direct("cfg.sub.k"), "MAD cfg.sub.k"),
                off("dict two, key '1', k", nested(two["1"]), direct("two['1'].k"), "MAD two['1'].k"),
            ]
            if any(controls):
                sys.exit("A control case disagrees with its expected value; the comparison is invalid.")

            print("Nested tables under integer keys:")
            defect = [
                off("dict cfg, key 1, k", nested(cfg[1]), direct("cfg[1].k"), "MAD cfg[1].k"),
                off("dict cfg, key 2, k", nested(cfg[2]), direct("cfg[2].k"), "MAD cfg[2].k"),
                off("dict two, key 1, k", nested(two[1]), direct("two[1].k"), "MAD two[1].k"),
            ]
            two[1].k = 5
            defect += [
                off("after two[1].k = 5, MAD two[1].k", direct("two[1].k"), 5, "value written"),
                off("after two[1].k = 5, MAD two['1'].k", direct("two['1'].k"), 77, "not written"),
            ]
        _madng.verdict(any(defect))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | pymadng 1.0.1 (`93b2cd914cb5`), pymadng 1.0.1 source (93b2cd914cb5), Python 3.13, MAD-NG 1.2.0 (78b2387e982b), CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | pymadng 1.0.1 (`93b2cd914cb5`), pymadng 1.0.1 source (93b2cd914cb5), Python 3.13, MAD-NG 1.2.0 (78b2387e982b), CPU, serial |

