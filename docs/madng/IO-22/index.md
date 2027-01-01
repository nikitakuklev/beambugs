---
title: "IO-22: pymadng item access on a reference interprets backslashes in string keys as Lua escapes"
hide:
  - toc
---

# IO-22 — pymadng item access on a reference interprets backslashes in string keys as Lua escapes

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on pymadng release [v1.0.1](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/tree/v1.0.1) (`93b2cd9`) |
| Source | [`madp_pymad.py#L409-L412`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_pymad.py#L409-L412)<br>[`madp_classes.py#L47-L58`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_classes.py#L47-L58)<br>[`madp_pymad.py#L856-L897`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_pymad.py#L856-L897)<br>[`madp_pymad.py#L391-L404`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_pymad.py#L391-L404) |

Indexing a pymadng reference with a string key that contains a backslash reads or
writes another key. pymadng inserts the key between quotes into Lua source without escaping it, so
Lua turns sequences such as `\b`, `\n` or `\065` into other characters. For a Lua table `cfg` that
holds the value 1.5 under the key `\beta_x`, `mad.cfg[r'\beta_x']` raises `KeyError`, and
`mad.cfg[r'\beta_x'] = 7.5` leaves 1.5 in place and creates a second key that starts with a
backspace character. If that second key already exists, its value is returned without an error. Keys
without backslashes, single quotes or line breaks work, and whole dictionaries are transferred with
the right keys.

Run `python IO-22.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-22.py"

    [Download IO-22.py](IO-22.py)

    ```python
    r"""IO-22: pymadng item access on a reference interprets backslashes in string keys as Lua escapes

    Indexing a pymadng reference with a string key that contains a backslash reads or writes another
    key. pymadng inserts the key between quotes into Lua source without escaping it, so Lua turns
    sequences such as `\b`, `\n` or `\065` into other characters. For a Lua table `cfg` that holds the
    value 1.5 under the key `\beta_x`, `mad.cfg[r'\beta_x']` raises `KeyError`, and `mad.cfg[r'\beta_x']
    = 7.5` leaves 1.5 in place and creates a second key that starts with a backspace character. If that
    second key already exists, its value is returned without an error. Keys without backslashes, single
    quotes or line breaks work, and whole dictionaries are transferred with the right keys.

    Setup: Install pymadng in the active Python environment; the script connects it to the MAD-NG
    executable named by MADNG_BIN.

    The script sends a dictionary with one key to MAD-NG, reads and then overwrites its value by item
    access on the reference, and lists the keys held by MAD-NG as byte codes. The expected result is
    that of a Python dictionary receiving the same operations. Keys without a backslash, one of them
    holding a tab character, are the control cases.
    """

    import os
    import sys

    import _madng
    import pymadng
    from pymadng import MAD

    PLAIN = ["beta_x", "MQ.1", "tab\there"]
    BACKSLASH = [r"\beta_x", r"C:\new\run", r"\065"]

    # The keys held by MAD-NG, as their byte codes, with the values: `98 101 116 97=1.5`.
    KEYS = """
    local r = {}
    for k,v in pairs(cfg) do r[#r+1] = table.concat({string.byte(k, 1, -1)}, ' ')..'='..v end
    py:send(r, true)
    """


    def main() -> None:
        for key, val in _madng.THREADS.items():
            os.environ.setdefault(key, val)
        print(f"{_madng.mad_version()}; pymadng {pymadng.__version__}")

        with MAD(mad_path=str(_madng.binary())) as mad:

            def held() -> dict[str, float]:
                mad.send(KEYS)
                pairs = (item.split("=") for item in sorted(mad.recv()))
                return {bytes(map(int, k.split())).decode(): float(v) for k, v in pairs}

            def off(key: str) -> bool:
                mad["cfg"] = {key: 1.5}  # by value, no key in Lua source
                if held() != {key: 1.5}:
                    sys.exit(f"The key {key!r} did not reach MAD-NG; the comparison is invalid.")
                try:
                    read = float(mad.cfg[key])
                except KeyError:
                    read = "KeyError"
                mad.cfg[key] = 7.5
                after = held()
                agrees = read == 1.5 and after == {key: 7.5}
                print(
                    f"key {key!r}: observed read {read}, after writing 7.5 {after}, "
                    f"expected read 1.5, after writing 7.5 {{{key!r}: 7.5}} (a dict with that key), "
                    f"{'agrees' if agrees else 'off'}"
                )
                return not agrees

            print("Control cases:")
            controls = [off(key) for key in PLAIN]
            if any(controls):
                sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
            print("Keys with a backslash:")
            defect = [off(key) for key in BACKSLASH]
        _madng.verdict(any(defect))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | pymadng 1.0.1 (`93b2cd914cb5`), pymadng 1.0.1 source (93b2cd914cb5), Python 3.13, MAD-NG 1.2.0 (78b2387e982b), CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | pymadng 1.0.1 (`93b2cd914cb5`), pymadng 1.0.1 source (93b2cd914cb5), Python 3.13, MAD-NG 1.2.0 (78b2387e982b), CPU, serial |

