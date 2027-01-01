---
title: "IO-18: mtable:read turns nil and false cells into 0 when the first cell of the column is numeric"
hide:
  - toc
---

# IO-18 — `mtable:read` turns `nil` and `false` cells into 0 when the first cell of the column is numeric

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Source | [`madl_mtable.mad#L1845-L1876`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_mtable.mad#L1845-L1876)<br>[`madl_mtable.mad#L766-L777`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_mtable.mad#L766-L777)<br>[`madl_mtable.mad#L1033-L1039`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_mtable.mad#L1033-L1039)<br>[`mad_gen_mtable.rst#L243-L244`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_mtable.rst#L243-L244)<br>[`mad_gen_mtable.rst#L38-L39`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_mtable.rst#L38-L39) |

`mtable:read` silently replaces `nil` and `false` cells of a TFS column with 0 when the
first cell of the column is a number. At the second row, a column starting with a number is
specialized into a real vector, and every later `nil` or `false` entry is stored as 0. A missing
measurement or boolean flag is then read back as a measured zero, although the manual lists `nil`
and booleans as readable and states that each cell's type is deduced from its value. The same rows
are read accurately when a non-numeric cell comes first, or with `novector=true`.

Run `python IO-18.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-18.py"

    [Download IO-18.py](IO-18.py)

    ```python
    """IO-18: `mtable:read` turns `nil` and `false` cells into 0 when the first cell of the column is numeric

    `mtable:read` silently replaces `nil` and `false` cells of a TFS column with 0 when the first cell
    of the column is a number. At the second row, a column starting with a number is specialized into a
    real vector, and every later `nil` or `false` entry is stored as 0. A missing measurement or boolean
    flag is then read back as a measured zero, although the manual lists `nil` and booleans as readable
    and states that each cell's type is deduced from its value. The same rows are read accurately when a
    non-numeric cell comes first, or with `novector=true`.

    The script writes a TFS column holding a number, `nil` and `false`, once starting with the number
    and once with `nil`, and reads both files with `mtable:read`. The expected cells are the ones
    written in the file. The file starting with `nil`, and the read of the other file with
    `novector=true`, are the control cases.
    """

    import sys

    import _madng

    CELLS = {"a": "1.5", "b": "nil", "c": "false", "d": "2.5"}


    def tfs(names: str) -> str:
        return "* name val\n$ %s %le\n" + "".join(f' "{n}" {CELLS[n]}\n' for n in names)


    SCRIPT = r"""
    local mtable in MAD
    local function show (label, t)
      for i=1,#t do print(string.format('%s|%s|%s', label, t[i].name, tostring(t[i].val))) end
    end
    show('nil', mtable:read('nil_first.tfs'))
    show('novector', (mtable { novector=true }):read('number_first.tfs'))
    show('number', mtable:read('number_first.tfs'))
    """


    def main() -> None:
        print(_madng.mad_version())
        files = {"number_first.tfs": tfs("abcd"), "nil_first.tfs": tfs("bacd")}
        got: dict[str, dict[str, str]] = {"nil": {}, "novector": {}, "number": {}}
        for line in _madng.run_mad(SCRIPT, files=files)["stdout"].splitlines():
            label, name, value = line.split("|")
            got[label][name] = value

        def off(label: str, key: str) -> bool:
            bad = False
            for name, token in CELLS.items():
                agrees = got[key][name] == token
                bad = bad or not agrees
                print(
                    f"{label}, row {name}: observed {got[key][name]}, expected {token} (cell in the file), "
                    f"{'agrees' if agrees else 'off'}"
                )
            return bad

        print("Control cases:")
        if any([off("nil row first", "nil"), off("number first, novector=true", "novector")]):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Default read of the column that starts with a number:")
        _madng.verdict(off("number first", "number"))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

