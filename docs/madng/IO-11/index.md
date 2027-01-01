---
title: "IO-11: mtable:addrow drops named cells of mixed positional-and-named rows"
hide:
  - toc
---

# IO-11 — `mtable:addrow` drops named cells of mixed positional-and-named rows

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_mtable.mad#L1024-L1044`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_mtable.mad#L1024-L1044)<br>[`madl_mtable.mad#L1046-L1070`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_mtable.mad#L1046-L1070)<br>[`mad_gen_mtable.rst#L168-L174`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_mtable.rst#L168-L174) |

Appending a row that mixes positional and named cells to an mtable, such as
`t:addrow{'q3', s=2.5, k1=0.23}`, silently drops the named cells. `addrow` fills only as many
columns as the row has positional cells and never looks up the others by name, although the manual
allows both forms to be combined in one row. In a table with the columns `name`, `s` and `k1`, the
appended row keeps its name, while its position s = 2.5 m and normalized gradient k₁ = 0.23 m⁻² read
back as 0 once another row follows. Fully positional rows, fully named rows, and mixed rows inserted
before an existing row with `insrow` keep all their cells.

Run `python IO-11.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-11.py"

    [Download IO-11.py](IO-11.py)

    ```python
    """IO-11: `mtable:addrow` drops named cells of mixed positional-and-named rows

    Appending a row that mixes positional and named cells to an mtable, such as `t:addrow{'q3', s=2.5,
    k1=0.23}`, silently drops the named cells. `addrow` fills only as many columns as the row has
    positional cells and never looks up the others by name, although the manual allows both forms to be
    combined in one row. In a table with the columns `name`, `s` and `k1`, the appended row keeps its
    name, while its position s = 2.5 m and normalized gradient k₁ = 0.23 m⁻² read back as 0 once
    another row follows. Fully positional rows, fully named rows, and mixed rows inserted before an existing row
    with `insrow` keep all their cells.

    The script builds the same five-row table with its third and fourth rows given as positional, named
    and mixed rows appended with `addrow`, and as mixed rows inserted with `insrow`. The expected cells
    are the values given in the rows. The positional, named and inserted rows are the control cases.
    """

    import sys

    import _madng

    # Rows of the table: name, s [m], k1 [1/m^2]
    ROWS = [
        ("q1", 0.5, 0.21),
        ("q2", 1.5, -0.22),
        ("q3", 2.5, 0.23),
        ("q4", 3.5, -0.24),
        ("q5", 4.5, 0.25),
    ]

    SCRIPT = r"""
    local mtable in MAD
    local printf in MAD.utility
    local rows = { {'q1',0.5,0.21}, {'q2',1.5,-0.22}, {'q3',2.5,0.23}, {'q4',3.5,-0.24}, {'q5',4.5,0.25} }
    local form = {
      positional = \r -> { r[1], r[2], r[3] },
      named      = \r -> { name=r[1], s=r[2], k1=r[3] },
      mixed      = \r -> { r[1], s=r[2], k1=r[3] } }
    local function dump (key, t)
      for i=1,#t do
        printf("%s_%s_s = %.17g\n" , key, t[i].name, t[i].s)
        printf("%s_%s_k1 = %.17g\n", key, t[i].name, t[i].k1)
      end
    end
    for key,f in pairs(form) do -- rows q3 and q4 in the form under test, the others positional
      local t = mtable 'tab' { {'name'}, 's', 'k1' }
      for i,r in ipairs(rows) do t:addrow((i == 3 or i == 4) and f(r) or form.positional(r)) end
      dump(key, t)
    end
    local t = mtable 'tab' { {'name'}, 's', 'k1' } -- q3 and q4 inserted before q5
    for _,i in ipairs{1, 2, 5} do t:addrow(form.positional(rows[i])) end
    t:insrow(3, form.mixed(rows[3])) t:insrow(4, form.mixed(rows[4]))
    dump('insrow', t)
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])

        def cases(key: str, rows) -> list[tuple[str, float, float, str]]:
            return [
                (f"{key}, {name} {col}", o[f"{key}_{name}_{col}"], val, "value given in the row")
                for name, s, k1 in rows
                for col, val in (("s", s), ("k1", k1))
            ]

        print("Control cases:")
        controls = _madng.report(
            cases("positional", ROWS[2:4]) + cases("named", ROWS[2:4]) + cases("insrow", ROWS[2:4]),
            rtol=0,
            atol=0,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Rows appended as { name, s=..., k1=... }:")
        defect = _madng.report(cases("mixed", ROWS[2:4]), rtol=0, atol=0)
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

