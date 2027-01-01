---
title: "IO-15: pymadng to_df() raises on a one-row mtable whose requested columns are all real numbers"
hide:
  - toc
---

# IO-15 — pymadng `to_df()` raises on a one-row mtable whose requested columns are all real numbers

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on pymadng release [v1.0.1](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/tree/v1.0.1) (`93b2cd9`) |
| Source | [`madp_classes.py#L282-L290`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_classes.py#L282-L290)<br>[`madp_classes.py#L203-L212`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_classes.py#L203-L212) |

Converting an mtable with a single row to a data frame with pymadng raises `ValueError:
If using all scalar values, you must pass an index` when all the requested columns are real numbers.
`to_df()` squeezes each received 1×1 matrix to a scalar, and pandas cannot build rows from scalars
alone. For example, `to_df(columns=['s', 'beta11'])` fails on a `twiss` table reduced to one
quadrupole, and so does `to_df()` without arguments on a one-row table that has only real
columns. The same request succeeds with two rows, or when a string column such as `name` is
included.

Run `python IO-15.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-15.py"

    [Download IO-15.py](IO-15.py)

    ```python
    """IO-15: pymadng `to_df()` raises on a one-row mtable whose requested columns are all real numbers

    Converting an mtable with a single row to a data frame with pymadng raises `ValueError: If using all
    scalar values, you must pass an index` when all the requested columns are real numbers. `to_df()`
    squeezes each received 1×1 matrix to a scalar, and pandas cannot build rows from scalars alone. For
    example, `to_df(columns=['s', 'beta11'])` fails on a `twiss` table reduced to one quadrupole, and so
    does `to_df()` without arguments on a one-row table that has only real columns. The same request
    succeeds with two rows, or when a string column such as `name` is included.

    Setup: Install pymadng in the active Python environment; the script connects it to the MAD-NG
    executable named by MADNG_BIN.

    The script reduces the `twiss` table of a FODO cell to one and to two quadrupoles and converts the
    columns `s` and `beta11`. The expected cells are sent by MAD-NG one by one. Two rows with the same
    columns, and one row with the column `name` added, are the control cases.
    """

    import os
    import sys

    import _madng
    import pandas as pd
    import pymadng
    from pymadng import MAD

    SETUP = r"""
    local twiss, beam, sequence in MAD
    local quadrupole in MAD.element
    local seq = sequence 'fodo' { l=10, refer='entry', beam=beam { particle='proton', energy=450 },
      quadrupole 'qf' { at=0, l=1, k1=0.3 }, quadrupole 'qd' { at=5, l=1, k1=-0.3 } }
    local tw = twiss { sequence=seq }
    one_row  = tw:copy():remove(nil, \r -> r.name ~= 'qd')
    two_rows = tw:copy():remove(nil, \r -> r.name ~= 'qd' and r.name ~= 'qf')
    """


    def main() -> None:
        for key, val in _madng.THREADS.items():
            os.environ.setdefault(key, val)
        print(f"{_madng.mad_version()}; pymadng {pymadng.__version__}; pandas {pd.__version__}")

        with MAD(mad_path=str(_madng.binary())) as mad:
            mad.send(SETUP)

            def off(table: str, columns: list[str]) -> bool:
                # Expected: the cells of the table, sent by MAD-NG one by one.
                cells = {}
                for col in columns:
                    mad.send(f"py:send(#{table}) for i=1,#{table} do py:send({table}[i].{col}) end")
                    cells[col] = [mad.recv() for _ in range(int(mad.recv()))]
                expected = pd.DataFrame(cells).to_dict("list")
                try:
                    got = mad[table].to_df(columns=columns, force_pandas=True).to_dict("list")
                    agrees = got == expected
                    observed = f"{len(got[columns[0]])} row(s), cells {'equal' if agrees else 'differ'}"
                except ValueError as err:
                    agrees, observed = False, f"ValueError: {err}"
                print(
                    f"{table}, columns {columns}: observed {observed}, "
                    f"expected {len(cells[columns[0]])} row(s), cells equal (cells sent one by one), "
                    f"{'agrees' if agrees else 'off'}"
                )
                return not agrees

            print("Control cases:")
            if any([off("two_rows", ["s", "beta11"]), off("one_row", ["name", "s", "beta11"])]):
                sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
            print("One row, real columns only:")
            defect = off("one_row", ["s", "beta11"])
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | pymadng 1.0.1 (`93b2cd914cb5`), pymadng 1.0.1 source (93b2cd914cb5), Python 3.13, MAD-NG 1.2.0 (78b2387e982b), CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | pymadng 1.0.1 (`93b2cd914cb5`), pymadng 1.0.1 source (93b2cd914cb5), Python 3.13, MAD-NG 1.2.0 (78b2387e982b), CPU, serial |

