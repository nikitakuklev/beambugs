"""IO-14: pymadng `to_df()` turns an empty mtable into one blank row and splits multi-line cells

Converting an empty mtable or one with multi-line string cells via pymadng's `to_df()` silently
alters the row count. `to_df()` transfers each string or empty column as one string joined with
line breaks and splits it back into rows in Python. An empty mtable, such as a tracking loss table
with no lost particles, therefore becomes a data frame with one row of blank strings, the same
length as a table with one loss. A string cell containing a line break arrives as extra rows when
its column is requested alone, or raises a pandas length-mismatch error alongside other columns.
Non-empty tables whose string cells stay on one line convert correctly.

Setup: Install pymadng in the active Python environment; the script connects it to the MAD-NG
executable named by MADNG_BIN.

The script tracks two particles through an aperture, keeps the rows of the lost ones and converts
these tables with `to_df()`, once with one loss and once without any, then converts string columns
that stay on one line or hold a line break. The expected rows are the cells sent by MAD-NG one by
one. The table with one loss and the single-line column are the control cases.
"""

import os
import sys

import _madng
import pandas as pd
import pymadng
from pymadng import MAD

SETUP = r"""
local track, beam, sequence, mtable in MAD
local quadrupole in MAD.element
local seq = sequence 'line' { l=3, refer='entry',
  quadrupole 'q' { at=1, l=1, k1=0.02, aperture={kind='circle', 0.05} } }
local function losses (x) -- rows of the particles lost out of two, the second launched at x
  local t = track { sequence=seq, beam=beam{}, X0={ {1e-3}, {x} }, observe=0, aper=true }
  return t:remove(nil, \r -> r.status ~= 'lost')
end
one_lost  = losses(0.06) -- outside the 50 mm pipe
none_lost = losses(0.02)
full  = mtable 'full'  { {'name'}, 'note' } + {'a', 'x'} + {'b', 'y'} + {'c', 'z'}
lines = mtable 'lines' { {'name'}, 'note' } + {'a', 'x\ny'} + {'b', 'z'}
"""


def main() -> None:
    for key, val in _madng.THREADS.items():
        os.environ.setdefault(key, val)
    print(f"{_madng.mad_version()}; pymadng {pymadng.__version__}; pandas {pd.__version__}")

    with MAD(mad_path=str(_madng.binary())) as mad:
        mad.send(SETUP)

        def off(table: str, column: str) -> bool:
            # Expected: the cells of the column, sent by MAD-NG one by one.
            mad.send(f"py:send(#{table}) for i=1,#{table} do py:send({table}[i].{column}) end")
            expected = [mad.recv() for _ in range(int(mad.recv()))]
            frame = mad[table].to_df(columns=[column], force_pandas=True)
            observed = frame[column].tolist()
            print(
                f"{table}, column {column}: observed {observed}, expected {expected} "
                f"(cells sent one by one), {'agrees' if observed == expected else 'off'}"
            )
            return observed != expected

        def rows_off(table: str) -> bool:
            mad.send(f"py:send(#{table})")
            expected, observed = int(mad.recv()), len(mad[table].to_df(force_pandas=True))
            print(
                f"{table}, rows of to_df(): observed {observed}, expected {expected} (#table), "
                f"{'agrees' if observed == expected else 'off'}"
            )
            return observed != expected

        print("Control cases:")
        if any([rows_off("one_lost"), off("one_lost", "name"), off("full", "note")]):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Empty table and cell with a line break:")
        defect = [
            rows_off("none_lost"),
            off("none_lost", "name"),
            off("none_lost", "x"),
            off("lines", "note"),
        ]
    _madng.verdict(any(defect))


if __name__ == "__main__":
    main()
