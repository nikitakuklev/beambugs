"""IO-12: `mtable:copy` loses row selections and all cells after the first `nil` of a list-backed column

`mtable:copy` silently loses row selections, and the cells after the first missing (`nil`) one in
any column kept as a Lua list, such as a column of strings. It copies these columns, and the hidden
one that stores the selection, with an iterator that stops at the first `nil`. After selecting the
two quadrupoles of a FODO cell in a `twiss` table, whose first row `$start` is not selected, the
copy has no selected rows, and writing its selection gives an empty table. A string column of
five rows whose third cell is missing keeps two of its four values. Numeric columns, which are
stored as vectors, and list columns without missing cells are copied in full.

The script selects rows of a `twiss` table and writes the selected rows of the table and of its
copy, and does the same for the cells of a string column with a missing first or third cell. The
expected rows and cells are those of the source table. A selection of all rows and a string column
without a missing cell are the control cases.
"""

import sys

import _madng

SCRIPT = r"""
local mtable, twiss, sequence, beam in MAD
local quadrupole in MAD.element
local seq = sequence 'fodo' { l=10, refer='entry', beam=beam { particle='proton', energy=450 },
  quadrupole 'qf' { at=0, l=1, k1=0.3 }, quadrupole 'qd' { at=5, l=1, k1=-0.3 } }
local function selected (t) -- names of the rows that write(..., true) saves
  t:write('sel.tfs', {'name', 's'}, {}, true)
  local r = {}
  for l in io.lines('sel.tfs') do local n = l:match('^%s+"(.-)"') if n then r[#r+1] = n end end
  return r
end
local function notes (t)
  local r = {} for i=1,#t do r[i] = tostring(t[i].note) end
  return r
end
local function show (key, get, t)
  io.write(key, '|', table.concat(get(t), ' '), '|', table.concat(get(t:copy()), ' '), '\n')
end
local tw = twiss { sequence=seq }
tw:select(nil, {pattern='^q'})        show('quadrupoles selected', selected, tw)
tw:select(1)                          show('$start and quadrupoles selected', selected, tw)
tw:select()                           show('all rows selected', selected, tw)
for _,gap in ipairs{0, 1, 3} do
  local t = mtable 'log' { {'name'}, 'note', 'val' }
  for i=1,5 do t:addrow { 'p'..i, i ~= gap and 'c'..i or nil, i/2 } end
  show(gap == 0 and 'column note without gap' or 'column note, cell '..gap..' missing', notes, t)
end
"""


def main() -> None:
    print(_madng.mad_version())
    rows = [ln.split("|") for ln in _madng.run_mad(SCRIPT)["stdout"].splitlines() if "|" in ln]
    cases = {label: (source.split(), copied.split()) for label, source, copied in rows}

    def off(label: str) -> bool:
        source, copied = cases[label]  # expected: the copy holds the rows and cells of the source
        print(
            f"{label}: observed copy {copied}, expected {source} (source table), "
            f"{'agrees' if copied == source else 'off'}"
        )
        return copied != source

    print("Control cases:")
    if any([off("all rows selected"), off("column note without gap")]):
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
    print("Selections and columns with a gap:")
    defect = [
        off("quadrupoles selected"),
        off("$start and quadrupoles selected"),
        off("column note, cell 1 missing"),
        off("column note, cell 3 missing"),
    ]
    _madng.verdict(any(defect))


if __name__ == "__main__":
    main()
