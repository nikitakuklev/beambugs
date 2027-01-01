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
