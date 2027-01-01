"""IO-23: `mtable:write` without the reference column produces a TFS file that `mtable:read` refuses

Writing an mtable with a list of columns that leaves out its reference column gives a TFS file that
MAD-NG cannot read back. `mtable:write` still names the reference column, usually `name`, in the
header field `refcol`, and `mtable:read` stops with `invalid reference name (not found)`. This
happens for any `twiss` or `track` table exported without its names, for example with
`tw:write('tw.tfs', {'s', 'beta11'})`, and for a table whose reference column was removed with
`remcol`. The numbers in the file are correct. The file is read when `name` is among the columns, or
when the header is written without `refcol`.

The script writes the `twiss` table of a FODO cell with several choices of columns and reads each
file back. The expected result is the number of rows of the table, and the refused file is also
parsed in Python to compare its numbers with the table in memory. A file with the column `name` and
a file whose header leaves out `refcol` are the control cases.
"""

import shlex
import sys

import _madng

SCRIPT = r"""
local mtable, twiss, sequence, beam in MAD
local quadrupole in MAD.element
MAD.option.numfmt = '%.17g'
local seq = sequence 'fodo' { l=10, refer='entry', beam=beam { particle='proton', energy=450 },
  quadrupole 'qf' { at=0, l=1, k1=0.3 }, quadrupole 'qd' { at=5, l=1, k1=-0.3 } }
local tw = twiss { sequence=seq }
for i=1,#tw do print(string.format('MEM|%.17g|%.17g', tw.s[i], tw.beta11[i])) end
local function reread (key, t, ...)
  t:write(key..'.tfs', ...)
  local ok, r = pcall(mtable.read, mtable, key..'.tfs')
  local res = ok and #r..' rows' or tostring(r):match('invalid[^\n]*')
  print('READ|'..key..'|'..res)
end
reread('named'  , tw, {'name', 's', 'beta11'})
reread('header' , tw, {'s', 'beta11'}, {'q1'})
reread('columns', tw, {'s', 'beta11'})
reread('removed', tw:copy():remcol 'name')
for l in io.lines('columns.tfs') do print('FILE|'..l) end
"""

LABELS = {
    "named": "columns name, s, beta11",
    "header": "columns s, beta11, header without refcol",
    "columns": "columns s, beta11",
    "removed": "all columns after remcol 'name'",
}


def main() -> None:
    print(_madng.mad_version())
    lines = _madng.run_mad(SCRIPT)["stdout"].splitlines()
    mem = [[float(v) for v in ln.split("|")[1:]] for ln in lines if ln.startswith("MEM|")]
    got = dict(ln.split("|")[1:] for ln in lines if ln.startswith("READ|"))

    def off(key: str) -> bool:
        want = f"{len(mem)} rows"
        print(
            f"{LABELS[key]}: observed {got[key]!r}, expected {want!r} (rows of the twiss table), "
            f"{'agrees' if got[key] == want else 'off'}"
        )
        return got[key] != want

    # The refused file, parsed here: header fields `@ name type value`, column names `*`, types `$`.
    header, columns, data = {}, [], []
    for line in (ln.removeprefix("FILE|") for ln in lines if ln.startswith("FILE|")):
        mark, *rest = shlex.split(line)
        if mark == "@":
            header[rest[0]] = rest[2]
        elif mark == "*":
            columns = rest
        elif mark != "$":
            data.append([float(v) for v in (mark, *rest)])

    print("Control cases:")
    same = columns == ["s", "beta11"] and data == mem
    print(f"data of the file with columns s, beta11 equal to the twiss table: {same}")
    if any([off("named"), off("header")]) or not same:
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
    print(f"Files whose header has refcol={header['refcol']!r} without that column:")
    _madng.verdict(any([off("columns"), off("removed")]))


if __name__ == "__main__":
    main()
