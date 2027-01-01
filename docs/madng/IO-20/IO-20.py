"""IO-20: `sequence:update()` fails on a copied sequence that contains an `assembly`

Calling `sequence:update()` on a copy of a sequence containing an `assembly` aborts with an
`invalid from of 'assembly:` error, even when nothing was changed. MAD-NG places an assembly's exit
relative to its entry object, and `sequence:copy` leaves that reference pointing to the entry in the
original sequence instead of the copy. When `update()` recomputes positions, it fails to locate that
original entry in the copy and stops. Updating the original sequence, or a copy without an assembly,
preserves all element positions.

The script copies a 9 m sequence holding an assembly between two quadrupoles and calls `update()` on
the original and on the copy, without any other change. The expected positions follow from the `at`
attributes. The copy before `update()`, the original after it and an updated copy of the same layout
without the assembly are the control cases.
"""

import sys

import _madng

# Entries [m] of $start, q0, assembly entry, q1, assembly exit (2 + 4), q2, $end, from the `at` below.
EXPECTED = "0 0.5 2 2.5 6 7 9"
EXPECTED_PLAIN = "0 0.5 2.5 7 9"

SCRIPT = r"""
local sequence in MAD
local assembly, quadrupole in MAD.element
local function line ()
  return sequence 'line' { l=9, refer='entry', quadrupole 'q0' { at=0.5, l=0.4 },
    assembly 'g' { at=2, l=4, quadrupole 'q1' { at=2.5, l=0.5, k1=0.4 } },
    quadrupole 'q2' { at=7, l=0.6 } }
end
local function plain ()
  return sequence 'plain' { l=9, refer='entry', quadrupole 'q0' { at=0.5, l=0.4 },
    quadrupole 'q1' { at=2.5, l=0.5, k1=0.4 }, quadrupole 'q2' { at=7, l=0.6 } }
end
local function show (key, s, ok, err)
  local t = {}
  for i=1,#s do t[i] = string.format('%.10g', s:spos(i)) end
  err = ok and 'none' or tostring(err):gsub(' 0x%x+', ''):match('invalid[^\n]*')
  print(string.format('%s|%s|%s', key, table.concat(t, ' '), err))
end
local s, p, c = line(), plain(), line():copy()
show('copy', c, true)
show('original', s, pcall(s.update, s))
p = p:copy() show('plain', p, pcall(p.update, p))
show('update', c, pcall(c.update, c))
"""


def main() -> None:
    print(_madng.mad_version())
    rows = (ln.split("|") for ln in _madng.run_mad(SCRIPT)["stdout"].splitlines() if "|" in ln)
    got = {key: (positions, error) for key, positions, error in rows}

    def off(label: str, key: str, expected: str) -> bool:
        positions, error = got[key]
        agrees = positions == expected and error == "none"
        print(
            f"{label}: observed positions {positions}, error {error}, "
            f"expected {expected} (from at), error none, {'agrees' if agrees else 'off'}"
        )
        return not agrees

    print("Control cases:")
    controls = [
        off("copy with an assembly, before update()", "copy", EXPECTED),
        off("original with an assembly, update()", "original", EXPECTED),
        off("copy without an assembly, update()", "plain", EXPECTED_PLAIN),
    ]
    if any(controls):
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
    print("update() of the copy with an assembly, nothing changed:")
    _madng.verdict(off("copy with an assembly, update()", "update", EXPECTED))


if __name__ == "__main__":
    main()
