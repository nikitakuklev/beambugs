"""IO-21: `sequence:install` of an `assembly` fails with a nil index

Installing an `assembly` into an existing sequence with `sequence:install` always stops with the
internal error `attempt to index local 'sref' (a nil value)`. `install` expands the assembly into
its entry, content and exit without passing the destination sequence, whose name the expansion needs
to look for content specific to that sequence. The manual sets no restriction on the elements given
to `install`, whereas it excludes assemblies explicitly for `replace`. The failed call leaves the
sequence unchanged. The same assembly gets the expected positions when it is in the element list of
the sequence, or when it is wrapped in a sub-sequence that is then installed.

The script installs a 4 m assembly holding one quadrupole into a 9 m sequence with a quadrupole and
a marker. The expected positions follow from the `at` attributes. The same assembly in the element
list of the sequence, and wrapped in an installed sub-sequence, are the control cases.
"""

import sys

import _madng

# Entries [m] of $start, q0, assembly entry, q1, assembly exit (2 + 4), m, $end, from the `at` below.
EXPECTED = "0 0.5 2 2.5 6 8 9"

SCRIPT = r"""
local sequence in MAD
local assembly, quadrupole, marker in MAD.element
local function asm (at) -- at: entry of the assembly
  return assembly 'g' { at=at, l=4, quadrupole 'q1' { at=at+0.5, l=0.5, k1=0.4 } }
end
local q0, m = quadrupole 'q0' { at=0.5, l=0.4 }, marker 'm' { at=8 }
local function show (key, s, ok, err)
  local t = {}
  for i=1,#s do t[i] = string.format('%.10g', s:spos(i)) end
  print(string.format('%s|%s|%s', key, table.concat(t, ' '),
                      ok and 'none' or tostring(err):match('attempt[^\n]*')))
end
local function install (key, elm)
  local s = sequence 'host' { l=9, refer='entry', q0 {}, m {} }
  show(key, s, pcall(s.install, s, { elm }))
end
show('built', sequence 'built' { l=9, refer='entry', q0 {}, asm(2), m {} }, true)
install('wrapped', sequence 'w' { at=2, l=4, refer='entry', asm(0) })
install('direct', asm(2))
"""


def main() -> None:
    print(_madng.mad_version())
    rows = (ln.split("|") for ln in _madng.run_mad(SCRIPT)["stdout"].splitlines() if "|" in ln)
    got = {key: (positions, error) for key, positions, error in rows}

    def off(label: str, key: str) -> bool:
        positions, error = got[key]
        agrees = positions == EXPECTED and error == "none"
        print(
            f"{label}: observed positions {positions}, error {error}, "
            f"expected {EXPECTED} (from at), error none, {'agrees' if agrees else 'off'}"
        )
        return not agrees

    print("Control cases:")
    controls = [
        off("assembly in the element list of the sequence", "built"),
        off("install of a sub-sequence holding the assembly", "wrapped"),
    ]
    if any(controls):
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
    print("install of the assembly itself:")
    _madng.verdict(off("install of the assembly", "direct"))


if __name__ == "__main__":
    main()
