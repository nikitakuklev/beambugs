"""TRK-17: `track` starts at turn 0 when `range` does not start at `$start`

When the `range` of `track` starts after `$start`, the first turn is numbered 0 instead of 1,
because the turn and tapering counters advance only when the traversal meets `$start`. For a 3 GeV
electron line with a 1 m, 0.04 rad `sbend`, tracking three turns over a range starting after
`$start` numbers the bend passes 0, 1 and 2 instead of 1, 2 and 3, and records a first-pass
aperture loss at turn 0 instead of 1. With `taper=1` over two turns, two passes update the magnet's
tapering factor `ktap` instead of one, giving −9.197×10⁻⁷ instead of −3.046×10⁻⁷ (−U/2, U the
single-pass radiation loss). Without a range, or with `range='$start/$end'`, turns start at 1 and
`taper=1` tapers once.

The script tracks a line with one bend and one aperture marker over several turns without a range,
with `$start/$end` and with a range from the first to the last element, and compares the turn
column with the passes counted in the rows. It also checks the turn recorded for a first-pass
aperture loss and the tapering factor `ktap` against the analytic single-pass radiation loss of the
bend. Tracking without a range, with `$start/$end` and with `nturn=1` are the control cases.
"""

import sys

import _madng

E0, ANGLE, L = (
    3.0,
    0.04,
    1.0,
)  # electron energy [GeV], angle [rad] and length [m] of the bend
ME, RE = 0.51099895e-3, 2.8179403262e-15  # electron mass [GeV] and classical radius [m]

SCRIPT = r"""
local beam, sequence, track in MAD
local sbend, marker in MAD.element
local printf in MAD.utility
local function line ()
  return sequence 'line' { l=4, refer='entry', beam=beam { particle='electron', energy=3 },
    marker 'a' { at=0 }, sbend 'b' { at=1, l=1, angle=0.04 },
    marker 'c' { at=3, aperture={kind='circle', 1e-3} }, marker 'd' { at=3.5 } }
end
local function turns (key, tbl) -- column turn of the rows of the bend, in order
  local n, name = 0, tbl:getcol'name'
  for i=1,#tbl do
    if name[i] == 'b' then n = n+1 ; printf("%s%d = %d\n", key, n, tbl.turn[i]) end
  end
  printf("%srows = %d\n", key, n)
end
for name,range in pairs{ whole=false, explicit='$start/$end', part='a/d' } do
  range = range or nil
  turns(name..'_track', track { sequence=line(), range=range, nturn=3, observe=0, aper=false })
  -- outside the 1 mm circle at 'c'
  local t, m = track { sequence=line(), range=range, nturn=3, X0={x=2e-3} }
  printf("%s_lost = %d\n%s_lost_turn = %d\n", name, t.lost, name, m[1].turn)
  for n=1,2 do
    local s = line()
    track { sequence=s, range=range, nturn=n, radiate=true, taper=1, aper=false, save=false }
    printf("%s_ktap%d = %.17g\n", name, n, s.b.ktap)
  end
end
"""


def main() -> None:
    print(_madng.mad_version())
    o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
    # First pass of an on-momentum electron: it leaves the bend with the relative loss
    # U = (2/3) r_e γ³ angle²/L, and ktap is the mean of the deviations at entry and exit, −U/2.
    ktap1 = -(2 / 3 * RE * (E0 / ME) ** 3 * ANGLE**2 / L) / 2

    def ints(name, key, n):
        return ",".join(f"{o[f'{name}_{key}{i}']:.0f}" for i in range(1, n + 1))

    def show_str(label, observed, expected, how):
        ok = observed == expected
        print(
            f"{label}: observed {observed}, expected {expected} ({how}), {'agrees' if ok else 'off'}"
        )
        return ok

    def check(name, label):
        return [
            show_str(
                f"{label}, track turn of 'b'",
                ints(name, "track", 3),
                "1,2,3",
                "passes of the bend",
            ),
            show_str(
                f"{label}, turn of a loss on the first pass",
                f"{o[f'{name}_lost_turn']:.0f}",
                "1",
                "first turn",
            ),
            not _madng.report(
                [(f"{label}, taper=1, nturn=2, ktap", o[f"{name}_ktap2"], ktap1, "−U/2")],
                rtol=5e-3,
                atol=0,
            ),
        ]

    if any(o[f"{name}_trackrows"] != 3 for name in ("whole", "explicit", "part")):
        sys.exit("Unexpected number of rows of the bend.")
    if any(o[f"{name}_lost"] != 1 for name in ("whole", "explicit", "part")):
        sys.exit("The particle was not lost at the aperture.")
    print("Control cases:")
    controls = check("whole", "no range") + check("explicit", "range $start/$end")
    controls.append(
        not _madng.report(
            [("range a/d, taper=1, nturn=1, ktap", o["part_ktap1"], ktap1, "−U/2")],
            rtol=5e-3,
            atol=0,
        )
    )
    if not all(controls):
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
    print("Range over all elements that starts after $start:")
    _madng.verdict(not all(check("part", "range a/d")))


if __name__ == "__main__":
    main()
