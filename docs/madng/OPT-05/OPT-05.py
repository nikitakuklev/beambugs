"""OPT-05: `cofind{save=true}` leaves saved mtable `status` at `Xset`

Running `cofind` with `save=true` never writes `"stable"`, `"unstable"` or `"singular"` into the
returned mtable's `status` column, leaving every saved row at `"Xset"` for coordinate-table inputs.
Both the damap (`mapdef=true`) and finite-difference (`mapdef=false`) solvers append tracking rows
before setting `mflw[i].status` and never backfill the mtable status column afterward; the damap
solver leaves an explicit `TODO` comment for this step. On single-row 20 GeV proton searches
covering a converged cell, a one-iteration cap and a rank-0 kicker, `mflw[1].status` reports
`"stable"`, `"unstable"` and `"singular"`, while every saved `$end` row stays `"Xset"` on both
solver paths. The returned map flow, mtable `id` column and header `lost` count are unaffected.

The script runs single-row `cofind{save=true}` searches on both `mapdef=true` and `mapdef=false`
for converged (`stable`), iteration-limited (`unstable`) and rank-0 kicker (`singular`) lattices,
comparing the saved `$end` row's `status` against `mflw[1].status` and the expected solver
outcomes. Flow status, saved `id`, and an aperture-loss case checking `mtbl.lost` serve as
controls and must agree.
"""

from __future__ import annotations

import sys

import _madng

SCRIPT = r"""
local sequence, beam, cofind in MAD
local quadrupole, hkicker, marker in MAD.element
local printf in MAD.utility

local bm = beam { particle='proton', energy=20 }
local cell = sequence 'cell' { l=8, refer='entry',
  quadrupole 'qf' { at=1, l=0.5, k1= 0.5 },
  quadrupole 'qd' { at=5, l=0.5, k1=-0.5 },
}
local kick = sequence 'kick' { hkicker 'hk' { kick=2^-12 } }
local stop = sequence 'stop' { marker 'coll' { aperture={ kind='circle', 1e-4 } } }

local function check (tag, seq, x0, coitr, mapdef, obs)
  local t, m = cofind {
    sequence=seq, beam=bm, mapdef=mapdef, save=true, X0={ x=x0 },
    coitr=coitr, cotol=1e-10, costp=2^-20, info=0, observe=obs or 1,
  }
  local k = tag .. (mapdef and '_map' or '_fd')
  printf("REC %s flow=%s row=%s rows=%d id_match=%s lost=%d\n",
    k, m[1].status, t[#t].status, #t, tostring(t[#t].id == m[1].id), t.lost)
end

for _, md in ipairs{true, false} do
  check('stable',   cell, 0,    25, md)
  check('unstable', cell, 1e-3,  1, md)
  check('singular', kick, 0,    25, md)
  check('lost',     stop, 1e-3, 25, md, 0)
end
"""


def parse_records(stdout: str) -> dict[str, dict[str, str]]:
    records: dict[str, dict[str, str]] = {}
    for line in stdout.splitlines():
        if not line.startswith("REC "):
            continue
        parts = line.split()
        records[parts[1]] = dict(kv.split("=", 1) for kv in parts[2:])
    return records


def main() -> None:
    print(_madng.mad_version())
    rec = parse_records(_madng.run_mad(SCRIPT)["stdout"])

    print("Control cases (mflw[1].status, saved id, header lost):")
    ctrl_bad = False
    for solver in ("map", "fd"):
        for case in ("stable", "unstable", "singular"):
            r = rec[f"{case}_{solver}"]
            ok = r["flow"] == case and r["id_match"] == "true" and r["rows"] == "1"
            ctrl_bad = ctrl_bad or not ok
            print(
                f"{case} ({solver}): mflw[1].status = {r['flow']}, expected {case} "
                f"(Newton outcome), rows = {r['rows']}, id_match = {r['id_match']}, "
                f"{'agrees' if ok else 'off'}"
            )
        rl = rec[f"lost_{solver}"]
        ok_l = rl["flow"] == "lost" and rl["lost"] == "1"
        ctrl_bad = ctrl_bad or not ok_l
        print(
            f"lost ({solver}): mflw[1].status = {rl['flow']}, mtbl.lost = {rl['lost']}, "
            f"expected lost / 1 (aperture hit), {'agrees' if ok_l else 'off'}"
        )
    if ctrl_bad:
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")

    print("Saved mtable status column at $end:")
    defect = False
    for solver in ("map", "fd"):
        for case in ("stable", "unstable", "singular"):
            r = rec[f"{case}_{solver}"]
            agrees = r["row"] == case
            defect = defect or not agrees
            print(
                f"{case} ({solver}), mtbl.status[1]: observed {r['row']!r}, expected {case!r} "
                f"(documented cofind mtable status = mflw[1].status), "
                f"{'agrees' if agrees else 'off'}"
            )
    _madng.verdict(defect)


if __name__ == "__main__":
    main()
