"""OPT-04: `twiss` ignores `cofind=false` on coordinate-table `X0` objects

Setting `cofind=false` on a coordinate-table item in `twiss` `X0` is silently ignored, so `twiss`
still searches for a closed orbit and replaces the starting coordinates. When `track` converts
coordinate tables into damaps for `twiss`, it copies only `beam`, `nosave`, `rfdf` and `O1`,
leaving `cofind` unset before `twiss` checks it. In a 30 m five-cell ring (12 GeV protons) with an
80 μrad horizontal kick, `X0={{x=0, cofind=false}}` runs two `cofind` iterations and starts at
`x` = 2.820×10⁻⁴ m (the linear closed orbit) instead of skipping the search at `x` = 0.
Pre-tracked one-turn damaps with `cofind=false` preserve the attribute and skip the search.

The script runs `twiss` with `info=2` on a kicked five-cell ring for default coordinates, a
pre-tracked one-turn linear damap with `cofind=false`, and a coordinate table with `cofind=false`,
recording the `cofind` iteration count, the flow object's `cofind` attribute and the starting `x`
against the linear fixed point `(I − R)⁻¹ b`. Default coordinates and the pre-tracked damap with
`cofind=false` serve as controls and must agree.
"""

from __future__ import annotations

import math
import sys

import _madng
import numpy as np

SCRIPT = r"""
local sequence, beam, twiss, track, damap, vector in MAD
local quadrupole, hkicker in MAD.element
local printf in MAD.utility

local els = { l=30, refer='entry' }
for j=0,4 do
  els[#els+1] = quadrupole('qf'..j) { at=6*j,   l=0.3, k1= 0.72 }
  if j == 1 then els[#els+1] = hkicker 'hk' { at=7.7, kick=8e-5 } end
  els[#els+1] = quadrupole('qd'..j) { at=6*j+3, l=0.3, k1=-0.69 }
end
local seq = sequence 'ring' (els)
seq.beam = beam { particle='proton', energy=12 }

local function run (label, items)
  printf("CASE %s\n", label)
  local tw, m = twiss { sequence=seq, X0=items, info=2 }
  printf("%s_x0 = %.17g\n", label, tw.x[1])
  printf("%s_flag = %s\n", label, tostring(m[1].cofind))
end

-- Control 1: default coordinate table (closed-orbit search runs)
run('default', {{ x=0 }})

-- Control 2: pre-tracked one-turn damap with zero constant part and cofind=false
local _, base = track { sequence=seq, X0={ damap{nv=6, mo=1} }, save=false, info=0 }
local z = base[1]:copy()
z:set0(vector(6):zeros())
z.cofind = false
run('damap_false', { z })

-- Defect case: coordinate table with cofind=false
run('coord_false', {{ x=0, cofind=false }})
"""


def drift(ln: float) -> np.ndarray:
    return np.array([[1.0, ln, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])


def quad(ln: float, k: float) -> np.ndarray:
    w = math.sqrt(abs(k))
    c = (math.cos if k > 0 else math.cosh)(w * ln)
    s = (math.sin if k > 0 else math.sinh)(w * ln) / w
    return np.array([[c, s, 0.0], [-k * s, c, 0.0], [0.0, 0.0, 1.0]])


def linear_closed_orbit_x() -> float:
    """Horizontal fixed point of the kicked 5-cell ring from 3×3 affine transfer matrices."""
    m = np.eye(3)
    for j in range(5):
        m = quad(0.3, 0.72) @ m
        if j == 1:
            kick = np.eye(3)
            kick[1, 2] = 8e-5
            m = drift(1.3) @ kick @ drift(1.4) @ m
        else:
            m = drift(2.7) @ m
        m = drift(2.7) @ quad(0.3, -0.69) @ m
    z = np.linalg.solve(np.eye(2) - m[:2, :2], m[:2, 2])
    return float(z[0])


def parse_output(stdout: str) -> tuple[dict[str, float], dict[str, int], dict[str, str]]:
    vals = _madng.parse_kv(stdout)
    iters: dict[str, int] = {}
    flags: dict[str, str] = {}
    current = ""
    for line in stdout.splitlines():
        if line.startswith("CASE "):
            current = line.split()[1]
            iters[current] = 0
        elif "cofind: iteration=" in line and current:
            iters[current] += 1
        elif "_flag = " in line:
            k, v = line.split(" = ", 1)
            flags[k.removesuffix("_flag")] = v.strip()
    return vals, iters, flags


def main() -> None:
    print(_madng.mad_version())
    stdout = _madng.run_mad(SCRIPT)["stdout"]
    o, iters, flags = parse_output(stdout)
    x_co = linear_closed_orbit_x()

    print("Control cases:")
    ctrl = [
        ("default X0, x0", o["default_x0"], x_co, "(I − R)⁻¹ b linear closed orbit"),
        ("damap cofind=false, x0", o["damap_false_x0"], 0.0, "starting coordinate, no search"),
        (
            "damap cofind=false, cofind iterations",
            float(iters["damap_false"]),
            0.0,
            "search skipped",
        ),
    ]
    # Small nonlinearities of exact thick quadrupoles separate linear x_co by ~1e-9 relative.
    bad_ctrl = _madng.report(ctrl, rtol=1e-6, atol=1e-12)
    damap_flag_ok = flags["damap_false"] == "false"
    print(
        f"damap cofind=false, mflw[1].cofind: observed {flags['damap_false']}, "
        f"expected false (attribute preserved), {'agrees' if damap_flag_ok else 'off'}"
    )
    if bad_ctrl or not damap_flag_ok or iters["default"] < 1:
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")

    print("Coordinate table with cofind=false:")
    coord_cases = [
        ("coord cofind=false, x0", o["coord_false_x0"], 0.0, "starting coordinate, no search"),
        (
            "coord cofind=false, cofind iterations",
            float(iters["coord_false"]),
            0.0,
            "search skipped",
        ),
    ]
    bad_num = _madng.report(coord_cases, rtol=1e-6, atol=1e-12)
    flag_bad = flags["coord_false"] != "false"
    print(
        f"coord cofind=false, mflw[1].cofind: observed {flags['coord_false']}, "
        f"expected false (attribute preserved), {'off' if flag_bad else 'agrees'}"
    )
    _madng.verdict(bad_num or flag_bad)


if __name__ == "__main__":
    main()
