"""COL-10: `aper_n1` drops a one-axis `aper_tol` when floating-point angle accumulation misses that axis

`aper_n1` computes the aperture margin n₁, the largest halo in rms beam-size units fitting in the
aperture after subtracting the radial orbit uncertainty `cor` and `aper_tol` = {r, x, y}. With
`cor=0`, r = 0 and only x or y nonzero, the tolerance acts only on that exact axis, which
floating-point angle accumulation misses for many values of `nco` (azimuths per quadrant). For a
450 GeV proton beam of 0.8843 mm rms size in a 20 mm half-gap with `cor=0` and a 3 mm vertical
tolerance, the default `nco=5` gives n₁ = 15.80, whereas `nco=12` gives 18.59, as without
tolerance. With the default `cor` = 4 mm, every `nco` gives the right margin.

The script runs `aper_n1` on a marker with a rectangular aperture, for a vertical tolerance and for
a horizontal tolerance with the aperture shifted so that its −x side limits. The expected margin is
the free half-gap minus the tolerance, over the beam size and the 7.3σ cut of the default halo. The
controls are `nco=5`, a run without tolerance and a run with a radial uncertainty `cor` of 1 nm.
"""

from __future__ import annotations

import math
import sys

import _madng

M_P = 0.93827208816  # proton mass [GeV], CODATA 2018 as in MAD-NG
ENERGY, EMIT_N, BETA0, S = 450.0, 3.75e-6, 100.0, 1.0  # energy, εₙ [m], waist β [m], marker [m]
GAP, TOL, SHIFT = 20e-3, 3e-3, 4e-3  # half-gap, tolerance and horizontal shift of the aperture [m]

SCRIPT = f"""
local beam, sequence, aper_n1, beta0 in MAD
local marker in MAD.element
local printf in MAD.utility
local bm = beam {{ particle='proton', energy={ENERGY!r}, exn={EMIT_N!r}, eyn={EMIT_N!r} }}
local function n1 (key, nco, cor, aper, tol)
  local seq = sequence {{ l={2 * S!r}, refer='entry',
                         marker 'jaw' {{ at={S!r}, aperture=aper, aper_tol=tol }} }}
  local t = aper_n1 {{ sequence=seq, beam=bm, X0=beta0{{beta11={BETA0!r}, beta22={BETA0!r}}}, nco=nco,
                      cor=cor, bbeat=1, dp=0, dparx=0, dpary=0, aperoff=true }}
  printf("%s = %.17g\\n", key, t.n1[1])
end
local flat = {{kind='rectangle', 0.05, {GAP!r}}}               -- the half-height limits
local side = {{kind='rectangle', {GAP!r}, 0.05, xoff={SHIFT!r}}} -- from -16 to 24 mm: -x limits
n1('none_12', 12, 0, flat, {{0, 0, 0}})
n1('cor_12', 12, 1e-9, flat, {{0, 0, {TOL!r}}})
for _,nco in ipairs{{5, 12, 16}} do n1('v_'..nco, nco, 0, flat, {{0, 0, {TOL!r}}}) end
for _,nco in ipairs{{5, 3, 12}} do n1('h_'..nco, nco, 0, side, {{0, {TOL!r}, 0}}) end
"""


def main() -> None:
    print(_madng.mad_version())
    got = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
    # Drift from a waist: β(s) = β₀ + s²/β₀. Geometric emittance ε = εₙ/(βγ), βγ = pc/m.
    emit = EMIT_N * M_P / math.sqrt(ENERGY**2 - M_P**2)
    sigma = math.sqrt(emit * (BETA0 + S**2 / BETA0))
    print(f"Beam size at the marker: {sigma * 1e3:.6g} mm in both planes")

    def margin(free: float) -> float:
        # The primary halo is 6σ and the halo polygon is cut at 7.3σ in x and y.
        return 6 * free / (7.3 * sigma)

    v, h = margin(GAP - TOL), margin(GAP - SHIFT - TOL)
    why = "6 (gap − tolerance)/(7.3 σ)"
    print("Controls:")
    controls = [
        ("no tolerance, nco=12, n1", got["none_12"], margin(GAP), "6 gap/(7.3 σ)"),
        ("y tolerance, nco=5 (default), n1", got["v_5"], v, why),
        ("y tolerance, nco=12, cor=1 nm, n1", got["cor_12"], v, why),
        ("x tolerance, nco=5 (default), n1", got["h_5"], h, why),
    ]
    if _madng.report(controls, rtol=1e-6, atol=0):
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
    print("Other azimuth grids:")
    defect = _madng.report(
        [
            ("y tolerance, nco=12, n1", got["v_12"], v, why),
            ("y tolerance, nco=16, n1", got["v_16"], v, why),
            ("x tolerance, nco=3, n1", got["h_3"], h, why),
            ("x tolerance, nco=12, n1", got["h_12"], h, why),
        ],
        rtol=1e-6,
        atol=0,
    )
    _madng.verdict(defect)


if __name__ == "__main__":
    main()
