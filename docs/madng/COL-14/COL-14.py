"""COL-14: `aper_n1` keeps the entrance geometric emittance after a `changenrj` energy change instead of rescaling with local momentum

`aper_n1` computes the aperture margin n₁, the largest halo in units of the rms beam size σ = √(εβ)
that fits in the aperture, with ε the geometric emittance and β the beta function. When a
`changenrj` element changes the reference momentum from P₀ to P₁, β rescales by P₁/P₀, so ε must
rescale by P₀/P₁; `aper_n1` instead keeps the initial ε everywhere. For electrons decelerated from
1 GeV to 100 MeV between two ±2 mm apertures at the same location, where σ stays at 0.1016 mm, n₁
rises from 16.18 to 51.17, too large by √(P₀/P₁) = 3.162. The beam size of `twiss` and the margin
without `changenrj` are right.

The script puts the same aperture before and after a thin on-crest cavity followed by `changenrj`,
all at one position, so that the beam size at the two apertures is the same. The expected margin
follows from the drift of the beam from its waist and the 7.3σ cut of the default halo. The
controls are the aperture before the cavity, the `sigx` column of `twiss`, and the same cavity
without `changenrj`.
"""

from __future__ import annotations

import math
import sys

import _madng

M_E = 0.51099895000e-3  # electron mass [GeV], CODATA 2018 as in MAD-NG
HIGH, LOW, EMIT_N, BETA0, S, GAP = 1.0, 0.1, 2e-6, 10.0, 1.0, 2e-3  # [GeV], [GeV], [m] × 4
CASES = {"dec": ("1 GeV to 100 MeV", HIGH, LOW), "acc": ("100 MeV to 1 GeV", LOW, HIGH)}

SCRIPT = f"""
local beam, sequence, aper_n1, beta0 in MAD
local marker, rfcavity, changenrj in MAD.element
local printf in MAD.utility
local function run (key, e0, e1, follow)
  local bm = beam {{ particle='electron', energy=e0, exn={EMIT_N!r}, eyn={EMIT_N!r} }}
  local ap = {{kind='rectangle', {GAP!r}, 0.05}}
  -- lag=0.25 is the crest: a positive voltage decelerates an electron
  local seq = sequence {{ l={2 * S!r}, refer='entry',
    marker 'before' {{ at={S!r}, aperture=ap }},
    rfcavity 'gap' {{ at={S!r}, l=0, volt=(e0-e1)*1e3, freq=1300, lag=0.25 }},
    changenrj 'ref' {{ at={S!r}, dnrj=follow and e1-e0 or 0 }},
    marker 'after' {{ at={S!r}, aperture=ap }} }}
  local t, tw = aper_n1 {{ sequence=seq, beam=bm, X0=beta0{{beta11={BETA0!r}, beta22={BETA0!r}}}, cor=0,
                          bbeat=1, dp=0, dparx=0, dpary=0, beamsize=true }}
  local name = t:getcol 'name'
  assert(#t == 2 and name[1] == 'before' and name[2] == 'after')
  local i = tw:index_of 'after'
  printf("%s_before = %.17g\\n%s_after = %.17g\\n", key, t.n1[1], key, t.n1[2])
  printf("%s_sigx = %.17g\\n%s_energy = %.17g\\n", key, tw.sigx[i], key,
         tw.pt[i]*tw.pc[i] + math.sqrt(tw.pc[i]^2 + bm.mass^2))
end
run('dec_fixed', {HIGH!r}, {LOW!r}, false) run('dec', {HIGH!r}, {LOW!r}, true)
run('acc_fixed', {LOW!r}, {HIGH!r}, false) run('acc', {LOW!r}, {HIGH!r}, true)
"""


def main() -> None:
    print(_madng.mad_version())
    got = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
    why = "6 gap/(7.3 σ), same σ on both sides"
    controls, cases = [], []
    for key, (name, start, end) in CASES.items():
        # ε = εₙ/(βγ) at the start; drift from a waist, β(s) = β₀ + s²/β₀. An on-crest thin gap
        # leaves x and the physical pₓ unchanged, so σ is continuous across it.
        emit = EMIT_N * M_E / math.sqrt(start**2 - M_E**2)
        sigma = math.sqrt(emit * (BETA0 + S**2 / BETA0))
        # The primary halo is 6σ and the halo polygon is cut at 7.3σ in x.
        n1 = 6 * GAP / (7.3 * sigma)
        ratio = math.sqrt(math.sqrt(start**2 - M_E**2) / math.sqrt(end**2 - M_E**2))
        print(f"{name}: σx = {sigma * 1e3:.6g} mm, √(P₀/P₁) = {ratio:.6g}")
        controls += [
            (f"{name}, energy after the cavity [GeV]", got[f"{key}_energy"], end, "E + qV"),
            (f"{name}, σx of twiss after the cavity [m]", got[f"{key}_sigx"], sigma, "√(ε₀ β(s))"),
            (f"{name}, n1 before the cavity", got[f"{key}_before"], n1, why),
            (f"{name}, n1 after, no changenrj", got[f"{key}_fixed_after"], n1, why),
        ]
        cases.append((f"{name}, n1 after changenrj", got[f"{key}_after"], n1, why))
    print("Controls:")
    if _madng.report(controls, rtol=1e-8, atol=0):
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
    print("Reference energy changed with the beam:")
    _madng.verdict(_madng.report(cases, rtol=1e-8, atol=0))


if __name__ == "__main__":
    main()
