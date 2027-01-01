---
title: "COL-11: radiate='quantum' and 'photon' abort when a pole-face radiation wedge exceeds a half-slice length"
hide:
  - toc
---

# COL-11 — `radiate='quantum'` and `'photon'` abort when a pole-face radiation wedge exceeds a half-slice length

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Radiation, beam-beam and apertures |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [srad_curv, src/madl_synrad.mad:359–360](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_synrad.mad#L359-L360)<br>[srad_kick, src/madl_synrad.mad:536–545](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_synrad.mad#L536-L545)<br>[argument check, src/madl_gmath.mad:354–356](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gmath.mad#L354-L356)<br>[wedge of the pole face, refman/source/mad_phy_radiation.rst:10](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_radiation.rst#L10)<br>[quantum model, refman/source/mad_phy_radiation.rst:30](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_radiation.rst#L30)<br>[notes on slicing, refman/source/mad_phy_radiation.rst:35](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_radiation.rst#L35) |

At horizontal offset x, a bend pole face of angle e shortens a particle's radiating path by the wedge x·tan(e). MAD-NG subtracts the whole wedge from the first or last half-slice of the magnet. When the wedge exceeds the half-slice length, `radiate='quantum'` and `'photon'` pass a negative mean photon count to the Poisson sampler, aborting `track`. For 0.5 GeV positrons in a default 0.3 m, 45° `rbend`, a particle at x = 20 mm aborts `track` from 19 slices onward, although its path in the field is 0.3 m and it emits 8.094 photons on average. `radiate='damping'` gives the right loss at the same slicing.

Run `python COL-11.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: COL-11.py"

    [Download COL-11.py](COL-11.py)

    ```python
    """COL-11: `radiate='quantum'` and `'photon'` abort when a pole-face radiation wedge exceeds a half-slice length

    At horizontal offset x, a bend pole face of angle e shortens a particle's radiating path by the
    wedge x·tan(e). MAD-NG subtracts the whole wedge from the first or last half-slice of the magnet.
    When the wedge exceeds the half-slice length, `radiate='quantum'` and `'photon'` pass a negative
    mean photon count to the Poisson sampler, aborting `track`. For 0.5 GeV positrons in a default 0.3
    m, 45° `rbend`, a particle at x = 20 mm aborts `track` from 19 slices onward, although its path in
    the field is 0.3 m and it emits 8.094 photons on average. `radiate='damping'` gives the right loss
    at the same slicing.

    The script tracks positrons at x = 20 mm through the bend with 18, 19 and 32 slices and records
    whether `track` returns or stops with an error. The faces of the magnet are parallel, so its path in
    the field is 0.3 m at any x, and the Liénard formula gives the expected mean loss. The controls are
    `'damping'` at every slicing and the mean loss of 2000 positrons at 18 slices. The last case is a
    bunch of 100 positrons with one of them at x = 5 mm.
    """

    from __future__ import annotations

    import math
    import sys

    import _madng

    # CODATA 2018 as in MAD-NG: classical electron radius [m], electron mass [GeV], fine structure.
    R_E, M_E, ALPHA = 2.8179403262e-15, 0.51099895000e-3, 7.2973525693e-3
    ENERGY, LENGTH, ANGLE, X = 0.5, 0.3, math.pi / 4, 0.020  # [GeV], [m], [rad], [m]
    MESSAGE = "positive lambda expected"

    SCRIPT = f"""
    local beam, sequence, track in MAD
    local rbend in MAD.element
    local printf in MAD.utility
    local bm = beam {{ particle='positron', energy={ENERGY!r} }}
    local seq = sequence {{ l={LENGTH!r}, refer='entry', rbend 'b' {{ at=0, l={LENGTH!r}, angle={ANGLE!r} }} }}
    local function try (key, rad, nslice, X0)
      MAD.gmath.randseed(1)
      local ok, t, m = pcall(track, {{ sequence=seq, beam=bm, X0=X0, radiate=rad, nslice=nslice,
                                      aper=false, save=false }})
      if not ok and not string.find(tostring(t), '{MESSAGE}', 1, true) then error(t) end
      printf("%s_stop = %d\\n", key, ok and 0 or 1)
      if ok then
        local sum = 0 ; for i=1,#X0 do sum = sum - m[i].pt end
        printf("%s_loss = %.17g\\n", key, sum/#X0)
      end
    end
    local one, many, bunch = {{ {{x={X!r}}} }}, {{}}, {{}}
    for i=1,2000 do many[i] = {{x={X!r}}} end
    for i=1,100 do bunch[i] = {{x=i == 50 and 5e-3 or 0}} end
    for _,n in ipairs{{18, 19, 32}} do
      try('damping_'..n, 'damping', n, one)
      try('quantum_'..n, 'quantum', n, many)
      try('photon_'..n, 'photon', n, many)
    end
    try('damping_80', 'damping', 80, bunch)
    try('bunch_80', 'quantum', 80, bunch)
    """


    def main() -> None:
        print(_madng.mad_version())
        got = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        gamma, h, face = ENERGY / M_E, ANGLE / LENGTH, ANGLE / 2
        loss = 2 / 3 * R_E * (1 - gamma**-2) * gamma**3 * h**2 * LENGTH
        photons = 5 / (2 * math.sqrt(3)) * ALPHA * gamma * ANGLE
        print(f"Path in the field {LENGTH:g} m, mean number of photons {photons:.4g}")
        for n in (18, 19, 32):
            half = LENGTH * (1 + h * X) / (2 * n)
            print(
                f"{n} slices: half slice {half * 1e3:.4g} mm, entry wedge x tan(e) "
                f"{X * math.tan(face) * 1e3:.4g} mm"
            )
        why, tracks = "Liénard loss over 0.3 m", "the path in the field is positive"
        print("Controls:")
        off = _madng.report(
            [
                (f"'damping', {n} slices, -Δpt", got[f"damping_{n}_loss"], loss, why)
                for n in (18, 19, 32)
            ],
            rtol=1e-3,
            atol=0,
        )
        stops = [
            (f"'{mode}', 18 slices, stopped (1) or tracked (0)", got[f"{mode}_18_stop"], 0, tracks)
            for mode in ("quantum", "photon")
        ]
        stops.append(
            (
                "'damping', bunch, 80 slices, stopped (1) or tracked (0)",
                got["damping_80_stop"],
                0,
                tracks,
            )
        )
        off |= _madng.report(stops, rtol=0, atol=0)
        # Mean of 2000 positrons emitting 8.1 photons each: statistical error about 1.6 % of the loss.
        if not off:
            off = _madng.report(
                [
                    (f"'{mode}', 18 slices, mean -Δpt", got[f"{mode}_18_loss"], loss, why)
                    for mode in ("quantum", "photon")
                ],
                rtol=0.08,
                atol=0,
            )
        if off:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Finer slicing:")
        cases = [
            (f"'{mode}', {n} slices, stopped (1) or tracked (0)", got[f"{mode}_{n}_stop"], 0, tracks)
            for mode in ("quantum", "photon")
            for n in (19, 32)
        ]
        cases.append(
            (
                "'quantum', bunch with one positron at 5 mm, 80 slices, stopped (1) or tracked (0)",
                got["bunch_80_stop"],
                0,
                tracks,
            )
        )
        _madng.verdict(_madng.report(cases, rtol=0, atol=0))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

