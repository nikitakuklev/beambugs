---
title: "COL-05: Compiled radiation uses one classical radius for mixed species under nocharge"
hide:
  - toc
---

# COL-05 — Compiled radiation uses one classical radius for mixed species under `nocharge`

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Radiation, beam-beam and apertures |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [beam emrad and nchg, src/madl_beam.mad:133–137](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_beam.mad#L133-L137)<br>[nocharge scaling, src/madl_beam.mad:164–190](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_beam.mad#L164-L190)<br>[M.sync_cbeam, src/madl_dynmap.mad:377–396](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L377-L396)<br>[srad_dampc, src/madl_synrad.mad:688–724](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_synrad.mad#L688-L724)<br>[srad_cst, src/madl_synrad.mad:413–421](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_synrad.mad#L413-L421)<br>[srad_kick, src/madl_synrad.mad:456–459](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_synrad.mad#L456-L459)<br>[cmap, refman/source/mad_cmd_track.rst:224–226](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_track.rst#L224-L226) |

Under `option.nocharge`, an ion of charge Z and mass m is stored with unit charge, mass m/|Z| and `nchg` = |Z|. In mixed-beam damap tracking, `sync_cbeam` compares `beta`, `pc`, `betgam`, `charge` and `echarge` without `nchg`, keeping C++ maps active when species share m/|Z| and per-charge momentum. C++ damping then uses the command beam's classical radius for every damap, scaling another species's relative energy change Δpₜ by the charge ratio. For D (Z = 1, m = 2 u) and C⁶⁺ (Z = 6, m = 12 u) at 3500 GeV per charge in a 14.3 m, 5 mrad bend, C⁶⁺ loses Δpₜ = −5.973 × 10⁻¹⁵ instead of −3.584 × 10⁻¹⁴. Particles, `cmap=false` and species with unequal m/|Z| are unaffected.

Run `python COL-05.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: COL-05.py"

    [Download COL-05.py](COL-05.py)

    ```python
    """COL-05: Compiled radiation uses one classical radius for mixed species under `nocharge`

    Under `option.nocharge`, an ion of charge Z and mass m is stored with unit charge, mass m/|Z| and
    `nchg` = |Z|. In mixed-beam damap tracking, `sync_cbeam` compares `beta`, `pc`, `betgam`, `charge`
    and `echarge` without `nchg`, keeping C++ maps active when species share m/|Z| and per-charge
    momentum. C++ damping then uses the command beam's classical radius for every damap, scaling another
    species's relative energy change Δpₜ by the charge ratio. For D (Z = 1, m = 2 u) and C⁶⁺ (Z = 6,
    m = 12 u) at 3500 GeV per charge in a 14.3 m, 5 mrad bend, C⁶⁺ loses Δpₜ = −5.973 × 10⁻¹⁵ instead
    of −3.584 × 10⁻¹⁴. Particles, `cmap=false` and species with unequal m/|Z| are unaffected.

    The script tracks order-1 damaps for D and C⁶⁺ together under `option.nocharge = true` through a
    sector bend with `radiate='damping'`, in both command-beam orders, and compares Δpₜ against the
    Liénard formula for each species. Controls are the same mixed run with `cmap=false`, mixed particle
    tracking, single-species `cmap=true` runs, and a physical deuteron/He⁴²⁺ pair whose m/|Z| differs.
    """

    from __future__ import annotations

    import math

    import _madng

    # CODATA 2018 constants as in MAD-NG: elementary charge [C], permittivity [F/m], atomic mass unit [GeV].
    QE, EPS0, AMU = 1.602176634e-19, 8.8541878128e-12, 0.93149410242
    M_DEU, M_HE4 = 1.87561294257, 3.727379378  # physical deuteron and He4(2+) masses [GeV]
    PC_Q, LENGTH, ANGLE = (
        3500.0,
        14.3,
        5e-3,
    )  # per-charge momentum [GeV], bend length [m] and angle [rad]

    SCRIPT = f"""
    local beam, sequence, track, option in MAD
    local sbend in MAD.element
    local is_number in MAD.typeid
    local printf in MAD.utility
    local v0 = \\a -> is_number(a) and a or a:get0()

    beam:new_particle {{particle='d_u',   mass=2*{AMU!r},  charge=1, spin=0}}
    beam:new_particle {{particle='c12_u', mass=12*{AMU!r}, charge=6, spin=0}}
    beam:new_particle {{particle='he4',   mass={M_HE4!r},  charge=2, spin=0}}

    option.nocharge = true
    local bD  = beam {{particle='d_u',      pc={PC_Q!r}}}
    local bC  = beam {{particle='c12_u',    pc={PC_Q!r}}}
    local bD2 = beam {{particle='deuteron', pc={PC_Q!r}}}
    local bHe = beam {{particle='he4',      pc={PC_Q!r}}}
    option.nocharge = false

    local seq = sequence {{l={LENGTH!r}, refer='entry', sbend 'b' {{at=0, l={LENGTH!r}, angle={ANGLE!r}}}}}

    local function run (key, cmd_beam, objs, mapdef, cmap)
      local _, m = track {{sequence=seq, beam=cmd_beam, X0=objs, mapdef=mapdef, cmap=cmap,
                           radiate='damping', aper=false, save=false}}
      for i=1,m.npar do printf("%s_%d = %.17g\\n", key, i, v0(m[i].pt)) end
      printf("%s_cmap = %d\\n", key, m.cmap == 't' and 1 or 0)
    end

    run('par',     bD,  {{{{x=0}}, {{x=0, beam=bC}}}},  false, true)
    run('lua',     bD,  {{{{x=0}}, {{x=0, beam=bC}}}},  1,     false)
    run('singleD', bD,  {{{{x=0}}}},                    1,     true)
    run('singleC', bC,  {{{{x=0}}}},                    1,     true)
    run('phys',    bD2, {{{{x=0}}, {{x=0, beam=bHe}}}}, 1,     true)
    run('mixDC',   bD,  {{{{x=0}}, {{x=0, beam=bC}}}},  1,     true)
    run('mixCD',   bC,  {{{{x=0}}, {{x=0, beam=bD}}}},  1,     true)
    """


    def larmor_dpt(mass: float, charge: int, pc_per_q: float) -> float:
        """Classical loss Δpt = -(2/3) r_c β² γ³ θ² / L for an ion of mass [GeV], charge Z, pc/Z [GeV]."""
        m_q = mass / abs(charge)
        energy_q = math.hypot(pc_per_q, m_q)
        gamma = energy_q / m_q
        beta = pc_per_q / energy_q
        r_c = 1e-9 * QE / (4 * math.pi * EPS0) * charge**2 / mass
        return -(2 / 3) * r_c * beta**2 * gamma**3 * (ANGLE**2) / LENGTH


    def main() -> None:
        print(_madng.mad_version())
        dpt_d = larmor_dpt(2 * AMU, 1, PC_Q)
        dpt_c = larmor_dpt(12 * AMU, 6, PC_Q)
        dpt_deu = larmor_dpt(M_DEU, 1, PC_Q)
        dpt_he = larmor_dpt(M_HE4, 2, PC_Q)

        got = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        print("Controls:")
        control_off = _madng.report(
            [
                ("mixed particles (Lua), D Δpt", got["par_1"], dpt_d, "Liénard for D"),
                ("mixed particles (Lua), C⁶⁺ Δpt", got["par_2"], dpt_c, "Liénard for C⁶⁺"),
                ("mixed damaps (cmap=false), D Δpt", got["lua_1"], dpt_d, "Liénard for D"),
                ("mixed damaps (cmap=false), C⁶⁺ Δpt", got["lua_2"], dpt_c, "Liénard for C⁶⁺"),
                ("single-species C++ damap, D Δpt", got["singleD_1"], dpt_d, "Liénard for D"),
                ("single-species C++ damap, C⁶⁺ Δpt", got["singleC_1"], dpt_c, "Liénard for C⁶⁺"),
                (
                    "physical deuteron + He⁴²⁺ (unequal m/Z), deuteron Δpt",
                    got["phys_1"],
                    dpt_deu,
                    "Liénard for deuteron",
                ),
                (
                    "physical deuteron + He⁴²⁺ (unequal m/Z), He⁴²⁺ Δpt",
                    got["phys_2"],
                    dpt_he,
                    "Liénard for He⁴²⁺",
                ),
            ],
            rtol=1e-8,
            atol=0,
        )
        print(
            f"Mixed equal-m/Z damaps with default cmap=true "
            f"(flow cmap active: {int(got['mixDC_cmap'])}, physical control cmap active: {int(got['phys_cmap'])}):"
        )
        defect_off = _madng.report(
            [
                ("command beam D: C⁶⁺ Δpt", got["mixDC_2"], dpt_c, "Liénard for C⁶⁺ (6× D)"),
                ("command beam C⁶⁺: D Δpt", got["mixCD_2"], dpt_d, "Liénard for D (1/6× C⁶⁺)"),
            ],
            rtol=1e-8,
            atol=0,
        )
        _madng.verdict(defect_off and not control_off)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

