---
title: "LAT-19: The manual contradicts the additive initialization time offset"
hide:
  - toc
---

# LAT-19 — The manual contradicts the additive initialization time offset

| | |
|---|---|
| Code | [Bmad](../index.md) · Lattices, particles and I/O |
| Priority | P4 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-12-12 on Bmad release [20261128-0](https://github.com/bmad-sim/bmad-ecosystem/tree/20261128-0) (`bcef2af`) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [Bmad manual, Beam_Init_Struct Structure (`s:beam.init.struct`), bmad/doc/beam-init.tex:264–283](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/doc/beam-init.tex#L264-L283)<br>[bunch_init_end_calc time offset and center, bmad/multiparticle/beam_utils.f90:1897–1920](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/multiparticle/beam_utils.f90#L1897-L1920)<br>[coordinate-dependent finalization, bmad/multiparticle/beam_utils.f90:1944–1978](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/multiparticle/beam_utils.f90#L1944-L1978) |

Initializing an ordinary moving-particle bunch with use_particle_start enabled adds t_offset to the time specified by particle_start. The manual first says the offset always applies, then says it is ignored in this mode. An electron at 1 MeV/c with starting time 2 ns and offset 3 ns is initialized at 5 ns, with longitudinal coordinate −0.5339 m determined by the initial 2 ns. The contradictory paragraph should describe the additive time convention.

Run `python LAT-19.py` with [_bmad.py](../helpers/_bmad.py) and [_s3_12_particle_contracts.py](../helpers/_s3_12_particle_contracts.py) in the same directory.

??? example "Reproducer: LAT-19.py"

    [Download LAT-19.py](LAT-19.py)

    ```python
    """LAT-19: The manual contradicts the additive initialization time offset

    Initializing an ordinary moving-particle bunch with use_particle_start enabled adds t_offset to the time specified by particle_start. The manual first says the offset always applies, then says it is ignored in this mode. An electron at 1 MeV/c with starting time 2 ns and offset 3 ns is initialized at 5 ns, with longitudinal coordinate −0.5339 m determined by the initial 2 ns. The contradictory paragraph should describe the additive time convention.

    The script initializes one particle from an inline lattice and compares its time, speed and longitudinal coordinate with the finite-beta expectation. BMAD_SOURCE supplies the contradictory manual statements.
    """

    import numpy as np
    from _bmad import compare, fortran, verdict
    from _s3_12_particle_contracts import TIME, document_claim, rows

    lat = "parameter[particle]=electron\nparameter[p0c]=1e6\nparticle_start[t]=2e-9\nd: drift,l=1\nl: line=(d)\nuse,l\n"
    row = rows(fortran(TIME, files={"lat.bmad": lat}).log)["time"]
    beta = 1e6 / np.hypot(1e6, row[3])
    if compare(
        "time (s), z (m), beta; additive offset and z=-beta*c*2ns",
        row[:3],
        [5e-9, -beta * 299792458 * 2e-9, beta],
        atol=0,
        rtol=3e-15,
    ):
        raise RuntimeError("Additive-time control failed")
    verdict(
        document_claim(
            "bmad/doc/beam-init.tex",
            r"the setting of \vn{beam_init%t_offset} will be ignored in favor of \vn{particle_start[t]}",
        )
    )

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-20</span> | 20261020-0 (`19b8afb46a40`), source, production, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-21</span> | 20261020-0 (`19b8afb46a40`), source, production, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-05</span> | 20261031-0 (`c4c629fc9071`), source, production, GNU Fortran 15.3.0, CPU, double, serial, OpenMP=1 |

