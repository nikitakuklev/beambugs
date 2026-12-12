---
title: "TRK-73: PTC replaces an RF cavity that has electric multipoles with an unpowered bend"
hide:
  - toc
---

# TRK-73 — PTC replaces an RF cavity that has electric multipoles with an unpowered bend

| | |
|---|---|
| Code | [Bmad](../index.md) · Tracking, RF, fields and spin |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-12-12 on Bmad release [20261128-0](https://github.com/bmad-sim/bmad-ecosystem/tree/20261128-0) (`bcef2af`) |
| Source | [the electric-field test, bmad/ptc/ele_to_fibre.f90:227–236](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/ptc/ele_to_fibre.f90#L227-L236)<br>[The RF cavity case, bmad/ptc/ele_to_fibre.f90:388–431](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/ptc/ele_to_fibre.f90#L388-L431)<br>[the electric-field block, bmad/ptc/ele_to_fibre.f90:516–526](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/ptc/ele_to_fibre.f90#L516-L526)<br>[The cavity's magnetic coefficients are withheld from the key, bmad/ptc/ele_to_fibre.f90:562–566](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/ptc/ele_to_fibre.f90#L562-L566)<br>[added after construction only to KIND4 and KIND21 cavity fibres, bmad/ptc/ele_to_fibre.f90:787–799](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/ptc/ele_to_fibre.f90#L787-L799)<br>[lcavity, bmad/doc/elements.tex:3255–3264](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/doc/elements.tex#L3255-L3264)<br>[rfcavity, bmad/doc/elements.tex:4838–4848](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/doc/elements.tex#L4838-L4848)<br>[tracking-method table, bmad/doc/methods.tex:187–218](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/doc/methods.tex#L187-L218)<br>[the accelerating-phase search, bmad/low_level/autoscale_phase_and_amp.f90:411–434](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/low_level/autoscale_phase_and_amp.f90#L411-L434) |

With tracking_method = symp_lie_ptc, an rfcavity or lcavity that carries any electric multipole, even one set to zero, is translated to PTC as a static electric bend, and its RF voltage is dropped. On crest of a 0.2 m, 2 MV cavity, a 2 GeV/c positron gains 0 eV instead of 2.000 MeV when amplitude autoscaling is off; the cavity's magnetic b0 and hkick are dropped as well. With amplitude autoscaling on, the accelerating-phase search fails: lattice parsing stops for an rfcavity, while an lcavity parses and its particles gain nothing. The same cavity without electric multipoles, and bmad_standard or runge_kutta tracking with them, gain the full 2.000 MeV.

Run `python TRK-73.py` with [_bmad.py](../helpers/_bmad.py) in the same directory.

??? example "Reproducer: TRK-73.py"

    [Download TRK-73.py](TRK-73.py)

    ```python
    """TRK-73: PTC replaces an RF cavity that has electric multipoles with an unpowered bend

    With tracking_method = symp_lie_ptc, an rfcavity or lcavity that carries any electric multipole, even one set to zero, is translated to PTC as a static electric bend, and its RF voltage is dropped. On crest of a 0.2 m, 2 MV cavity, a 2 GeV/c positron gains 0 eV instead of 2.000 MeV when amplitude autoscaling is off; the cavity's magnetic b0 and hkick are dropped as well. With amplitude autoscaling on, the accelerating-phase search fails: lattice parsing stops for an rfcavity, while an lcavity parses and its particles gain nothing. The same cavity without electric multipoles, and bmad_standard or runge_kutta tracking with them, gain the full 2.000 MeV.

    Each case parses a one-element positron line and calls track1 in a fresh native process; the energy gain comes from the exit reference momentum and δ. The expected gain is the crest voltage of a half-wavelength standing-wave cavity, and an hkick of 2×10⁻⁶ should give Pₓc = 4000 eV. Both cavity keys run under PTC with b1_elec = 10⁶ V/m² and with b1_elec = 0, with autoscaling off; PTC without electric multipoles and bmad_standard with them are the controls. Two last cases enable autoscaling and report the failed phase search and its outcome.
    """

    from __future__ import annotations

    import math

    from _bmad import compare, fortran, verdict

    PROGRAM = r"""
    program trk73
    use bmad
    implicit none
    type(lat_struct) :: lat
    type(coord_struct) :: start, finish
    logical :: err
    global_com%exit_on_error = .false.
    call bmad_parser('lat.bmad', lat, make_mats6=.false., err_flag=err)
    write(*,'(a,1x,l1)') 'PARSE_ERROR', err
    if (err) stop
    call init_coord(start, lat%particle_start%vec, lat%ele(1), upstream_end$)
    call track1(start, lat%ele(1), lat%param, finish, err_flag=err)
    if (err .or. finish%state /= alive$) error stop 'tracking failure'
    write(*,'(a,9es26.17)') 'ORBIT', mass_of(start%species), start%p0c, finish%p0c, finish%vec
    end program
    """

    P0C = 2e9
    LENGTH = 0.2  # rf_frequency 749.481145 MHz makes the cavity one half wavelength long.
    VOLTAGE = 2e6
    HKICK = 2e-6


    def track(key: str, extra: str) -> tuple[bool, str, float, float]:
        # Crest: the rfcavity waveform is a sine of phi0 (in turns), the lcavity waveform a cosine.
        phi0 = 0.25 if key == "rfcavity" else 0.0
        lattice = f"""no_digested
    parameter[geometry] = open
    parameter[particle] = positron
    parameter[p0c] = {P0C}
    c: {key}, l = {LENGTH}, rf_frequency = 749481145, voltage = {VOLTAGE}, phi0 = {phi0},
       cavity_type = standing_wave, ds_step = 0.002{extra}
    ln: line = (c)
    use, ln
    """
        log = fortran(PROGRAM, files={"lat.bmad": lattice}).log
        rows = {
            line.split()[0]: line.split()[1:]
            for line in log.splitlines()
            if line.split() and line.split()[0] in ("PARSE_ERROR", "ORBIT")
        }
        if "PARSE_ERROR" not in rows:
            raise RuntimeError(f"Missing output:\n{log}")
        if rows["PARSE_ERROR"] == ["T"]:
            return True, log, math.nan, math.nan
        mass, p_in, p_out, _x, px, _y, _py, _z, delta = (float(value) for value in rows["ORBIT"])
        # Energy gain from absolute momenta: Bmad's δ is relative to the exit reference momentum.
        gain = math.hypot(p_out * (1 + delta), mass) - math.hypot(p_in, mass)
        return False, log, gain, px * p_out


    def main() -> None:
        off = ", autoscale_amplitude = F, autoscale_phase = F"
        defect = False
        for key in ("rfcavity", "lcavity"):
            cases = [
                ("control PTC, no electric multipole", f", tracking_method = symp_lie_ptc{off}", True),
                ("control bmad_standard, b1_elec = 1e6", f", b1_elec = 1e6{off}", True),
                ("PTC, b1_elec = 1e6", f", tracking_method = symp_lie_ptc, b1_elec = 1e6{off}", False),
                ("PTC, b1_elec = 0", f", tracking_method = symp_lie_ptc, b1_elec = 0{off}", False),
            ]
            for label, extra, control in cases:
                failed, log, gain, _ = track(key, extra)
                if failed:
                    raise RuntimeError(f"{key} {label}: parse failed\n{log}")
                # On axis the b1_elec quadrupole exerts no force; at beta ~ 1 a half-wavelength
                # standing wave on crest gains its full voltage (finite-beta slip < 1 eV here).
                bad = compare(
                    f"{key} {label}: energy gain on crest, eV; crest voltage", gain, VOLTAGE, atol=1.0
                )
                if control and bad:
                    raise RuntimeError(f"Control failed: {key} {label}")
                defect |= bad and not control
            for label, extra, control in (
                (
                    "control PTC, hkick = 2e-6",
                    f", tracking_method = symp_lie_ptc, hkick = {HKICK}{off}",
                    True,
                ),
                (
                    "PTC, hkick = 2e-6, b1_elec = 0",
                    f", tracking_method = symp_lie_ptc, hkick = {HKICK}, b1_elec = 0{off}",
                    False,
                ),
            ):
                _, _, _, pxc = track(key, extra)
                # Integrated steering: P_x = hkick * P0 with entrance P0c = 2 GeV. The kick is spread
                # along a cavity that raises P0 by 0.1%, which bounds the spread of the expectation.
                bad = compare(
                    f"{key} {label}: exit P_x c, eV; hkick * P0c", pxc, HKICK * P0C, atol=0, rtol=2e-3
                )
                if control and bad:
                    raise RuntimeError(f"Control failed: {key} {label}")
                defect |= bad and not control
        for key in ("rfcavity", "lcavity"):
            failed, log, gain, _ = track(key, ", tracking_method = symp_lie_ptc, b1_elec = 1e6")
            print(
                f"{key} PTC, b1_elec = 1e6, default autoscaling: phase search failed="
                f"{'CANNOT FIND ACCELERATING PHASE REGION' in log}, parse error={failed}, "
                f"particle energy gain={gain:.6g} eV"
            )
        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 20261128-0 (`bcef2af299ca`), source, GNU Fortran, double, OpenMP (1 thread), serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 20261128-0 (`bcef2af299ca`), source, GNU Fortran, double, OpenMP (1 thread), serial |

