---
title: "TRK-76: Zero-gain stepped lcavities drop the exit half kick through step-index roundoff"
hide:
  - toc
---

# TRK-76 — Zero-gain stepped lcavities drop the exit half kick through step-index roundoff

| | |
|---|---|
| Code | [Bmad](../index.md) · Tracking, RF, fields and spin |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-12-12 on Bmad release [20261128-0](https://github.com/bmad-sim/bmad-ecosystem/tree/20261128-0) (`bcef2af`) |
| Source | [reference energy, bmad/low_level/compute_reference_energy.f90:637–638](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/low_level/compute_reference_energy.f90#L637-L638)<br>[ele_rf_step_index, bmad/low_level/ele_rf_step_index.f90:43–59](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/low_level/ele_rf_step_index.f90#L43-L59)<br>[The step setup, bmad/low_level/lcavity_rf_step_setup.f90:225–228](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/low_level/lcavity_rf_step_setup.f90#L225-L228)<br>[track_a_lcavity, bmad/low_level/track_a_lcavity.f90:103–113](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/low_level/track_a_lcavity.f90#L103-L113)<br>[The forward step loop, bmad/low_level/track_a_lcavity.f90:117–156](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/low_level/track_a_lcavity.f90#L117-L156)<br>[energy kick, bmad/low_level/lcavity_rf_step_setup.f90:241–251](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/low_level/lcavity_rf_step_setup.f90#L241-L251)<br>[bookkeeper, bmad/code/attribute_bookkeeper.f90:663–673](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/code/attribute_bookkeeper.f90#L663-L673)<br>[n_rf_steps defaults to 10, bmad/parsing/set_ele_defaults.f90:214](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/parsing/set_ele_defaults.f90#L214)<br>[stepped model, bmad/doc/charged-tracking.tex:1170–1181](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/doc/charged-tracking.tex#L1170-L1181)<br>[lcavities carry multipoles, bmad/doc/elements.tex:3429–3430](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/doc/elements.tex#L3429-L3430) |

A bmad_standard lcavity with zero reference energy gain, because it is unpowered or at exact RF zero crossing, finds its exit RF step from its s position. When its length is a whole number of half RF wavelengths, roundoff can place the exit face inside the last step, and tracking skips that step: the exit half of the multipole, hkick/vkick and RF energy kicks, the exit fringe and the coupler kick. With the default 10 steps, a 0.2 m unpowered 749.5 MHz cavity with hkick = 10⁻⁶ deflects a 2 GeV/c positron by 9.500×10⁻⁷ instead of 1.000×10⁻⁶, and at zero crossing it gives 95.00% of the energy change. Whether a cavity is affected depends on its length, step count and lattice position.

Run `python TRK-76.py` with [_bmad.py](../helpers/_bmad.py) in the same directory.

??? example "Reproducer: TRK-76.py"

    [Download TRK-76.py](TRK-76.py)

    ```python
    """TRK-76: Zero-gain stepped lcavities drop the exit half kick through step-index roundoff

    A bmad_standard lcavity with zero reference energy gain, because it is unpowered or at exact RF zero crossing, finds its exit RF step from its s position. When its length is a whole number of half RF wavelengths, roundoff can place the exit face inside the last step, and tracking skips that step: the exit half of the multipole, hkick/vkick and RF energy kicks, the exit fringe and the coupler kick. With the default 10 steps, a 0.2 m unpowered 749.5 MHz cavity with hkick = 10⁻⁶ deflects a 2 GeV/c positron by 9.500×10⁻⁷ instead of 1.000×10⁻⁶, and at zero crossing it gives 95.00% of the energy change. Whether a cavity is affected depends on its length, step count and lattice position.

    Each case parses a positron lattice and tracks one particle through the cavity with track1 in a fresh native process, printing the exit step index that the step lookup returns. The manual's N+1 kicks with half-weight ends sum to the full integrated kick, which sets the expected deflection; the zero-crossing energy change follows from the lcavity waveform V cos 2π(φ₀ − fz/(βc)) at φ₀ = 0.25. The same cavity with 8 steps, after a 0.1 m drift, 0.21 m long or powered on crest is the passing control; after a 0.3 m drift it fails again.
    """

    from __future__ import annotations

    import math

    from _bmad import compare, fortran, verdict

    PROGRAM = r"""
    program trk76
    use bmad
    implicit none
    type(lat_struct), target :: lat
    type(ele_pointer_struct), allocatable :: eles(:)
    type(coord_struct) :: start, finish
    real(rp) :: vec(6)
    integer :: n_loc
    logical :: err
    call bmad_parser('lat.bmad', lat, make_mats6=.false., err_flag=err)
    if (err) error stop 'parse failure'
    call lat_ele_locator('CAV', lat, eles, n_loc, err)
    if (err .or. n_loc /= 1) error stop 'CAV not found'
    read(*,*) vec
    associate (ele => eles(1)%ele)
      ! Step lookup at the exit face, s_rel = L, as tracking performs it.
      write(*,'(a,2i6)') 'STEPS', ubound(ele%rf%steps, 1) - 1, &
        ele_rf_step_index(ele%value(e_tot$), ele%s - ele%s_start, ele)
      call init_coord(start, vec, ele, upstream_end$)
      call track1(start, ele, lat%param, finish, err_flag=err)
      if (err .or. finish%state /= alive$) error stop 'tracking failure'
      write(*,'(a,9es26.17)') 'ORBIT', mass_of(start%species), start%p0c, finish%p0c, finish%vec
    end associate
    end program
    """

    C_LIGHT = 299792458.0
    P0C = 2e9
    F_RF = 749481145.0  # lambda/2 = 0.2 m
    HKICK = 1e-6


    def track(cavity: str, drift: float = 0.0, z0: float = 0.0) -> tuple[int, int, float, float]:
        """Return (N, exit step index, exit px, energy change in eV) for one cavity."""
        line = "(d, cav)" if drift else "(cav)"
        lattice = f"""no_digested
    parameter[geometry] = open
    parameter[particle] = positron
    parameter[p0c] = {P0C}
    d: drift, l = {drift}
    cav: lcavity, rf_frequency = {F_RF}, {cavity}
    ln: line = {line}
    use, ln
    """
        log = fortran(PROGRAM, files={"lat.bmad": lattice}, stdin=f"0 0 0 0 {z0!r} 0\n").log
        rows = {
            line.split()[0]: line.split()[1:]
            for line in log.splitlines()
            if line.split() and line.split()[0] in ("STEPS", "ORBIT")
        }
        if set(rows) != {"STEPS", "ORBIT"}:
            raise RuntimeError(f"Missing output:\n{log}")
        n, ix_end = (int(value) for value in rows["STEPS"])
        mass, p_in, p_out, _x, px, _y, _py, _z, delta = (float(value) for value in rows["ORBIT"])
        gain = math.hypot(p_out * (1 + delta), mass) - math.hypot(p_in, mass)
        return n, ix_end, px * p_out / p_in, gain


    def main() -> None:
        defect = False
        unpowered = f"voltage = 0, hkick = {HKICK}"
        cases = [
            ("0.2 m, N = 10 (default), at s = 0", f"l = 0.2, {unpowered}", 0.0, False),
            ("0.2 m, N = 10 after a 0.3 m drift", f"l = 0.2, {unpowered}", 0.3, False),
            ("control 0.2 m, N = 10 after a 0.1 m drift", f"l = 0.2, {unpowered}", 0.1, True),
            ("control 0.2 m, N = 8, at s = 0", f"l = 0.2, {unpowered}, n_rf_steps = 8", 0.0, True),
            ("control 0.21 m (active length 0.2 m), N = 10", f"l = 0.21, {unpowered}", 0.0, True),
            (
                "control 0.2 m powered on crest, 1 MV, N = 10",
                f"l = 0.2, voltage = 1e6, hkick = {HKICK}",
                0.0,
                True,
            ),
        ]
        for label, cavity, drift, control in cases:
            n, ix_end, px, _ = track(cavity, drift)
            print(f"{label}: exit step index={ix_end} (N + 1 = {n + 1})")
            # Kicks at both ends and between the N steps, end kicks half weight: the N + 1 weights
            # sum to one, so the exit transverse momentum is the integrated hkick, P_x/P0 = 1e-6
            # (P0 at the entrance; the powered control changes P0 along the kick, hence 1e-3).
            bad = compare(
                f"{label}: exit P_x/P0_start; integrated hkick",
                px,
                HKICK,
                atol=0,
                rtol=1e-9 if "powered" not in label else 1e-3,
            )
            if control and bad:
                raise RuntimeError(f"Control failed: {label}")
            defect |= bad and not control
        # Exact zero crossing: the reference gain V cos(pi/2) rounds to zero, which selects the
        # s-based lookup. lcavity energy change V cos 2pi(phi0 - f z/(beta c)) = V sin(2pi f z/(beta c)).
        voltage, z0 = 1e7, 1e-3
        beta = P0C / math.hypot(P0C, 510998.95069)
        expected = voltage * math.sin(2 * math.pi * F_RF * z0 / (beta * C_LIGHT))
        for steps, control in ((10, False), (8, True)):
            n, ix_end, _, gain = track(
                f"l = 0.2, voltage = {voltage}, phi0 = 0.25, n_rf_steps = {steps}", z0=z0
            )
            label = f"{'control ' if control else ''}zero crossing, 10 MV, z = 1 mm, N = {n}"
            print(f"{label}: exit step index={ix_end} (N + 1 = {n + 1})")
            bad = compare(
                f"{label}: energy change, eV; V sin(2 pi f z/(beta c))",
                gain,
                expected,
                atol=0,
                rtol=1e-8,
            )
            if control and bad:
                raise RuntimeError(f"Control failed: {label}")
            defect |= bad and not control
        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 20261128-0 (`bcef2af299ca`), source, GNU Fortran, double, OpenMP (1 thread), serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 20261128-0 (`bcef2af299ca`), source, GNU Fortran, double, OpenMP (1 thread), serial |

