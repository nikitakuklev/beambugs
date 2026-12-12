---
title: "TAO-28: Orbit floor pitch divides the vertical slope by the transverse slope magnitude"
hide:
  - toc
---

# TAO-28 — Orbit floor pitch divides the vertical slope by the transverse slope magnitude

| | |
|---|---|
| Code | [Bmad](../index.md) · Tao |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-12-12 on Bmad release [20261128-0](https://github.com/bmad-sim/bmad-ecosystem/tree/20261128-0) (`bcef2af`) |
| Source | [orbit_to_local_curvilinear, bmad/geometry/orbit_to_local_curvilinear.f90:45–52](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/geometry/orbit_to_local_curvilinear.f90#L45-L52)<br>[defined, bmad/doc/coordinates.tex:321–324](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/doc/coordinates.tex#L321-L324)<br>[W(θ, φ, ψ), bmad/doc/coordinates.tex:353–366](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/doc/coordinates.tex#L353-L366)<br>[floor_angles_to_w_mat, bmad/geometry/floor_angles_to_w_mat.f90:36–42](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/geometry/floor_angles_to_w_mat.f90#L36-L42)<br>[floor_w_mat_to_angles, bmad/geometry/floor_w_mat_to_angles.f90:51–53](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/geometry/floor_w_mat_to_angles.f90#L51-L53)<br>[tao_eval_floor_orbit, tao/code/tao_data_and_eval_mod.f90:2116–2129](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/tao/code/tao_data_and_eval_mod.f90#L2116-L2129)<br>[tao_param_value_at_s, tao/code/tao_param_value_at_s.f90:402–414](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/tao/code/tao_param_value_at_s.f90#L402-L414)<br>[coords_local_curvilinear_to_floor, bmad/geometry/coords_local_curvilinear_to_floor.f90:126–136](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/geometry/coords_local_curvilinear_to_floor.f90#L126-L136)<br>[floor_orbit.theta, .phi and .psi, tao/doc/data.tex:1318–1320](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/tao/doc/data.tex#L1318-L1320) |

Tao's floor_orbit.phi datum should give the pitch of the particle's direction of motion above the horizontal floor plane, which on a level reference is asin(pᵧ) for direction components pₓ, pᵧ. Bmad's conversion of the orbit to a local frame instead computes the local pitch as atan2(pᵧ, √(pₓ² + pᵧ²)), dividing by the transverse slope magnitude rather than by the horizontal component of the direction, so for pₓ = 0 any nonzero pᵧ gives ±π/4. On a straight drift with pᵧ = 0.001, Tao reports 0.7854 rad instead of 0.001000 rad, the slope of the orbit's own floor positions. After a vertical bend, the wrong frame also shifts floor_orbit.theta and floor_orbit.psi. Orbits with pᵧ = 0 are unaffected.

Run `python TAO-28.py` with [_bmad.py](../helpers/_bmad.py) in the same directory.

??? example "Reproducer: TAO-28.py"

    [Download TAO-28.py](TAO-28.py)

    ```python
    """TAO-28: Orbit floor pitch divides the vertical slope by the transverse slope magnitude

    Tao's floor_orbit.phi datum should give the pitch of the particle's direction of motion above the horizontal floor plane, which on a level reference is asin(pᵧ) for direction components pₓ, pᵧ. Bmad's conversion of the orbit to a local frame instead computes the local pitch as atan2(pᵧ, √(pₓ² + pᵧ²)), dividing by the transverse slope magnitude rather than by the horizontal component of the direction, so for pₓ = 0 any nonzero pᵧ gives ±π/4. On a straight drift with pᵧ = 0.001, Tao reports 0.7854 rad instead of 0.001000 rad, the slope of the orbit's own floor positions. After a vertical bend, the wrong frame also shifts floor_orbit.theta and floor_orbit.psi. Orbits with pᵧ = 0 are unaffected.

    Tao tracks a single proton through two drifts, alone or after a vertical bend, and evaluates floor_orbit.phi and floor_orbit.theta at the second drift's exit. The expected direction is the unit vector between Tao's own floor_orbit.x/y/z at the two drift exits, since the particle moves on a straight line in a drift; its pitch is asin(Y) and its yaw atan2(X, Z), compared modulo 2π. Starts with pᵧ = 0 are the controls.
    """

    from __future__ import annotations

    import math
    import re

    from _bmad import compare, run, verdict

    AXES = ("x", "y", "z", "theta", "phi")


    def evaluate(bend: bool, px: float, py: float) -> dict[str, list[float]]:
        line = "(vb, d1, d2)" if bend else "(d1, d2)"
        lattice = f"""no_digested
    parameter[geometry] = open
    parameter[particle] = proton
    parameter[p0c] = 1e9
    beginning[beta_a] = 2
    beginning[beta_b] = 2
    particle_start[px] = {px}
    particle_start[py] = {py}
    vb: sbend, l = 1, angle = 0.3, ref_tilt = pi/2, fringe_type = none
    d1: drift, l = 0.5
    d2: drift, l = 0.75
    ln: line = {line}
    use, ln
    """
        expressions = [f"lat::floor_orbit.{axis}[{ele}]" for ele in ("D1", "D2") for axis in AXES]
        commands = "".join(f"pipe evaluate {e}\n" for e in expressions) + "quit\n"
        log = run(
            "tao",
            ["-noplot", "-lat", "lat.bmad", "-noinit", "-startup", "run.tao"],
            files={"lat.bmad": lattice, "run.tao": commands},
        ).log
        if re.search(r"\[(ERROR|FATAL|ABORT|WARNING)", log) or "Tao: quit" not in log:
            raise RuntimeError(log)
        values: dict[str, list[float]] = {"D1": [], "D2": []}
        for expression in expressions:
            match = re.search(rf"Tao: pipe evaluate {re.escape(expression)}\n1;\s*(\S+)\n", log)
            if match is None:
                raise RuntimeError(f"No value for {expression}:\n{log}")
            values[expression[-3:-1]].append(float(match[1]))
        return values


    def wrap(angle: float) -> float:
        return math.remainder(angle, 2 * math.pi)


    def main() -> None:
        defect = False
        for bend, px, py, control in (
            (False, 0.0, 1e-3, False),
            (False, 2e-3, 1e-3, False),
            (True, 2e-3, 1e-3, False),
            (False, 2e-3, 0.0, True),
            (False, 0.0, 0.0, True),
        ):
            values = evaluate(bend, px, py)
            delta = [b - a for a, b in zip(values["D1"][:3], values["D2"][:3], strict=True)]
            norm = math.sqrt(sum(d * d for d in delta))
            direction = [d / norm for d in delta]
            # Unit direction from Tao's own floor positions: pitch asin(Y), yaw atan2(X, Z).
            pitch = math.asin(direction[1])
            yaw = math.atan2(direction[0], direction[2])
            theta, phi = values["D2"][3:5]
            label = f"{'control ' if control else ''}{'vertical bend + drifts' if bend else 'drifts'}, start (px, py) = ({px}, {py})"
            bad = compare(
                f"{label}: floor_orbit.phi at D2, rad; pitch of floor-position direction",
                phi,
                pitch,
                atol=1e-12,
            )
            # theta is defined modulo 2 pi; compare the wrapped difference.
            bad |= compare(
                f"{label}: floor_orbit.theta at D2 minus yaw (mod 2 pi), rad; zero",
                wrap(theta - yaw),
                0.0,
                atol=1e-12,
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

