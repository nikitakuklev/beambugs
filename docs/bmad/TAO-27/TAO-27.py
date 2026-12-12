"""TAO-27: Beam floor_orbit data use the single-particle orbit instead of the bunch centroid

Tao's floor_orbit.x, .y and .z data with data_source = beam should give the global floor position of the tracked bunch's centroid. Tao instead converts the single-particle lattice orbit, so beam and lat floor_orbit data agree even when the two orbits differ, while beam orbit.x and orbit.y return the correct centroid. With the centroid at (x, y) = (3, −4) mm and the single-particle orbit at (−2, 1) mm, 1.250 m downstream of a sector bend of 2.5 m radius, beam floor_orbit gives (X, Y, Z) = (−1.2516, 0.0010, 2.4988) m instead of (−1.2476, −0.0040, 2.5018) m. Stored beam targets and range averages carry the same error, so an optimizer matches the wrong orbit.

Tao tracks a twelve-particle bunch centred at (3, −4) mm from the end of a 36.87° sector bend through two drifts, while the single-particle orbit, launched with δ = x/R, stays at (−2, 1) mm. The expected floor position places the bunch centroid on the reference geometry, X = (R + x) cos α − R − d sin α, Y = y, Z = (R + x) sin α + d cos α. Controls check beam orbit.x/y against the centroid, lat floor_orbit against the same formula for the single particle, and a bunch centred on the single particle.
"""

from __future__ import annotations

import math
import re

from _bmad import compare, run, verdict

RADIUS = 2.5
COS, SIN = 0.8, 0.6
ANGLE = math.atan2(SIN, COS)
DISTANCE = 1.25  # D1 + D2 after the bend exit


def floor(x: float, y: float, d: float) -> list[float]:
    # The bend centre is at (X, Z) = (-R, 0). At the exit, the outward normal is (cos a, sin a)
    # and the tangent (-sin a, cos a); local x lies along the normal, Y = y.
    return [(RADIUS + x) * COS - RADIUS - d * SIN, y, (RADIUS + x) * SIN + d * COS]


def evaluate(particle: tuple[float, float], center: tuple[float, float]) -> dict[str, float]:
    x0, y0 = particle
    xc, yc = center
    lattice = f"""no_digested
parameter[geometry] = open
parameter[particle] = proton
parameter[p0c] = 1e9
beginning[beta_a] = 2
beginning[beta_b] = 2
particle_start[x] = {x0}
particle_start[y] = {y0}
particle_start[pz] = {x0 / RADIUS}
arc: sbend, rho = {RADIUS}, angle = {ANGLE!r}, fringe_type = none
d1: drift, l = 0.5
d2: drift, l = 0.75
ln: line = (arc, d1, d2)
use, ln
"""
    # δ = x/R puts the single particle on a concentric circle, so its local x, y stay fixed.
    # The bunch starts at the bend exit; each coordinate is displaced symmetrically in turn, so
    # equal and opposite slopes keep the drift centroid at (xc, yc).
    rows = []
    for j, width in enumerate((6e-4, 1e-4, 3e-4, 5e-5, 7e-4, 2e-4)):
        for sign in (-1, 1):
            vec = [xc, 0.0, yc, 0.0, 0.0, 0.0]
            vec[j] += sign * width
            rows.append(" ".join(f"{v!r}" for v in vec))
    bunch = (
        "# species = proton\n# state = alive\n# p0c = 1e9\n# charge_tot = 12e-12\n"
        "#! x px y py z pz\n" + "".join(f"{row}\n" for row in rows)
    )
    init = """&tao_design_lattice
 design_lattice(1) = "lat.bmad"
/
&tao_params
 global%track_type = "beam"
/
&tao_beam_init
 track_start = "ARC"
 beam_init%position_file = "bunch.dat"
 beam_init%n_particle = 12
 saved_at = "D2"
/
"""
    expressions = [
        f"{source}::{quantity}.{axis}[D2]"
        for source in ("beam", "lat")
        for quantity, axes in (("orbit", "xy"), ("floor_orbit", "xyz"))
        for axis in axes
    ]
    commands = "".join(f"pipe evaluate {e}\n" for e in expressions) + "quit\n"
    log = run(
        "tao",
        ["-noplot", "-init_file", "tao.init", "-startup_file", "run.tao"],
        files={"lat.bmad": lattice, "bunch.dat": bunch, "tao.init": init, "run.tao": commands},
    ).log
    if re.search(r"\[(ERROR|FATAL|ABORT|WARNING)", log) or "Tao: quit" not in log:
        raise RuntimeError(log)
    values = {}
    for expression in expressions:
        match = re.search(rf"Tao: pipe evaluate {re.escape(expression)}\n1;\s*(\S+)\n", log)
        if match is None:
            raise RuntimeError(f"No value for {expression}:\n{log}")
        values[expression] = float(match[1])
    return values


def vector(values: dict[str, float], source: str, quantity: str, axes: str) -> list[float]:
    return [values[f"{source}::{quantity}.{axis}[D2]"] for axis in axes]


def main() -> None:
    particle = (-2e-3, 1e-3)
    defect = False
    for label, center, control in (
        ("bunch at (3, -4) mm, particle at (-2, 1) mm", (3e-3, -4e-3), False),
        ("control bunch centred on the particle", particle, True),
    ):
        values = evaluate(particle, center)
        if compare(
            f"{label}: beam orbit.x/y at D2, m; bunch centroid",
            vector(values, "beam", "orbit", "xy"),
            center,
            atol=1e-15,
        ):
            raise RuntimeError("Beam centroid control failed")
        if compare(
            f"{label}: lat floor_orbit.x/y/z at D2, m; single particle on reference geometry",
            vector(values, "lat", "floor_orbit", "xyz"),
            floor(*particle, DISTANCE),
            atol=2e-15,
        ):
            raise RuntimeError("Single-particle floor control failed")
        bad = compare(
            f"{label}: beam floor_orbit.x/y/z at D2, m; centroid on reference geometry",
            vector(values, "beam", "floor_orbit", "xyz"),
            floor(*center, DISTANCE),
            atol=2e-15,
        )
        if control and bad:
            raise RuntimeError("Matched control failed")
        defect |= bad and not control
    verdict(defect)


if __name__ == "__main__":
    main()
