"""LAT-12: Linac lattice reversal leaves the standalone `AxisFieldRF_Gap` axis field in forward order

`LinacAccLattice.reverseOrder()`, the lattice reversal used for backtracking, reverses the node order and the cavity phases but leaves the on-axis field table of a standalone `AxisFieldRF_Gap` in forward order, so the reversed gap applies the forward field. For a field that is not symmetric about the gap centre the reversed lattice gives the wrong energy gain. A 5 MeV proton sent through a 402.5 MHz gap with a 200 kV field integral, whose 125 mm field peaks 93.75 mm from the entrance, and back through the reversed lattice at the inverse RF phase ends 26.44 keV above its starting energy instead of returning to it. With the table mirrored by hand, or with `AxisField_and_Quad_RF_Gap`, it returns within 1.1×10⁻⁵ keV.

The script builds a one-gap cavity between two drifts with a triangular field table, tracks the design and the reference proton forward, reverses the lattice, and sends the proton back at the forward exit energy with the RF entrance phase π − φ_exit, the time reverse of the forward pass, so that it must return to 5 MeV. It also compares the energy change at one fixed entrance phase for the forward gap, the reversed gap and a gap given the mirrored table. The mirrored table and the reversed overlapping-field gap are the controls; an independent Runge–Kutta integration of the on-axis equations predicts the energy change for the forward and the mirrored field.
"""

import math
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

from orbit.core.bunch import Bunch
from orbit.core.orbit_utils import Function
from orbit.lattice import AccActionsContainer
from orbit.py_linac.lattice import (
    AxisField_and_Quad_RF_Gap,
    AxisFieldRF_Gap,
    BaseRF_Gap,
    Drift,
    LinacAccLattice,
    RF_Cavity,
    Sequence,
)

C, FREQ = 299792458.0, 402.5e6
OMEGA = 2.0 * math.pi * FREQ
LENGTH, PEAK, SLICES = (
    0.125,
    0.09375,
    128,
)  # field length and peak position from the forward entrance (m)
E0L, EK0 = 0.0002, 0.005  # field integral and kinetic energy, GeV
PHASE = 0.45  # RF phase at the gap entrance, rad
KEV = 1e6


def field(s):
    # Triangular profile of unit integral; s is the distance from the forward entrance.
    return (2.0 / LENGTH) * (s / PEAK if s <= PEAK else (LENGTH - s) / (LENGTH - PEAK))


def table(mirrored):
    points = [(s - LENGTH / 2, field(s)) for s in (0.0, PEAK, LENGTH)]
    if mirrored:
        points = [(-z, e) for z, e in reversed(points)]
    f = Function()
    for z, e in points:
        f.add(z, e)
    return f


def lattice(kind="axis", mirrored=False, reversed_layout=False):
    lat = LinacAccLattice("one gap")
    seq = Sequence("seq")
    seq.setLinacAccLattice(lat)
    cav = RF_Cavity("cav")
    cav.setFrequency(FREQ)
    cav.setAmp(1.0)
    cav.setPhase(PHASE)
    cav.setUsePhaseAtEntrance(True)
    seq.addRF_Cavity(cav)
    base = BaseRF_Gap("rf")
    base.setRF_Cavity(cav)
    base.setParam("E0L", E0L)
    base.setParam("E0TL", E0L)
    gap = AxisFieldRF_Gap(base)
    gap.setAxisFieldFunction(table(mirrored), LENGTH / SLICES)
    if kind == "overlap":
        axis = gap
        gap = AxisField_and_Quad_RF_Gap(axis)
        gap.setZ_Min_Max(*axis.getZ_Min_Max())
        gap.setZ_Step(LENGTH / SLICES)
    cav.addRF_GapNode(gap)
    head, tail = Drift("head"), Drift("tail")
    head.setLength(0.03125)
    tail.setLength(0.046875)
    for node in (tail, gap, head) if reversed_layout else (head, gap, tail):
        seq.addNode(node)
        lat.addNode(node)
    lat.initialize()
    return lat, cav, gap


def run(case, ek):
    """Design pass, then the reference proton; returns its exit kinetic energy and its RF phase at the gap exit."""
    lat, cav, gap = case
    b = Bunch()
    b.getSyncParticle().kinEnergy(ek)
    lat.trackDesignBunch(b)
    times = []
    actions = AccActionsContainer("gap times")
    actions.addAction(
        lambda p: times.append(p["bunch"].getSyncParticle().time()) if p["node"] is gap else None,
        AccActionsContainer.ENTRANCE,
    )
    actions.addAction(
        lambda p: times.append(p["bunch"].getSyncParticle().time()) if p["node"] is gap else None,
        AccActionsContainer.EXIT,
    )
    lat.trackBunch(b, actionContainer=actions)
    return b.getSyncParticle().kinEnergy(), cav.getFirstGapEntranceDesignPhase() + OMEGA * (
        times[1] - times[0]
    )


def rk4(ek, phase, mirrored, steps=8192):
    # On axis: dK/ds = q E0L f(s) cos(phi), dphi/ds = omega/(beta(K) c); proton mass from the Bunch default.
    mass = Bunch().mass()

    def rhs(s, k, ph):
        beta = math.sqrt(k * (k + 2.0 * mass)) / (k + mass)
        return E0L * field(LENGTH - s if mirrored else s) * math.cos(ph), OMEGA / (beta * C)

    h = LENGTH / steps
    for i in range(steps):
        s = i * h
        k1, p1 = rhs(s, ek, phase)
        k2, p2 = rhs(s + h / 2, ek + h * k1 / 2, phase + h * p1 / 2)
        k3, p3 = rhs(s + h / 2, ek + h * k2 / 2, phase + h * p2 / 2)
        k4, p4 = rhs(s + h, ek + h * k3, phase + h * p3)
        ek += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        phase += h * (p1 + 2 * p2 + 2 * p3 + p4) / 6
    return ek


forward = lattice()
ek_out, phase_exit = run(forward, EK0)
sample = [forward[2].getEzFiled(z) / 1e6 for z in (-0.03125, 0.03125)]
forward[0].reverseOrder()
reversed_sample = [forward[2].getEzFiled(z) / 1e6 for z in (-0.03125, 0.03125)]
print(
    f"[reverseOrder] node order {[n.getName() for n in forward[0].getNodes()]}; standalone gap field at -31.25, +31.25 mm "
    f"{sample[0]:.6f}, {sample[1]:.6f} MV/m before and {reversed_sample[0]:.6f}, {reversed_sample[1]:.6f} after, expected {sample[1]:.6f}, {sample[0]:.6f} (reflected)"
)

overlap = lattice("overlap")
run(overlap, EK0)
overlap[0].reverseOrder()
mirror = lattice(mirrored=True, reversed_layout=True)

# Fixed entrance phase: the reversed gap must act like the mirrored field.
gain_rk_forward, gain_rk_mirror = (rk4(EK0, PHASE, m) - EK0 for m in (False, True))
for case in (forward, overlap, mirror):
    case[1].setPhase(PHASE)
gains = {
    label: run(case, EK0)[0] - EK0
    for label, case in (
        ("reversed gap", forward),
        ("mirrored table", mirror),
        ("reversed overlapping-field gap", overlap),
    )
}
for label, gain in gains.items():
    print(
        f"[{label}, entrance phase {PHASE} rad] energy change observed {gain * KEV:+.6f} keV, expected {gain_rk_mirror * KEV:+.6f} keV "
        f"(Runge-Kutta, mirrored field; forward field gives {gain_rk_forward * KEV:+.6f} keV)"
    )

# Round trip: back from the forward exit energy at the time-reversed phase pi - phi_exit must restore 5 MeV.
phase_back = math.remainder(math.pi - phase_exit, 2.0 * math.pi)
residual_rk = rk4(ek_out, phase_back, False) - EK0  # what the forward field gives on the way back
residuals = {}
for label, case in (
    ("reversed gap", forward),
    ("mirrored table", mirror),
    ("reversed overlapping-field gap", overlap),
):
    case[1].setPhase(phase_back)
    residuals[label] = run(case, ek_out)[0] - EK0
    print(
        f"[round trip, {label}] final minus initial energy observed {residuals[label] * KEV:+.6f} keV, expected 0 "
        f"(time reverse; Runge-Kutta with the forward field kept gives {residual_rk * KEV:+.6f} keV)"
    )

reproduced = (
    reversed_sample == sample
    and abs(gains["reversed gap"] - gain_rk_forward) * KEV < 0.05
    and abs(residuals["reversed gap"] - residual_rk) * KEV < 0.05
    and abs(residuals["reversed gap"]) * KEV > 1.0
)
controls_ok = all(
    abs(residuals[k]) * KEV < 1e-3 and abs(gains[k] - gain_rk_mirror) * KEV < 0.05
    for k in ("mirrored table", "reversed overlapping-field gap")
)
print("DEFECT REPRODUCED" if reproduced and controls_ok else "NOT REPRODUCED")
