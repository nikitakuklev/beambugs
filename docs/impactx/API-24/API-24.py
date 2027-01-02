"""API-24: `plot_survey()` raises `KeyError: 'k'` for a lattice containing `SoftQuadrupole`

Calling `plot_survey()` on a lattice containing a `SoftQuadrupole` or `ChrSoftQuadrupole` raises
`KeyError: 'k'` instead of drawing it, with or without a reference particle and for every palette.
The plot treats every element whose type name contains `Quad` as a quadrupole and reads its
strength from the `k` entry of `to_dict()`, but both soft-edge quadrupoles store their strength as
`gscale` and have no `k`. The function is documented to plot all elements of the lattice and draws
types without a special case at a default height; equivalent `Quad` and `ChrQuad` cells are drawn.
All other element classes, including `SoftSolenoid` and `RFCavity`, are drawn or skipped by design.

The script builds the same focusing-defocusing cell four times, from `Quad` and `ChrQuad` elements
with k = ±1 m⁻² and from `SoftQuadrupole` and `ChrSoftQuadrupole` elements with gscale = ±1 m⁻²
and a constant on-axis profile, and calls `plot_survey()` with each of the three palettes, without
a reference particle and with a 100 MeV proton, on Matplotlib's noninteractive backend. It prints
the strength keys of each element's `to_dict()` and, per call, whether the plot is drawn and the
heights of its rectangles. The `Quad` and `ChrQuad` cells and lattices with a `SoftSolenoid` or an
`RFCavity`, the other soft-edge elements, are the controls.
"""

import os

for name in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "NPROC",
    "PJRT_NPROC",
):
    os.environ[name] = "1"

import traceback

import impactx
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from impactx import RefPart, elements

PALETTES = ("cern-lhc", "fnal-booster", "fnal-iota")
# A one-term cosine series [2] is the constant on-axis profile 2/2 = 1, so gscale is the
# gradient over the whole length; the documentation gives gscale in the units of Quad.k.
FLAT_COS = [2.0]
FLAT_SIN = [0.0]


def cell(quad):
    return elements.KnownElementsList(
        [elements.Drift(ds=0.25), quad(+1.0), elements.Drift(ds=0.5), quad(-1.0), elements.Drift(ds=0.25)]
    )


def survey(lattice, ref, palette):
    """Draw the lattice; return the rectangle heights, or the exception and where it was raised."""
    fig = plt.figure()
    try:
        ax = lattice.plot_survey(ref=ref, palette=palette)
        fig.canvas.draw()
        return [round(p.get_height(), 3) + 0.0 for p in ax.patches], None
    except Exception as err:  # noqa: BLE001 -- the failure is the observation
        frame = traceback.extract_tb(err.__traceback__)[-1]
        return None, f"{type(err).__name__}: {err} at {os.path.basename(frame.filename)}:{frame.lineno}"
    finally:
        plt.close(fig)


print(
    f"impactx {impactx.__version__}, matplotlib {matplotlib.__version__}, "
    f"backend {matplotlib.get_backend()}"
)
proton = RefPart()
proton.set_species("proton").set_kin_energy_MeV(100.0)

hard = cell(lambda k: elements.Quad(ds=0.5, k=k))
chr_hard = cell(lambda k: elements.ChrQuad(ds=0.5, k=k))
soft = cell(
    lambda k: elements.SoftQuadrupole(
        ds=0.5, gscale=k, cos_coefficients=FLAT_COS, sin_coefficients=FLAT_SIN
    )
)
chr_soft = cell(
    lambda k: elements.ChrSoftQuadrupole(
        ds=0.5, gscale=k, cos_coefficients=FLAT_COS, sin_coefficients=FLAT_SIN
    )
)
for label, lattice in (
    ("Quad", hard),
    ("ChrQuad", chr_hard),
    ("SoftQuadrupole", soft),
    ("ChrSoftQuadrupole", chr_soft),
):
    print(f"{label}.to_dict() strength keys: {sorted(set(lattice[1].to_dict()) & {'k', 'gscale'})}")

# Expected for every call: a drawn plot with one rectangle per non-drift element. plot_survey()
# documents a plot of all elements of the list; it skips only Drift, ChrDrift, ExactDrift, Empty,
# Marker and Source and draws a type without a special case at the default height 0.5. Its
# quadrupole branch draws +-0.8 by the sign of the strength (times charge), as for the Quad and
# ChrQuad cells.
failures = 0
for ref_label, ref in (("ref=None", None), ("ref=proton", proton)):
    for palette in PALETTES:
        for ctrl_label, ctrl_cell in (("Quad", hard), ("ChrQuad", chr_hard)):
            heights, error = survey(ctrl_cell, ref, palette)
            if error:
                raise RuntimeError(f"control {ctrl_label} cell {ref_label} palette={palette}: {error}")
            print(f"control {ctrl_label} cell {ref_label} palette={palette}: drawn, heights {heights}")
        for soft_label, soft_cell in (("SoftQuadrupole", soft), ("ChrSoftQuadrupole", chr_soft)):
            observed, error = survey(soft_cell, ref, palette)
            failures += error is not None
            print(
                f"{soft_label} cell {ref_label} palette={palette}: observed="
                f"{error if error else f'drawn, heights {observed}'}; expected=drawn, 2 rectangles "
                f"(plot of all elements; the Quad and ChrQuad cells of the same strengths draw [0.8, -0.8])"
            )

for label, element in (
    (
        "SoftSolenoid",
        elements.SoftSolenoid(
            ds=0.5, bscale=1.0, cos_coefficients=FLAT_COS, sin_coefficients=FLAT_SIN
        ),
    ),
    (
        "RFCavity",
        elements.RFCavity(
            ds=0.5,
            escale=1.0,
            freq=1.3e9,
            phase=0.0,
            cos_coefficients=FLAT_COS,
            sin_coefficients=FLAT_SIN,
        ),
    ),
):
    lattice = elements.KnownElementsList([elements.Drift(ds=0.25), element, elements.Drift(ds=0.25)])
    heights, error = survey(lattice, proton, "cern-lhc")
    if error:
        raise RuntimeError(f"control {label}: {error}")
    print(f"control {label} ref=proton: drawn, heights {heights} (default height 0.5)")

print(
    f"SoftQuadrupole and ChrSoftQuadrupole calls that raise: {failures} of {4 * len(PALETTES)}; "
    "expected 0"
)
print("DEFECT REPRODUCED" if failures else "NOT REPRODUCED")
