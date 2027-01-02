"""TRK-53: RFCA and RFCW lose transverse drift through weak-gain logarithmic cancellation

RFCA's default matrix tracker can corrupt transverse drift near zero net acceleration, including at ordinary RF voltage. In a 0.4 m, 1 MV, 500 MHz cavity at 180°, a 3 GeV/c electron with 10 µrad initial slope moves 3.996 µm instead of 4.000 µm, a 4.480 nm error. Independent momentum-profile quadrature identifies cancellation in the logarithmic transport coefficient, and kick tracking preserves the near-drift result. RFCW shares the failure; exactly zero voltage bypasses it.

Track fixed rays through ordinary-voltage zero crossings and compare with 70-digit momentum-profile quadrature. Check a zero-voltage drift, aligned 16-kick tracking and finite-gain controls with cavity-center T_REFERENCE.
"""

import math

from _precision import (
    LENGTH,
    P0,
    C,
    mp,
    native,
    position_line,
    require_close,
    rf_transport,
    verdict,
)


def cavity(kind, p0, voltage, phase, frequency, kicks, model="none"):
    beta = p0 / math.sqrt(1 + p0 * p0)
    # T_REFERENCE is the reference particle's arrival time at the cavity center for both methods.
    reference = LENGTH / (2 * C * beta)
    extra = f",CELL_LENGTH={LENGTH},LSC=0" if kind == "RFCW" else ""
    return (
        f"{kind},L={LENGTH},VOLT={voltage:.17g},FREQ={frequency:.17g},PHASE={phase},"
        f"T_REFERENCE={reference:.17g},END1_FOCUS=0,END2_FOCUS=0,CHANGE_P0=0,"
        f'N_KICKS={kicks},BODY_FOCUS_MODEL="{model}",STANDING_WAVE={int(model == "srs")}' + extra
    )


def main():
    defect = False
    for kind, voltage, phase, slope, kicks in (
        ("RFCA", 0.0, 180, 1e-5, 0),
        ("RFCA", 1e6, 180, 1e-5, 0),
        ("RFCW", 1e6, 180, 1e-5, 0),
        ("RFCA", 1e6, 0, 3e-5, 0),
        ("RFCA", 1e6, 180, 1e-5, 16),
        ("RFCA", 1e6, 90, 1e-5, 0),
    ):
        out, _ = native(
            cavity(kind, P0, voltage, phase, 5e8, kicks),
            [{"xp": 0.0}, {"xp": slope}, {"xp": -slope}],
        )
        expected = mp.mpf(slope) * rf_transport(P0, voltage, phase, 5e8, slope)
        error = position_line(
            f"{kind}/V={voltage:.0e}/phase={phase}/kicks={kicks}",
            out["x"][1],
            expected,
            "70-digit momentum-profile integral",
        )
        if voltage == 0 or kicks or phase == 90:
            require_close(out["x"][1], expected, 5e-14)
        else:
            defect |= error > 1e-12
        require_close(out["x"][2], -mp.mpf(float(out["x"][1])), 2e-17)

    verdict(defect)


if __name__ == "__main__":
    main()
