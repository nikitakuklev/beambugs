"""OPT-19: tracking_matrix_cleanup=1 crashes at second order

Setting `global_settings tracking_matrix_cleanup=1`, which removes spurious path-coordinate terms
from tracking-derived element maps, causes a segmentation fault at matrix order 2 (the `run_setup`
default). The cleanup routine writes third-order coefficients after the third-order map storage has
been freed. Computing the second-order matrix of two CCBENDs exits with "Terminated by SIGSEGV"; the
same input at order 3, or with cleanup disabled, completes and writes R56 = 0.05613 m.

The script computes the second-order matrix of two CCBENDs, whose maps Elegant derives by tracking,
in serial Elegant with `global_settings tracking_matrix_cleanup=1` and `default_order=2`, and
reports whether the run ends with a segmentation fault. The controls are the same input with the
cleanup off and the same input at order 3; both finish and write the matrix.
"""

from _elegant import RunFailure, run, verdict

LATTICE = "E: DRIF,L=0.8\nB: CCBEND,L=1.1,ANGLE=0.16,K1=0.1,K2=2,N_SLICES=32\nBL: LINE=(B,E,B)\n"


def case(cleanup, order):
    """Return (finished, note) for one run."""
    commands = (
        f"&global_settings tracking_matrix_cleanup={cleanup} &end\n"
        f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central_mev=3000,"
        f" default_order={order} &end\n"
        f"&matrix_output SDDS_output=matrix.sdds, SDDS_output_order={order} &end\n"
    )
    try:
        result = run({"lattice.lte": LATTICE, "run.ele": commands}, outputs=("matrix.sdds",))
    except RunFailure as failure:
        crashed = "SIGSEGV" in failure.log
        return False, f"exit status {failure.status}{', Terminated by SIGSEGV' if crashed else ''}"
    r56 = float(result["matrix.sdds"][0, "R56"][-1])
    return True, f"finished, R56={r56:.10g} m"


defect = False
for cleanup, order, control in ((0, 2, True), (1, 3, True), (1, 2, False)):
    finished, note = case(cleanup, order)
    label = "control, " if control else ""
    print(
        f"{label}tracking_matrix_cleanup={cleanup} default_order={order}: observed={note} expected=finished"
    )
    if control and not finished:
        raise SystemExit("A control run failed: invalid comparison.")
    defect |= not finished
verdict(defect)
