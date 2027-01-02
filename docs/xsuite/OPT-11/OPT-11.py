"""OPT-11: Variable weights rescale physical maximum steps

Giving a matching variable in `Line.match()` a `weight` other than one rescales its effective
`max_step` in physical variable units by that weight. Because the solver steps in weighted
coordinates `x = k/w` for variable value `k` and weight `w`, applying `max_step` directly in solver
coordinates yields a physical bound of `w · max_step` instead of `max_step`. For a single
dimensionless variable starting at 3, targeting 20, and limited to `max_step` = 0.2, one accepted
iteration changes it by 2.000 with weight 10 and by 0.02000 with weight 0.1 instead of 0.2000. With
unit weight, the accepted change matches 0.2000.

The script takes one accepted `Line.match()` iteration on an empty line with a single variable, read
back as the target by a tracking-free action, for weights w = 0.1, 1 and 10. Solver coordinates x
relate to the variable k by k = w·x, so the bound in solver units is `max_step`/w; the script checks
that conversion and shows that the physical change is w × 0.2 instead. Unit weight is the control.
"""

from _matching import optimizer
from _prebuilt import identity, np

identity()
print("EXECUTION Python only; no tracking kernels invoked")
for weight in (0.1, 1.0, 10.0):
    line, opt = optimizer({"k": 3.0}, {"k": 20.0}, {"k": 0.2}, weights={"k": weight})
    opt.step(1)
    physical_change = line["k"] - 3.0
    print(
        "weight",
        weight,
        "physical_change",
        f"{physical_change:.17g}",
        "max_step",
        0.2,
        "solver_change",
        opt.solver._last_xstep,
    )
    np.testing.assert_allclose(physical_change, weight * 0.2, rtol=0, atol=1e-14)
    if weight > 1:
        assert physical_change > 0.2 + 1e-12
    # Independent unit conversion: k=w*x implies |dx| <= max_step/w.
    np.testing.assert_allclose(opt._err._x_to_knobs([0.2 / weight]), [0.2], rtol=1e-15, atol=0)
print("DEFECT REPRODUCED")
