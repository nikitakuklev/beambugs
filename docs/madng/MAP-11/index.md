---
title: "MAP-11: mat:nsolve (MICADO) overwrites the residual vector when no further column improves the fit"
hide:
  - toc
---

# MAP-11 — `mat:nsolve` (MICADO) overwrites the residual vector when no further column improves the fit

| | |
|---|---|
| Code | [MAD-NG](../index.md) · GTPSA, maps and normal forms |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`mad_mat.c#L2625-L2775`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_mat.c#L2625-L2775)<br>[`mad_mat.c#L2727-L2731`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_mat.c#L2727-L2731)<br>[`mad_mat.c#L2746-L2753`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_mat.c#L2746-L2753)<br>[`mad_mat.c#L2693-L2697`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_mat.c#L2693-L2697)<br>[`mad_mat.c#L2764`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_mat.c#L2764)<br>[`madl_matrix.mad#L2666-L2673`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_matrix.mad#L2666-L2673)<br>[`mad_mod_linalg.rst#L870-L872`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_linalg.rst#L870-L872) |

`mat:nsolve`, the MICADO best-corrector solver for min‖Ax − b‖, returns a wrong
residual vector when it stops because no remaining column improves the fit. This exit overwrites the
residual b − Ax with the right-hand side b after the solver's Householder reflections, whose norm
still equals ‖b‖, as if the correction achieved nothing. For a matrix A with columns (3, 4) and
(6, 8) and b = (2, 11), the solution x = (2, 0) leaves b − Ax = (−4, 3) of norm 5, but `nsolve`
returns (−10, 5) of norm 11.18. A full-rank matrix whose remaining column is orthogonal to the
residual gives the same error. The solution and the number of correctors used are correct.

Run `python MAP-11.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: MAP-11.py"

    [Download MAP-11.py](MAP-11.py)

    ```python
    """MAP-11: `mat:nsolve` (MICADO) overwrites the residual vector when no further column improves the fit

    `mat:nsolve`, the MICADO best-corrector solver for min‖Ax − b‖, returns a wrong residual vector when
    it stops because no remaining column improves the fit. This exit overwrites the residual b − Ax with
    the right-hand side b after the solver's Householder reflections, whose norm still equals ‖b‖, as if
    the correction achieved nothing. For a matrix A with columns (3, 4) and (6, 8) and b = (2, 11), the
    solution x = (2, 0) leaves b − Ax = (−4, 3) of norm 5, but `nsolve` returns (−10, 5) of norm 11.18.
    A full-rank matrix whose remaining column is orthogonal to the residual gives the same error. The
    solution and the number of correctors used are correct.

    The script calls `A:nsolve(b, nc)` with at most nc = 1 and nc = 2 correctors for three systems: a
    dependent second column, a second column orthogonal to the remaining residual, and a right-hand side
    orthogonal to both columns, where no corrector is used. The expected residual is b − Ax for the
    returned solution. The calls limited to one corrector and the system without a usable column are the
    control cases.
    """

    import sys

    import _madng
    import numpy as np

    # Projecting b on the first column (3,4) gives 2*(3,4) = (6,8) in every system but the last, and the
    # second column cannot reduce what is left.
    SYSTEMS = {
        "dependent": ([[3, 6], [4, 8]], [2, 11]),
        "orthogonal": ([[3, 0], [4, 0], [0, 1], [0, 1]], [2, 11, 3, -3]),
        "unused": ([[3, 6], [4, 8]], [-4, 3]),
    }

    SCRIPT = r"""
    local matrix, vector in MAD
    local printf in MAD.utility
    local function solve (k, A, b)
      for nc=1,2 do
        local x, n, r = A:nsolve(b, nc)
        printf("%s%d_n = %d\n", k, nc, n)
        for i=1,#x do printf("%s%d_x%d = %.17g\n", k, nc, i, x[i]) end
        for i=1,#r do printf("%s%d_r%d = %.17g\n", k, nc, i, r[i]) end
      end
    end
    """


    def lua(values: list) -> str:
        return str(values).replace("[", "{").replace("]", "}")


    def main() -> None:
        print(_madng.mad_version())
        calls = "".join(
            f"solve('{k}', matrix{lua(a)}, vector{lua(b)})\n" for k, (a, b) in SYSTEMS.items()
        )
        o = _madng.parse_kv(_madng.run_mad(SCRIPT + calls)["stdout"])
        controls, cases = [], []
        for key, (a, b) in SYSTEMS.items():
            for nc in (1, 2):
                x = np.array([o[f"{key}{nc}_x{i}"] for i in (1, 2)])
                r = np.array([o[f"{key}{nc}_r{i + 1}"] for i in range(len(b))])
                exact = np.array(b) - np.array(a) @ x
                used = f"{o[f'{key}{nc}_n']:.0f} used"
                label = f"{key} column" if key != "unused" else "no usable column"
                x_ref = [0, 0] if key == "unused" else [2, 0]
                controls.append(
                    (
                        f"{label}, nc={nc}, error of x",
                        float(np.abs(x - x_ref).max()),
                        0,
                        "projection of b",
                    )
                )
                norm = float(np.linalg.norm(exact))
                case = [
                    (
                        f"{label}, nc={nc} ({used}), norm of residual",
                        float(np.linalg.norm(r)),
                        norm,
                        "‖b − Ax‖",
                    ),
                    (
                        f"{label}, nc={nc} ({used}), error of residual",
                        float(np.abs(r - exact).max()),
                        0,
                        "b − Ax",
                    ),
                ]
                (cases if nc == 2 and key != "unused" else controls).extend(case)
                print(
                    f"{label}, nc={nc}: x = {x.tolist()}, residual {r.tolist()}, b − Ax = {exact.tolist()}"
                )
        print("Control cases:")
        if _madng.report(controls, rtol=0, atol=1e-12):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Second corrector allowed but not usable:")
        defect = _madng.report(cases, rtol=0, atol=1e-12)
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

