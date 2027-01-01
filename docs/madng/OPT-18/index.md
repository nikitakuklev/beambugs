---
title: "OPT-18: match stores its accessors in the caller's variables list, so a reused list drives the previous lattice"
hide:
  - toc
---

# OPT-18 — `match` stores its accessors in the caller's `variables` list, so a reused list drives the previous lattice

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_match.mad#L270-L272`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_match.mad#L270-L272)<br>[`madl_match.mad#L316-L317`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_match.mad#L316-L317)<br>[`mad_cmd_match.rst#L304`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_match.rst#L304) |

`match` takes the quantities to vary from a list of names such as `{var='seq.qf.k1'}`,
which it resolves in the scope of the caller. It stores the functions that read and write each
quantity in this list, so a list used again for a second lattice still acts on the first one. With
the list that set the quadrupole strength k₁ of one cell to 0.3 m⁻², setting the same quadrupole of
a second cell to 0.4 m⁻² reports convergence (`FMIN`), but leaves the second cell at its initial 0.1
m⁻² and changes the first one to 0.4 m⁻². With a new list the second cell reaches 0.4 m⁻².

Run `python OPT-18.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-18.py"

    [Download OPT-18.py](OPT-18.py)

    ```python
    """OPT-18: `match` stores its accessors in the caller's `variables` list, so a reused list drives the previous lattice

    `match` takes the quantities to vary from a list of names such as `{var='seq.qf.k1'}`, which it
    resolves in the scope of the caller. It stores the functions that read and write each quantity in
    this list, so a list used again for a second lattice still acts on the first one. With the list that
    set the quadrupole strength k₁ of one cell to 0.3 m⁻², setting the same quadrupole of a second cell
    to 0.4 m⁻² reports convergence (`FMIN`), but leaves the second cell at its initial 0.1 m⁻² and
    changes the first one to 0.4 m⁻². With a new list the second cell reaches 0.4 m⁻².

    The script sets one quadrupole strength of a first FODO cell with `match`, then that of a second
    cell with the same `variables` list, and repeats the second match with a new list as control. It
    then fits the two tunes of identical cells, with a new list and with a list used before: the
    expected strengths are those of the first match, since the cells and their starting points are the
    same.
    """

    from __future__ import annotations

    import sys

    import _madng

    START, FIRST, SECOND = 0.1, 0.3, 0.4  # k1 [m⁻²]: initial, target of cell 1, target of cell 2

    SCRIPT = r"""
    local sequence, beam, twiss, match in MAD
    local quadrupole in MAD.element
    local printf in MAD.utility
    local function cell (k)
      return sequence { l=10, refer='entry', beam=beam { particle='proton', energy=10 },
        quadrupole 'qf' { at=0, l=1, k1=k }, quadrupole 'qd' { at=5, l=1, k1=-k } }
    end
    local function show (key, status, fmin, seq)
      printf("%s_converged = %d\n%s_penalty = %.17g\n", key, status == 'FMIN' and 1 or 0, key, fmin)
      printf("%s_kf = %.17g\n%s_kd = %.17g\n", key, seq.qf.k1, key, seq.qd.k1)
    end

    -- one strength set to a target value; 'seq' is the parameter of this function
    local function set (key, seq, vars, target)
      local status, fmin = match { variables=vars, maxcall=20, info=0,
        equalities={ nequ=1, exec=function (x, c, J) c[1] = x[1]-target ; if J then J:set(1,1,1) end end },
        objective={ method='LD_JACOBIAN', fmin=1e-12 } }
      show(key, status, fmin, seq)
    end
    local list = { { var='seq.qf.k1' } }
    local c1, c2, c3 = cell(.1), cell(.1), cell(.1)
    set('first' , c1, list, .3)
    set('reused', c2, list, .4)
    printf("first_after = %.17g\n", c1.qf.k1)
    set('fresh' , c3, { { var='seq.qf.k1' } }, .4)

    -- two strengths fitted to the tunes of the cell
    local function tunes (key, seq, vars)
      local status, fmin = match { command := twiss { sequence=seq, observe=1 }, variables=vars,
        equalities={ { expr=\t -> t.q1-.23 }, { expr=\t -> t.q2-.21 } },
        objective={ fmin=1e-12 }, maxcall=50, info=0 }
      show(key, status, fmin, seq)
    end
    local pair = \ -> { { var='seq.qf.k1' }, { var='seq.qd.k1' } }
    local used = pair()
    tunes('tunes1', cell(.28), used)
    tunes('tunes2', cell(.28), used)
    tunes('tunes3', cell(.28), pair())
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        kf, kd = o["tunes1_kf"], o["tunes1_kd"]
        print("Control cases:")
        controls: list[tuple[str, float, float, str]] = [
            ("cell 1, new list, k1", o["first_kf"], FIRST, "target"),
            ("cell 3, new list, k1", o["fresh_kf"], SECOND, "target"),
            ("cell 2, reused list, converged", o["reused_converged"], 1, "status FMIN"),
            ("tunes of a cell, new list, converged", o["tunes1_converged"], 1, "status FMIN"),
            ("same cell, another new list, kf", o["tunes3_kf"], kf, "first match"),
            ("same cell, another new list, kd", o["tunes3_kd"], kd, "first match"),
        ]
        if _madng.report(controls, rtol=1e-9, atol=1e-12):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print(f"List used before for another cell (initial k1 = {START}):")
        cases = [
            ("cell 2, reused list, k1", o["reused_kf"], SECOND, "target"),
            ("cell 1 after the match of cell 2, k1", o["first_after"], FIRST, "its own target"),
            ("same cell, reused list, converged", o["tunes2_converged"], 1, "status FMIN"),
            ("same cell, reused list, kf", o["tunes2_kf"], kf, "first match"),
            ("same cell, reused list, kd", o["tunes2_kd"], kd, "first match"),
        ]
        _madng.verdict(_madng.report(cases, rtol=1e-9, atol=1e-12))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">constraints on the variables, one reuse of the list</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">constraints on the variables, in a loop over three lattices; constraints on the tunes</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

