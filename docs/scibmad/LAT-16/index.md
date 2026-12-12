---
title: "LAT-16: nonlinear-twiss.ipynb Python example has a syntax error"
hide:
  - toc
---

# LAT-16 — `nonlinear-twiss.ipynb` Python example has a syntax error

| | |
|---|---|
| Code | [SciBmad](../index.md) · Lattice and API |
| Priority | P4 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-22 on SciBmad release [v0.6.0](https://github.com/bmad-sim/SciBmad.jl/tree/v0.6.0) (`62399f9`) |
| Status | **Fixed upstream**: not reproduced on 2026-12-05 with SciBmad release [v0.9.1](https://github.com/bmad-sim/SciBmad.jl/tree/v0.9.1) (`b93a922`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/SciBmad.jl/pull/172]], fix |
| Source | [`SciBmad.jl/examples/python/nonlinear-twiss.ipynb:333`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/examples/python/nonlinear-twiss.ipynb#L333) |

The Python example notebook `nonlinear-twiss.ipynb` contains `nparray(tw2.dbeta1 / tw2.beta1` without a closing parenthesis, in notebook cell 15 counting all cells from zero (code cell 8 counting only code cells). Parsing the notebook's code cells reports `SyntaxError: '(' was never closed`, and an independent count finds one opening and no closing parenthesis on the offending line. It is the only syntax error found by that parser check.

Run `julia LAT-16.jl`.

??? example "Reproducer: LAT-16.jl"

    [Download LAT-16.jl](LAT-16.jl)

    ```julia
    # LAT-16: `nonlinear-twiss.ipynb` Python example has a syntax error
    #
    # The Python example notebook `nonlinear-twiss.ipynb` contains `nparray(tw2.dbeta1 / tw2.beta1`
    # without a closing parenthesis, in notebook cell 15 counting all cells from zero (code cell 8
    # counting only code cells). Parsing the notebook's code cells reports `SyntaxError: '(' was never
    # closed`, and an independent count finds one opening and no closing parenthesis on the offending
    # line. It is the only syntax error found by that parser check.
    #
    # Setup: `SCIBMAD_SOURCE` set to a clone of bmad-sim/SciBmad.jl at the commit of the build under
    # test, and `python3` on `PATH`; the script reads an example notebook from the clone and parses its
    # cells with CPython.
    #
    # The script parses every code cell of the notebook with CPython's `ast` module, after dropping
    # IPython magic and shell lines, and counts the parentheses on the offending raw notebook line;
    # every code cell of a shipped example should parse.
    haskey(ENV, "SCIBMAD_SOURCE") || error("set SCIBMAD_SOURCE to a SciBmad.jl clone at the commit of the build under test")
    nb = joinpath(ENV["SCIBMAD_SOURCE"], "examples", "python", "nonlinear-twiss.ipynb")
    isfile(nb) || error("notebook not found at $nb")
    py = raw"""
    import ast, json, sys
    nb = json.load(open(sys.argv[1]))
    bad = 0
    for i, c in enumerate(nb["cells"]):
        if c["cell_type"] != "code":
            continue
        src = "".join(c["source"])
        src = "\n".join(l for l in src.splitlines() if not l.lstrip().startswith(("%", "!")))
        try:
            ast.parse(src)
        except SyntaxError as e:
            bad += 1
            print(f"code cell index {i}: SyntaxError: {e.msg}; line: {src.splitlines()[e.lineno-1].strip()}")
    print(f"cells with syntax errors: {bad}")
    """
    out = read(`python3 -I -c $py $nb`, String)
    print(out)
    # The offending source line (file line 333 at SciBmad 0.6.0); outputs that echo it carry ANSI escapes.
    lines = readlines(nb)
    k = findfirst(l -> occursin("tw2.dbeta1 / tw2.beta1", l) && !occursin("\\u001b", l), lines)
    if isnothing(k)
        println("notebook: no source line contains `tw2.dbeta1 / tw2.beta1`")
    else
        line = lines[k]
        println("notebook file line $k: ", strip(line), "  '(' count = ", count(==('('), line), ", ')' count = ", count(==(')'), line))
    end
    println("expected: every code cell of a shipped example parses")
    println(occursin("cells with syntax errors: 0", out) ? "NOT REPRODUCED" : "DEFECT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |

