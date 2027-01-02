---
title: "API-29: MAD-X import rejects a numeric macro argument in EXEC"
hide:
  - toc
---

# API-29 — MAD-X import rejects a numeric macro argument in `EXEC`

| | |
|---|---|
| Code | [ImpactX](../index.md) · Python API |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Source | [`MADXParser.py#L1977-L1985`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/MADXParser.py#L1977-L1985)<br>[`exec_macro()`](https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/7998e738eca575c82a424138517c2a17115f3cdb/src/mad_macro.c#L164-L213)<br>[MACRO example](https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/7998e738eca575c82a424138517c2a17115f3cdb/doc/latexuguide/programflow.tex#L139-L146)<br>[real-life example](https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/7998e738eca575c82a424138517c2a17115f3cdb/doc/latexuguide/foot.tex#L163)<br>[`load_file` contract](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L1261-L1263) |

Importing a MAD-X file that calls a macro with a number as argument, such as `EXEC, setk(2);`, raises `MADXInputError: Expected IDENTIFIER, got NUMBER (2.0)`, so `lattice.load_file()` refuses the whole file. MAD-X inserts the argument's text `2` for the formal in the macro body, its User Guide passes digits this way (`EXEC, mkho(1);`, `EXEC, tricky(quadrupole, $n, 1);`), and it reads such files without a warning. A body `kq = 0.1*vv` then gives the quadrupole strength k = 0.2 m⁻², as the same call with the variable `v2 = 2` as argument does, which imports correctly. Passing a variable name instead of the number avoids the error.

Run `python API-29.py`.

??? example "Reproducer: API-29.py"

    [Download API-29.py](API-29.py)

    ```python
    """API-29: MAD-X import rejects a numeric macro argument in `EXEC`

    Importing a MAD-X file that calls a macro with a number as argument, such as `EXEC, setk(2);`,
    raises `MADXInputError: Expected IDENTIFIER, got NUMBER (2.0)`, so `lattice.load_file()` refuses
    the whole file. MAD-X inserts the argument's text `2` for the formal in the macro body, its User
    Guide passes digits this way (`EXEC, mkho(1);`, `EXEC, tricky(quadrupole, $n, 1);`), and it reads
    such files without a warning. A body `kq = 0.1*vv` then gives the quadrupole strength
    k = 0.2 m⁻², as the same call with the variable `v2 = 2` as argument does, which imports
    correctly. Passing a variable name instead of the number avoids the error.

    The script writes small MAD-X files into a temporary directory and imports each with
    `lattice.load_file()`. Each macro call passes an integer or decimal number, once into an
    expression and once as a repetition count in a `LINE`; each case has an equivalent file in which
    the text that MAD-X's substitution produces needs no macro, and its import is the expected
    lattice. The same macro called with a variable holding the number is the control.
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

    import tempfile
    import warnings

    import impactx
    from impactx import ImpactX
    from impactx.MADXParser import MADXInputError

    HEAD = "BEAM, PARTICLE=PROTON, ENERGY=2.0;\nD1: DRIFT, L=0.5;\nQ1: QUADRUPOLE, L=0.3, K1=0.7;\n"
    QK = "QF: QUADRUPOLE, L=0.3, K1:=kq;\nCELL: LINE=(D1, QF, D1);\n"
    USE = "USE, SEQUENCE=CELL;\n"
    SETK = "setk(vv): MACRO = { kq = 0.1*vv; };\n"
    # MAD-X executes "EXEC, m(a1, ..., an);" by replacing each formal's text in a copy of the body by
    # the argument's text and then parsing the result (src/mad_macro.c exec_macro L191-L196, L211);
    # nothing there restricts an argument to a name. The User Guide passes digits as arguments:
    # "EXEC, tricky(quadrupole, $n, 1);" (programflow.tex L143) and "exec, mkho(1);" (foot.tex L163).
    # Its remark that macros "cannot be called with number arguments" (programflow.tex L160-L170)
    # concerns "$" before a number, "EXEC, thismacro($99, $129); ! fails...": "$" needs a variable.
    # The equivalent file of each case writes out the expanded text.
    CASES = (
        # label, macro text, equivalent text without a macro, lattice, expected (type, ds, k)
        (
            "control v2 = 2; setk(vv) body 'kq = 0.1*vv;', EXEC, setk(v2);",
            SETK + "v2 = 2;\nEXEC, setk(v2);\n",
            "v2 = 2;\nkq = 0.1*v2;\n",
            QK,
            [("Drift", 0.5, None), ("Quad", 0.3, 0.1 * 2), ("Drift", 0.5, None)],
        ),
        (
            "setk(vv) body 'kq = 0.1*vv;', EXEC, setk(2);",
            SETK + "EXEC, setk(2);\n",
            "kq = 0.1*2;\n",
            QK,
            [("Drift", 0.5, None), ("Quad", 0.3, 0.1 * 2), ("Drift", 0.5, None)],
        ),
        (
            "setk(vv) body 'kq = 0.1*vv;', EXEC, setk(0.6);",
            SETK + "EXEC, setk(0.6);\n",
            "kq = 0.1*0.6;\n",
            QK,
            [("Drift", 0.5, None), ("Quad", 0.3, 0.1 * 0.6), ("Drift", 0.5, None)],
        ),
        (
            "rep(nn) body 'CELL: LINE=(nn*Q1, D1);', EXEC, rep(2);",
            "rep(nn): MACRO = { CELL: LINE=(nn*Q1, D1); };\nEXEC, rep(2);\n",
            "CELL: LINE=(2*Q1, D1);\n",
            "",
            [("Quad", 0.3, 0.7), ("Quad", 0.3, 0.7), ("Drift", 0.5, None)],
        ),
    )


    def load(sim, path):
        """Import a MAD-X file; return its (type, ds, k) list or the parser error."""
        sim.lattice.clear()
        with warnings.catch_warnings():
            # the importer's general preview notice, printed for every file
            warnings.filterwarnings("ignore", message="Our MAD-X and PALS parsers", category=RuntimeWarning)
            try:
                sim.lattice.load_file(path)
            except MADXInputError as err:
                err_file = os.path.basename(str(getattr(err, "file", None)))
                err_line = getattr(err, "line_number", None)
                err_msg = getattr(err, "message", str(err))
                return None, f"MADXInputError {err_file}:{err_line}: {err_msg}"
        return [(el.to_dict()["type"], el.ds, el.to_dict().get("k")) for el in sim.lattice], None


    def write(path, text):
        with open(path, "w") as f:
            f.write(text)


    def show(elements):
        return "[" + ", ".join(f"{t} ds={ds:.6g}" + ("" if k is None else f" k={k:.6g}") for t, ds, k in elements) + "]"


    print(f"impactx {impactx.__version__}")
    sim = ImpactX()
    reproduced = False
    try:
        with tempfile.TemporaryDirectory() as tmp:
            for i, (label, macro, equivalent, lattice, values) in enumerate(CASES):
                write(os.path.join(tmp, f"case{i}.madx"), HEAD + macro + lattice + USE)
                write(os.path.join(tmp, f"case{i}-expanded.madx"), HEAD + equivalent + lattice + USE)
                elements, error = load(sim, os.path.join(tmp, f"case{i}.madx"))
                expected, expected_error = load(sim, os.path.join(tmp, f"case{i}-expanded.madx"))
                # the expanded file needs no macro; its import must carry the values it assigns
                assert expected == values, (label, expected, expected_error)
                if i == 0:
                    assert elements == expected, (label, elements, error)
                    print(f"{label}: imported {show(elements)}; the expanded file imports the same")
                    continue
                observed = error if error else f"imported {show(elements)}"
                print(
                    f"{label}: observed={observed}; expected=imported {show(expected)} "
                    f"(expanded file '{' '.join(equivalent.split())}' without a macro)"
                )
                reproduced |= elements != expected
    finally:
        sim.finalize()

    print("DEFECT REPRODUCED" if reproduced else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-fable-5-2`</span> | high | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |

