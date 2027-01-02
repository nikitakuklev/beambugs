---
title: "API-25: MAD-X import rejects a macro defined without a parameter list"
hide:
  - toc
---

# API-25 — MAD-X import rejects a macro defined without a parameter list

| | |
|---|---|
| Code | [ImpactX](../index.md) · Python API |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Source | [`MADXParser.py#L1416-L1434`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/MADXParser.py#L1416-L1434)<br>[`_parse_labeled_definition()`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/MADXParser.py#L2039-L2061)<br>[`_parse_element_definition()`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/MADXParser.py#L2063-L2126)<br>[`_parse_macro_definition()`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/MADXParser.py#L1923-L1926)<br>[`_parse_exec_command()`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/MADXParser.py#L1977)<br>[skipped](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/MADXParser.py#L1504-L1553)<br>[`load_file` contract](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L1261-L1263)<br>[MACRO section](https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/7998e738eca575c82a424138517c2a17115f3cdb/doc/latexuguide/programflow.tex#L102-L117) |

Importing a MAD-X file that defines a macro without a parameter list, `name: MACRO = { … };`, raises `MADXInputError: Expected SEMICOLON, got EQUALS ('=')` at the definition, whether or not the macro is executed, so `lattice.load_file()` refuses the whole file. The MAD-X User Guide gives this as the first of its two macro forms, executed with `EXEC, name;`, and MAD-X reads such files without a warning. The same macro with an empty parameter list, `name(): MACRO = { … };`, imports and gives the MAD-X result: a body that changes a quadrupole's `K1` from 0.7 to 1.1 m⁻² yields the `Quad` strength k = 1.1 m⁻² after `EXEC`. Adding the empty parentheses avoids the error.

Run `python API-25.py`.

??? example "Reproducer: API-25.py"

    [Download API-25.py](API-25.py)

    ```python
    """API-25: MAD-X import rejects a macro defined without a parameter list

    Importing a MAD-X file that defines a macro without a parameter list, `name: MACRO = { … };`,
    raises `MADXInputError: Expected SEMICOLON, got EQUALS ('=')` at the definition, whether or not the
    macro is executed, so `lattice.load_file()` refuses the whole file. The MAD-X User Guide gives this as
    the first of its two macro forms, executed with `EXEC, name;`, and MAD-X reads such files without a
    warning. The same macro with an empty parameter list, `name(): MACRO = { … };`, imports and gives the
    MAD-X result: a body that changes a quadrupole's `K1` from 0.7 to 1.1 m⁻² yields the `Quad` strength
    k = 1.1 m⁻² after `EXEC`. Adding the empty parentheses avoids the error.

    The script writes small MAD-X files into a temporary directory and imports each with
    `lattice.load_file()`. The lattice is drift, quadrupole, drift with the quadrupole's `K1 := kq`,
    `kq = 0.7`, and a macro whose body sets `kq = 1.1`, so the imported `Quad` strength tells whether
    the macro was defined and executed. The parameterless definition is imported alone and followed by
    `EXEC, setk;`; the same macro with an empty parameter list `setk()` and with one parameter are the
    controls that fix the expected strengths.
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

    HEAD = "BEAM, PARTICLE=PROTON, ENERGY=2.0;\nD1: DRIFT, L=0.5;\nkq = 0.7;\n"
    TAIL = "QF: QUADRUPOLE, L=0.3, K1:=kq;\nCELL: LINE=(D1, QF, D1);\nUSE, SEQUENCE=CELL;\n"
    # The MAD-X User Guide (section MACRO) gives two definition forms,
    #   label: MACRO = { statements; };   and   label(arg1, ..., argn): MACRO = { statements; };
    # and "EXEC, label;" runs the statements of the first form once. A definition alone runs
    # nothing, so K1 keeps kq = 0.7; after EXEC the body has set kq = 1.1. With no arguments,
    # "setk: MACRO" and "setk(): MACRO" define the same macro, so each case has an equivalent control.
    CASES = (
        # label, macro lines, K1 by the MAD-X semantics, equivalent control or None for a control
        ("setk() definition only", "setk(): MACRO = { kq = 1.1; };\n", 0.7, None),
        ("setk() definition, EXEC, setk;", "setk(): MACRO = { kq = 1.1; };\nEXEC, setk;\n", 1.1, None),
        ("setk(v) definition, EXEC, setk(kv);", "setk(v): MACRO = { kq = v; };\nkv = 1.1;\nEXEC, setk(kv);\n", 1.1, None),
        ("setk definition only", "setk: MACRO = { kq = 1.1; };\n", 0.7, "setk() definition only"),
        ("setk definition, EXEC, setk;", "setk: MACRO = { kq = 1.1; };\nEXEC, setk;\n", 1.1, "setk() definition, EXEC, setk;"),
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


    print(f"impactx {impactx.__version__}")
    sim = ImpactX()
    results = {}
    reproduced = False
    try:
        with tempfile.TemporaryDirectory() as tmp:
            for i, (label, macro, k1, control) in enumerate(CASES):
                path = os.path.join(tmp, f"case{i}.madx")
                with open(path, "w") as f:
                    f.write(HEAD + macro + TAIL)
                elements, error = load(sim, path)
                results[label] = elements
                expected = [("Drift", 0.5, None), ("Quad", 0.3, k1), ("Drift", 0.5, None)]
                if control is None:
                    # controls must import with the MAD-X strengths, or the comparison is void
                    assert elements == expected, (label, elements, error)
                    print(f"control {label}: imported {elements}; MAD-X semantics give K1 = {k1}")
                    continue
                # expected: the import of the equivalent empty-parameter-list definition
                assert results[control] == expected
                observed = error if error else f"imported {elements}"
                print(
                    f"{label}: observed={observed}; expected=imported {results[control]} "
                    f"as '{control}', MAD-X User Guide first MACRO form"
                )
                reproduced |= elements != results[control]
    finally:
        sim.finalize()

    print("DEFECT REPRODUCED" if reproduced else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | high | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |

