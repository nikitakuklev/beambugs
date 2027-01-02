---
title: "API-28: MAD-X macro $ arguments substitute the variable's name instead of its truncated integer value"
hide:
  - toc
---

# API-28 — MAD-X macro `$` arguments substitute the variable's name instead of its truncated integer value

| | |
|---|---|
| Code | [ImpactX](../index.md) · Python API |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Source | [`MADXParser.py#L1964-L2002`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/MADXParser.py#L1964-L2002)<br>[`myrepl()`](https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/7998e738eca575c82a424138517c2a17115f3cdb/src/mad_str.c#L76-L79)<br>[Passing arguments](https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/7998e738eca575c82a424138517c2a17115f3cdb/doc/latexuguide/programflow.tex#L134-L137)<br>[`load_file` contract](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L1261-L1263) |

In a MAD-X macro call such as `EXEC, setk($n);`, `$n` substitutes the value of `n` at the call truncated to an integer, as MAD-X and its User Guide specify. The reader substitutes the name `n` instead, so the body receives the untruncated value and a deferred `:=` expression tracks later changes of `n`. With `n = 2.7`, `kq = 0.1*nn` gives quadrupole strength k = 0.27 instead of 0.2 m⁻²; a deferred `kq := 0.1*nn` in a `WHILE` loop over `$i` = 1, 2, 3 gives 0.4 instead of 0.3 m⁻²; and MAD-X's test-deck rounding macro leaves 0.523456 m unrounded instead of 0.523 m. Immediate expressions of integer variables are unaffected.

Run `python API-28.py`.

??? example "Reproducer: API-28.py"

    [Download API-28.py](API-28.py)

    ```python
    """API-28: MAD-X macro `$` arguments substitute the variable's name instead of its truncated integer value

    In a MAD-X macro call such as `EXEC, setk($n);`, `$n` substitutes the value of `n` at the call
    truncated to an integer, as MAD-X and its User Guide specify. The reader substitutes the name `n`
    instead, so the body receives the untruncated value and a deferred `:=` expression tracks later
    changes of `n`. With `n = 2.7`, `kq = 0.1*nn` gives quadrupole strength k = 0.27 instead of
    0.2 m⁻²; a deferred `kq := 0.1*nn` in a `WHILE` loop over `$i` = 1, 2, 3 gives 0.4 instead of
    0.3 m⁻²; and MAD-X's test-deck rounding macro leaves 0.523456 m unrounded instead of 0.523 m.
    Immediate expressions of integer variables are unaffected.

    The script writes small MAD-X files into a temporary directory and imports each with
    `lattice.load_file()`. Each macro call passes a `$` argument; each case has an equivalent file in
    which the text that MAD-X's substitution produces, with the truncated integer written out, needs
    no macro, and its import is the expected lattice. An immediate expression of an integer variable
    is the control.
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

    HEAD = "BEAM, PARTICLE=PROTON, ENERGY=2.0;\nD1: DRIFT, L=0.5;\n"
    QK = "QF: QUADRUPOLE, L=0.3, K1:=kq;\nCELL: LINE=(D1, QF, D1);\nUSE, SEQUENCE=CELL;\n"
    QL = "QF: QUADRUPOLE, L:=lq, K1=0.7;\nCELL: LINE=(D1, QF, D1);\nUSE, SEQUENCE=CELL;\n"
    # MAD-X executes "EXEC, m(a1, ..., an);" by replacing each formal's text in a copy of the body by
    # the argument's text and then parsing the result (src/mad_macro.c exec_macro L191-L196, L211).
    # An argument "$v" is first replaced by the text of the integer (int) get_variable("v"), the
    # value of v at the EXEC truncated toward zero (src/mad_str.c myrepl L76-L79); the User Guide,
    # programflow.tex L134-L137: "a "$" in front of an argument means that the truncated integer
    # value of this argument is used for replacement, rather than the argument string itself".
    # The equivalent file of each case writes out that expanded text.
    ROUND = (
        # MAD-X tests/test-match/test-match.madx L143-L149, with the digit count in a variable
        "__round(xv,xn): MACRO = { IF (xv-xn > 0.5) { xv=xn+1; } ELSE { xv=xn; }; };\n"
        "round(xv,digits): MACRO = {\n  xtmp=xv*digits;\n  EXEC, __round(xtmp,$xtmp);\n  xv=xtmp/digits;\n};\n"
    )
    CASES = (
        # label, macro text, equivalent text without a macro, lattice, expected (type, ds, k)
        (
            "control n = 3; setk(nn) body 'kq = 0.1*nn;', EXEC, setk($n); n = 5;",
            "n = 3;\nsetk(nn): MACRO = { kq = 0.1*nn; };\nEXEC, setk($n);\nn = 5;\n",
            "n = 3;\nkq = 0.1*3;\nn = 5;\n",
            QK,
            [("Drift", 0.5, None), ("Quad", 0.3, 0.1 * 3), ("Drift", 0.5, None)],
        ),
        (
            # int(2.7) = 2
            "n = 2.7; setk(nn) body 'kq = 0.1*nn;', EXEC, setk($n);",
            "n = 2.7;\nsetk(nn): MACRO = { kq = 0.1*nn; };\nEXEC, setk($n);\n",
            "n = 2.7;\nkq = 0.1*2;\n",
            QK,
            [("Drift", 0.5, None), ("Quad", 0.3, 0.1 * 2), ("Drift", 0.5, None)],
        ),
        (
            # the text 3 is inserted at the EXEC; the later n = 5 does not reach kq
            "n = 3; setk(nn) body 'kq := 0.1*nn;', EXEC, setk($n); n = 5;",
            "n = 3;\nsetk(nn): MACRO = { kq := 0.1*nn; };\nEXEC, setk($n);\nn = 5;\n",
            "n = 3;\nkq := 0.1*3;\nn = 5;\n",
            QK,
            [("Drift", 0.5, None), ("Quad", 0.3, 0.1 * 3), ("Drift", 0.5, None)],
        ),
        (
            # three EXECs with i = 1, 2, 3 insert the texts 1, 2, 3; the loop leaves i = 4
            "setk(nn) body 'kq := 0.1*nn;', WHILE (i <= 3) { EXEC, setk($i); i = i + 1; }",
            "setk(nn): MACRO = { kq := 0.1*nn; };\ni = 1;\nWHILE (i <= 3) { EXEC, setk($i); i = i + 1; };\n",
            "kq := 0.1*1;\nkq := 0.1*2;\nkq := 0.1*3;\ni = 4;\n",
            QK,
            [("Drift", 0.5, None), ("Quad", 0.3, 0.1 * 3), ("Drift", 0.5, None)],
        ),
        (
            # round(lq, dig) expands to xtmp=lq*dig; exec,__round(xtmp,$xtmp); lq=xtmp/dig; with
            # xtmp = 523.456 the inner call receives the text 523: 523.456 - 523 = 0.456 <= 0.5, so
            # xtmp = 523 and lq = 523/1000
            "MAD-X test-match rounding macro, lq = 0.523456; dig = 1000; EXEC, round(lq, dig);",
            ROUND + "lq = 0.523456;\ndig = 1000;\nEXEC, round(lq, dig);\n",
            (
                "lq = 0.523456;\ndig = 1000;\nxtmp = lq*dig;\n"
                "IF (xtmp-523 > 0.5) { xtmp=523+1; } ELSE { xtmp=523; };\nlq = xtmp/dig;\n"
            ),
            QL,
            [("Drift", 0.5, None), ("Quad", 523 / 1000, 0.7), ("Drift", 0.5, None)],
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
                write(os.path.join(tmp, f"case{i}.madx"), HEAD + macro + lattice)
                write(os.path.join(tmp, f"case{i}-expanded.madx"), HEAD + equivalent + lattice)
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

