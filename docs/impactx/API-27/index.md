---
title: "API-27: MAD-X macro arguments inside longer names are not substituted"
hide:
  - toc
---

# API-27 — MAD-X macro arguments inside longer names are not substituted

| | |
|---|---|
| Code | [ImpactX](../index.md) · Python API |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Source | [`MADXParser.py#L1964-L2022`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/MADXParser.py#L1964-L2022)<br>[`#L1945-L1962`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/MADXParser.py#L1945-L1962)<br>[`_read_identifier()`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/MADXParser.py#L274-L295)<br>[`get_variable()`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/MADXParser.py#L1112-L1118)<br>[`exec_macro()`](https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/7998e738eca575c82a424138517c2a17115f3cdb/src/mad_macro.c#L164-L213)<br>[`myrepl()`](https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/7998e738eca575c82a424138517c2a17115f3cdb/src/mad_str.c#L69-L90)<br>[MACRO section](https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/7998e738eca575c82a424138517c2a17115f3cdb/doc/latexuguide/programflow.tex#L119-L146)<br>[`load_file` contract](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L1261-L1263) |

Importing a MAD-X file whose macro builds a name from a formal argument, such as `setk(nn, vv): MACRO = { kq.nn = vv; };` with `EXEC, setk(f, ka);`, leaves the formal inside the name unreplaced because the reader substitutes only whole-token matches. MAD-X replaces the formal's text anywhere in the body, as its User Guide states, so the call sets `kq.f`. A quadrupole with `K1 := kq.f` and `ka = 0.4` silently imports with k = 0 instead of 0.4 m⁻² (the undefined `kq.f` evaluates to zero), while an element name built this way for a `LINE` raises `Unknown line or element`. Whole-token formals are replaced correctly.

Run `python API-27.py`.

??? example "Reproducer: API-27.py"

    [Download API-27.py](API-27.py)

    ```python
    """API-27: MAD-X macro arguments inside longer names are not substituted

    Importing a MAD-X file whose macro builds a name from a formal argument, such as `setk(nn, vv):
    MACRO = { kq.nn = vv; };` with `EXEC, setk(f, ka);`, leaves the formal inside the name unreplaced
    because the reader substitutes only whole-token matches. MAD-X replaces the formal's text anywhere
    in the body, as its User Guide states, so the call sets `kq.f`. A quadrupole with `K1 := kq.f` and
    `ka = 0.4` silently imports with k = 0 instead of 0.4 m⁻² (the undefined `kq.f` evaluates to zero),
    while an element name built this way for a `LINE` raises `Unknown line or element`. Whole-token
    formals are replaced correctly.

    The script writes small MAD-X files into a temporary directory and imports each with
    `lattice.load_file()`. Each macro builds a variable or element name from a formal argument, as
    the MAD-X User Guide's examples do; each such case has an equivalent file in which the text that
    MAD-X's substitution produces is written out, so it needs no substitution, and its import is the
    expected lattice. A macro whose formal is a whole token of its body is the control.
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

    HEAD = "BEAM, PARTICLE=PROTON, ENERGY=2.0;\nD1: DRIFT, L=0.5;\nka = 0.4;\nkb = -0.4;\n"
    QF = "QF: QUADRUPOLE, L=0.3, K1:=kq;\nCELL: LINE=(D1, QF, D1);\n"
    FD = "QF: QUADRUPOLE, L=0.3, K1:=kq.f;\nQD: QUADRUPOLE, L=0.3, K1:=kq.d;\nCELL: LINE=(D1, QF, D1, QD, D1);\n"
    USE = "USE, SEQUENCE=CELL;\n"
    # MAD-X executes "EXEC, m(a1, ..., an);" by copying the body text of m, replacing every
    # occurrence of each formal's text by the actual argument's text (src/mad_macro.c exec_macro
    # L191-L196 calling myrepl, src/mad_str.c L83-L89, a strstr loop), and only then parsing the
    # result (pro_input, src/mad_macro.c L211). The User Guide (programflow.tex L119-L121) states the
    # rule, "replace strings anywhere inside the statements", and its example tricky(xx,yy,zz) builds
    # the names mzz.yy and k.yy (L139). A "$" argument is replaced by the truncated integer value of
    # the variable (src/mad_str.c L76-L79), so "EXEC, setk($i);" with i = 1 inserts the text 1.
    # The equivalent file of each case writes out that expanded text.
    CASES = (
        # label, macro text, equivalent text without substitution, lattice, expected (type, ds, k)
        (
            "control setk(vv) body 'kq = vv;', EXEC, setk(ka);",
            "setk(vv): MACRO = { kq = vv; };\nEXEC, setk(ka);\n",
            "kq = ka;\n",
            QF,
            [("Drift", 0.5, None), ("Quad", 0.3, 0.4), ("Drift", 0.5, None)],
        ),
        (
            "setk(nn, vv) body 'kq.nn = vv;', EXEC, setk(f, ka); EXEC, setk(d, kb);",
            "setk(nn, vv): MACRO = { kq.nn = vv; };\nEXEC, setk(f, ka);\nEXEC, setk(d, kb);\n",
            "kq.f = ka;\nkq.d = kb;\n",
            FD,
            [("Drift", 0.5, None), ("Quad", 0.3, 0.4), ("Drift", 0.5, None), ("Quad", 0.3, -0.4), ("Drift", 0.5, None)],
        ),
        (
            "setk(nn, vv) body 'kqnnx = vv;', EXEC, setk(f, ka);",
            "setk(nn, vv): MACRO = { kqnnx = vv; };\nEXEC, setk(f, ka);\n",
            "kqfx = ka;\n",
            "QF: QUADRUPOLE, L=0.3, K1:=kqfx;\nCELL: LINE=(D1, QF, D1);\n",
            [("Drift", 0.5, None), ("Quad", 0.3, 0.4), ("Drift", 0.5, None)],
        ),
        (
            "setk(nn) body 'kq.nn = 0.1*nn;', WHILE (i <= 2) { EXEC, setk($i); i = i + 1; }",
            "setk(nn): MACRO = { kq.nn = 0.1*nn; };\ni = 1;\nWHILE (i <= 2) { EXEC, setk($i); i = i + 1; };\n",
            "kq.1 = 0.1*1;\nkq.2 = 0.1*2;\ni = 3;\n",
            "Q1: QUADRUPOLE, L=0.3, K1:=kq.1;\nQ2: QUADRUPOLE, L=0.3, K1:=kq.2;\nCELL: LINE=(D1, Q1, D1, Q2, D1);\n",
            [("Drift", 0.5, None), ("Quad", 0.3, 0.1), ("Drift", 0.5, None), ("Quad", 0.3, 0.2), ("Drift", 0.5, None)],
        ),
        (
            "mkq(nn, kk) body 'q.nn: QUADRUPOLE, L=0.3, K1=kk;', EXEC, mkq(f, ka); EXEC, mkq(d, kb); then LINE=(D1, q.f, D1, q.d, D1)",
            "mkq(nn, kk): MACRO = { q.nn: QUADRUPOLE, L=0.3, K1=kk; };\nEXEC, mkq(f, ka);\nEXEC, mkq(d, kb);\n",
            "q.f: QUADRUPOLE, L=0.3, K1=ka;\nq.d: QUADRUPOLE, L=0.3, K1=kb;\n",
            "CELL: LINE=(D1, q.f, D1, q.d, D1);\n",
            [("Drift", 0.5, None), ("Quad", 0.3, 0.4), ("Drift", 0.5, None), ("Quad", 0.3, -0.4), ("Drift", 0.5, None)],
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
                # the expanded file needs no macro; its import must carry the strengths it assigns
                assert expected == values, (label, expected, expected_error)
                if i == 0:
                    assert elements == expected, (label, elements, error)
                    print(f"{label}: imported {elements}; the expanded file 'kq = ka;' imports the same")
                    continue
                observed = error if error else f"imported {elements}"
                print(
                    f"{label}: observed={observed}; expected=imported {expected} "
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

