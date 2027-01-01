---
title: "IO-09: pymadng failed assignment leaves the pipe mid-transfer, returning stale values or ending the session"
hide:
  - toc
---

# IO-09 — pymadng failed assignment leaves the pipe mid-transfer, returning stale values or ending the session

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on pymadng release [v1.0.1](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/tree/v1.0.1) (`93b2cd9`) |
| Source | [`madp_object.py#L361-L383`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_object.py#L361-L383)<br>[`madp_pymad.py#L281-L296`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_pymad.py#L281-L296)<br>[`madp_pymad.py#L191-L205`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_pymad.py#L191-L205)<br>[`madp_pymad.py#L977-L1016`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_pymad.py#L977-L1016)<br>[`madp_object.py#L401-L413`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_object.py#L401-L413)<br>[`madp_pymad.py#L679-L691`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_pymad.py#L679-L691)<br>[`madl_pymad.mad#L181-L186`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_pymad.mad#L181-L186)<br>[`madl_matrix.mad#L98-L104`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_matrix.mad#L98-L104)<br>[`madl_pymad.mad#L355-L364`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_pymad.mad#L355-L364)<br>[`madl_pymad.mad#L395-L398`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_pymad.mad#L395-L398)<br>[`madp_pymad.py#L838-L840`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_pymad.py#L838-L840)<br>[`madp_pymad.py#L869-L877`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_pymad.py#L869-L877)<br>[`mad_gen_python.rst#L42-L52`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_python.rst#L42-L52)<br>[`communication.md#L61-L92`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/docs/source/communication.md#L61-L92) |

A failed assignment `mad["x"] = value` in pymadng leaves MAD-NG mid-transfer, so later commands
either return stale results silently or end the subprocess. `send_vars` transmits `x = py:recv()`
before validating `value`, and `send` writes the 4-byte wire tag before checking array rank. After
`mad.eval("48")` and a caught `TypeError` on a NumPy `int64` array, `mad.eval("6*7")` silently
returns `48` because MAD-NG stores `"_last[1] = 6*7"` in `x` and sends back the previous `_last[1]`
slot. After a caught `AssertionError` on a 1-D `float64` array, the dangling `mat_` tag makes MAD-NG
read the next command as matrix dimensions and exit with status 1; valid 2-D `float64` and `int32`
assignments keep the session synchronized.

Run `python IO-09.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-09.py"

    [Download IO-09.py](IO-09.py)

    ```python
    """IO-09: pymadng failed assignment leaves the pipe mid-transfer, returning stale values or ending the session

    A failed assignment `mad["x"] = value` in pymadng leaves MAD-NG mid-transfer, so later commands
    either return stale results silently or end the subprocess. `send_vars` transmits `x = py:recv()`
    before validating `value`, and `send` writes the 4-byte wire tag before checking array rank. After
    `mad.eval("48")` and a caught `TypeError` on a NumPy `int64` array, `mad.eval("6*7")` silently
    returns `48` because MAD-NG stores `"_last[1] = 6*7"` in `x` and sends back the previous `_last[1]`
    slot. After a caught `AssertionError` on a 1-D `float64` array, the dangling `mat_` tag makes MAD-NG
    read the next command as matrix dimensions and exit with status 1; valid 2-D `float64` and `int32`
    assignments keep the session synchronized.

    Setup: Install pymadng in the active Python environment; the script connects it to the MAD-NG
    executable named by MADNG_BIN.

    Each case runs in a fresh MAD-NG subprocess. After catching the Python serialization exception from
    `mad["x"] = value`, the script issues ordinary commands (`mad.eval("6*7")`, `mad.send("stamp=73")`)
    and checks whether they run and keep the session alive; valid 2-D `float64` and `int32` assignments
    serve as controls.
    """

    import os
    import sys
    import tempfile
    from pathlib import Path

    import _madng
    import numpy as np
    import pymadng
    from pymadng import MAD


    def eval_checked(mad: MAD, expr: str):
        """Evaluate an expression, raising BrokenPipeError on both pymadng 1.0+ and 0.9.6."""
        val = mad.eval(expr)
        if isinstance(val, BaseException):
            raise val
        return val


    def close_safely(mad: MAD) -> int | None:
        proc = mad._MAD__process  # type: ignore[attr-defined]
        try:
            if proc.process.poll() is None:
                try:
                    mad.close()
                except BrokenPipeError:
                    proc.process.wait(timeout=5)
                    mad.close()
            else:
                mad.close()
            return proc.process.returncode
        finally:
            if not proc.mad_read_stream.closed:
                proc.mad_read_stream.close()
            if not proc.mad_input_stream.closed:
                proc.mad_input_stream.close()


    def main() -> None:
        for key, val in _madng.THREADS.items():
            os.environ.setdefault(key, val)
        print(f"{_madng.mad_version()}; pymadng {pymadng.__version__}")

        with tempfile.TemporaryDirectory(prefix="madng-io09-") as tmp:
            work = Path(tmp)

            print("Control cases:")
            with MAD(
                mad_path=str(_madng.binary()), stdout=work / "ctrl.log", redirect_stderr=True
            ) as mad:
                mad.send("stamp = 0")
                mad["a"] = np.array([[1.0, 2.0]], dtype=np.float64)
                mad["b"] = np.array([[3, 4]], dtype=np.int32)
                mad.send("stamp = 73")
                stamp = int(eval_checked(mad, "stamp"))
                prod = int(eval_checked(mad, "6*7"))
            ctrl_ok = stamp == 73 and prod == 42
            print(
                f"valid 2-D float64 and int32: observed stamp={stamp}, eval('6*7')={prod}, "
                f"expected stamp=73, eval('6*7')=42, {'agrees' if ctrl_ok else 'off'}"
            )
            if not ctrl_ok:
                sys.exit("Control case failed; the comparison is invalid.")

            print("After caught failed assignments:")
            defect = False

            # Case 1: caught TypeError on int64 -> next mad.eval('6*7') silently returns stale 48
            with MAD(
                mad_path=str(_madng.binary()), stdout=work / "stale.log", redirect_stderr=True
            ) as mad:
                first = int(eval_checked(mad, "6*7"))
                primed = int(eval_checked(mad, "48"))
                try:
                    mad["x"] = np.array([[1, 2]], dtype=np.int64)
                    sys.exit("Expected TypeError for int64 array.")
                except TypeError:
                    pass
                got_stale = int(eval_checked(mad, "6*7"))
                got_x = eval_checked(mad, "x")
            ok1 = first == 42 and primed == 48 and got_stale == 42
            defect = defect or not ok1
            print(
                f"int64 TypeError -> eval('6*7'): observed {got_stale} (x={got_x!r}), "
                f"expected 42 (6*7=42), {'agrees' if ok1 else 'off'}"
            )

            # Case 2: caught TypeError on int64 -> next command 'stamp=73' swallowed into x
            with MAD(
                mad_path=str(_madng.binary()), stdout=work / "swallow.log", redirect_stderr=True
            ) as mad:
                mad.send("x = 11; stamp = 0")
                try:
                    mad["x"] = np.array([[1, 2]], dtype=np.int64)
                    sys.exit("Expected TypeError for int64 array.")
                except TypeError:
                    pass
                mad.send("stamp=73")
                stamp2 = int(eval_checked(mad, "stamp"))
                x2 = eval_checked(mad, "x")
            ok2 = stamp2 == 73 and x2 == 11
            defect = defect or not ok2
            print(
                f"int64 TypeError -> send('stamp=73'): observed stamp={stamp2}, x={x2!r}, "
                f"expected stamp=73, x=11, {'agrees' if ok2 else 'off'}"
            )

            # Case 3: caught AssertionError on 1-D float64 -> dangling 'mat_' kills MAD-NG
            log3 = work / "rank1.log"
            mad = MAD(mad_path=str(_madng.binary()), stdout=log3, redirect_stderr=True)
            try:
                mad.send("x = 11; stamp = 0")
                try:
                    mad["x"] = np.array([1.0, 2.0], dtype=np.float64)
                    sys.exit("Expected AssertionError for 1-D float64 array.")
                except AssertionError:
                    pass
                mad.send("stamp=73")
                proc = mad._MAD__process  # type: ignore[attr-defined]
                # The dangling 'mat_' tag first sends an error tag ("matrix is too large"), then the
                # leftover bytes terminate MAD-NG with exit 1; the next exchange hits BrokenPipeError.
                try:
                    got3: int | str = int(eval_checked(mad, "stamp"))
                    rc3 = proc.process.poll()
                except RuntimeError:
                    rc3 = proc.process.wait(timeout=2)
                    try:
                        got3 = int(eval_checked(mad, "stamp"))
                    except BrokenPipeError:
                        got3 = "RuntimeError then BrokenPipeError"
                except BrokenPipeError:
                    rc3 = proc.process.wait(timeout=2)
                    got3 = "BrokenPipeError"
            finally:
                close_safely(mad)
            stderr3 = log3.read_text()
            ok3 = got3 == 73 and rc3 is None
            defect = defect or not ok3
            print(
                f"1-D float64 AssertionError -> send('stamp=73'): observed eval('stamp')={got3}, "
                f"child rc={rc3}, matrix_err={'matrix is too large' in stderr3}, "
                f"expected stamp=73 and live session, {'agrees' if ok3 else 'off'}"
            )

        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2026-12-12</span> | pymadng 0.9.6 (`eb3748f81847`), installed pymadng 0.9.6, Python 3.13, MAD-NG 1.2.0 (8f11e76977dd), CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | pymadng 1.0.0 (`fa21c8630304`), pymadng 1.0.0 source (fa21c8630304), Python 3.13, MAD-NG 1.2.0 (8f11e76977dd), CPU, serial |

