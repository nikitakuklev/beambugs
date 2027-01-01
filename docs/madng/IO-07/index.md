---
title: "IO-07: pymadng frames Python-to-MAD strings by character count instead of UTF-8 byte count"
hide:
  - toc
---

# IO-07 — pymadng frames Python-to-MAD strings by character count instead of UTF-8 byte count

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on pymadng release [v1.0.1](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/tree/v1.0.1) (`93b2cd9`) |
| Source | [`madp_pymad.py#L539-L553`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_pymad.py#L539-L553)<br>[`madp_pymad.py#L191-L201`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_pymad.py#L191-L201)<br>[`madp_pymad.py#L291-L296`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_pymad.py#L291-L296)<br>[`madp_pymad.py#L914-L924`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_pymad.py#L914-L924)<br>[`madl_pymad.mad#L106-L111`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_pymad.mad#L106-L111)<br>[`madl_pymad.mad#L101-L104`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_pymad.mad#L101-L104)<br>[`madl_pymad.mad#L355-L364`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_pymad.mad#L355-L364)<br>[`madl_pymad.mad#L395-L398`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_pymad.mad#L395-L398) |

Sending any non-ASCII string from Python to MAD-NG through pymadng truncates it inside MAD-NG and
breaks the pipe framing, killing MAD-NG on the next message. `send_str` writes the character count
`len(value)` as the length header followed by `value.encode("utf-8")`, whereas MAD-NG's `recv_str`
reads that many bytes and leaves the extra bytes in the pipe. Sending `"β₀"` (2 characters, 5 bytes)
delivers `"β"` (2 bytes), sending `"Résumé.tfs"` (10 characters, 12 bytes) delivers `"Résumé.t"`,
and the code string `"-- β\ny = 25"` executes as `"-- β\ny = 2"`; the next message reads leftover
bytes as a type tag and terminates MAD-NG. ASCII strings and MAD-to-Python UTF-8 strings transfer
intact.

Run `python IO-07.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-07.py"

    [Download IO-07.py](IO-07.py)

    ```python
    """IO-07: pymadng frames Python-to-MAD strings by character count instead of UTF-8 byte count

    Sending any non-ASCII string from Python to MAD-NG through pymadng truncates it inside MAD-NG and
    breaks the pipe framing, killing MAD-NG on the next message. `send_str` writes the character count
    `len(value)` as the length header followed by `value.encode("utf-8")`, whereas MAD-NG's `recv_str`
    reads that many bytes and leaves the extra bytes in the pipe. Sending `"β₀"` (2 characters, 5 bytes)
    delivers `"β"` (2 bytes), sending `"Résumé.tfs"` (10 characters, 12 bytes) delivers `"Résumé.t"`,
    and the code string `"-- β\\ny = 25"` executes as `"-- β\\ny = 2"`; the next message reads leftover
    bytes as a type tag and terminates MAD-NG. ASCII strings and MAD-to-Python UTF-8 strings transfer
    intact.

    Setup: Install pymadng in the active Python environment; the script connects it to the MAD-NG
    executable named by MADNG_BIN.

    Each case runs in a fresh MAD-NG subprocess with output redirected to a temporary log. Value cases
    send a string from Python to MAD-NG, read back the received string and its Lua byte length `#s`,
    then test whether a follow-up `py:send(42)` survives; the code-string case runs with `debug=True`
    to record the exact truncated chunk executed by MAD-NG. ASCII transfer and MAD-to-Python UTF-8
    transfer are the controls.
    """

    import os
    import sys
    import tempfile
    from pathlib import Path

    import _madng
    import pymadng
    from pymadng import MAD


    def recv_checked(mad: MAD):
        """Raise on closed pipe on both pymadng 1.0+ (raises) and 0.9.6 (returns BrokenPipeError)."""
        val = mad.recv()
        if isinstance(val, BaseException):
            raise val
        return val


    def close_safely(mad: MAD) -> int | None:
        """Close MAD cleanly even after the subprocess has already exited on a framing error."""
        proc = mad._MAD__process  # type: ignore[attr-defined]
        try:
            rc = proc.process.poll()
            if rc is None:
                try:
                    mad.close()
                except BrokenPipeError:
                    rc = proc.process.wait(timeout=5)
                    mad.close()
            else:
                mad.close()
            return proc.process.returncode
        finally:
            if not proc.mad_read_stream.closed:
                proc.mad_read_stream.close()
            if not proc.mad_input_stream.closed:
                proc.mad_input_stream.close()


    def send_value_case(text: str, work: Path, tag: str) -> tuple[str, int, int | str, int | None, str]:
        log = work / f"{tag}.log"
        mad = MAD(mad_path=str(_madng.binary()), stdout=log, redirect_stderr=True)
        try:
            mad.send("local s = py:recv(); py:send(s, true); py:send(#s)")
            mad.send(text)
            got = recv_checked(mad)
            nbytes = int(recv_checked(mad))
            try:
                mad.send("py:send(42)")
                followup: int | str = int(recv_checked(mad))
            except BrokenPipeError:
                mad._MAD__process.process.wait(timeout=2)  # type: ignore[attr-defined]
                followup = "BrokenPipeError"
        finally:
            rc = close_safely(mad)
        return got, nbytes, followup, rc, log.read_text()


    def main() -> None:
        for key, val in _madng.THREADS.items():
            os.environ.setdefault(key, val)
        print(f"{_madng.mad_version()}; pymadng {pymadng.__version__}")

        with tempfile.TemporaryDirectory(prefix="madng-io07-") as tmp:
            work = Path(tmp)
            print("Control cases:")
            got_a, nb_a, follow_a, _, _ = send_value_case("beta0", work, "ascii")
            ctrl_ascii = got_a == "beta0" and nb_a == 5 and follow_a == 42
            print(
                f"ASCII Python->MAD 'beta0': observed {got_a!r} ({nb_a} bytes), next={follow_a}, "
                f"expected 'beta0' (5 bytes), next=42, {'agrees' if ctrl_ascii else 'off'}"
            )

            # MAD->Python UTF-8 built from ASCII byte escapes so the code string stays ASCII
            log_rev = work / "mad_to_py.log"
            mad = MAD(mad_path=str(_madng.binary()), stdout=log_rev, redirect_stderr=True)
            try:
                mad.send(r"py:send('\206\178\226\130\128 caf\195\169'); py:send(42)")
                got_rev = recv_checked(mad)
                follow_rev = int(recv_checked(mad))
            finally:
                close_safely(mad)
            ctrl_rev = got_rev == "β₀ café" and follow_rev == 42
            print(
                f"UTF-8 MAD->Python: observed {got_rev!r}, next={follow_rev}, "
                f"expected 'β₀ café', next=42 (MAD send_str uses byte count #s), "
                f"{'agrees' if ctrl_rev else 'off'}"
            )
            if not (ctrl_ascii and ctrl_rev):
                sys.exit("A control case failed; the comparison is invalid.")

            print("Non-ASCII Python->MAD strings:")
            defect = False
            for tag, text in (("beta0_u", "β₀"), ("resume", "Résumé.tfs")):
                want_bytes = len(text.encode("utf-8"))
                got, nbytes, follow, rc, stderr = send_value_case(text, work, tag)
                agrees = got == text and nbytes == want_bytes and follow == 42
                defect = defect or not agrees
                has_tag_err = "unsupported data type" in stderr
                print(
                    f"value {text!r} ({len(text)} chars, {want_bytes} UTF-8 bytes): "
                    f"observed {got!r} ({nbytes} bytes), next={follow}, rc={rc}, tag_err={has_tag_err}, "
                    f"expected {text!r} ({want_bytes} bytes), next=42, {'agrees' if agrees else 'off'}"
                )

            # Code string containing a 2-byte UTF-8 character in a comment
            code = "-- β\ny = 25"
            log_code = work / "code.log"
            mad = MAD(mad_path=str(_madng.binary()), debug=True, stdout=log_code, redirect_stderr=True)
            try:
                mad.send(code)
                try:
                    mad.send("py:send(y)")
                    got_y: int | str = int(recv_checked(mad))
                except BrokenPipeError:
                    mad._MAD__process.process.wait(timeout=2)  # type: ignore[attr-defined]
                    got_y = "BrokenPipeError"
            finally:
                rc_code = close_safely(mad)
            trace = log_code.read_text()
            truncated_line = next(
                (ln for ln in trace.splitlines() if "y = 2]" in ln),
                "",
            )
            code_ok = got_y == 25 and not truncated_line
            defect = defect or not code_ok
            print(
                f"code {code!r} ({len(code)} chars, {len(code.encode())} UTF-8 bytes): "
                f"observed next={got_y}, rc={rc_code}, trace_end={truncated_line!r}, "
                f"expected y=25 and intact session, {'agrees' if code_ok else 'off'}"
            )

        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | pymadng 1.0.0 (`fa21c8630304`), pymadng 1.0.0 source (fa21c8630304), Python 3.13, MAD-NG 1.2.0 (8f11e76977dd), CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | pymadng 1.0.0 (`fa21c8630304`), pymadng 1.0.0 source (fa21c8630304), Python 3.13, MAD-NG 1.2.0 (8f11e76977dd), CPU, serial |

