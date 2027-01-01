---
title: "MAD-NG shared helpers"
---

# MAD-NG shared helpers

These modules support the [MAD-NG reproducers](../index.md).
Each entry links all the helpers it needs, including those imported by another helper.
Save the linked helpers in the same directory as the downloaded reproducer scripts.

## `_madng.py` { #_madng }

[Download _madng.py](_madng.py)

??? example "Source: _madng.py"

    ```python
    """Shared runner for the MAD-NG reproducers: run a MAD-NG script with the `mad` executable, parse its output.

    The executable is the file named by MADNG_BIN when that variable is set, otherwise `mad` on PATH. Each run
    writes its script to a fresh temporary directory, starts `mad -q` there with one numerical thread and
    returns the captured output. Scripts print their results as `key = value` lines, which `parse_kv` reads.
    """

    from __future__ import annotations

    import math
    import os
    import re
    import shutil
    import subprocess
    import sys
    import tempfile
    from collections.abc import Iterable
    from pathlib import Path

    SCRIPT = "case.mad"
    THREADS = {
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "NUMEXPR_NUM_THREADS": "1",
    }
    # `name = number` on a line of its own. Names may carry dots, brackets and dashes (`m[1,2]`, `q1-ref`);
    # the number is whatever float() accepts, including LuaJIT's `nan`, `inf` and `-inf`.
    KV_LINE = re.compile(r"^\s*([A-Za-z_][\w.\[\],-]*)\s*=\s*(\S+)\s*$")


    class RunFailure(RuntimeError):
        """A MAD-NG run that exited with a nonzero status; `log` is its full stdout and stderr."""

        def __init__(self, status: int, log: str):
            super().__init__(f"mad exited with status {status}:\n{log[-3000:]}")
            self.status, self.log = status, log


    def binary() -> Path:
        """The MAD-NG executable: MADNG_BIN when set, otherwise `mad` on PATH. Exits when there is none."""
        named = os.environ.get("MADNG_BIN")
        if named:
            path = Path(named)
            if not path.is_file() or not os.access(path, os.X_OK):
                sys.exit(f"MADNG_BIN={named} is not an executable file.")
            return path.resolve()
        found = shutil.which("mad")
        if found is None:
            sys.exit("Set MADNG_BIN to the MAD-NG executable, or put `mad` on PATH.")
        return Path(found).resolve()


    def run_mad(
        script: str,
        *,
        files: dict[str, str] | None = None,
        args: tuple[str, ...] = (),
        timeout: int = 120,
        check: bool = True,
    ) -> dict:
        """Run one script and return {"returncode", "stdout", "stderr", "log"}; log is stdout then stderr.

        files: extra text inputs by name (sequences, tables), written beside the script. args: `mad` options
        placed before the script name, such as ("-j", "off"). The run uses `-q`, so stdout holds only what the
        script prints, without the start-up banner and its time stamp. A Lua error ends the run with status 1
        and its traceback on stderr. With check, a nonzero status raises RunFailure; a run longer than
        `timeout` seconds raises RuntimeError.
        """
        program = binary()
        if SCRIPT in (files or {}):
            raise ValueError(f"{SCRIPT} is the script itself; name the extra file differently")
        env = dict(os.environ, **THREADS)
        with tempfile.TemporaryDirectory(prefix="madng-repro-") as tmp:
            work = Path(tmp)
            (work / SCRIPT).write_text(script)
            for name, text in (files or {}).items():
                (work / name).write_text(text)
            try:
                done = subprocess.run(
                    [str(program), "-q", *args, SCRIPT],
                    cwd=work,
                    env=env,
                    capture_output=True,
                    text=True,
                    timeout=timeout,
                    check=False,
                )
            except subprocess.TimeoutExpired:
                raise RuntimeError(f"mad exceeded {timeout} s") from None
        log = done.stdout + done.stderr
        if check and done.returncode:
            raise RunFailure(done.returncode, log)
        return {"returncode": done.returncode, "stdout": done.stdout, "stderr": done.stderr, "log": log}


    def mad_version() -> str:
        """Release, release date and platform of the executable, for example `MAD-NG 1.1.14 (2026.07.10, Linux 64)`."""
        out = run_mad(
            "local env = MAD.env\n"
            "print(string.format('MAD-NG %s (%s, %s %s)', env.version, env.version_date, env.os, env.arch))\n"
        )
        return out["stdout"].strip()


    def parse_kv(stdout: str, *, finite: bool = True) -> dict[str, float]:
        """Numbers printed as `key = value` lines; every other line is skipped, as MAD-NG commands print their own.

        Scripts print with full precision, e.g. `printf("q1 = %.17g\\n", tw.q1)`. A key printed twice raises
        ValueError. With finite, so does a NaN or an infinity: such output is an invalid run, not evidence for
        a numerical discrepancy. A reproducer whose claim is the nonfinite value itself passes finite=False.
        """
        values: dict[str, float] = {}
        for line in stdout.splitlines():
            m = KV_LINE.match(line)
            if not m:
                continue
            key, text = m.groups()
            try:
                value = float(text)
            except ValueError:
                continue
            if key in values:
                raise ValueError(f"MAD-NG output repeats the key {key!r}")
            if finite and not math.isfinite(value):
                raise ValueError(f"MAD-NG output {key} = {text} is not finite")
            values[key] = value
        return values


    def report(cases: Iterable[tuple[str, float, float, str]], *, rtol: float, atol: float) -> bool:
        """Print one line per case and return True when any case is off.

        A case is (label, observed, expected, derivation of the expected value). It agrees when
        |observed - expected| <= atol + rtol |expected|; a nonfinite observed value is off.
        """
        off = False
        for label, observed, expected, derivation in cases:
            error = abs(observed - expected)
            agrees = math.isfinite(observed) and error <= atol + rtol * abs(expected)
            off = off or not agrees
            print(
                f"{label}: observed {observed:.4g}, expected {expected:.4g} ({derivation}), "
                f"difference {error:.3e}, {'agrees' if agrees else 'off'}"
            )
        return off


    def verdict(defect: bool) -> None:
        print("DEFECT REPRODUCED" if defect else "NOT REPRODUCED")

    ```
