---
title: "TRK-32: LineSegmentMap documents list inputs for dqx and dqy that construction rejects"
hide:
  - toc
---

# TRK-32 — LineSegmentMap documents list inputs for dqx and dqy that construction rejects

| | |
|---|---|
| Code | [Xsuite](../index.md) · Tracking |
| Priority | P5 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on xtrack release [v0.122.0](https://github.com/xsuite/xtrack/tree/v0.122.0) (`0f32421`) |
| Source | [`LineSegmentMap.__init__`, line_segment_map.py:196–199](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/beam_elements/line_segment_map.py#L196-L199)<br>[`ddqx`/`ddqy` and `dnqx`/`dnqy`, line_segment_map.py:200–215](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/beam_elements/line_segment_map.py#L200-L215)<br>[constructor body, line_segment_map.py:282–303](https://github.com/xsuite/xtrack/blob/0f32421ef00350fec78b52994b8fd60fd62250fa/xtrack/beam_elements/line_segment_map.py#L282-L303)<br>[`docs/apireference.rst:428–433`](https://github.com/xsuite/xsuite/blob/a1ba222c3ad0b7600f2e8e99a4d7148d999905a0/docs/apireference.rst#L428-L433)<br>[`autoclass_content = 'both'`, docs/conf.py:660](https://github.com/xsuite/xsuite/blob/a1ba222c3ad0b7600f2e8e99a4d7148d999905a0/docs/conf.py#L660) |

The `LineSegmentMap` constructor docstring, published in the API reference, documents the horizontal and vertical linear chromaticity parameters `dqx` and `dqy` as `float or list of float`. Passing any Python list—such as `[1.2]`, `[1.2, 2.4]`, `[0.0]`, or `[]`—to `dqx` or `dqy` raises `TypeError` during factorial division, while a multi-element or empty NumPy array raises `ValueError` in the nonzero check. Because the constructor treats both arguments as scalars while the docstring advertises list inputs, all Python list inputs fail at construction. Scalar `dqx` and `dqy` values and the polynomial list parameters `dnqx` and `dnqy` construct the expected coefficients.

Run `python TRK-32.py`.

??? example "Reproducer: TRK-32.py"

    [Download TRK-32.py](TRK-32.py)

    ```python
    """TRK-32: LineSegmentMap documents list inputs for dqx and dqy that construction rejects

    The `LineSegmentMap` constructor docstring, published in the API reference, documents the horizontal and vertical linear chromaticity parameters `dqx` and `dqy` as `float or list of float`. Passing any Python list—such as `[1.2]`, `[1.2, 2.4]`, `[0.0]`, or `[]`—to `dqx` or `dqy` raises `TypeError` during factorial division, while a multi-element or empty NumPy array raises `ValueError` in the nonzero check. Because the constructor treats both arguments as scalars while the docstring advertises list inputs, all Python list inputs fail at construction. Scalar `dqx` and `dqy` values and the polynomial list parameters `dnqx` and `dnqy` construct the expected coefficients.

    The script inspects the runtime docstring of `LineSegmentMap` (class and `__init__`) for the declared types of `dqx` and `dqy`, and constructs elements with list inputs (`[1.2]`, `[1.2, 2.4]`, `[0.0]`, and `[]`), tuples, and NumPy arrays for both planes. When a parameter's docstring advertises a list type, each Python list input is checked for acceptance and Taylor-series polynomial coefficients `Q^(n)/n!`. Scalar `dqx` and `dqy` values (alone and paired with `ddqx`/`ddqy`) and the documented polynomial list parameters `dnqx` and `dnqy` serve as passing controls.
    """

    import os

    for _name in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "NPROC",
        "PJRT_NPROC",
    ):
        os.environ[_name] = "1"
    os.environ["XSUITE_ALLOW_KERNEL_COMPILATION"] = "0"
    os.environ["XSUITE_FORCE_KERNEL_COMPILATION"] = "0"
    os.environ["XSUITE_CFFI_FORBID_COMPILE"] = "1"

    import importlib
    import importlib.metadata
    import math
    import platform
    import re
    import sys
    import traceback
    from pathlib import Path

    import numpy as np
    import xobjects as xo
    import xtrack as xt

    xo.settings.allow_kernel_compilation = False
    xo.settings.force_kernel_compilation = False

    ATOL = 1e-15


    def trim_trailing_zeros(values: list[float]) -> list[float]:
        out = [float(v) for v in values]
        while len(out) > 1 and abs(out[-1]) <= ATOL:
            out.pop()
        return out


    def taylor_coeffs(q0: float, derivatives: list[float]) -> list[float]:
        # Q(delta) = q0 + sum_{k>=1} (d^k Q / d delta^k) * delta^k / k!.
        raw = [float(q0)] + [
            float(v) / float(math.factorial(k))
            for k, v in enumerate(derivatives, start=1)
        ]
        return trim_trailing_zeros(raw)


    def coeffs_match(observed: list[float], expected: list[float]) -> bool:
        obs = trim_trailing_zeros(observed)
        exp = trim_trailing_zeros(expected)
        return len(obs) == len(exp) and bool(np.allclose(obs, exp, rtol=0.0, atol=ATOL))


    def runtime_docstring() -> str:
        parts = [xt.LineSegmentMap.__doc__ or "", xt.LineSegmentMap.__init__.__doc__ or ""]
        doc = "\n".join(p for p in parts if p)
        assert doc.strip(), "LineSegmentMap exposes no runtime docstring"
        return doc


    def parse_param_type(doc: str, name: str) -> str:
        match = re.search(rf"^\s*{re.escape(name)}\s*:\s*(.+?)\s*$", doc, re.MULTILINE)
        assert match is not None, f"Parameter {name!r} not found in LineSegmentMap docstring"
        return match.group(1)


    def check_control(label: str, kwargs: dict, coeffs_attr: str, expected: list[float]) -> None:
        element = xt.LineSegmentMap(longitudinal_mode="frozen", **kwargs)
        observed = [float(v) for v in getattr(element, coeffs_attr)]
        ok = coeffs_match(observed, expected)
        print(
            f"CONTROL {label}: observed_{coeffs_attr}={observed} expected={expected} "
            "derivation=Q(delta)=sum(Q^(k)*delta^k/k!)"
        )
        assert ok, f"Control {label} failed: observed={observed}, expected={expected}"


    def main() -> None:
        print(f"RUNTIME Python={platform.python_version()} platform={platform.platform()}")
        print(
            "CONTEXT Python-only LineSegmentMap construction; CPU float64; "
            "no tracking kernel, no compilation; deterministic inputs, no RNG"
        )
        for name in ("numpy", "scipy"):
            print(f"DEPENDENCY {name} {importlib.metadata.version(name)}")
        for name in ("xtrack", "xobjects", "xdeps", "xsuite"):
            mod = sys.modules.get(name)
            if mod is None:
                try:
                    mod = importlib.import_module(name)
                except ImportError:
                    continue
            print(f"PACKAGE {name} {getattr(mod, '__version__', '?')} {mod.__file__}")

        doc = runtime_docstring()
        print(
            f"DOCSTRING_LOCATION class_doc={xt.LineSegmentMap.__doc__ is not None} "
            f"init_doc={xt.LineSegmentMap.__init__.__doc__ is not None}"
        )

        doc_types = {}
        lists_documented = {}
        for param in ("dqx", "dqy", "ddqx", "ddqy", "dnqx", "dnqy"):
            ptype = parse_param_type(doc, param)
            doc_types[param] = ptype
            has_list = bool(re.search(r"\blist\b", ptype, re.IGNORECASE))
            lists_documented[param] = has_list
            print(f"DOCSTRING {param}: observed_type={ptype!r} lists_documented={has_list}")

        # Passing controls for scalar and polynomial-list interfaces.
        check_control("scalar_dqx", {"qx": 0.2, "dqx": 1.2}, "coeffs_dqx", taylor_coeffs(0.2, [1.2]))
        check_control("scalar_dqy", {"qy": 0.3, "dqy": -1.5}, "coeffs_dqy", taylor_coeffs(0.3, [-1.5]))
        check_control(
            "scalar_dqx_ddqx",
            {"qx": 0.2, "dqx": 1.2, "ddqx": 2.4},
            "coeffs_dqx",
            taylor_coeffs(0.2, [1.2, 2.4]),
        )
        check_control(
            "scalar_dqy_ddqy",
            {"qy": 0.3, "dqy": -1.5, "ddqy": 3.0},
            "coeffs_dqy",
            taylor_coeffs(0.3, [-1.5, 3.0]),
        )
        check_control("list_dnqx", {"dnqx": [0.2, 1.2, 2.4]}, "coeffs_dqx", taylor_coeffs(0.2, [1.2, 2.4]))
        check_control(
            "list_dnqy", {"dnqy": [0.3, -1.5, 3.0]}, "coeffs_dqy", taylor_coeffs(0.3, [-1.5, 3.0])
        )

        planes = (
            ("dqx", "qx", 0.2, "coeffs_dqx"),
            ("dqy", "qy", 0.3, "coeffs_dqy"),
        )
        list_inputs = ([1.2], [1.2, 2.4], [0.0], [])

        mismatches = []
        checked = 0
        for param, tune_key, q0, coeffs_attr in planes:
            doc_lists = lists_documented[param]
            for values in list_inputs:
                expected = taylor_coeffs(q0, values)
                if doc_lists:
                    checked += 1
                try:
                    element = xt.LineSegmentMap(
                        longitudinal_mode="frozen", **{tune_key: q0, param: list(values)}
                    )
                except (TypeError, ValueError) as exc:
                    frame = traceback.extract_tb(exc.__traceback__)[-1]
                    loc = f"{Path(frame.filename).name}:{frame.lineno}"
                    if doc_lists:
                        mismatches.append((param, values, f"{type(exc).__name__}@{loc}"))
                    expected_str = f"accepted_with_coeffs={expected}" if doc_lists else "rejected_as_non_float"
                    print(
                        f"CASE {param}={values!r}: observed={type(exc).__name__}({exc}) at {loc} "
                        f"expected={expected_str} "
                        f"derivation=docstring declares {param} as {doc_types[param]!r}"
                    )
                else:
                    observed = trim_trailing_zeros([float(v) for v in getattr(element, coeffs_attr)])
                    ok = coeffs_match(observed, expected)
                    if doc_lists and not ok:
                        mismatches.append((param, values, f"coeffs={observed}"))
                    print(
                        f"CASE {param}={values!r}: observed_{coeffs_attr}={observed} "
                        f"expected={expected} matches={ok} "
                        f"derivation=docstring declares {param} as {doc_types[param]!r}"
                    )

            # Additional non-list sequence/array observations for completeness.
            extra_inputs = (
                ("tuple(1.2,2.4)", (1.2, 2.4)),
                ("ndarray([1.2,2.4])", np.array([1.2, 2.4])),
                ("ndarray([])", np.array([])),
                ("ndarray([1.2])", np.array([1.2])),
                ("ndarray([0.0])", np.array([0.0])),
            )
            for tag, value in extra_inputs:
                try:
                    element = xt.LineSegmentMap(
                        longitudinal_mode="frozen", **{tune_key: q0, param: value}
                    )
                except (TypeError, ValueError) as exc:
                    frame = traceback.extract_tb(exc.__traceback__)[-1]
                    loc = f"{Path(frame.filename).name}:{frame.lineno}"
                    print(
                        f"OBSERVATION {param}={tag}: observed={type(exc).__name__}({exc}) at {loc}"
                    )
                else:
                    observed = [float(v) for v in getattr(element, coeffs_attr)]
                    print(f"OBSERVATION {param}={tag}: observed_{coeffs_attr}={observed}")

        doc_list_count = sum(int(lists_documented[p]) for p in ("dqx", "dqy"))
        print(
            f"COUNTS docstring_list_params={doc_list_count}/2 "
            f"observed_list_mismatches={len(mismatches)}/{checked} expected=0 "
            "derivation=documented parameter type must match accepted constructor inputs"
        )
        print("DEFECT REPRODUCED" if mismatches else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | xtrack 0.122.0 (`0f32421ef00350fec78b52994b8fd60fd62250fa`), main source worktrees (xsuite 0.72.1 a1ba222c3ad0, xtrack 0.122.0 0f32421ef003, xcoll 0.13.4 06d0ce045209, xfields 0.28.2 005368b944f5, xobjects 0.8.0 9db0fd93a4e9, xpart 0.23.26 f6c2f189658a, xdeps 0.11.2 6f713eaa654f), xdeps Cython extension built in place, serial kernels prebuilt from these sources, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | xtrack 0.122.0 (`0f32421ef00350fec78b52994b8fd60fd62250fa`), main source worktrees (xsuite 0.72.1 a1ba222c3ad0, xtrack 0.122.0 0f32421ef003, xcoll 0.13.4 06d0ce045209, xfields 0.28.2 005368b944f5, xobjects 0.8.0 9db0fd93a4e9, xpart 0.23.26 f6c2f189658a, xdeps 0.11.2 6f713eaa654f), xdeps Cython extension built in place, serial kernels prebuilt from these sources, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | xtrack 0.122.0 (`0f32421ef00350fec78b52994b8fd60fd62250fa`), main source worktrees (xsuite 0.72.1 a1ba222c3ad0, xtrack 0.122.0 0f32421ef003, xcoll 0.13.4 06d0ce045209, xfields 0.28.2 005368b944f5, xobjects 0.8.0 9db0fd93a4e9, xpart 0.23.26 f6c2f189658a, xdeps 0.11.2 6f713eaa654f), xdeps Cython extension built in place, serial kernels prebuilt from these sources, CPU, double, serial |

