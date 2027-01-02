---
title: "IO-16: Distinct native names collide after MAD-X escaping"
hide:
  - toc
---

# IO-16 — Distinct native names collide after MAD-X escaping

| | |
|---|---|
| Code | [Xsuite](../index.md) · Lattices, particles and I/O |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on xtrack release [v0.122.0](https://github.com/xsuite/xtrack/tree/v0.122.0) (`0f32421`) |
| Source | [MAD-X name mapping, mad_writer.py:743–745](https://github.com/xsuite/xtrack/blob/ad5e808cdc5b9a881eac2f41e32a0b7d11cc7028/xtrack/mad_writer.py#L743-L745)<br>[public corresponding-sequence contract](https://github.com/xsuite/xtrack/blob/ad5e808cdc5b9a881eac2f41e32a0b7d11cc7028/xtrack/line.py#L877-L894)<br>[colon/slash input-name tests](https://github.com/xsuite/xtrack/blob/ad5e808cdc5b9a881eac2f41e32a0b7d11cc7028/tests/test_mad_writer.py#L73-L89) |

MAD-X sequence export can map distinct native element names to the same MAD-X identifier, producing duplicate declarations that MAD-X refuses to parse. Replacing both `:` and `/` with `__` makes `q:one`, `q/one`, and `q__one` collide, and case-only name pairs such as `Qone` and `qone` collide under MAD-X's case-insensitive naming rules. Two quadrupoles of lengths 0.2000 m and 0.4000 m with different gradients therefore become duplicate definitions in the exported sequence. Uniquely named controls export and parse in MAD-X with both bodies and their expected positions preserved.

Run `python IO-16.py` with [_madx_io.py](../helpers/_madx_io.py), [_prebuilt.py](../helpers/_prebuilt.py) and [_common.py](../helpers/_common.py) in the same directory.

??? example "Reproducer: IO-16.py"

    [Download IO-16.py](IO-16.py)

    ```python
    """IO-16: Distinct native names collide after MAD-X escaping

    MAD-X sequence export can map distinct native element names to the same MAD-X identifier, producing
    duplicate declarations that MAD-X refuses to parse. Replacing both `:` and `/` with `__` makes
    `q:one`, `q/one`, and `q__one` collide, and case-only name pairs such as `Qone` and `qone` collide
    under MAD-X's case-insensitive naming rules. Two quadrupoles of lengths 0.2000 m and 0.4000 m with
    different gradients therefore become duplicate definitions in the exported sequence. Uniquely named
    controls export and parse in MAD-X with both bodies and their expected positions preserved.

    Export quadrupoles with distinct native names that collide after escaping or case folding, then
    parse the text in MAD-X. Compare a uniquely named control with independently specified lengths,
    gradients, and centre positions.
    """

    from _madx_io import consume
    from _prebuilt import identity, np, xt


    def main():
        identity()
        print("EXECUTION Python serialization and MAD-X parsing; no tracker or tracking kernel")
        failures = 0
        for first, second in (
            ("q:one", "q__one"),
            ("q/one", "q__one"),
            ("q:one", "q/one"),
            ("Qone", "qone"),
            ("qa", "qb"),
        ):
            line = xt.Line(
                elements={
                    first: xt.Quadrupole(length=0.2, k1=0.7),
                    "gap": xt.Drift(length=0.3),
                    second: xt.Quadrupole(length=0.4, k1=-0.2),
                }
            )
            assert len(set(line.element_names)) == 3
            source = line.to_madx_sequence("testseq")
            result = consume(source)
            ok = result["status"] == "accepted"
            if ok:
                np.testing.assert_allclose(
                    [e[1:] for e in result["elements"]],
                    [[0.1, 0.2, 0.7], [0.35, 0.3, 0.0], [0.7, 0.4, -0.2]],
                    rtol=0,
                    atol=2e-16,
                )
                assert abs(result["length"] - 0.9) < 2e-16
            if first == "qa":
                assert ok
            failures += not ok
            definitions = [s for s in source.splitlines() if ": quadrupole" in s]
            print(
                f"NAMES {first},{second}: declarations={definitions} observed={result} "
                "expected=two distinct quadrupoles at 0.1,0.7m with lengths 0.2,0.4m "
                f"derivation=independent physical body positions pass={ok}"
            )
        print("DEFECT REPRODUCED" if failures else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | xtrack 0.118.2 (`ad5e808cdc5b`), installed packages, prebuilt kernels (compilation forbidden), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | xtrack 0.118.2 (`ad5e808cdc5b`), installed packages, prebuilt kernels (compilation forbidden), CPU, double, serial |

