---
title: "IO-07: Manager.copy disconnects containers from dependency tasks"
hide:
  - toc
---

# IO-07 — Manager.copy disconnects containers from dependency tasks

| | |
|---|---|
| Code | [Xsuite](../index.md) · Lattices, particles and I/O |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on xdeps release [v0.11.2](https://github.com/xsuite/xdeps/tree/v0.11.2) (`6f713ea`) |
| Source | [Manager.copy, tasks.py:518–527](https://github.com/xsuite/xdeps/blob/6f713eaa654f23362afd2d0378bb560d411bfe55/xdeps/tasks.py#L518-L527)<br>[Manager.set_value](https://github.com/xsuite/xdeps/blob/6f713eaa654f23362afd2d0378bb560d411bfe55/xdeps/tasks.py#L239-L253) |

In Xdeps, `Manager.copy` deep-copies its containers, tasks (dependent expressions), and dependency maps in separate calls, so the returned containers and tasks refer to different copies while references stay bound to a separate internal manager. `Manager.set_value` is expected to update the target and evaluate dependent tasks, and `copy.deepcopy` on the manager keeps the copied graph connected. With `a.output = a.input * b.gain`, `a.input` = 4, and `b.gain` = 2.5, setting the copied gain to 7 leaves the copied output at 10 instead of 28. Redefining the output as `9 * a.input` and setting `a.input` to 6 then yields 42 instead of 54.

Run `python IO-07.py`.

??? example "Reproducer: IO-07.py"

    [Download IO-07.py](IO-07.py)

    ```python
    """IO-07: Manager.copy disconnects containers from dependency tasks

    In Xdeps, `Manager.copy` deep-copies its containers, tasks (dependent expressions), and dependency
    maps in separate calls, so the returned containers and tasks refer to different copies while
    references stay bound to a separate internal manager. `Manager.set_value` is expected to update the
    target and evaluate dependent tasks, and `copy.deepcopy` on the manager keeps the copied graph
    connected. With `a.output = a.input * b.gain`, `a.input` = 4, and `b.gain` = 2.5, setting the
    copied gain to 7 leaves the copied output at 10 instead of 28. Redefining the output as
    `9 * a.input` and setting `a.input` to 6 then yields 42 instead of 54.

    The script builds a manager with containers `a = {input: 4}` and `b = {gain: 2.5}` linked by
    `a.output = a.input * b.gain` and copies it with `Manager.copy`. In the copy it sets the gain to 7
    (expected output 28), then redefines the output as `9 * a.input` and sets the input to 6 through its
    reference (expected 54). Copying with `copy.deepcopy` is the control, and the original graph stays
    unchanged in both cases.
    """

    from copy import deepcopy

    import xdeps as xd

    print("PACKAGE xdeps", xd.__version__, xd.__file__)
    print("CONTEXT Python dependency graph; no tracking kernels or random seed")


    def make():
        manager = xd.Manager()
        a = manager.ref({"input": 4.0}, "a")
        b = manager.ref({"gain": 2.5}, "b")
        a["output"] = a["input"] * b["gain"]
        return manager


    for method in ("copy", "deepcopy"):
        original = make()
        duplicate = original.copy() if method == "copy" else deepcopy(original)
        da, db = duplicate.containers["a"], duplicate.containers["b"]
        duplicate.set_value(db["gain"], 7.0)
        observed = da._owner["output"]
        print(
            method,
            "gain=7 output=",
            observed,
            "expected=28",
            "refs_bound_to_result=",
            da._manager is duplicate,
        )
        print(method, "original=", original.containers["a"]._owner)
        if method == "copy":
            assert observed == 10.0
            assert da._manager is not duplicate
            target = next(iter(duplicate.tasks.values())).taskid
            assert target._owner._owner is not da._owner
            # Updating through a copied reference reaches another hidden manager.
            duplicate.set_value(da["output"], 9.0 * da["input"])
            da["input"] = 6.0
            print("copy redefine gain=9 then input=6 output=", da._owner["output"], "expected=54")
            assert da._owner["output"] == 42.0  # Hidden manager retained gain=7.
        else:
            assert observed == 28.0
            assert da._manager is duplicate
        assert original.containers["a"]._owner == {"input": 4.0, "output": 10.0}
    print("DEFECT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | xdeps 0.10.21 (`73147cf7d9f1`), installed packages, Python only, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | xdeps 0.10.21 (`73147cf7d9f1`), installed packages, Python only, serial |

