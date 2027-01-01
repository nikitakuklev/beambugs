"""IO-08: pymadng sub-references into a freed `_last` slot read later unrelated results

A pymadng sub-reference taken from a temporary `_last` result silently reads later, unrelated
results once the next call reuses that `_last` slot. `MAD.eval` holds its temporary `MadLastRef`
only locally and frees the slot on return, while chained access on a function or object call drops
the temporary holder immediately; the returned sub-reference stores only the Lua path string (such
as `_last[1]['alpha']`) and keeps no reference to the slot. After
`sub = mad.eval("{alpha={11, 22}}")["alpha"]`, calling `mad.eval("{alpha={99, 88}}")` changes
`sub.eval()` from `[11, 22]` to `[99, 88]` and `mad.eval("{other=7}")` turns it into `None`, with no
error. Keeping the parent `MadLastRef` alive preserves the sub-reference's value.

Setup: Install pymadng in the active Python environment; the script connects it to the MAD-NG
executable named by MADNG_BIN.

The script takes sub-references from `mad.eval`, from a chained attribute on a Lua function call,
and from a chained item lookup on a MAD object constructor call, then triggers slot reuse with
unrelated calls and compares `sub.eval()` with the original values. A control keeps the parent
`MadLastRef` bound in a Python variable so its slot is not reused.
"""

import os
import sys

import _madng
import pymadng
from pymadng import MAD


def main() -> None:
    for key, val in _madng.THREADS.items():
        os.environ.setdefault(key, val)
    print(f"{_madng.mad_version()}; pymadng {pymadng.__version__}")

    with MAD(mad_path=str(_madng.binary())) as mad:
        mad.send("function mk(v) return { alpha = {v, v + 1} } end")
        mad.send("obj = MAD.object 'obj' {}")

        print("Control case (parent MadLastRef kept alive):")
        parent = mad.mk(7)
        sub_held = parent.alpha
        mad.mk(100)
        got_held = [int(v) for v in sub_held.eval()]
        ctrl_ok = got_held == [7, 8]
        print(
            f"held parent ({sub_held._name}): observed {got_held}, expected [7, 8] "
            f"(parent keeps slot live), {'agrees' if ctrl_ok else 'off'}"
        )
        del sub_held, parent
        if not ctrl_ok:
            sys.exit("Control case failed; the comparison is invalid.")

        print("Sub-references whose temporary holder was freed:")
        defect = False

        # Case A: nested table returned from mad.eval()
        sub_eval = mad.eval("{alpha={11, 22}}")["alpha"]
        before_eval = [int(v) for v in sub_eval.eval()]
        mad.eval("{alpha={99, 88}}")
        after_same = [int(v) for v in sub_eval.eval()]
        mad.eval("{other=7}")
        after_other = sub_eval.eval()
        ok_a1 = before_eval == [11, 22] and after_same == [11, 22]
        ok_a2 = after_other == [11, 22]
        defect = defect or not (ok_a1 and ok_a2)
        print(
            f"eval nested ({sub_eval._name}) after eval('{{alpha={{99,88}}}}'): "
            f"observed {after_same} (before {before_eval}), expected [11, 22], "
            f"{'agrees' if ok_a1 else 'off'}"
        )
        print(
            f"eval nested ({sub_eval._name}) after eval('{{other=7}}'): "
            f"observed {after_other!r}, expected [11, 22], {'agrees' if ok_a2 else 'off'}"
        )

        # Case B: chained attribute access on a temporary function return
        sub_fn = mad.mk(5).alpha
        before_fn = [int(v) for v in sub_fn.eval()]
        mad.mk(100)
        after_fn = [int(v) for v in sub_fn.eval()]
        ok_b = before_fn == [5, 6] and after_fn == [5, 6]
        defect = defect or not ok_b
        print(
            f"chained call ({sub_fn._name}) after mk(100): "
            f"observed {after_fn} (before {before_fn}), expected [5, 6], "
            f"{'agrees' if ok_b else 'off'}"
        )

        # Case C: chained item access on a temporary MadLastObject
        sub_obj = mad.obj(nested={"k": 1})["nested"]
        before_obj = {k: int(v) for k, v in sub_obj.eval().items()}
        mad.obj(nested={"k": 2})
        after_obj = {k: int(v) for k, v in sub_obj.eval().items()}
        ok_c = before_obj == {"k": 1} and after_obj == {"k": 1}
        defect = defect or not ok_c
        print(
            f"chained object ({sub_obj._name}) after obj(nested={{'k':2}}): "
            f"observed {after_obj} (before {before_obj}), expected {{'k': 1}}, "
            f"{'agrees' if ok_c else 'off'}"
        )

    _madng.verdict(defect)


if __name__ == "__main__":
    main()
