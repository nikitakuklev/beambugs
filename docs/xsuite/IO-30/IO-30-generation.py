"""IO-30: Generation and slicer scope of leading-empty filling splits

Setup: Run on Linux so the script can verify loaded prebuilt libraries through /proc/self/maps. Use --legacy with Xpart 0.23.23 to select its filling_scheme API.

The script generates a 72-bunch train using helper selections and explicit nonnegative selections, then counts physical slots from longitudinal positions. It also checks the slicer’s separate first-slot restriction; the generator verdict counts rejected calls, and the successful-call subtotal is reported explicitly.
"""

import argparse
import os
from pathlib import Path

for variable in (
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS", "NPROC", "PJRT_NPROC",
):
    os.environ[variable] = "1"
os.environ["XSUITE_ALLOW_KERNEL_COMPILATION"] = "0"
os.environ["XSUITE_FORCE_KERNEL_COMPILATION"] = "0"
os.environ["XSUITE_CFFI_FORBID_COMPILE"] = "1"

import numpy as np
import xfields as xf
import xobjects as xo
import xpart as xp
import xtrack as xt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--legacy", action="store_true")
    args = parser.parse_args()
    split = xp.matched_gaussian.split_scheme if args.legacy else xp.split_filling_pattern
    keyword = "filling_scheme" if args.legacy else "filling_pattern"
    for module in (xp, xt, xf, xo):
        print(f"PACKAGE {module.__name__} {module.__version__} {module.__file__}")
    print("CONTEXT CPU serial double; seed=12345 before each generation; "
          "prebuilt kernels; compilation forbidden")
    xo.settings.allow_kernel_compilation = False
    xo.settings.force_kernel_compilation = False
    context = xo.ContextCpu(omp_num_threads=0)
    circumference = 26658.8832
    spacing = circumference / 3564
    per_bunch = 16
    line = xt.Line(elements=[xt.LineSegmentMap(
        length=circumference, betx=70.0, bety=80.0, qx=0.31, qy=0.32,
        longitudinal_mode="linear_fixed_qs", qs=0.002, bets=731.27,
    )])
    line.particle_ref = xt.Particles(p0c=7e12, _context=context)
    line.build_tracker(_context=context)

    pattern = np.zeros(3564, dtype=np.int64)
    pattern[1:73] = 1
    occupied_zero = np.zeros(3564, dtype=np.int64)
    occupied_zero[:72] = 1
    direct = [np.arange(rank * 18, (rank + 1) * 18) for rank in range(4)]

    primary_rejections = 0
    for name, filling, selections in (
        ("split_train72", pattern, split(pattern, n_chunk=4)),
        ("explicit_selection_control", pattern, direct),
        ("occupied_zero_control", occupied_zero, split(occupied_zero, n_chunk=4)),
        ("single_chunk_control", pattern, split(pattern, n_chunk=1)),
    ):
        rejected = []
        slots_by_rank = []
        all_slots = []
        for rank, selection in enumerate(selections):
            np.random.seed(12345)
            try:
                particles = xp.generate_matched_gaussian_multibunch_beam(
                    **{keyword: filling}, bunch_selection=selection,
                    bunch_num_particles=per_bunch, bunch_intensity_particles=2.3e11,
                    nemitt_x=2e-6, nemitt_y=2e-6, sigma_z=0.08,
                    line=line, bucket_length=spacing / 10, bunch_spacing_buckets=10,
                    _context=context,
                )
            except ValueError as error:
                if str(error) != "`bunch_selection` contains an index outside the filled bunches":
                    raise
                rejected.append((rank, str(error)))
                slots_by_rank.append(None)
                continue
            # Each center is zeta = -slot * spacing; the observed random
            # displacement is under a quarter spacing, so nearest-slot labels
            # have an unambiguous integer interpretation.
            slots = np.rint(-particles.zeta / spacing).astype(int)
            assert np.max(np.abs(particles.zeta + slots * spacing)) < spacing / 4
            assert np.all(particles.state == 1)
            all_slots.extend(slots.tolist())
            slots_by_rank.append(slots[::per_bunch].tolist())
        counts = {int(slot): all_slots.count(int(slot)) for slot in np.flatnonzero(filling)}
        wrong_counts = {slot: count for slot, count in counts.items() if count != per_bunch}
        if name == "split_train72":
            primary_rejections = len(rejected)
        else:
            assert not rejected and not wrong_counts
        first_slots = [None if slots is None else slots[:2] for slots in slots_by_rank]
        print(f"CASE {name}: observed_rejected_ranks={rejected} "
              f"generated_particles={len(all_slots)} wrong_slot_counts={wrong_counts} "
              f"first_two_slots_per_rank={first_slots}; "
              f"expected_rejected_ranks=[] generated_particles={72 * per_bunch} "
              "wrong_slot_counts={}; derivation=72 occupied slots, "
              f"{per_bunch} particles per slot; "
              f"match={not rejected and not wrong_counts}")

    slicer_results = []
    for name, filling in (("leading_empty", pattern), ("occupied_zero", occupied_zero)):
        try:
            xf.UniformBinSlicer(
                **{keyword: filling}, zeta_range=(-0.4, 0.4), num_slices=4,
                bunch_spacing_zeta=spacing, _context=context,
            )
            outcome = "accepted"
        except (ValueError, AssertionError) as error:
            if str(error) != "First slot must be filled":
                raise
            outcome = f"{type(error).__name__}: {error}"
        slicer_results.append((name, outcome))
    print(f"CASE slicer_scope_control: observed={slicer_results}; "
          "expected=leading_empty rejected with 'First slot must be filled', "
          "occupied_zero accepted; derivation=explicit UniformBinSlicer source precondition")
    libraries = sorted({line.split()[-1] for line in Path("/proc/self/maps").read_text().splitlines()
                        if "/xsuite/lib/" in line and ".so" in line})
    assert libraries, "No prebuilt kernel loaded"
    print(f"KERNEL_LIBRARIES {libraries}")
    print("DEFECT REPRODUCED" if primary_rejections else "NOT REPRODUCED")


if __name__ == "__main__":
    main()
