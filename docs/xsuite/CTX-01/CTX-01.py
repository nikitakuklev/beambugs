"""CTX-01: CPU linked-array views bypass dependent-state updates

Writing through a shared CPU view of `Particles.delta` changes the relative momentum deviation δ
without updating the dependent energy and momentum fields, leaving tracked coordinates inconsistent.
Setting a 1 GeV/c proton to δ = 0.3 through a slice view and tracking a 1.7 m expanded drift with
normalized horizontal momentum `px` = 0.0008 gives x = 1.360 mm against 1.046 mm from relativistic
kinematics. Strided views, NumPy `out=` writes, aliased in-place updates, `.fill`, and `.put` also
bypass updates on `delta`, `ptau`, and `pzeta`, and slices of read-only arrays such as `rpp` accept
writes. Direct indexed and in-place assignments on the particle attribute (`p.delta[...]`,
`p.delta += ...`) update the dependent fields consistently.

The script sets δ = 0.3 on the second of four 1 GeV/c protons with `px` = 0.0008 through five paths
(direct indexed assignment, a slice view, a strided view, a universal function with `out=`, and an
aliased in-place add) and tracks each through a 1.7 m expanded drift. It compares the resulting
`rpp`, `ptau` and x with 1/(1 + δ), the relativistic mass-shell value of `ptau` and L·`px`/(1 + δ);
direct assignment is the control. It also writes through a slice of the read-only `rpp` array,
where direct indexing raises `ValueError`.
"""

from _prebuilt import CTX, identity, kernels, np, particles, report, xt

identity()
cases = {}
drift = xt.Drift(_context=CTX, length=1.7, model="expanded")
for mode in ("direct", "view", "strided_view", "ufunc_out", "aliased_inplace"):
    p = particles(delta=[0.0, 0.0, 0.0, 0.0], px=[0.0008] * 4)
    if mode == "direct":
        p.delta[1] = 0.3
    elif mode == "view":
        view = p.delta[1:]
        print(
            "VIEW",
            type(view).__name__,
            "mode=",
            view.mode,
            "shares_memory=",
            np.shares_memory(view, p.delta),
        )
        view[0] = 0.3
    elif mode == "strided_view":
        p.delta[1::2][0] = 0.3
    elif mode == "ufunc_out":
        increments = np.array([0.0, 0.3, 0.0, 0.0])
        np.add(p.delta, increments, out=p.delta)
    else:
        alias = p.delta
        alias += [0.0, 0.3, 0.0, 0.0]
    np.testing.assert_array_equal(p.delta, [0.0, 0.3, 0.0, 0.0])
    expected_rpp = 1 / 1.3
    # Rationalized relativistic energy conversion, independent of Xtrack setter.
    beta0 = 1e9 / np.hypot(1e9, p.mass0)
    u = beta0**2 * 0.3 * 2.3
    expected_ptau = beta0 * 0.3 * 2.3 / (np.sqrt(1 + u) + 1)
    expected_x = 1.7 * 0.0008 / 1.3
    rpp, ptau = float(p.rpp[1]), float(p.ptau[1])
    drift.track(p)
    print(
        mode,
        f"rpp={rpp:.17g} expected={expected_rpp:.17g}",
        f"ptau={ptau:.17g} expected={expected_ptau:.17g}",
        f"x={p.x[1]:.17g} expected={expected_x:.17g}",
    )
    if mode == "direct":
        np.testing.assert_allclose(rpp, expected_rpp, rtol=2e-15, atol=0)
        np.testing.assert_allclose(ptau, expected_ptau, rtol=3e-15, atol=0)
        np.testing.assert_allclose(p.x[1], expected_x, rtol=2e-15, atol=0)
    else:
        cases[mode + " rpp,ptau,x"] = (
            [rpp, ptau, p.x[1]],
            [expected_rpp, expected_ptau, expected_x],
        )

# Read-only control: a sliced view of `rpp` also loses the array's read-only mode.
p = particles(delta=[0.0, 0.0])
try:
    p.rpp[1] = 0.5
except ValueError as exc:
    print("READONLY direct:", str(exc))
else:
    raise AssertionError("Readonly direct control did not reject mutation")
try:
    p.rpp[1:][0] = 0.5
except ValueError:
    pass  # A view that enforces the read-only contract leaves rpp unchanged.
print("READONLY sliced:", p.rpp, "delta=", p.delta)
cases["read-only view rpp,delta"] = ([p.rpp[1], p.delta[1]], [1.0, 0.0])
kernels()
report(cases, rtol=4e-15, atol=0)
