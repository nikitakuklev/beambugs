# OPT-47: Subtracting an unsigned integer or signed typemin from a TPS wraps around
#
# `GTPSA.sub!(c::TPSType, a::TPSType, v)` delegates to `add!(c, a, -v)`, negating `v` in its own
# integer type before converting to `Float64` or `ComplexF64`. Subtracting an unsigned integer or
# the minimum value of a signed integer type from a real or complex `TPS` therefore wraps around
# silently across `-`, `GTPSA.sub!`, `TPSAInterface.sub!`, and `@FastTPSA`: for `t = 2 + x`,
# `t - 0x01` has scalar part `257.0` instead of `1.000`, `t - UInt16(1)` gives `6.554e4`,
# `t - UInt64(1)` gives `1.845e19`, `t - typemin(Int8)` gives `−126.0` instead of `130.0`, and
# `t - typemin(Int64)` gives `−9.223e18` instead of `9.223e18`, while higher-order coefficients
# remain unchanged. Addition (`t + 0x01`), reversed subtraction (`0x05 - t`), ordinary signed
# subtraction (`t - 1`, `t - true`), and Base `Float64` subtraction (`2.0 - 0x01`,
# `2.0 - typemin(Int8)`) are exact.
#
# Imports `GTPSA` and `TPSAInterface` directly. Evaluates real and complex TPS subtraction against
# Base `Float64` / `ComplexF64` arithmetic across unsigned types (`UInt8`, `UInt16`, `UInt32`,
# `UInt64`) and signed `typemin` values (`Int8`, `Int64`) via `-`, `GTPSA.sub!`,
# `TPSAInterface.sub!`, and `@FastTPSA`, alongside passing addition, reversed-subtraction, and
# signed-integer controls.
using GTPSA, Printf
import TPSAInterface as TI

function main()
    println("GTPSA ", pkgversion(GTPSA), ", TPSAInterface ", pkgversion(TI), ", Julia ", VERSION)

    d = Descriptor(2, 3)
    x, p = vars(d)
    t = 2.0 + x + 0.5 * p^2
    ct = complex(t)

    # --- Defect: unsigned integers and signed typemin wrap around on negation ---
    wrap_cases = (
        ("0x01",           0x01),
        ("UInt16(1)",      UInt16(1)),
        ("UInt32(1)",      UInt32(1)),
        ("UInt64(1)",      UInt64(1)),
        ("typemin(Int8)",  typemin(Int8)),
        ("typemin(Int64)", typemin(Int64)),
    )

    real_wrap_ok = true
    for (label, u) in wrap_cases
        r = t - u
        base_exact = 2.0 - u
        wrapped_model = 2.0 + Float64(-u)
        higher_unchanged = (r[1] == 1.0 && r[2] == 0.0 && r[[0, 2]] == 0.5)
        is_wrapped = (r[0] == wrapped_model) && (r[0] != base_exact) && higher_unchanged
        real_wrap_ok &= is_wrapped
        @printf("DEFECT  t - %-14s => scalar=%-14.4g expected(Base)=%-14.4g wrapped(2+(-u))=%-14.4g coeff_x=%.1f\n",
                label, r[0], base_exact, wrapped_model, r[1])
    end

    # Same defect through GTPSA.sub!, TPSAInterface.sub!, @FastTPSA, and ComplexTPS64
    c_gtpsa = zero(t)
    GTPSA.sub!(c_gtpsa, t, 0x01)
    c_ti = zero(t)
    TI.sub!(c_ti, t, 0x01)
    c_fast = TI.@FastTPSA t - 0x01
    c_cplx_u8 = ct - 0x01
    c_cplx_i8 = ct - typemin(Int8)

    paths_ok = (c_gtpsa[0] == 257.0 && c_ti[0] == 257.0 && c_fast[0] == 257.0 &&
                c_cplx_u8[0] == 257.0 + 0.0im && c_cplx_i8[0] == -126.0 + 0.0im)
    @printf("DEFECT  GTPSA.sub!(c, t, 0x01): scalar=%.1f  TI.sub!(c, t, 0x01): scalar=%.1f  @FastTPSA(t - 0x01): scalar=%.1f (expected 1.0)\n",
            c_gtpsa[0], c_ti[0], c_fast[0])
    @printf("DEFECT  complex(t) - 0x01: scalar=%.1f+%.1fim (expected 1.0+0.0im); complex(t) - typemin(Int8): scalar=%.1f+%.1fim (expected 130.0+0.0im)\n",
            real(c_cplx_u8[0]), imag(c_cplx_u8[0]), real(c_cplx_i8[0]), imag(c_cplx_i8[0]))

    # --- Passing controls ---
    r_add = t + 0x01
    r_rev = 0x05 - t
    r_int = t - 1
    r_bool = t - true
    base_u8 = 2.0 - 0x01
    base_i8 = 2.0 - typemin(Int8)
    ctrl_ok = (r_add[0] == 3.0 && r_add[1] == 1.0 &&
               r_rev[0] == 3.0 && r_rev[1] == -1.0 &&
               r_int[0] == 1.0 && r_bool[0] == 1.0 &&
               base_u8 == 1.0 && base_i8 == 130.0)
    @printf("CONTROL t + 0x01=%.1f  0x05 - t=%.1f (x_coeff=%.1f)  t - 1=%.1f  t - true=%.1f  Base(2.0 - 0x01)=%.1f  Base(2.0 - typemin(Int8))=%.1f\n",
            r_add[0], r_rev[0], r_rev[1], r_int[0], r_bool[0], base_u8, base_i8)

    println(real_wrap_ok && paths_ok && ctrl_ok ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
end

main()
