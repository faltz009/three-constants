#!/usr/bin/env python3
"""Exact invariant and numerical checks for the Furey/Shape spectral bridge.

The script uses only the Python standard library.  The integer data are read
from the post-Higgs charge operator

    Q = (1/3) P_O2 + P_H2 + P_C

on Furey's eight-complex-dimensional carrier V.  The projector ranks are
3, 1, and 1.  Consequently

    tau = Tr_C(Q) = 3,
    r   = rank_C(Q) = 5,
    d   = dim_C(V) = 8.

These three invariants reproduce the integer structure of alpha, the proton,
and the Planck/electron hierarchy.  The script also checks the S^4 spectral
normalization and the multiplication-algebra counts in the heavy sector.
"""

from fractions import Fraction
import math


# CODATA 2022, https://physics.nist.gov/cuu/pdf/all.pdf
# Only used for comparison. G fixes the measured log ratio.
ALPHA_INV_MEASURED = 137.035999177
ALPHA_INV_UNC = 0.000000021
PROTON_RATIO_MEASURED = 1836.152673426
PROTON_RATIO_UNC = 0.000000032
G_MEASURED = 6.67430e-11
G_UNC = 0.00015e-11
ELECTRON_MASS = 9.1093837139e-31
PLANCK_ELECTRON_LOG_MEASURED = math.log(
    math.sqrt(6.62607015e-34 * 299792458 / (2*math.pi*G_MEASURED)) / ELECTRON_MASS
)
SIN2_THETA_W = 0.223044624


def zeta5(terms=100_000):
    """Return zeta(5); the omitted tail is below 3e-21."""
    return math.fsum(1.0 / n**5 for n in range(1, terms + 1))


def ppm(predicted, measured):
    return (predicted / measured - 1.0) * 1_000_000.0


def endpoint_trace(charges):
    """Trace of X ↦ X + (QX+XQ)/2 in a charge eigenbasis."""
    return sum(1 + (i+j)*Fraction(1, 2) for i in charges for j in charges)


def inverse_coupling(bare, ratio, trace, quadratic, cubic):
    """Iterate from the bare value, as in the one-page paper."""
    x = bare
    for _ in range(4):
        x = bare - (math.log(ratio) + quadratic/x**2 + cubic/x**3)/(trace*math.pi)
    return x


def main():
    # Spectrum of Furey's post-Higgs Q on V_C:
    # O triplet, surviving H line, C line, and three neutral directions.
    q_spectrum = (
        Fraction(1, 3),
        Fraction(1, 3),
        Fraction(1, 3),
        Fraction(1, 1),
        Fraction(1, 1),
        Fraction(0, 1),
        Fraction(0, 1),
        Fraction(0, 1),
    )
    y_spectrum = (
        Fraction(1, 3),
        Fraction(1, 3),
        Fraction(1, 3),
        Fraction(1, 2),
        Fraction(1, 2),
        Fraction(1, 1),
        Fraction(0, 1),
        Fraction(0, 1),
    )

    d = len(q_spectrum)
    tau = sum(q_spectrum)
    rank_q = sum(value != 0 for value in q_spectrum)
    trace_y = sum(y_spectrum)
    rank_y = sum(value != 0 for value in y_spectrum)

    assert d == 8
    assert tau == 3
    assert rank_q == 5
    assert trace_y == 3
    assert rank_y == 6
    assert tau / d == Fraction(3, 8)
    assert trace_y / d == Fraction(3, 8)

    # Multiplication-algebra dimensions from Furey's centralizers.
    dim_end_c_v = d * d
    dim_g_sm = 8 + 3 + 1
    dim_g_le = 8 + 1
    dim_delta_sm = 1 + 9 + 4 + 1
    dim_delta_le = 1 + 9 + 1 + 1 + 1
    dim_im_o = 7
    dim_h_real = 4
    dim_v_real = 2 * d
    broken_generators = dim_g_sm - dim_g_le

    assert dim_end_c_v == 64
    assert dim_g_sm == 12
    assert dim_g_le == 9
    assert dim_delta_sm == 15
    assert dim_delta_le == 13
    assert broken_generators == 3

    tau_f = float(tau)
    rank_f = float(rank_q)
    d_f = float(d)
    z5 = zeta5()

    # Bare and one-loop electromagnetic coupling.
    alpha_bare_inv = tau_f**2 * math.pi**rank_q / math.e**tau_f
    qed_scale_ratio = (tau_f / 2.0) ** 2
    alpha_one_loop_inv = (
        alpha_bare_inv
        - math.log(qed_scale_ratio) / (tau_f * math.pi)
    )
    alpha_endomorphic_inv = inverse_coupling(
        alpha_bare_inv, qed_scale_ratio, tau_f, dim_end_c_v, 0
    )
    alpha_third_order_count = endpoint_trace(q_spectrum)
    assert alpha_third_order_count == d*(d+tau) == 88
    alpha_third_order_inv = inverse_coupling(
        alpha_bare_inv, qed_scale_ratio, tau_f, dim_end_c_v, alpha_third_order_count
    )
    alpha = 1.0 / alpha_third_order_inv
    # Gaussian factor on the five nonzero charge directions.
    volume = math.prod(math.pi/math.exp(q) for q in q_spectrum if q)
    assert math.isclose(tau_f**2 * volume, alpha_bare_inv, rel_tol=2e-15)

    # Proton: bare Q support volume and the two correction routes.
    proton_bare = 2.0 * tau_f * math.pi**rank_q
    s4_top_zeta5 = z5 / tau_f
    proton_spectral = proton_bare + s4_top_zeta5 / (2.0 * rank_f)
    proton_electromagnetic = proton_bare * math.exp(
        alpha**2 / math.sqrt(d_f)
    )

    # Gravity: normalized charge trace, aggregated spectral correction,
    # and the post-Higgs endomorphism-channel correction.
    gravity_tree = (tau_f / d_f) * alpha_bare_inv
    gravity_spectral = z5 / (2.0 * rank_f)
    gravity_base = gravity_tree + gravity_spectral
    gravity_channel_count = dim_end_c_v - broken_generators
    gravity_second_order = gravity_channel_count * alpha**2
    gravity_improved = gravity_base + gravity_second_order
    gravity_log_residual = (
        PLANCK_ELECTRON_LOG_MEASURED - gravity_improved
    )
    gravity_relative_ppm = (
        math.expm1(2.0 * gravity_log_residual) * 1_000_000.0
    )
    gravity_third_order_count = -2 * rank_q
    gravity_third_order = (
        gravity_improved + gravity_third_order_count * alpha**3
    )
    gravity_third_log_residual = (
        PLANCK_ELECTRON_LOG_MEASURED - gravity_third_order
    )
    gravity_third_relative_ppm = (
        math.expm1(2.0 * gravity_third_log_residual) * 1_000_000.0
    )

    # Regression check against the published precision of the one-page table.
    assert f"{alpha_third_order_inv:.9f}" == "137.035999109"
    assert f"{proton_spectral:.9f}" == "1836.152672970"
    assert f"{gravity_third_order:.8f}" == "51.52783974"
    assert round(gravity_third_relative_ppm, 3) == 0.508

    # Heavy-sector bare coefficients: exact multiplication-algebra counts
    # discovered by comparing the existing pi^7 family to Furey's carrier.
    heavy_coefficients = {
        "top": dim_im_o * dim_v_real,
        "W": dim_end_c_v - dim_g_sm,
        "Z": dim_end_c_v - rank_q,
        "Higgs": dim_g_le * dim_g_le,
    }
    assert heavy_coefficients == {
        "top": 112,
        "W": 52,
        "Z": 59,
        "Higgs": 81,
    }

    # Multiplicative one-loop coefficients.
    kappa = {
        "top": Fraction(2, 3),
        "W": Fraction(dim_h_real, int(tau)),
        "Higgs": Fraction(dim_delta_le, d),
    }
    lambda_z = Fraction(dim_im_o, dim_g_sm)
    kappa_z = float(kappa["W"]) - float(lambda_z) * SIN2_THETA_W
    extracted = {
        "top": 0.652012858,
        "W": 1.295012119,
        "Z": 1.203927825,
        "Higgs": 1.624995931,
    }

    print("== Furey charge invariants ==")
    print(f"Q spectrum: {q_spectrum}")
    print(f"Tr(Q)={tau}, rank(Q)={rank_q}, dim_C(V)={d}")
    print(f"Tr(Q)/dim_C(V)={tau / d}")
    print(f"Tr(Y)={trace_y}, rank(Y)={rank_y}")
    print()

    print("== Alpha ==")
    print(f"bare invariant       {alpha_bare_inv:.15f}")
    print(f"one-loop invariant   {alpha_one_loop_inv:.15f}")
    print(f"one-loop residual    {ppm(alpha_one_loop_inv, ALPHA_INV_MEASURED):+.6f} ppm")
    print(f"64-channel invariant {alpha_endomorphic_inv:.15f}")
    print(f"64-channel residual  {ppm(alpha_endomorphic_inv, ALPHA_INV_MEASURED):+.6f} ppm")
    print(
        "third-order count    "
        f"dim(V)*(dim(V)+Tr(Q)) = {alpha_third_order_count}"
    )
    print(f"third-order invariant {alpha_third_order_inv:.15f}")
    print(f"third-order residual  {ppm(alpha_third_order_inv, ALPHA_INV_MEASURED):+.9f} ppm")
    print()

    print("== S4/proton spectral bridge ==")
    print(f"top zeta(5) term     zeta(5)/Tr(Q) = {s4_top_zeta5:.15f}")
    print(f"normalization        2*rank(Q) = {2 * rank_q}")
    print(f"proton denominator   2*Tr(Q)*rank(Q) = {2 * tau * rank_q}")
    print(f"proton spectral      {proton_spectral:.15f}")
    print(f"proton residual      {proton_spectral - PROTON_RATIO_MEASURED:+.12e}")
    print(f"proton EM            {proton_electromagnetic:.15f}")
    print(f"proton EM residual   {proton_electromagnetic - PROTON_RATIO_MEASURED:+.12e}")
    print()

    print("== Gravity ==")
    print(f"tree coefficient     Tr(Q)/dim_C(V) = {tau / d}")
    print(f"tree                 {gravity_tree:.15f}")
    print(f"spectral correction  zeta(5)/(2*rank(Q)) = {gravity_spectral:.15f}")
    print(f"base                 {gravity_base:.15f}")
    print(
        "second-order count   "
        f"dim End_C(V) - (dim gSM - dim gLE) = {gravity_channel_count}"
    )
    print(f"improved             {gravity_improved:.15f}")
    print(f"log residual         {gravity_log_residual:+.12e}")
    print(f"implied G residual   {gravity_relative_ppm:+.6f} ppm")
    print(
        "third-order count    "
        f"-2*rank(Q) = {gravity_third_order_count}"
    )
    print(f"third-order improved {gravity_third_order:.15f}")
    print(f"third-order log res  {gravity_third_log_residual:+.12e}")
    print(f"third-order G res    {gravity_third_relative_ppm:+.6f} ppm")
    print()

    print("== What the measurements resolve ==")
    print(f"CODATA 2022 H = {PLANCK_ELECTRON_LOG_MEASURED:.12f}")
    print(f"G relative standard uncertainty = {G_UNC/G_MEASURED*1e6:.4f} ppm")
    for c in (gravity_third_order_count, 0, -gravity_third_order_count):
        model = gravity_improved + c*alpha**3
        delta = math.expm1(2*(PLANCK_ELECTRON_LOG_MEASURED-model))
        print(f"gravity cubic {c:+3d}   H={model:.12f}   G residual {delta*1e6:+.6f} ppm")
    # Invert the truncated series for comparison *after* the forward calculation.
    def inferred_cubic(x):
        return (tau_f*math.pi*(alpha_bare_inv-x) - math.log(qed_scale_ratio)
                - dim_end_c_v/x**2)*x**3
    for year, x in [(2018, 137.035999084), (2022, ALPHA_INV_MEASURED)]:
        error = (inferred_cubic(x-ALPHA_INV_UNC)-inferred_cubic(x+ALPHA_INV_UNC))/2
        print(f"CODATA {year}, fixed quadratic 64: inferred cubic {inferred_cubic(x):.4f} +/- {error:.4f}")
    print()

    print("== Heavy sector ==")
    for particle, coefficient in heavy_coefficients.items():
        print(f"{particle:<6} bare coefficient = {coefficient}")
    print(f"kappa_top   = {kappa['top']} ({float(kappa['top']):.9f}), extracted {extracted['top']:.9f}")
    print(f"kappa_W     = {kappa['W']} ({float(kappa['W']):.9f}), extracted {extracted['W']:.9f}")
    print(f"kappa_Higgs = {kappa['Higgs']} ({float(kappa['Higgs']):.9f}), extracted {extracted['Higgs']:.9f}")
    print(
        f"lambda_Z    = {lambda_z} ({float(lambda_z):.9f}); "
        f"kappa_Z={kappa_z:.9f}, extracted {extracted['Z']:.9f}"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable checks")
    main()
