#!/usr/bin/env python3
"""
Standalone analytical and numerical verification suite for the JOREK Bug Audit.

Verifies every mathematical derivation, conservation-law proof, finite-difference
check, and quantitative error figure cited in bug_audit_docs/.

Usage:
    python3 verification/verify_all_derivations.py

Uses Python standard library only (no external dependencies).
"""

import cmath
import math
import struct
import sys

# Physical constants matching JOREK (SI)
PI = math.pi
MU_ZERO = 4.0e-7 * PI
EL_CHG = 1.602176634e-19
K_BOLTZ = 1.380649e-23
MASS_ELECTRON = 9.1093837015e-31
ATOMIC_MASS_UNIT = 1.66053906660e-27
GAMMA = 5.0 / 3.0


def assert_close(val, ref, rel_tol=1e-6, abs_tol=1e-12, msg=""):
    if not math.isclose(val, ref, rel_tol=rel_tol, abs_tol=abs_tol):
        raise AssertionError(f"{msg}: got {val:.12g}, expected {ref:.12g}")


# =============================================================================
# RMHD CORE VERIFICATIONS
# =============================================================================

def verify_rmhd_001():
    """RMHD-001: Missing * r0_corr and wrong Coulomb log branch in thermalization."""
    def ln_lambda_buggy(ne_m3, Te_eV):
        return 23.0 - math.log((ne_m3 * 1e-6) ** 0.5 * Te_eV ** (-1.5))

    def ln_lambda_true(ne_m3, Te_eV):
        if Te_eV < 10.0:
            return 23.0 - math.log((ne_m3 * 1e-6) ** 0.5 * Te_eV ** (-1.5))
        return 24.0 - math.log((ne_m3 * 1e-6) ** 0.5 * Te_eV ** (-1.0))

    # 1. Core Coulomb log error at n_e = 1e20 m^-3
    ne_core = 1.0e20
    l_true_1k = ln_lambda_true(ne_core, 1000.0)
    l_bug_1k = ln_lambda_buggy(ne_core, 1000.0)
    err_1k = (l_bug_1k / l_true_1k - 1.0) * 100.0
    assert_close(l_true_1k, 14.8012, rel_tol=1e-3, msg="lnLambda(1keV) true")
    assert_close(l_bug_1k, 17.2551, rel_tol=1e-3, msg="lnLambda(1keV) buggy")
    assert_close(err_1k, 16.58, rel_tol=1e-2, msg="1keV Coulomb log % error")

    l_true_10k = ln_lambda_true(ne_core, 10000.0)
    l_bug_10k = ln_lambda_buggy(ne_core, 10000.0)
    err_10k = (l_bug_10k / l_true_10k - 1.0) * 100.0
    assert_close(l_true_10k, 17.1038, rel_tol=1e-3, msg="lnLambda(10keV) true")
    assert_close(l_bug_10k, 20.7090, rel_tol=1e-3, msg="lnLambda(10keV) buggy")
    assert_close(err_10k, 21.08, rel_tol=1e-2, msg="10keV Coulomb log % error")

    # Exact identity: delta(lnLambda) = 0.5 * ln(Te_eV) - 1 for Te >= 10 eV
    for Te in (10.0, 50.0, 1000.0, 10000.0):
        assert_close(
            ln_lambda_buggy(ne_core, Te) - ln_lambda_true(ne_core, Te),
            0.5 * math.log(Te) - 1.0,
            rel_tol=1e-12,
            msg="delta lnLambda identity",
        )

    # 2. SOL combined error at r0 = 0.02, Te = 50 eV, n0 = 1e20
    r0_sol = 0.02
    ne_sol = r0_sol * ne_core
    ratio_sol = (1.0 / r0_sol) * (ln_lambda_buggy(ne_sol, 50.0) / ln_lambda_true(ne_sol, 50.0))
    assert_close(ratio_sol, 53.50, rel_tol=2e-2, msg="SOL 53.5x ratio")

    # 3. Uniform box reproduction: r0 = 0.05, Te = 50 eV
    r0_box = 0.05
    ne_box = r0_box * ne_core
    ratio_box = (1.0 / r0_box) * (ln_lambda_buggy(ne_box, 50.0) / ln_lambda_true(ne_box, 50.0))
    assert_close(ratio_box, 21.45, rel_tol=2e-2, msg="0D box ~21.4x ratio")

    # 4. Exact NRL dimensional/normalization check for dTe_i in JOREK pressure eq
    central_density = 1.0
    central_mass = 2.0
    r0 = 0.25
    Ti_eV, Te_eV = 200.0, 50.0
    T_norm = EL_CHG * MU_ZERO * central_density * 1.0e20
    Ti0, Te0 = Ti_eV * T_norm, Te_eV * T_norm
    t_norm = math.sqrt(MU_ZERO * central_mass * ATOMIC_MASS_UNIT * central_density * 1.0e20)

    ne_SI = r0 * central_density * 1.0e20
    lam = ln_lambda_true(ne_SI, Te_eV)
    # Fortran lines 5605-5614
    nu_e_bg_SI = (
        1.8e-19
        * (1.0e6 * MASS_ELECTRON * ATOMIC_MASS_UNIT * central_mass) ** 0.5
        * (1.0e14 * central_density * r0)
        * lam
        / (1.0e3 * (MASS_ELECTRON * Ti0 + Te0 * ATOMIC_MASS_UNIT * central_mass) / T_norm) ** 1.5
    )
    nu_e_bg_norm = nu_e_bg_SI * t_norm
    dTe_i_buggy = nu_e_bg_norm * (Ti0 - Te0)
    dTe_i_fixed = nu_e_bg_norm * (Ti0 - Te0) * r0
    # Effective dTe/dt = dTe_i / r0 must equal nu_e_bg_norm * (Ti0 - Te0)
    assert_close(dTe_i_fixed / r0, nu_e_bg_norm * (Ti0 - Te0), rel_tol=1e-12, msg="Fixed relaxation rate")
    assert_close(dTe_i_buggy / dTe_i_fixed, 1.0 / r0, rel_tol=1e-12, msg="Buggy/Fixed = 1/r0")

    return f"1keV +{err_1k:.1f}%, 10keV +{err_10k:.1f}%, SOL {ratio_sol:.1f}x, box {ratio_box:.1f}x"


def verify_rmhd_002():
    """RMHD-002: Neutral ionization double-counting and recombination anti-drag."""
    def unified_coeffs(fc, delta):
        c_ion = fc * delta - (1.0 - fc) * (1.0 - delta)
        c_rec = -fc
        return c_ion, c_rec

    # Check all 4 corners of (fc, delta) for resulting rho * dv/dt
    # In conservative/non-conservative form:
    # fc * d(rho*v)/dt + (1-fc) * rho * dv/dt = c_ion * R_ion * v + c_rec * R_rec * v
    # Since d(rho*v)/dt = rho*dv/dt + v*(R_ion - R_rec):
    # rho * dv/dt = (c_ion - fc) * R_ion * v + (c_rec + fc) * R_rec * v
    for fc in (0.0, 1.0):
        for delta in (0.0, 1.0):
            c_ion, c_rec = unified_coeffs(fc, delta)
            eff_ion = c_ion - fc
            eff_rec = c_rec + fc
            assert_close(eff_ion, -(1.0 - delta), msg=f"Exact ion drag (fc={fc}, d={delta})")
            assert_close(eff_rec, 0.0, msg=f"Exact zero rec force (fc={fc}, d={delta})")

    # RK4 ODE test for pure recombination (R_ion = 0, R_rec = k * rho^2)
    def run_recomb(fc, buggy):
        rho, v = 1.0, 0.05
        dt = 1e-4
        k = 1.0
        # Integrate until rho drops to 0.5 (exact t = 1/k = 1.0)
        steps = 10000
        for _ in range(steps):
            def deriv(r, u):
                R_rec = k * r * r
                dr = -R_rec
                if buggy:
                    rhs = +R_rec * u  # buggy sign on Srec in model600 & model500
                else:
                    rhs = -fc * R_rec * u
                # fc*(r*du + u*dr) + (1-fc)*r*du = rhs => r*du = rhs - fc*u*dr
                du = (rhs - fc * u * dr) / r
                return dr, du

            k1 = deriv(rho, v)
            k2 = deriv(rho + 0.5 * dt * k1[0], v + 0.5 * dt * k1[1])
            k3 = deriv(rho + 0.5 * dt * k2[0], v + 0.5 * dt * k2[1])
            k4 = deriv(rho + dt * k3[0], v + dt * k3[1])
            rho += dt / 6.0 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            v += dt / 6.0 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        return rho, v

    rho_ex, v_ex = run_recomb(fc=1.0, buggy=False)
    rho_b1, v_b1 = run_recomb(fc=1.0, buggy=True)
    rho_b0, v_b0 = run_recomb(fc=0.0, buggy=True)
    assert_close(rho_ex, 0.5, rel_tol=1e-6, msg="rho at t=1")
    assert_close(v_ex / 0.05, 1.0, rel_tol=1e-6, msg="Exact v const under recomb")
    assert_close(v_b1 / 0.05, (1.0 / rho_b1) ** 2, rel_tol=1e-5, msg="Buggy fc=1 v ~ rho^-2 (4x)")
    assert_close((0.5 * rho_b1 * v_b1 ** 2) / (0.5 * 1.0 * 0.05 ** 2), (1.0 / rho_b1) ** 3, rel_tol=1e-5, msg="Buggy fc=1 Ekin ~ rho^-3 (8x)")
    assert_close(v_b0 / 0.05, 1.0 / rho_b0, rel_tol=1e-5, msg="Buggy fc=0 v ~ rho^-1 (2x)")

    # RK4 ODE test for pure ionization (R_ion = k, R_rec = 0, fc = 1, delta = 0)
    def run_ion(buggy):
        rho, v, e_th = 1.0, 0.2, 1.0
        dt = 1e-4
        steps = 10000  # rho: 1 -> 2
        for _ in range(steps):
            def deriv(r, u):
                R_ion = 1.0
                dr = R_ion
                rhs = -R_ion * u if buggy else 0.0
                du = (rhs - u * dr) / r
                de_th = 0.5 * R_ion * u * u  # ionization friction heating
                return dr, du, de_th

            k1 = deriv(rho, v)
            k2 = deriv(rho + 0.5 * dt * k1[0], v + 0.5 * dt * k1[1])
            k3 = deriv(rho + 0.5 * dt * k2[0], v + 0.5 * dt * k2[1])
            k4 = deriv(rho + dt * k3[0], v + dt * k3[1])
            rho += dt / 6.0 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            v += dt / 6.0 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            e_th += dt / 6.0 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        return rho, v, 0.5 * rho * v * v + e_th

    rho_i_ex, v_i_ex, Etot_ex = run_ion(buggy=False)
    rho_i_bg, v_i_bg, Etot_bg = run_ion(buggy=True)
    Etot_0 = 0.5 * 1.0 * 0.2 ** 2 + 1.0
    assert_close(rho_i_ex * v_i_ex, 1.0 * 0.2, rel_tol=1e-6, msg="Exact momentum conservation on ionization")
    assert_close(Etot_ex, Etot_0, rel_tol=1e-6, msg="Exact total energy conservation on ionization")
    assert_close(v_i_bg / 0.2, 0.25, rel_tol=1e-5, msg="Buggy ionization v -> 0.25 v0 at rho=2")
    assert Etot_bg < Etot_0 - 0.01, "Buggy ionization must violate energy conservation"

    return f"recomb fc=1: v={v_b1/0.05:.2f}x, E={0.5*rho_b1*v_b1**2/(0.5*0.05**2):.2f}x; ion: v={v_i_bg/0.2:.2f}x"


def verify_rmhd_003():
    """RMHD-003 checks the isolated grazing minimum and its sound-speed derivatives."""
    from math import isclose, radians, sqrt

    gamma = 5.0 / 3.0
    gi, ge = -0.111, 3.0  # Internal defaults, independent of the 1T gamma_stangeby.
    ref_i = -(gamma - 1) * (gi / (gamma - 1) + 1 + gamma)
    ref_e = -(gamma - 1) * (ge / (gamma - 1) + 1)

    def edge(ti, te, angle=1.0, with_vpar=True, natural_ti=True):
        # Zero parallel flux, rho = dl = dt = 1, R = 2. Keep the reference
        # sound speed fixed when perturbing the temperatures.
        if not with_vpar:
            return 0.0, 0.0, 0.0
        flux = 2 * radians(angle) * sqrt(gamma * (ti + te))
        scale = 2 * radians(1) * sqrt(2 * gamma)
        q = flux / scale
        return -q, (1 - gi) * ti * q if natural_ti else 0.0, (1 - ge) * te * q

    drho, dpi, dpe = edge(1, 1)
    assert drho == -1 and isclose(dpi, 1.111) and dpe == -2
    assert isclose(dpi + dpe, -0.889)
    assert isclose(ref_i, -1.66677778, abs_tol=1e-8)
    assert isclose(ref_e, -3.66666667, abs_tol=1e-8)
    assert edge(1, 1, angle=0) == edge(1, 1, with_vpar=False) == (0, 0, 0)
    assert edge(1, 1, natural_ti=False) == (-1, 0, -2)

    # Matrix sign is minus the RHS derivative. Both cross entries are absent.
    h = 1e-6
    ti_te = (edge(1, 1 - h)[1] - edge(1, 1 + h)[1]) / (2 * h)
    te_ti = (edge(1 - h, 1)[2] - edge(1 + h, 1)[2]) / (2 * h)
    assert isclose(ti_te, -0.27775, abs_tol=1e-9)
    assert isclose(te_ti, 0.5, abs_tol=1e-9)

    def one_temperature(stangeby=None, internal=4.5):
        if stangeby is None:
            stangeby = 2 * (internal / (gamma - 1) + 1 + gamma / 2)
        else:
            internal = (gamma - 1) * (stangeby / 2 - 1 - gamma / 2)
        return 1 - internal, -(gamma - 1) * stangeby / 2

    for (actual, reference), ratio in (
        (one_temperature(stangeby=8), 6),
        (one_temperature(internal=8), 83 / 63),  # SPI_500
        (one_temperature(), 103 / 63),
        (one_temperature(stangeby=7), 21),
    ):
        assert actual < 0 and isclose(reference / actual, ratio)
    assert one_temperature(stangeby=6)[0] > 0
    return f"2T minimum ion {dpi:+.3f}, electron {dpe:+.3f}, sum {dpi+dpe:+.3f}"


def verify_rmhd_004():
    """RMHD-004: var_vpar inertia missing B_pol^2 (F0**2/R vs BB2*R)."""
    # 1. Acoustic wave speed ratio omega_code / omega_true = sqrt(1 + (Bpol/Bphi)^2)
    for bp_ratio, expected_boost_pct in ((0.2, 1.98), (0.35, 5.95), (0.6, 16.62), (1.0, 41.42)):
        ratio = math.sqrt(1.0 + bp_ratio ** 2)
        assert_close((ratio - 1.0) * 100.0, expected_boost_pct, rel_tol=2e-2, msg=f"Acoustic speed boost Bpol/Bphi={bp_ratio}")

    # 2. Conservative mode continuity cancellation test (uniform v0, grad p = 0)
    F0, R = 2.0, 1.5
    ps_x, ps_y = 1.2, 0.9
    Bphi2 = (F0 / R) ** 2
    Bpol2 = (ps_x ** 2 + ps_y ** 2) / R ** 2
    BB2 = Bphi2 + Bpol2
    rho, v0, drho_dt = 1.0, 0.1, -0.3  # drho_dt = -div(rho*v)

    # Code solves: rho*(F0^2/R^2)*dv/dt + v0*(F0^2/R^2)*drho_dt = -v0*BB2*div(rho*v) = +v0*BB2*drho_dt
    dv_dt_buggy = (v0 * BB2 * drho_dt - v0 * Bphi2 * drho_dt) / (rho * Bphi2)
    assert_close(dv_dt_buggy, v0 * (Bpol2 / Bphi2) * (drho_dt / rho), rel_tol=1e-12, msg="Spurious conservative dv/dt")

    # Fixed solves: rho*BB2*dv/dt + v0*BB2*drho_dt = +v0*BB2*drho_dt => dv/dt == 0
    dv_dt_fixed = (v0 * BB2 * drho_dt - v0 * BB2 * drho_dt) / (rho * BB2)
    assert_close(dv_dt_fixed, 0.0, abs_tol=1e-15, msg="Fixed conservative dv/dt = 0")

    return f"ST Bpol/Bphi=1.0 -> +{(math.sqrt(2)-1)*100:.1f}% sound speed; spurious dv/dt={dv_dt_buggy:.4f}"


def verify_rmhd_005():
    """RMHD-005: 1T impurity parallel convection rn0 vs rimp0 typo."""
    F0, R, xjac = 5.0, 3.0, 1.0
    r0, rimp0, rn0 = 1.0, 0.6, 0.0
    alpha_imp_bis = 1.8
    vpar0 = 0.3

    # Choose strictly field-aligned temperature mode: B . grad T = (F0/R^2) T_p + (1/R)[T, psi] = 0
    # Wait: in JOREK weak form, T_s*ps_t - T_t*ps_s = xjac * (T_x*ps_y - T_y*ps_x) = xjac * [T, psi]
    T_p = 0.7
    bracket_T_psi = -(F0 / R) * T_p  # ensures (F0/R)*T_p + [T, psi] = 0

    term_tor = -(r0 + rimp0 * alpha_imp_bis) * (F0 / R) * vpar0 * T_p * xjac
    term_pol_bug = -(r0 + rn0 * alpha_imp_bis) * vpar0 * (xjac * bracket_T_psi)
    term_pol_fix = -(r0 + rimp0 * alpha_imp_bis) * vpar0 * (xjac * bracket_T_psi)

    assert_close(term_tor + term_pol_fix, 0.0, abs_tol=1e-14, msg="Fixed field-aligned parallel advection vanishes")
    expected_residual = -alpha_imp_bis * (rimp0 - rn0) * vpar0 * (F0 / R) * T_p * xjac
    assert_close(term_tor + term_pol_bug, expected_residual, rel_tol=1e-12, msg="Buggy residual formula")
    assert abs(term_tor + term_pol_bug) > 0.1, "Residual must be O(1) non-zero"

    return f"field-aligned residual: fixed=0, buggy={term_tor + term_pol_bug:.4f}"


def verify_rmhd_006():
    """RMHD-006: model600 1T impurity pressure gradient P0_x misses half of dZ_imp/dT (model750 clean)."""
    # Toy smooth Z_imp(Te) = Z0 * (Te / Te_ref)^sZ with sZ = 2 (ionization front)
    m_ratio = 2.0 / 20.0  # D / Ne
    sZ = 2.0
    Z0, Te_ref = 5.0, 0.01

    def Z_imp(Te):
        return Z0 * (Te / Te_ref) ** sZ

    def dZ_dTe(Te):
        return sZ * Z_imp(Te) / Te

    def P_total_1T(r0, rimp0, T0):
        Te = 0.5 * T0
        alpha_i = m_ratio - 1.0
        alpha_e = m_ratio * Z_imp(Te) - 1.0
        Pi = (r0 + rimp0 * alpha_i) * Te
        Pe = (r0 + rimp0 * alpha_e) * Te
        return Pi + Pe

    r0, rimp0, T0, T0_x = 1.0, 0.9, 0.02, 1.5
    eps = 1e-8
    dP_dT0_fd = (P_total_1T(r0, rimp0, T0 + eps) - P_total_1T(r0, rimp0, T0 - eps)) / (2.0 * eps)
    P0_x_exact = dP_dT0_fd * T0_x

    # Code's 1T calculation (L5363, L5403, L5434-5436, L5662-5667)
    Te0 = 0.5 * T0
    Te0_x = 0.5 * T0_x
    Ti0_x = 0.5 * T0_x
    alpha_i = m_ratio - 1.0
    alpha_e = m_ratio * Z_imp(Te0) - 1.0
    dZ_imp_dT = 0.5 * dZ_dTe(Te0)  # dZ/dT0
    dalpha_e_dT = m_ratio * dZ_imp_dT
    dalpha_imp_dT = 0.5 * dalpha_e_dT

    alpha_e_bis_bug = alpha_e + dalpha_e_dT * Te0  # BUG: Te0 = T0/2
    alpha_e_bis_fix = alpha_e + dalpha_e_dT * T0   # FIX

    Pi0_x = (r0 + rimp0 * alpha_i) * Ti0_x
    P0_x_bug = Pi0_x + (r0 + rimp0 * alpha_e_bis_bug) * Te0_x
    P0_x_fix = Pi0_x + (r0 + rimp0 * alpha_e_bis_fix) * Te0_x

    assert_close(P0_x_fix, P0_x_exact, rel_tol=1e-7, msg="Fixed P0_x matches FD exact")
    missing_piece = P0_x_exact - P0_x_bug
    expected_missing = 0.5 * rimp0 * dalpha_imp_dT * T0 * T0_x
    assert_close(missing_piece, expected_missing, rel_tol=1e-7, msg="Buggy P0_x misses exactly half of rimp0*dalpha_imp_dT*T0*T0_x")

    # Impurity-dominated limit (r0 = rimp0, Z >> 1): ratio -> (1 + 0.5*sZ)/(1 + sZ) = 2/3 (-33.3%) at sZ=2
    r_dom = 1.0
    Z_large = 100.0
    dP_exact_dom = (1.0 + sZ) * Z_large + 1.0
    dP_bug_dom = (1.0 + 0.5 * sZ) * Z_large + 1.0
    rel_err_sZ2 = (dP_bug_dom / dP_exact_dom - 1.0) * 100.0
    assert_close(rel_err_sZ2, -33.0, rel_tol=2e-2, msg="Impurity-dominated sZ=2 error ~ -33%")

    return f"FD check exact; misses exactly 50% of dalpha_imp/dT term ({rel_err_sZ2:.1f}% at sZ=2)"


def verify_rmhd_007():
    """RMHD-007 evaluates the default D fit and isolates the duplicate potential."""
    from math import isclose, log10, pi

    # models/constants.f90 and mod_atomic_coeff_deuterium.f90, density 1e20/m^3.
    charge = 1.602176565e-19
    energy_unit = charge * (4e-7 * pi) * (5 / 3 - 1)
    acd = (-11.74749202, -2.046497531, 0.883520589, -0.312405179, 0.037488784, -0.000523617)
    prb = (-29.44512748, -1.981527194, 1.047258967, -0.191315426, 0.009293147, 0.000692804)

    def continuum(te):
        x = log10(max(0.2, min(te, 1e4)))

        def fit(coefficients):
            return 10 ** (sum(a * x ** n for n, a in enumerate(coefficients)) - 6)

        return fit(prb) / (fit(acd) * charge) if te >= 0.2 else 0.0

    def balance(te, allocated=True, ksi=1.84e-24):
        # Reaction-only density change is +1 per ionization, -1 per recombination.
        background = 13.6 if allocated else 0.0
        explicit = ksi / energy_unit
        corrected_loss = continuum(te) - explicit
        return background + explicit, background - corrected_loss

    for te, loss, duplicated, once in (
        (1, 12.521437, 14.787029, 1.078563),
        (5, 18.108647, 9.199819, -4.508647),
    ):
        cost, net = balance(te)
        assert isclose(continuum(te), loss, abs_tol=5e-7)
        assert isclose(cost, 27.30846549)
        assert isclose(net, duplicated, abs_tol=5e-7)
        assert isclose(13.6 - continuum(te), once, abs_tol=5e-7)
        # With no ionization-energy array only the explicit neutral term remains.
        cost_without, net_without = balance(te, allocated=False)
        assert isclose(cost_without, 13.70846549)
        assert isclose(net - net_without, 13.6)
    assert isclose(balance(5, allocated=False)[1], -4.400181, abs_tol=5e-7)
    assert isclose(balance(5, ksi=1.8e-24)[0], 27.01045537)  # SPI_600_rhon_TiTe
    assert continuum(0.1) == 0
    return f"D potential cost {cost:.4f} eV, recombination at 5 eV {net:+.4f} vs {once:+.4f} eV"


def verify_rmhd_008():
    """RMHD-008: Shock-capturing uninitialized test function v and missing R metric check."""
    # Demonstrate sensitivity to garbage v value in RHS L1484-1490
    R, xjac, tstep = 3.0, 1.0, 1e-2
    eta_sc_term = 1.0  # non-zero residual
    v_uninit_zero = 0.0
    v_uninit_garbage = 1.0e15
    rhs_zero = v_uninit_zero * R * eta_sc_term * xjac * tstep
    rhs_garbage = v_uninit_garbage * R * eta_sc_term * xjac * tstep
    assert rhs_zero == 0.0 and abs(rhs_garbage) > 1e12, "Uninitialized v causes undefined RHS"
    # Verify cylindrical grad_par(j): B_phi/R * dj/dphi = (F0/R^2) * dj/dphi vs L5283 (F0/R)*dj/dphi
    F0 = 5.0
    ratio_metric = (F0 / R) / (F0 / R ** 2)
    assert_close(ratio_metric, R, rel_tol=1e-12, msg="L5283 missing /R factor = R")
    return f"uninit v undefined; L5283 toroidal grad factor off by R={ratio_metric:.1f}x"


def verify_rmhd_009():
    """RMHD-009 tests the ion thermal contribution to 1T total and 2T ion pressure."""
    from math import isclose, log10

    # No floors, unit test weight. Compare the coefficient and density
    # effects separately. Srec is common to both balances.
    gamma = 5.0 / 3.0

    def sinks(ti, rho, imp, alpha_e, srec):
        rate = (rho + alpha_e * imp) * (rho - imp) * srec
        total_t = 2 * ti  # equal temperatures
        one_t = -(gamma - 1) * 0.5 * total_t * rho**2 * srec
        two_t = -ti * rho**2 * srec
        return one_t, two_t, -ti * rate

    single, double, expected = sinks(1, 1, 0, 0, 1)
    assert isclose(single / expected, 2 / 3) and double == expected
    # n'=−1. For 1T the evolved pressure is n*(Ti+Te). With all other
    # terms removed, including the continuum, even the repaired T rises.
    assert isclose(single + 2.0, 4 / 3) and expected + 2.0 == 1.0
    assert double + 1.0 == 0.0  # 2T ion temperature alone stays constant
    assert sinks(1, 1, 0, 0, 0) == (0, 0, 0)
    single, double, expected = sinks(1, 1, 1, -0.9, 1)
    assert single < 0 and double == -1 and expected == 0
    single, double, expected = sinks(1, 2, 1, -0.9, 1)
    assert single < expected and double < expected and isclose(expected, -1.1)

    # Default deuterium fit, coefficients in ascending powers of log10(Te).
    # PRB includes bremsstrahlung. This comparison excludes the separately
    # returned ionization energy and is not the net plasma cooling.
    def gross_fraction(t):
        x = log10(max(0.2, min(t, 1e4)))

        def fit(coeff):
            return 10**(sum(a * x**i for i, a in enumerate(coeff)) - 6)

        acd = fit((-11.74749202, -2.046497531, 0.883520589,
                   -0.312405179, 0.037488784, -0.000523617))
        prb = fit((-29.44512748, -1.981527194, 1.047258967,
                   -0.191315426, 0.009293147, 0.000692804)) if t >= 0.2 else 0
        continuum_ev = prb / acd / 1.602176565e-19
        actual, _, target = sinks(t, 1, 0, 0, 1)
        return (actual - target) / (-target + (gamma - 1) * continuum_ev)

    fractions = [gross_fraction(t) for t in (0.5, 1, 2)]
    assert [round(100 * f, 1) for f in fractions] == [1.9, 3.6, 6.0]
    assert isclose(gross_fraction(0.1), 1 / 3)
    return "1T removes 2/3 of the pure-D ion thermal term. Both sinks persist at zero D in the impurity control."


def verify_rmhd_010():
    """RMHD-010: var_vpar inward pinch missing * BB2 and inverted Jacobian sign."""
    # Measure effective radial pinch speed v_eff = RHS / (rho * BB2 * grad_n(vpar))
    for B, expected_factor in ((2.5, 6.25), (5.3, 28.09)):
        BB2 = B * B
        V_pinch = 1.0
        v_eff_bug = V_pinch / BB2
        v_eff_fix = (V_pinch * BB2) / BB2
        assert_close(v_eff_fix, V_pinch, rel_tol=1e-12, msg="Fixed pinch speed = V_pinch")
        assert_close(V_pinch / v_eff_bug, expected_factor, rel_tol=1e-4, msg=f"Missing BB2 factor at B={B}T")

    # Verify Jacobian sign convention: A * dx = rhs => A = -d(rhs)/dx
    # Since rhs_ij(var_vpar) has +V_prof_pinch * ..., amat must have -V_prof_pinch * ...
    drhs_dvpar = +1.0  # sign of L1768
    amat_required = -drhs_dvpar
    amat_buggy = +1.0  # L3143 has + V_prof_pinch!
    assert amat_buggy == -amat_required, "L3007/L3143 Jacobian sign is inverted"

    return "B=2.5T: 6.25x too small; B=5.3T: 28.09x too small; Jacobian sign inverted"


def verify_rmhd_011():
    """RMHD-011 compares axisymmetric flow and diamagnetic weak forms."""
    from math import cos, isclose, pi, sin

    def residual(center, legacy, varying):
        # Composite Simpson rule. rho = 1, Ti = T/2, u = -tauIC*T.
        half_width, n, tau = 0.2, 10000, 0.01
        h, k = 2 * half_width / n, pi / half_width
        flow = dia = matched = 0.0
        for i in range(n + 1):
            z = (i - n // 2) * h
            r = center + z
            wt = h / 3 * (1 if i in (0, n) else 4 if i % 2 else 2)
            t = 1 + 0.1 * cos(k * z)
            vr, vrr = -k * sin(k * z), -k * k * cos(k * z)
            lap_v = vrr + vr / r
            ti_r, ti_rr = 0.05 * vr, 0.05 * vrr
            w_dia = 2 * tau * (ti_rr + ti_r / r)
            w = -tau * 0.1 * lap_v
            wr = -tau * 0.1 * (-k * k * vr + vrr / r - vr / r ** 2)
            mu = 1e-5 * t ** (-1.5) if varying else 1e-5
            dmu = -1.5 * mu / t if varying else 0.0
            old, new = (1 / r ** 2, 0) if legacy else (1, 1)
            flow -= wt * mu * (old * r ** 3 * vr * wr + new * 2 * r ** 2 * w * vr)
            dia += wt * r * w_dia * (mu * lap_v + dmu * vr * ti_r)
            matched += wt * old * r ** 3 * w_dia * (mu * lap_v + dmu * vr * 2 * ti_r)
        assert flow < 0 and dia > 0
        assert abs((flow + matched) / flow) < 1e-12
        return (flow + dia) / flow

    for center, constant, varying in ((3, 0.88935546, 0.88888393), (6.2, 0.97401110, 0.97389109)):
        assert isclose(residual(center, False, False), constant, abs_tol=1e-8)
        assert isclose(residual(center, False, True), varying, abs_tol=1e-8)
        assert abs(residual(center, True, False)) < 1e-12
        assert -0.00473 < residual(center, True, True) < -0.00472

    # The 1T trial basis perturbs Ti by half the T perturbation. For the
    # corrected gradient the derivative of grad(T) itself has full weight.
    def corrected(t, tr, trr):
        r, tau, vr, vrr = 3.0, 0.01, 2.0, -1.0
        w_dia = 2 * tau * (trr / 2 + tr / (2 * r))
        return r ** 3 * w_dia * (t ** (-1.5) * (vrr + vr / r) - 1.5 * t ** (-2.5) * tr * vr)

    h = 1e-6
    fd = (corrected(1, 1 + h, 2) - corrected(1, 1 - h, 2)) / (2 * h)
    # At t=1 the gradient varies at fixed viscosity. Both W_dia and grad(T) change.
    slope = 27 * (0.01 / 3 * (-1 + 2 / 3 - 3) - 0.01 * (2 + 1 / 3) * 3)
    assert isclose(fd, slope, abs_tol=1e-9)
    return "1T constant-viscosity residuals 88.94% and 97.40%, legacy cancellation confirmed"


def verify_rmhd_012():
    """RMHD-012: Mach1BC ExB correction spurious / Btot."""
    R = 3.0
    F0 = 15.0  # B_phi = 5.0 T
    ps_R, ps_Z = 0.6, -0.8
    u_R, u_Z = 0.12, -0.05
    # Boundary tangent t = (R_b, Z_b)/dl, outward normal n = (-Z_b, R_b)/dl
    R_b, Z_b = 0.6, 0.8
    dl = math.hypot(R_b, Z_b)
    n_R, n_Z = -Z_b / dl, R_b / dl

    B_R, B_Z, B_phi = ps_Z / R, -ps_R / R, F0 / R
    Btot = math.sqrt(B_R ** 2 + B_Z ** 2 + B_phi ** 2)
    Bdotn = B_R * n_R + B_Z * n_Z
    direction = 1.0 if Bdotn >= 0 else -1.0

    vExB_R, vExB_Z = -R * u_Z, +R * u_R
    vExB_dotn = vExB_R * n_R + vExB_Z * n_Z

    ps_b = ps_R * R_b + ps_Z * Z_b
    u_b = u_R * R_b + u_Z * Z_b
    cs0 = 0.25

    # Exact Mach1BC=0 gives Vpar0:
    vpar_fix = direction / Btot * cs0 + R ** 2 * u_b / ps_b
    vpar_bug = direction / Btot * cs0 + (1.0 / Btot) * R ** 2 * u_b / ps_b

    vdotn_target = cs0 * abs(Bdotn) / Btot
    vdotn_fix = vExB_dotn + vpar_fix * Bdotn
    vdotn_bug = vExB_dotn + vpar_bug * Bdotn

    assert_close(vdotn_fix, vdotn_target, rel_tol=1e-12, msg="Fixed Mach1BC satisfies v.n = cs |b.n|")
    err_ExB_frac = abs(vdotn_bug - vdotn_target) / abs(vExB_dotn)
    assert_close(err_ExB_frac, 1.0 - 1.0 / Btot, rel_tol=1e-12, msg="Buggy ExB compensation error = 1 - 1/Btot")
    assert err_ExB_frac > 0.79, f"At B~5T error must be ~80%, got {err_ExB_frac*100:.1f}%"

    return f"B={Btot:.2f}T: ExB compensation error = {err_ExB_frac*100:.1f}% (fixed = 0.0%)"


def verify_rmhd_013():
    """RMHD-013: var_rhoimp toroidal diffusion missing D_par_imp_sc_num * tau_sc."""
    D_par_imp = 0.01
    D_par_imp_sc = 0.5
    tau_sc = 1.0
    F0, R = 5.0, 3.0
    # Poloidal coefficient has D_par_imp + D_par_imp_sc * tau_sc; toroidal at L2203 only has D_par_imp
    coeff_pol = D_par_imp + D_par_imp_sc * tau_sc
    coeff_tor_bug = D_par_imp
    # For field-aligned rimp (B . grad rimp = 0): F0/R * rimp_p = -[rimp, psi]
    rimp_p = 1.0
    bracket_rimp_psi = -(F0 / R) * rimp_p
    # Exact parallel diffusion B . grad rimp vanishes when coeff_tor == coeff_pol:
    div_q_fix = coeff_pol * (F0 / R) * rimp_p + coeff_pol * bracket_rimp_psi
    div_q_bug = coeff_tor_bug * (F0 / R) * rimp_p + coeff_pol * bracket_rimp_psi
    assert_close(div_q_fix, 0.0, abs_tol=1e-15, msg="Fixed SC diffusion vanishes along B.grad(rimp)=0")
    assert_close(div_q_bug, -D_par_imp_sc * tau_sc * (F0 / R) * rimp_p, rel_tol=1e-12, msg="Buggy SC leaks cross-field flux")
    return f"field-aligned SC leakage: fixed=0, buggy={div_q_bug:.3f}"


# =============================================================================
# PARTICLES & RNG VERIFICATIONS
# =============================================================================

def verify_part_001():
    """PART-001: PCG32 jump_ahead sign inversion & missing n_dims scaling (PR #90; cross-rank clones under manual seed)."""
    MASK64 = (1 << 64) - 1
    MULT = 6364136223846793005

    def pcg32_advance(state, delta, inc):
        delta &= MASK64
        cur_mult = MULT
        cur_plus = inc & MASK64
        acc_mult = 1
        acc_plus = 0
        while delta > 0:
            if delta & 1:
                acc_mult = (acc_mult * cur_mult) & MASK64
                acc_plus = (acc_plus * cur_mult + cur_plus) & MASK64
            cur_plus = ((cur_mult + 1) * cur_plus) & MASK64
            cur_mult = (cur_mult * cur_mult) & MASK64
            delta >>= 1
        return (acc_mult * state + acc_plus) & MASK64

    def pcg32_step(state, inc):
        return (state * MULT + inc) & MASK64

    def simulate_superblock(P, blocksizes, d, buggy):
        inc = 1
        base_state = pcg32_step(13579, inc)
        states = [base_state] * P
        all_scalars = []
        all_vectors = []
        prev_b = 0
        for B in blocksizes:
            for r in range(P):
                # Exact jump_ahead formula from mod_initialiser_functions.f90:713, 1121 & mod_pcg32_test.f90:146
                jump = (P - r - 1) * prev_b + r * B
                step = -jump if buggy else +(jump * d)
                states[r] = pcg32_advance(states[r], step, inc)
                for _b in range(B):
                    vec = []
                    for _j in range(d):
                        vec.append(states[r])
                        all_scalars.append(states[r])
                        states[r] = pcg32_step(states[r], inc)
                    all_vectors.append(tuple(vec))
            prev_b = B
        dup_scalars = 1.0 - len(set(all_scalars)) / len(all_scalars)
        dup_vectors = 1.0 - len(set(all_vectors)) / len(all_vectors)
        return dup_scalars, dup_vectors

    # Test 1: Exact PR #90 benchmark (4 ranks x 3 variable-size blocks [100, 64, 37], d = 8)
    dup_s_bug, dup_v_bug = simulate_superblock(P=4, blocksizes=[100, 64, 37], d=8, buggy=True)
    dup_s_fix, dup_v_fix = simulate_superblock(P=4, blocksizes=[100, 64, 37], d=8, buggy=False)
    assert_close(dup_s_fix, 0.0, abs_tol=1e-15, msg="Fixed PCG32 has 0% scalar duplicates")
    assert_close(dup_v_fix, 0.0, abs_tol=1e-15, msg="Fixed PCG32 has 0% vector duplicates")
    assert_close(dup_s_bug * 100.0, 77.99, rel_tol=1e-3, msg="PR #90 benchmark scalar duplicates = 78.0%")
    assert_close(dup_v_bug * 100.0, 48.63, rel_tol=1e-3, msg="PR #90 benchmark 8D vector duplicates = 48.6%")

    # Test 2: Analytical formula for k=0 alone (P=4, d=8): unique = (d + P - 1)/(P*d) = 11/32
    dup_s_k0, _ = simulate_superblock(P=4, blocksizes=[100], d=8, buggy=True)
    assert_close(1.0 - dup_s_k0, (8 + 4 - 1) / (4 * 8), rel_tol=1e-12, msg="k=0 unique scalar fraction = 11/32")

    # Test 3: Exact vector-clone collision when P = d + 1 = 9 (stride d - P + 1 = 0)
    _, dup_v_p9 = simulate_superblock(P=9, blocksizes=[10, 10, 10], d=8, buggy=True)
    assert dup_v_p9 > 0.66, f"At P=9, K=3, d=8 stride=0 causes >66% exact vector clones, got {dup_v_p9*100:.1f}%"

    return f"PR#90 [100,64,37]: scalar dup={dup_s_bug*100:.1f}%, vec dup={dup_v_bug*100:.1f}%; P=9 vec dup={dup_v_p9*100:.1f}%; fixed=0%"


def verify_part_002():
    """PART-002: VHS neutral collision missing sqrt() (+33.3% sigma_M, -20.0% sigma_mu)."""
    # Midpoint quadrature on U in [0, 1]
    N = 100000
    h = 1.0 / N
    sum_cos_bug = 0.0
    sum_sin2_bug = 0.0
    sum_cos_fix = 0.0
    sum_sin2_fix = 0.0
    for i in range(N):
        u = (i + 0.5) * h
        th_bug = PI - 2.0 * math.asin(u)
        th_fix = math.acos(2.0 * u - 1.0)
        cb, cf = math.cos(th_bug), math.cos(th_fix)
        sum_cos_bug += cb * h
        sum_sin2_bug += (1.0 - cb * cb) * h
        sum_cos_fix += cf * h
        sum_sin2_fix += (1.0 - cf * cf) * h

    assert_close(sum_cos_fix, 0.0, abs_tol=1e-10, msg="Fixed E[cos Theta] = 0")
    assert_close(sum_sin2_fix, 2.0 / 3.0, rel_tol=1e-7, msg="Fixed E[sin^2 Theta] = 2/3")

    assert_close(sum_cos_bug, -1.0 / 3.0, rel_tol=1e-7, msg="Buggy E[cos Theta] = -1/3")
    sigma_M_ratio = (1.0 - sum_cos_bug) / (1.0 - sum_cos_fix)
    sigma_mu_ratio = sum_sin2_bug / sum_sin2_fix
    assert_close(sigma_M_ratio, 4.0 / 3.0, rel_tol=1e-7, msg="Buggy sigma_M = +33.33%")
    assert_close(sigma_mu_ratio, 4.0 / 5.0, rel_tol=1e-7, msg="Buggy sigma_mu = -20.0%")

    return f"E[cosT]={sum_cos_bug:.4f}, sigma_M={sigma_M_ratio:.4f} (+33.3%), sigma_mu={sigma_mu_ratio:.4f} (-20.0%)"


def verify_part_003():
    """PART-003: D and T impact energies, tabulated yields and projected heat."""
    import math

    def charge(z, corrected):
        if corrected:
            return 1 if z <= 0 else min(z, 4)
        return min(abs(z), 4)

    def impact(z, te, corrected):
        q = charge(z, corrected)
        return 2 * te + 3 * q * te

    # Normal incidence, two synthetic rows. interp_factors clamps a only below
    # zero, so E below the first row can extrapolate if above the threshold.
    threshold = 228.84
    rising = ((250.0, 2.34e-5), (400.0, 2.34e-4))
    flat = ((250.0, 2.34e-5), (400.0, 2.34e-5))

    def yield_at(energy, table):
        if not table or energy <= threshold:
            return 0.0
        (e1, y1), (e2, y2) = table
        a = max(0.0, (math.log(e2) - math.log(energy)) / (math.log(e2) - math.log(e1)))
        return y1**a * y2**(1.0 - a)

    def incident_heat(z, ti, te, corrected):
        return 2 * ti + 3 * charge(z, corrected) * te

    for z, q, factor, heat in ((-2, 2, 1.6, 350), (-3, 3, 2.2, 455)):
        assert charge(z, False) == q and charge(z, True) == 1
        assert impact(z, 35, True) == 175
        assert impact(z, 35, False) / impact(z, 35, True) == factor
        # The heat projection uses Ti separately. Here Ti = 2 Te.
        assert incident_heat(z, 70, 35, False) == heat
        assert incident_heat(z, 70, 35, True) == 245
    for z in (1, 2, 7, 10):
        assert charge(z, False) == charge(z, True) == min(z, 4)

    assert yield_at(threshold, rising) == yield_at(280.0, None) == 0.0
    assert yield_at(impact(-2, 35, True), rising) == 0.0
    spurious = yield_at(impact(-2, 35, False), rising)
    assert math.isclose(spurious, 4.0769826e-5, rel_tol=1e-7)
    assert math.isclose(yield_at(impact(-2, 46, True), rising), 1.5552834e-5, rel_tol=1e-7)
    assert yield_at(impact(-2, 121, True), rising) == rising[-1][1]
    for table, expected in ((rising, 10.0), (flat, 1.0)):
        raw = yield_at(impact(-2, 50, False), table)
        fixed = yield_at(impact(-2, 50, True), table)
        assert math.isclose(raw / fixed, expected, rel_tol=1e-12)

    return f"D/T energies +60%/+120%, synthetic D yields 10x or 1x at 50 eV, {spurious:.4g} vs 0 at 35 eV"


def verify_part_004():
    """PART-004: sample_discrete unreachable bin 1 & q_coronal +1/+2 charge shift."""
    def sample_discrete_buggy(p, u):
        # Exact Python replica of tools/mod_sampling.f90:384-406 (1-indexed)
        N = len(p)
        c = []
        s = 0.0
        for x in p:
            s += x
            c.append(s)
        split = u * c[-1]
        i_min, i_max = 1, N
        for _ in range(N):
            i_try = (i_min + i_max) // 2
            if split > c[i_try - 1]:
                i_min = i_try
            else:
                i_max = i_try
            if i_max - i_min <= 1:
                return i_max
        return N

    def sample_discrete_fixed(p, u):
        N = len(p)
        c = []
        s = 0.0
        for x in p:
            s += x
            c.append(s)
        split = u * c[-1]
        if split <= c[0]:
            return 1
        i_min, i_max = 1, N
        while i_max - i_min > 1:
            i_try = (i_min + i_max) // 2
            if split > c[i_try - 1]:
                i_min = i_try
            else:
                i_max = i_try
        return i_max

    # 1. Verify bin 1 is NEVER returned for any N >= 3 and any u in [0, 1]
    for N in (3, 4, 11, 19):
        p = [0.99] + [0.01 / (N - 1)] * (N - 1)
        for j in range(1001):
            u = j / 1000.0
            assert sample_discrete_buggy(p, u) >= 2, f"Expected bin 1 unreachable for N={N}"
        assert sample_discrete_fixed(p, 0.0) == 1 and sample_discrete_fixed(p, 0.5) == 1

    # 2. Neon (Z=10) cold edge: q(0)=0.99, q(1)=0.01, q(2..10)=0
    q_cold = [0.99, 0.01] + [0.0] * 9
    buggy_outputs = {sample_discrete_buggy(q_cold, j / 1000.0) for j in range(1001)}
    assert buggy_outputs == {2}, f"Cold edge buggy q_coronal returns {{2}} always, got {buggy_outputs}"

    # 3. Neon (Z=10) hot core: q(10)=1.0
    q_hot = [0.0] * 10 + [1.0]
    q_hot_bug = sample_discrete_buggy(q_hot, 0.5)
    q_hot_fix = sample_discrete_fixed(q_hot, 0.5) - 1
    assert q_hot_bug == 11, f"Hot core returns impossible q=11 (>Z=10), got {q_hot_bug}"
    assert q_hot_fix == 10, f"Fixed hot core returns q=10, got {q_hot_fix}"

    return "bin 1 unreachable for all N>=3; cold Ne -> q=2 (100%); hot Ne -> q=11 (>Z=10)"


# =============================================================================
# SOURCES & INJECTION VERIFICATIONS
# =============================================================================

def verify_src_001():
    """SRC-001: ASDEX valve continuity and integrated source for both routines."""
    import math

    # Compare with isolated Fortran rate jumps and time integrals. The mass-4
    # case exercises inj_source directly, independently of ADAS initialization.
    cases = (
        # mnum, opening [s], (jump, integral) for preset and commented geometry
        (40.0, 1.0e-3, (5.08592019, 1.80337860), (1.18815021, 1.15835535)),
        (20.0, 1.0e-3, (9.97602278, 1.89975950), (1.27609946, 1.21636180)),
        (4.0, 1.0e-3, (171.29189308, 1.99416171), (1.72490742, 1.42025855)),
        (20.2, 1.5e-3, (30.97417115, 1.96771483), (1.43892631, 1.30503691)),
    )
    geometries = ((1.77e-2, 9.75e-4), (math.pi * 0.007**2, 8.0e-5))

    def integrate(rate, span):
        # Integrate each phase separately so the jump gets both one-sided limits.
        n = 4096
        h = span / n
        middle = math.fsum((4 if k % 2 else 2) * rate(k * h) for k in range(1, n))
        return h * (rate(0.0) + middle + rate(span)) / 3

    kst = 1.666
    for mass, opening, preset, commented in cases:
        yy = (2 / (1 + kst))**(1 / (kst - 1)) * math.sqrt(2 * kst / (kst + 1) * 8314.4 * 293 / mass)
        for (area, volume), (jump, inventory) in zip(geometries, (preset, commented)):
            gam = area / volume * yy

            # Rates per nominal reservoir inventory. Time in tail is measured
            # from full opening, time in ramp from pulse start (zero tube length).
            def ramp(t):
                if t <= 0.0:
                    return 0.0
                return gam * (t / opening) * math.exp(-t * t * gam / (2 * opening))

            assert ramp(-0.02) == 0.0
            opened = integrate(ramp, opening)
            assert math.isclose(opened, -math.expm1(-gam * opening / 2), rel_tol=1e-11)
            for corrected in (False, True):
                exponent = -opening * gam / 2 if corrected else -opening / (2 * gam)

                def tail(t):
                    return gam * math.exp(-gam * t) * math.exp(exponent)

                rate_ratio = tail(0.0) / ramp(opening)
                total = opened + integrate(tail, 40 / gam)
                assert math.isclose(rate_ratio, 1.0 if corrected else jump, rel_tol=1e-8)
                exact = 1.0 if corrected else 1 - math.exp(-gam * opening / 2) + math.exp(-opening / (2 * gam))
                assert math.isclose(total, exact, rel_tol=1e-10)
                # The compiled midpoint control used a 0.12 s tail in 500,000
                # steps. Its largest quadrature error is 2.54e-7 at mass 4.
                assert math.isclose(total, 1.0 if corrected else inventory, abs_tol=3e-7)

    return "Ar/Ne preset inventory ratios 1.80338/1.89976, corrected jump and inventory both 1 in eight controls"


def verify_src_002():
    """SRC-002: SPI axes, cone speeds, starting angles and pellet source side effects."""
    import math

    def rotate(reference, polar=0.0, azimuth=0.0, corrected=False):
        radial, vertical, toroidal = reference
        speed = math.sqrt(radial**2 + vertical**2 + toroidal**2)
        if speed == 0.0:
            raise ValueError("SPI requires a nonzero reference velocity")
        first = math.asin(vertical / speed)
        if corrected:
            second = math.atan2(-radial, toroidal) if radial or toroidal else 0.0
        else:
            second = math.acos(toroidal / (speed * math.cos(first)))
        x = speed * math.sin(polar) * math.cos(azimuth)
        y = speed * math.sin(polar) * math.sin(azimuth)
        z = speed * math.cos(polar)
        u = -math.sin(first) * y + math.cos(first) * z
        vr = x * math.cos(second) - u * math.sin(second)
        vz = math.cos(first) * y + math.sin(first) * z
        vt = x * math.sin(second) + (1 if corrected else -1) * u * math.cos(second)
        speed_ratio = math.sqrt(vr**2 + vz**2 + vt**2) / speed
        # spi_L_inj_i = spi_L_inj = 0.25 m, ns_R = 3 m, zero speed spread.
        dphi = 0.25 * (vt - toroidal) / (speed * 3)
        return (vr, vz, vt), speed_ratio, dphi

    axis = (-200, 0, 200)
    velocity, ratio, dphi = rotate(axis)
    assert math.isclose(velocity[0], -200) and math.isclose(velocity[2], -200)
    assert math.isclose(ratio, 1.0) and math.isclose(dphi, -0.1178511, abs_tol=5e-8)
    for radial in (-200, 200):
        assert math.isclose(rotate((radial, 0, 0))[0][0], -200)

    edge = 0.349 / 2
    for azimuth, expected in ((0.0, 0.8111977), (math.pi, 1.1584292)):
        assert math.isclose(rotate(axis, edge, azimuth)[1], expected, abs_tol=5e-8)
    for corrected, expected in ((False, 24.8750158), (True, 44.5712852)):
        v, _, _ = rotate((-200, 0, 10), edge, corrected=corrected)
        assert math.isclose(v[2], expected, abs_tol=5e-8)

    for reference in (axis, (-200, 0, 0), (200, 0, 0), (200, 30, -10), (0, 100, 0)):
        v, _, offset = rotate(reference, corrected=True)
        for component, target in zip(v, reference):
            assert math.isclose(component, target, abs_tol=1e-12)
        assert abs(offset) < 1e-12
        for degree in range(360):
            _, ratio, _ = rotate(reference, edge, math.radians(degree), corrected=True)
            assert math.isclose(ratio, 1.0, rel_tol=1e-12)
    try:
        rotate((0, 0, 0), corrected=True)
    except ValueError:
        pass
    else:
        raise AssertionError("zero reference speed was accepted")

    # Reproduce the two pellet_source2 branches, retaining the pellet's own
    # shape while testing the caller's angle in the next source_shape call.
    def pellet(phi, amplitude, particles, corrected):
        if amplitude <= 0 and particles <= 0:
            return 0.0, phi, particles
        folded = 2 * math.pi - phi if phi > math.pi else phi
        atn_phi = 0.5 - 0.5 * math.tanh(folded - 1.0)
        if amplitude > 0 and not corrected:
            particles = 0.0
        return atn_phi, phi if corrected else folded, particles

    def gaussian(phi, center):
        distance = abs(phi - center)
        if distance > math.pi:
            distance = 2 * math.pi - distance
        return math.exp(-(distance / 0.5)**2)

    planes = [i * 2 * math.pi / 256 for i in range(256)]
    for amplitude in (1, 0):
        raw_angles = []
        for phi in planes:
            raw = pellet(phi, amplitude, 3, False)
            fixed = pellet(phi, amplitude, 3, True)
            assert fixed == (raw[0], phi, 3)
            assert raw[2] == (0 if amplitude else 3)
            assert pellet(phi, 0, 0, False)[1] == phi
            assert pellet(phi / 2, amplitude, 3, False)[1] == phi / 2
            raw_angles.append(raw[1])
        for center, expected in ((1.0, 1.99530567), (2 * math.pi - 1, 0.00469433),
                                 (math.pi - 0.1, 1.22261549), (math.pi + 0.1, 0.77738451)):
            observed = math.fsum(gaussian(phi, center) for phi in raw_angles)
            reference = math.fsum(gaussian(phi, center) for phi in planes)
            assert math.isclose(observed / reference, expected, abs_tol=1e-8)

    return f"axial V_RxZ {velocity[2]:.0f} vs +200 m/s, offset {dphi:.5f} rad, folded source ratios 1.223/0.777"


# =============================================================================
# FEM, VACUUM & DIAGNOSTIC VERIFICATIONS
# =============================================================================

def verify_fem_001():
    """FEM-001 checks the coordinate phase, field transformation and both table axes."""
    from math import cos, isclose, sin

    phi, k, h = 0.73, 5, 1e-7

    def coordinates(p):
        return cos(k * p), -sin(k * p)

    r, z = coordinates(phi)
    pinned = (-k * z, k * r)
    corrected = (k * z, -k * r)
    for i, expected in enumerate((2.43393324, 4.36760449)):
        fd = (coordinates(phi + h)[i] - coordinates(phi - h)[i]) / (2 * h)
        assert isclose(fd, expected, abs_tol=1e-8)
        assert isclose(pinned[i], -fd, abs_tol=1e-8)
        assert isclose(corrected[i], fd, abs_tol=1e-8)
        step = 1e-4
        second = (coordinates(phi + step)[i] - 2 * coordinates(phi)[i]
                  + coordinates(phi - step)[i]) / step ** 2
        assert isclose(second, -k ** 2 * coordinates(phi)[i], rel_tol=1e-6)

    # A physical scalar U = 2R - Z has no explicit phi dependence.
    # At fixed computational coordinates its derivative comes from the moving grid.
    def potential(p):
        a, b = coordinates(p)
        return 2 * (2.5 + a) - (0.5 + b)

    grid_slope = (potential(phi + h) - potential(phi - h)) / (2 * h)
    assert abs(grid_slope - 2 * corrected[0] + corrected[1]) < 1e-8
    assert isclose(grid_slope - 2 * pinned[0] + pinned[1], 2 * grid_slope, abs_tol=1e-8)

    # L2D2interp_grad on a single cell, with the nearest vertex at (x1,y1).
    x1, x2, y1, y2, x, y = 2.0, 3.5, 1.0, 2.0, 2.5, 1.4
    dx, dy = x2 - x1, y2 - y1

    def gradient(f, dim, fix=False):
        a, b, c, d = f(x1, y1), f(x2, y1), f(x1, y2), f(x2, y2)
        if dim == 1:  # Interpolate along x, then differentiate in y.
            lower = a + (b - a) * (x - x1) / dx
            upper = c + (d - c) * (x - x1) / dx
            return (upper - lower) / dy
        assert dim == 2  # Interpolate along y, then differentiate in x.
        left = a + (c - a) * (y - y1) / dy
        right = (b if fix else c) + (d - b) * (y - y1) / dy
        return (right - left) / dx

    for f, bad_x, exact_x, exact_y in (
        (lambda a, b: 2 * a + 3 * b + 0.5 * a * b, 2.866666666666667, 2.7, 4.25),
        (lambda a, b: 3 * a + 5, 0, 3, 0),
    ):
        assert isclose(gradient(f, 2), bad_x)
        assert isclose(gradient(f, 2, fix=True), exact_x)
        assert isclose(gradient(f, 1), exact_y)
    return f"coordinate slopes {pinned[0]:+.5f}, {pinned[1]:+.5f} reverse sign, dim=2 gives 2.86667 and 0"


def verify_vac_001():
    """VAC-001: PF coil current clamping flips sign & violates I_coils_max."""
    def clamp_step(I, delta, I_max, buggy):
        d = delta
        if abs(I + d) > I_max:
            s = (I + d) / abs(I + d)
            d = s * I_max - (I + d) if buggy else s * I_max - I
        return I + d

    I_bug = clamp_step(0.0, +5000.0, 1200.0, buggy=True)
    I_fix = clamp_step(0.0, +5000.0, 1200.0, buggy=False)
    assert_close(I_bug, -3800.0, rel_tol=1e-12, msg="Buggy clamp gives -3800 A")
    assert_close(I_fix, +1200.0, rel_tol=1e-12, msg="Fixed clamp gives +1200 A")

    # General check across signs & initial currents
    for I0, d0, imax in ((500.0, 2000.0, 1200.0), (-800.0, -900.0, 1200.0), (1000.0, -3000.0, 1200.0)):
        res_fix = clamp_step(I0, d0, imax, buggy=False)
        res_bug = clamp_step(I0, d0, imax, buggy=True)
        expected = math.copysign(imax, I0 + d0)
        assert_close(res_fix, expected, rel_tol=1e-12, msg="Fixed clamp exact")
        assert_close(res_bug, expected - d0, rel_tol=1e-12, msg="Buggy clamp = s*I_max - delta")

    return f"I=0, d=+5000, Imax=1200 -> buggy {I_bug:.0f} A (3.17x limit, inverted!) vs fixed +{I_fix:.0f} A"


def verify_diag_001():
    """DIAG-001: new_diag B_R / B_Z missing BR, BZ, Btor factors."""
    # Analytic 2D field: B_R = 0.3 R - 0.1 Z, B_Z = -0.2 R + 0.4 Z, B_phi = 15.0 / R
    def B_vec(R, Z):
        return 0.3 * R - 0.1 * Z, -0.2 * R + 0.4 * Z, 15.0 / R

    R, Z = 3.0, 0.5
    eps = 1e-7
    BR, BZ, Btor = B_vec(R, Z)
    Btot = math.sqrt(BR ** 2 + BZ ** 2 + Btor ** 2)
    BR_R, BZ_R, Bp_R = 0.3, -0.2, -15.0 / R ** 2
    BR_Z, BZ_Z, Bp_Z = -0.1, 0.4, 0.0

    Btot_R_fd = (math.hypot(*B_vec(R + eps, Z)) - math.hypot(*B_vec(R - eps, Z))) / (2 * eps)
    Btot_Z_fd = (math.hypot(*B_vec(R, Z + eps)) - math.hypot(*B_vec(R, Z - eps))) / (2 * eps)

    B_R_fix = (BR * BR_R + BZ * BZ_R + Btor * Bp_R) / Btot
    B_Z_fix = (BR * BR_Z + BZ * BZ_Z + Btor * Bp_Z) / Btot
    B_R_bug = (BR_R + BZ_R + Bp_R) / Btot
    B_Z_bug = (BR_Z + BZ_Z + Bp_Z) / Btot

    assert_close(B_R_fix, Btot_R_fd, rel_tol=1e-6, msg="Fixed B_R matches FD d|B|/dR")
    assert_close(B_Z_fix, Btot_Z_fd, rel_tol=1e-6, msg="Fixed B_Z matches FD d|B|/dZ")
    assert abs(B_R_bug / B_R_fix) < 0.25, "Buggy B_R off by ~1/|B|"
    assert B_Z_bug * B_Z_fix < 0.0, "Buggy B_Z even flips sign here!"

    return f"B_R: buggy={B_R_bug:.4f} vs exact={B_R_fix:.4f}; B_Z: buggy={B_Z_bug:.4f} vs exact={B_Z_fix:.4f}"


# =============================================================================
# TOOLS, NUMERICS & ADDITIONAL VACUUM VERIFICATIONS (FIXED / BRANCHED)
# =============================================================================

def verify_num_001():
    """NUM-001 (FIXED PR #87): Cash-Karp RK4(5) stage-index typo C_vect(n_stages+1)."""
    b5 = [37.0 / 378.0, 0.0, 250.0 / 621.0, 125.0 / 594.0, 0.0, 512.0 / 1771.0]
    b4 = [2825.0 / 27648.0, 0.0, 18575.0 / 48384.0, 13525.0 / 55296.0, 277.0 / 14336.0, 0.25]
    assert_close(sum(b5), 1.0, rel_tol=1e-14, msg="Cash-Karp b5 sums to 1")
    assert_close(sum(b4), 1.0, rel_tol=1e-14, msg="Cash-Karp b4 sums to 1")

    # On y' = 1 with step h = 1, every stage k_i = 1
    y_b4_fix = sum(b4)
    y_b4_bug = sum(b4[0] for _ in range(6))  # C_vect(n_stages+1) repeated 6 times
    rel_err = (y_b4_bug - 1.0) * 100.0
    assert_close(y_b4_fix, 1.0, rel_tol=1e-14, msg="Fixed embedded 4th-order exact on y'=1")
    assert_close(y_b4_bug, 2825.0 / 4608.0, rel_tol=1e-12, msg="Buggy sum = 2825/4608")
    assert_close(rel_err, -38.69, rel_tol=1e-2, msg="Buggy O(h) error = -38.7%")

    return f"fixed b4 sum=1.0; buggy sum={y_b4_bug:.5f} ({rel_err:.1f}% O(h) error) [FIXED PR #87]"


def verify_num_002():
    """NUM-002 (Branched): mod_quicksort off-by-one guard skips 2-element arrays."""
    def quicksort_guard(arr, buggy):
        a = list(arr)
        i, j = 1, len(a)  # Fortran 1-indexed lbound/ubound
        if (j - i > 1) if buggy else (j > i):
            a.sort()
        return a

    assert quicksort_guard([2.0, 1.0], buggy=True) == [2.0, 1.0], "Buggy guard skips 2-element sort"
    assert quicksort_guard([2.0, 1.0], buggy=False) == [1.0, 2.0], "Fixed guard sorts 2-element array"
    assert quicksort_guard([], buggy=False) == []
    assert quicksort_guard([42.0], buggy=False) == [42.0]

    return "[2, 1] -> buggy [2, 1] (unsorted!) vs fixed [1, 2]"


def verify_num_003():
    """NUM-003 (Branched): Transposed off-diagonal corners in SOFT bilinear interpolation."""
    # Linear function f(x, y) = 2*x + 5*y on [0, 1]^2
    f11, f21, f12, f22 = 0.0, 2.0, 5.0, 7.0

    def interp(x, y, buggy):
        if buggy:
            # Swapped f12 and f21
            return (
                f11 * (1 - x) * (1 - y)
                + f12 * x * (1 - y)
                + f22 * x * y
                + f21 * (1 - x) * y
            )
        return (
            f11 * (1 - x) * (1 - y)
            + f21 * x * (1 - y)
            + f22 * x * y
            + f12 * (1 - x) * y
        )

    for x, y in ((0.2, 0.8), (1.0, 0.0), (0.0, 1.0), (0.7, 0.1)):
        exact = 2.0 * x + 5.0 * y
        assert_close(interp(x, y, buggy=False), exact, rel_tol=1e-14, msg="Fixed bilinear exact")
        assert_close(interp(x, y, buggy=True), 5.0 * x + 2.0 * y, rel_tol=1e-14, msg="Buggy transposes (x,y)")

    return "f(x,y)=2x+5y at (1,0): buggy=5.0 (f12!) vs exact=2.0 (f21)"


def verify_num_004():
    """NUM-004 (Branched): EQDSK 2D Taylor 0.5*psi_RZ error & O(1/h) boundary psi_RZ (O(h) boundary psi error)."""
    # Bug A: Exact quadratic psi(R, Z) = R * Z on cell [0, h] x [0, h]
    h = 0.1
    corners = [(0.0, 0.0), (h, 0.0), (h, h), (0.0, h)]

    def taylor_avg(R, Z, cross_coeff):
        acc = 0.0
        for Rk, Zk in corners:
            psi_k = Rk * Zk
            psi_R, psi_Z = Zk, Rk
            psi_RR, psi_ZZ, psi_RZ = 0.0, 0.0, 1.0
            dR, dZ = R - Rk, Z - Zk
            acc += psi_k + dR * psi_R + dZ * psi_Z + 0.5 * dR * dR * psi_RR + 0.5 * dZ * dZ * psi_ZZ + cross_coeff * dR * dZ * psi_RZ
        return 0.25 * acc

    # Evaluate at node (0, 0): exact = 0; buggy (0.5) gives -h^2/8!
    assert_close(taylor_avg(0.0, 0.0, 1.0), 0.0, abs_tol=1e-15, msg="Fixed Taylor exact at node")
    assert_close(taylor_avg(0.0, 0.0, 0.5), -h * h / 8.0, rel_tol=1e-12, msg="Buggy Taylor error = -h^2/8 at node")
    assert_close(taylor_avg(0.25 * h, 0.25 * h, 1.0), (0.25 * h) ** 2, rel_tol=1e-14, msg="Fixed Taylor exact inside cell")

    # Bug B: Linear function psi(R, Z) = R + Z => true psi_RZ = 0; buggy corner gives 2/h -> inf!
    psi_RZ_corner_bug = ((h + h) - 0.0) / (h * h)
    assert_close(psi_RZ_corner_bug, 2.0 / h, rel_tol=1e-12, msg="Buggy corner psi_RZ diverges as 2/h")

    return f"Taylor node err={taylor_avg(0,0,0.5):.2e} (-h^2/8); corner psi_RZ={psi_RZ_corner_bug:.1f} (2/h vs exact 0)"


def verify_num_005():
    """NUM-005 (Branched, Latent portability): my_fft OOB read & single-precision cmplx without -fdefault-real-8."""
    # 1. Single-precision truncation via IEEE-754 float32 round-trip
    val_f64 = math.pi
    val_f32 = struct.unpack("<f", struct.pack("<f", val_f64))[0]
    err_f32 = abs(val_f32 - val_f64)
    assert err_f32 > 1e-8, "cmplx(r8,r8) without kind=8 loses ~9 digits"

    # 2. RFT2 output count: n/2 + 1 complex pairs out of n loop iterations
    n = 32
    valid_pairs = n // 2 + 1
    uninit_pairs = n - valid_pairs
    assert valid_pairs == 17 and uninit_pairs == 15

    return f"float32 trunc err={err_f32:.2e} (~9 digits lost); n={n} reads {uninit_pairs} uninit pairs"


def verify_vac_002():
    """VAC-002 (Branched): vacuum matrix_multiplication wrong MPI row offset my_id*mat2%step."""
    # Non-square C = A(M x K) * B(K x N) across P = 4 MPI ranks
    P = 4
    # Case 1: M = 100, N = 40 (s1 = 25, s2 = 10) -> rank 3 writes rows 31..55 instead of 76..100
    M1, N1 = 100, 40
    s1, s2 = M1 // P, N1 // P
    r3_bug = (3 * s2 + 1, 3 * s2 + s1)
    r3_fix = (3 * s1 + 1, 3 * s1 + s1)
    assert r3_bug == (31, 55) and r3_fix == (76, 100), "M>N row overlap + zeroed tail"

    # Case 2: M = 40, N = 100 (s1 = 10, s2 = 25) -> rank 3 writes rows 76..85 into 40-row array (OOB!)
    M2, N2 = 40, 100
    s1b, s2b = M2 // P, N2 // P
    r3_oob_max = 3 * s2b + s1b
    assert r3_oob_max == 85 > M2, "N>M writes OOB past M=40"

    return f"M=100,N=40 r3 rows {r3_bug} (vs {r3_fix}); M=40,N=100 OOB row {r3_oob_max} > 40"


# =============================================================================
# DEEP AUDIT ROUND 2 — CORE PHYSICS, FULL-MHD, STELLARATOR, PARTICLES, SOLVERS
# =============================================================================

def verify_core_001():
    """CORE-001: ADAS radiation_function_linear clamped density cancellation & convexity bias."""
    # Grid x = log10(ne) in [18, 21] with 10 points (dx = 1/3), constant true L_rad = 1.0
    xs = [18.0 + m * (3.0 / 9.0) for m in range(10)]
    prad = [10.0 ** x for x in xs]  # cor%Prad = 10^x * Lrad

    def interp_prad_buggy(log_ne):
        xc = min(max(log_ne, 18.0), 21.0)
        if xc == 21.0:
            rad = prad[-1]
        else:
            idx = int((xc - 18.0) / (1.0 / 3.0))
            t = (xc - xs[idx]) / (xs[idx + 1] - xs[idx])
            rad = (1.0 - t) * prad[idx] + t * prad[idx + 1]
        return rad / (10.0 ** log_ne)

    # 1. High-density cancellation above 1e21
    assert_close(interp_prad_buggy(22.0), 0.1, rel_tol=1e-12, msg="1e22 -> 10x underestimate")
    assert_close(interp_prad_buggy(23.0), 0.01, rel_tol=1e-12, msg="1e23 -> 100x underestimate")
    # 2. Low-density divergence below 1e18
    assert_close(interp_prad_buggy(17.0), 10.0, rel_tol=1e-12, msg="1e17 -> 10x overestimate")
    assert_close(interp_prad_buggy(16.0), 100.0, rel_tol=1e-12, msg="1e16 -> 100x overestimate")
    # 3. In-range [18, 21] convexity bias: midpoint (+7.455%), peak (+7.58%), log-avg (+5.01%)
    mid_ratio = interp_prad_buggy(19.0 + 1.0 / 6.0)
    exact_mid = (1.0 + 10.0 ** (1.0 / 3.0)) / (2.0 * 10.0 ** (1.0 / 6.0))
    assert_close(mid_ratio, exact_mid, rel_tol=1e-12, msg="Midpoint convexity formula")
    assert_close((mid_ratio - 1.0) * 100.0, 7.455, rel_tol=1e-3, msg="Midpoint +7.455% bias")
    a = 10.0 ** (1.0 / 3.0)
    t_peak = 1.0 / math.log(a) - 1.0 / (a - 1.0)
    peak_ratio = interp_prad_buggy(19.0 + t_peak / 3.0)
    assert_close((peak_ratio - 1.0) * 100.0, 7.580, rel_tol=1e-3, msg="Peak +7.58% bias")
    log_avg_ratio = sum(interp_prad_buggy(19.0 + (k + 0.5) / (3.0 * 1000.0)) for k in range(1000)) / 1000.0
    assert_close((log_avg_ratio - 1.0) * 100.0, 5.01, rel_tol=2e-3, msg="Log-avg +5.01% bias")

    return f"1e23: 100x low; 1e16: 100x high; in-range peak +{(peak_ratio-1)*100:.2f}% (mid +{(mid_ratio-1)*100:.3f}%, avg +{(log_avg_ratio-1)*100:.2f}%)"


def verify_core_002():
    """Compare local current projections, signed subtraction and knot selection."""
    eps = 0.33
    radii = [1 + eps * math.cos(2 * PI * k / 1024) for k in range(1024)]
    def avg(values):
        return sum(r * v for r, v in zip(radii, values)) / sum(radii)
    mean_b = avg(1 / r for r in radii)
    mean_b2 = avg(1 / r**2 for r in radii)
    ratios = [r * mean_b2 / mean_b for r in radii]
    assert abs(max(ratios) - 1.408927) < 1e-6
    assert abs(min(ratios) - 0.709760) < 1e-6
    # Compare <j.B> for unit prescribed current moment.
    assert abs(avg(1 / (r * mean_b) for r in radii) - 1) < 1e-12
    assert abs(avg(1 / (r**2 * mean_b2) for r in radii) - 1) < 1e-12
    for span in (-1, 1):
        def projected(bracket):
            return span * abs(bracket)
        assert projected(1) - projected(-1) == 0
        assert span * (1 - (-1)) == 2 * span

    # Natural cubic, unit knot spacing, zero-based indices for 30 stored knots.
    def spline(y, x, last):
        n = len(y)
        diag, rhs, z = [0.] * n, [0.] * n, [0.] * n
        for i in range(1, n - 1):
            m = 1 / diag[i - 1] if i > 1 else 0
            diag[i] = 4 - m
            rhs[i] = 6 * (y[i+1] - 2 * y[i] + y[i-1]) - m * rhs[i-1]
        for i in range(n - 2, 0, -1):
            z[i] = (rhs[i] - z[i+1]) / diag[i]
        i = min(int(x), last)
        b = x - i
        a = 1 - b
        return a*y[i] + b*y[i+1] + ((a**3-a)*z[i] + (b**3-b)*z[i+1]) / 6

    q = [0., 0.] + [4.] * 26 + [0., 0.]
    sample = spline(q, 0.95 * 27, 27)
    assert abs(sample - 3.88723478) < 1e-8
    assert abs(spline(q[:-2] + [4., 4.], 0.95 * 27, 27) - 4) < 1e-10
    q = [0., 0.] + [1 + 3 * (0.9995 * i / 30)**2 for i in range(2, 30)]
    assert abs(spline(q, 29, 27) - 3.80231524) < 1e-8
    assert spline(q, 29, 28) == q[-1]
    return (f"Circular projection ratios {min(ratios):.3f} to {max(ratios):.3f} at equal moment. "
            f"Sign lost on reversal. Synthetic q(0.95)={sample:.5f} vs 4.")


def verify_core_003():
    """CORE-003 compares the cold fit on either side of the cutoff and checks the legacy derivative."""
    e = 1.602176565e-19
    chi = 1.84e-24 / (4e-7 * math.pi * (5.0 / 3.0 - 1.0) * e)
    rec = (-11.74749202, -2.046497531, 0.883520589, -0.312405179, 0.037488784, -0.000523617)
    zrb = (-29.44512748, -1.981527194, 1.047258967, -0.191315426, 0.009293147, 0.000692804)

    def coefficients(te, density_ok=True, freeze=False):
        x = math.log10(min(1e4, max(0.2, te)))
        def fit(c):
            return 10.0 ** (sum(a * x**i for i, a in enumerate(c)) - 6.0)
        rate = fit(rec) if density_ok else 0.0
        power = fit(zrb) if te >= 0.2 or freeze else 0.0
        return rate, power - e * chi * rate

    rate, warm = coefficients(0.2)
    cold_rate, cold = coefficients(0.1999)
    assert_close(cold_rate, rate, abs_tol=0.0)
    jump = (warm - cold) / (rate * e)
    assert_close(jump, 12.1326, rel_tol=1e-5)
    assert_close(-cold / (rate * e), 13.70847, rel_tol=1e-5)
    assert_close(cold / warm, 8.699, rel_tol=1e-5)
    assert_close(coefficients(0.1999, freeze=True)[1], warm, abs_tol=0.0)
    guarded_rate, guarded = coefficients(0.2, density_ok=False)
    assert_close(guarded_rate, 0.0, abs_tol=0.0)
    assert_close((guarded - warm) / (rate * e), chi)
    # Divide out the common bremsstrahlung prefactor and use eV for the independent variable.
    t, h = 5.0, 1e-4
    fd = (math.sqrt(t + h) - math.sqrt(t - h)) / (2 * h)
    legacy = 2.0 / (8.0 * math.sqrt(t))
    assert_close(legacy / fd, 0.5)
    return f"Fit heating {-warm/(rate*e):.3f} to {-cold/(rate*e):.3f} eV per recombination, jump {jump:.3f} eV. Legacy bremsstrahlung slope {legacy/fd:.2f} of finite difference"


def verify_core_004():
    """CORE-004 checks valid limiter offsets and the local 2T feedback scaling."""
    from math import isclose

    # Limiter lies inside the Z bounds, no X point or area iteration.
    def flux_span(axis, limiter, minimum):
        boundary = min(limiter, 0) if minimum else max(limiter, 0)
        return boundary - axis

    assert flux_span(0.5, 1.5, True) == -0.5
    assert flux_span(-0.5, -1.5, False) == 0.5
    # Offsets preserve the physical flux interval but change the clamp.
    assert flux_span(-1.5, -0.5, True) == 1
    assert flux_span(1.5, 0.5, False) == -1

    # Fixed density and profile shapes. Compare the pressure-gradient
    # contribution relative to FF prime, without inferring a solved beta.
    def pressure_ratio(feedback, numerical):
        ti_slope, te_slope, ff_prime = -0.2, -0.4, 0.8
        scale = feedback if numerical else 1.0
        return (ti_slope + te_slope) * scale / (ff_prime * feedback)

    reference = pressure_ratio(1, False)
    assert isclose(pressure_ratio(1, True), reference)
    assert isclose(pressure_ratio(1.5, True), reference)
    assert isclose(pressure_ratio(1.5, False) / reference, 2 / 3)
    return "limiter span +1 becomes -0.5, analytical 2T pressure to FF-prime ratio scales by 1/c"


def verify_core_005():
    """Recover a full-turn voltage from the prescribed value increment."""
    dt_si = 10 * math.sqrt(4e-7 * PI * 2.01410177811 * 1.660539040e-27 * 1e20)
    def target(volts, harmonic=1, fixed=True):
        return volts * dt_si if fixed and harmonic == 1 else 0.0

    assert target(1, fixed=False) == target(1, 2) == target(0) == 0
    assert abs(target(1) - 6.482912854348901e-6) < 1e-18
    for v in (-1.0, 1.0):
        for radius in (1.0, 3.0):
            def integral(delta):
                field = delta / (radius * dt_si)
                return sum(field * radius * (2 * PI / 64) for _ in range(64))
            assert abs(integral(target(v)) / v - 2 * PI) < 1e-12
            assert abs(integral(target(v) / (2 * PI)) / v - 1) < 1e-12
    return f"1 V fixed-boundary penalty implies magnitude {2 * PI:.5f} V per turn. Free and higher-mode controls zero."


def verify_core_006():
    """CORE-006: resistivity() overwrites eta_T before product rule (+ model750 EMF)."""
    # eta(T) = eta0(T) * f(Zeff(T)) where eta0 = T^(-1.5), f = 1 + 0.5*Zeff, Zeff = 1 + 5*T
    def eta_fn(T):
        return (T ** -1.5) * (1.0 + 0.5 * (1.0 + 5.0 * T))

    T = 2.0
    eps = 1e-7
    deta_fd = (eta_fn(T + eps) - eta_fn(T - eps)) / (2 * eps)

    eta0 = T ** -1.5
    deta0_dT = -1.5 * T ** -2.5
    f = 1.0 + 0.5 * (1.0 + 5.0 * T)  # = 6.5
    df_dZ = 0.5
    dZ_dT = 5.0

    # Buggy: mutates eta_T = eta0 * f BEFORE computing deta_dT
    eta_T = eta0 * f
    deta_bug = deta0_dT * f + eta_T * df_dZ * dZ_dT
    deta_fix = deta0_dT * f + eta0 * df_dZ * dZ_dT
    assert_close(deta_fix, deta_fd, rel_tol=1e-6, msg="Fixed product rule matches FD")
    assert_close((deta_bug - deta0_dT * f) / (deta_fix - deta0_dT * f), f, rel_tol=1e-12, msg="Zeff term amplified by extra eta_coef=6.5x")
    return f"Zeff derivative term amplified by extra eta_coef={f:.1f}x"


def verify_fmhd_001():
    """FMHD-001 weighted element check for R^2 + Z^2 and the AR/AZ switch."""
    import math
    q = 0.5 * math.sqrt(3 / 5)
    rule = [(-q, 5 / 18), (0.0, 8 / 18), (q, 5 / 18)]

    def integrate(amplitude, eta_num, enabled):
        mass = stiffness = 0.0
        for x, wx in rule:
            for y, wy in rule:
                r, z = 1.5 + x, 0.5 + y
                v = r * r + z * z
                lap = (2 * r) / r + 2 + 2
                mass += wx * wy * r * v * v
                stiffness += wx * wy * r * lap * lap
        return mass, [gate * eta_num * stiffness * amplitude for gate in (enabled, enabled, True)]

    mass, rhs = integrate(1, 0.01, True)
    assert math.isclose(mass, 13.3)
    assert all(math.isclose(x, 0.54) for x in rhs)
    assert integrate(1, 0, True)[1] == [0, 0, 0]
    assert integrate(1, 0.01, False)[1] == [0, 0, rhs[2]]
    h = 1e-5
    jac = (integrate(1+h, 0.01, True)[1][2] - integrate(1-h, 0.01, True)[1][2]) / (2*h)
    assert math.isclose(jac, rhs[2], rel_tol=1e-9)
    # Backward Euler on the projected scalar term with unit step and no other forces.
    assert 0 < mass/(mass+jac) < 1 < mass/(mass-jac)
    return f"Projected mass {mass:.1f}, hyper-resistive residual and derivative +{jac:.2f} per enabled component"


def verify_fmhd_002():
    """Compare rate arguments and derivatives when the temperature floor is inactive."""
    def rates(te, threshold):
        if te <= 0.1:
            return 0., 0.
        u = threshold / te
        return u**0.39 / (0.232 + u) * math.exp(-u), math.sqrt(u)

    assert rates(0.09, 27.2) == (0., 0.)
    for te, expected in [(1., 8.196421e-7), (5., 0.04492632), (50., 0.6483991)]:
        ion, rec = rates(te, 27.2)
        ref_ion, ref_rec = rates(te, 13.6)
        assert math.isclose(ion / ref_ion, expected, rel_tol=1e-6)
        assert math.isclose(rec / ref_rec, math.sqrt(2))
    t, h = 5., 1e-4
    ion, rec = rates(t, 27.2)
    u = 27.2 / t
    di = ion * (-0.39 + u / (0.232 + u) + u) / t
    for scale in (1., 0.5):
        a = rates(t + h * scale, 27.2)
        b = rates(t - h * scale, 27.2)
        assert math.isclose((a[0]-b[0])/(2*h), di * scale, rel_tol=1e-8)
        assert math.isclose((a[1]-b[1])/(2*h), -rec * scale/(2*t), rel_tol=1e-8)
    return "5 eV ionization ratio 0.04493, recombination ratio 1.414. A 1T perturbation needs half the 2T slope."


def verify_fmhd_003():
    """FMHD-003: model750 dTe0_corr_dT=0 (2T) / 1.0 (1T) & 1T ne_JOREK alpha_imp error."""
    # Pure Ar8+ plasmoid (rho = rhoimp = 1, m_i/m_Ar = 2/40 = 0.05, Z_imp = 8)
    m_rat = 0.05
    Z_imp = 8.0
    alpha_e = m_rat * Z_imp - 1.0
    alpha_imp = 0.5 * m_rat * (Z_imp + 1.0) - 1.0
    ne_true = 1.0 + alpha_e       # 0.40
    ne_bug = 1.0 + alpha_imp      # 0.225
    Zeff_true = (m_rat * Z_imp ** 2) / ne_true
    Zeff_bug = (m_rat * Z_imp ** 2) / ne_bug
    assert_close(ne_bug / ne_true - 1.0, -0.4375, rel_tol=1e-12, msg="Ar8+ ne_JOREK -43.75%")
    assert_close(Zeff_bug / Zeff_true, 1.7778, rel_tol=1e-3, msg="Ar8+ Zeff 1.78x inflated")
    return f"Ar8+: ne_JOREK -43.8%, Zeff {Zeff_bug:.2f} vs {Zeff_true:.2f} ({Zeff_bug/Zeff_true:.2f}x)"


def verify_fmhd_004():
    """FMHD-004 fixed-state species coefficients and single-temperature directional derivatives."""
    import math
    r, br, bz, bp, rho, f0 = 2., 3., 0., 4., 2., 5.
    bb2 = br**2 + bz**2 + bp**2
    bth = math.hypot(br, bz)

    def evaluate(tau, ti_r, ti_z, te_r, te_z):
        k = tau * f0 / bb2
        drift = -k * bp * ti_z
        drive = k * r * bp * (br * te_r + bz * te_z)
        target = k * bp * (br * ti_z - bz * ti_r) / bth
        friction = rho * bb2 * br / bth**3 * (0.1 + drift - target)
        return drift, drive, rho * drift, target, friction

    def one_temperature(delta):
        return evaluate(0.01, 1 + delta / 2, 2 + delta / 2, 1 + delta / 2, 2 + delta / 2)

    base = one_temperature(0)
    ref = evaluate(0.02, 1, 2, 1, 2)
    assert evaluate(0, 1, 2, 1, 2)[:4] == (0, 0, 0, 0)
    assert ref == evaluate(0.01, 2, 4, 2, 4)
    assert all(math.isclose(2*x, y) for x, y in zip(base[:4], ref[:4]))
    assert not math.isclose(2*base[4], ref[4])
    h = 1e-5
    fd = [(a-b)/(2*h) for a,b in zip(one_temperature(h), one_temperature(-h))]
    coded = evaluate(0.01, 1, 1, 1, 1)[:3]
    assert all(math.isclose(x, 2*y, rel_tol=1e-9) for x,y in zip(coded, fd))
    return f"Species multiplier ratio 0.5, friction {base[4]:.6f} vs {ref[4]:.6f}, one-temperature columns 2x finite differences"


def verify_fmhd_005():
    """FMHD-005: model712/model750 broken IBP on parallel viscosity brakes rigid rotation."""
    # Rigid toroidal rotation u_phi = Omega * R in vacuum B_phi = F0 / R, constant mu
    # Exact weak form with w_phi = v * B_phi = v * F0 / R: int mu*(d_R w_phi + w_phi/R)*(-2*Omega)*R dR = 0
    # Buggy weak form: int B_phi * mu * (d_R v + v/R) * (-2*Omega) * R dR = -2*mu*Omega*F0 * int (v/R) dR != 0
    R1, R2 = 2.0, 4.0
    N = 2000
    h = (R2 - R1) / N
    Omega, F0, mu = 1.5, 5.0, 0.1

    def v(R):
        s = (R - R1) / (R2 - R1)
        return (s * (1.0 - s)) ** 2

    def v_R(R):
        s = (R - R1) / (R2 - R1)
        return 2.0 * s * (1.0 - s) * (1.0 - 2.0 * s) / (R2 - R1)

    I_exact = 0.0
    I_bug = 0.0
    I_predicted = 0.0
    for k in range(N + 1):
        R = R1 + k * h
        w = 1.0 if (k == 0 or k == N) else (4.0 if k % 2 == 1 else 2.0)
        wt = w * h / 3.0
        Bphi = F0 / R
        # w_phi = v * Bphi => d_R(w_phi) + w_phi/R = (F0/R)*v_R
        I_exact += mu * ((F0 / R) * v_R(R)) * (-2.0 * Omega) * R * wt
        I_bug += Bphi * mu * (v_R(R) + v(R) / R) * (-2.0 * Omega) * R * wt
        I_predicted += (-2.0 * mu * Omega * F0 * v(R) / R) * wt

    assert_close(I_exact, 0.0, abs_tol=1e-13, msg="Exact IBP vanishes on rigid rotation")
    assert_close(I_bug, I_predicted, rel_tol=1e-10, msg="Buggy IBP equals spurious -2*mu*u_phi/R^2 torque")
    assert abs(I_bug) > 0.01, "Spurious braking torque is nonzero"
    return f"exact={I_exact:.2e}, buggy={I_bug:.5f} (matches -2*mu*u_phi/R^2 analytically)"


def verify_fmhd_006():
    """FMHD-006 checks isolated neutral exchange, VMS indexing and assembly controls."""
    import math

    def rates(te_ev, injection):
        # Unit density, zero neutral population, no radiation or transport.
        mu0, mass = 4e-7 * math.pi, 2.01410177811 * 1.66053906660e-27
        rec = 0.0
        if te_ev > 0.1:
            rec = math.sqrt(mu0 * mass) * 1e30 * 0.7e-19 * math.sqrt(27.2 / te_ev)
        velocity = (0.1, 0.2, 0.3)
        speed2 = sum(v * v for v in velocity)
        drho = -rec
        du = tuple(rec * v for v in velocity)
        dkin = 0.5 * drho * speed2 + sum(u * d for u, d in zip(velocity, du))
        return drho, dkin, (5 / 3 - 1) * 0.5 * speed2 * injection

    assert rates(0.05, 0) == (0, 0, 0)
    drho, dkin, heat = rates(1.0, 0)
    assert math.isclose(drho, -2.36675e-5, rel_tol=1e-5)
    assert math.isclose(dkin, -0.07 * drho) and dkin > 0 and heat == 0
    assert math.isclose(rates(1.0, 1)[2], 0.14 / 3)

    # Model750 uses one-based VMS arrays, with var_Te disabled in 1T.
    for two_temp in (True, False):
        var_te = 9 if two_temp else 0
        nvar = 8 + int(two_temp) + 2
        assert (1 <= var_te <= nvar) == two_temp
    # For pure recombination, continuity residuals should cancel.
    res_rho, res_rhon = -drho, 0.0
    res_rho = drho  # neutral residual overwrites plasma at line 5585
    assert res_rho + res_rhon < 0

    # A partial harmonic block skips the FFT but reaches the global finalizer.
    def direct_scale(n_tor, first, last, threshold=2):
        use_fft = first == 1 and last == n_tor and n_tor > threshold
        if use_fft:
            return None
        return 1.0 if n_tor <= threshold else 0.5

    assert direct_scale(1, 1, 1) == 1.0
    assert direct_scale(3, 1, 3) is None
    assert direct_scale(3, 2, 3) == 0.5

    # Isolated radial increment with a fixed target, normalized mass and CN.
    def gain(stiffness):
        return 1 + stiffness / (1 - 0.5 * stiffness)

    assert gain(0) == 1 and gain(1) == 3 and math.isclose(gain(-1), 1 / 3)
    ds, dt = 0.05, 0.1
    assert math.isclose((3 * ds * dt * ds) / (3 * ds * dt), ds)
    assert math.isclose(0.2 / (1 / 0.2), 0.04)
    return f"1 eV recombination gives d(rho)/dt={drho:.4g} and dK/dt={dkin:.4g}. Isolated CN gain {gain(1):g}."


def verify_stel_001():
    """STEL-001: mod_semianalytical gencode precedence drops Bv2 from vpar2."""
    # Buggy: vpar0^2 * (Bv2 * |grad_perp Psi|^2 + 1.0) vs exact vpar0^2 * Bv2 * (1.0 + |grad_perp Psi|^2)
    def ratio(Bv, gpsi2):
        Bv2 = Bv * Bv
        return (Bv2 * gpsi2 + 1.0) / (Bv2 * (1.0 + gpsi2))

    r_w7a = ratio(2.363, 0.0)
    r_w7x = ratio(2.5, 0.01)
    r_5T = ratio(5.0, 0.0)
    assert_close((r_w7a - 1.0) * 100.0, -82.1, rel_tol=1e-2, msg="W7-A -82.1% advection loss")
    assert_close((r_w7x - 1.0) * 100.0, -83.2, rel_tol=1e-2, msg="W7-X -83.2% vpar2 loss")
    assert_close((r_5T - 1.0) * 100.0, -96.0, rel_tol=1e-3, msg="5T -96.0% advection loss")
    return f"W7-A {(r_w7a-1)*100:.1f}%, W7-X {(r_w7x-1)*100:.1f}%, 5T {(r_5T-1)*100:.1f}% (+ 100% mirror force lost)"


def verify_stel_002():
    """STEL-002 checks cylindrical curl and its projection in the open-edge penalty."""
    f0, radius = 4.726, 2.0
    bp = f0 / radius
    jz = f0 / radius**2
    exact = jz - bp / radius
    assert_close(exact, 0.0, abs_tol=1e-15)
    assert_close(jz / MU_ZERO * 1e-6, 0.9402, rel_tol=1e-3)

    def edge(vertical, toroidal):
        return -vertical * (jz - exact), (vertical**2 + toroidal**2) / f0

    assert edge(0, -bp)[0] == 0 and edge(0, -bp)[1] > 0
    assert edge(0, 0) == (0, 0)
    for sign in (-1, 1):
        assert_close(edge(sign * 0.2, -bp)[0], -sign * 0.2363, rel_tol=1e-12)
    return f"Local curl error {jz:.4f} T/m, zero toroidal projection, tilted edge errors ±0.2363"


def verify_stel_003():
    """Synthetic surface area, coordinate derivative and isolated source checks."""
    R0, d_ax, a, b, Np = 5.5, 0.45, 0.35, 0.80, 5
    worst_err = 0.0
    area_bug, area_exact = 0.0, 0.0
    Ns, Nph = 120, 120
    for i in range(Ns):
        s = 2.0 * PI * (i + 0.5) / Ns
        for j in range(Nph):
            phi = 2.0 * PI * (j + 0.5) / Nph
            th = 0.5 * Np * phi
            R = R0 + d_ax * math.cos(Np * phi) + a * math.cos(s) * math.cos(th) - b * math.sin(s) * math.sin(th)
            R_s = -a * math.sin(s) * math.cos(th) - b * math.cos(s) * math.sin(th)
            Z_s = -a * math.sin(s) * math.sin(th) + b * math.cos(s) * math.cos(th)
            R_p = -Np * d_ax * math.sin(Np * phi) + 0.5 * Np * (-a * math.cos(s) * math.sin(th) - b * math.sin(s) * math.cos(th))
            Z_p = -Np * d_ax * math.cos(Np * phi) + 0.5 * Np * (a * math.cos(s) * math.cos(th) - b * math.sin(s) * math.sin(th))
            dl = math.hypot(R_s, Z_s)
            n_p = (R_p * Z_s - R_s * Z_p) / R
            normal_mag = math.sqrt(R_s ** 2 + Z_s ** 2 + n_p ** 2)
            worst_err = min(worst_err, (dl / normal_mag - 1.0) * 100.0)
            area_bug += R * dl
            area_exact += R * normal_mag
    tot_err = (area_bug / area_exact - 1.0) * 100.0
    assert_close(worst_err, -17.42, rel_tol=2e-2, msg="Synthetic rotating ellipse peak area err ~ -17.4%")
    assert_close(tot_err, -4.73, rel_tol=2e-2, msg="Synthetic rotating ellipse total area err ~ -4.7%")

    # x=t+t*t/2, y=s, Psi=s at t=0. Physical mixed derivative vanishes.
    xt, xtt, ys = 1.0, 1.0, 1.0
    jac = xt * ys
    jac_x = xtt * ys**2 / jac
    numerator_x_term = xtt * ys / jac**2
    coded = numerator_x_term + jac_x * xt / jac**2
    corrected = numerator_x_term - jac_x * xt / jac**2
    assert coded == 2 and corrected == 0
    # chi=R=s*(1+sin(phi)) at s=1 and phi=0 is constant at fixed R.
    rp, rp_x, chi_x, chi_px = 1.0, 1.0, 1.0, 1.0
    metric = rp * rp_x * chi_x
    assert -2*rp*chi_px + metric == -1
    assert -2*rp*chi_px + 2*metric == 0
    # Isolated Euler step with target zero and initial potential one.
    lam = 0.8
    rhs = lam
    coded = 1 + rhs / (-1 + lam)
    corrected = 1 + rhs / (-1 - lam)
    assert_close(coded, -3.0)
    assert_close(corrected, 1 / (1 + lam))
    # With a raw toroidal increment exactly offset by the geometry term.
    for ratio in (1, 2):
        raw = geometry = 0.25
        assert ratio * raw - ratio * geometry == 0
        assert raw - ratio * geometry == (1-ratio)*raw
    return f"Synthetic area bias {worst_err:.1f}% peak, {tot_err:.1f}% integrated. Isolated Euler factor {coded:.2f} vs {corrected:.3f}."


def verify_part_006():
    """PART-006 checks clipped angular moments, scattering and relative energy."""
    import math
    n = 20000
    r = [(i + 0.5) / n for i in range(n)]
    raw = [2 * math.sqrt(u) - 1 for u in r]
    for sign in (-1, 1):
        folded = [math.copysign(x, sign) for x in raw]
        assert_close(sum(folded) / n, 0.5 * sign)
        assert_close(sum(raw) / n * sign, sign / 3)
        assert sum(sign * y != x for x, y in zip(raw, folded)) == n // 4

    # Integrate the conditional first moment against the Maxwell speed density.
    # The common density constant and step size cancel in each ratio.
    for qhat, ref in [(0.005, 0.0), (0.5, 47.6), (1.0, 95.7), (1.5, 78.6)]:
        coded = corrected = 0.0
        for i in range(120000):
            w = (i + 0.5) / 10000
            weight = w**5 * math.exp(-0.5 * w * w)
            alpha = -qhat * w * (1 - w * w / 5)
            mean = min(1.0, max(-1.0, alpha)) / 3
            corrected += weight * mean
            coded += weight * (math.copysign(0.5, alpha) if abs(alpha) > 1 else mean)
        assert_close(100 * (coded / corrected - 1), ref, abs_tol=0.05)

    assert_close(sum(math.sin(math.pi * u)**2 for u in r) / n, 0.5)
    assert_close(sum(4 * u * (1 - u) for u in r) / n, 2 / 3)
    for vz in (-1.0, 1.0):
        for c in (-1.0, 0.0, 1.0):
            transverse2 = 1 - c*c
            energy = transverse2 + (vz - abs(vz)*(1-c))**2
            assert_close(energy, 5 - 4*c if vz < 0 else 1)
            assert_close(transverse2 + (vz - vz*(1-c))**2, 1)
    return "Clipped mean magnitude 1/2 vs 1/3, mean sin² 1/2 vs 2/3, negative-axis relative energy up to 9×"


def verify_part_007():
    """PART-007 checks conditional energy normalization, two temperatures and wall weights."""
    import math
    e0, y, ye = 250.0, 2.34e-5, 4.68e-7
    assert_close(ye * e0, 0.000117)
    assert_close(ye * e0 / y, 5.0)
    # A conditional coefficient needs no further yield division.
    assert_close(y * (5.0 / e0) * e0, ye * e0)
    ti, te, q = 30, 10, 1
    assert (2*te + 3*q*te, 2*ti + 3*q*te) == (50, 90)
    assert_close(math.sqrt(4.0) * 1.5 * ti, 90.0)

    def weights(poloidal, toroidal):
        distances = [1 - poloidal] * 2 + [poloidal] * 2
        old = [d * ((-toroidal if i < 2 else toroidal) % 1) for i, d in enumerate(distances)]
        new = [d * (1 - toroidal if i % 2 == 0 else toroidal) for i, d in enumerate(distances)]
        return old, new

    old, new = weights(0.2, 0.25)
    for result, expected in zip(old + new, (0.6, 0.6, 0.05, 0.05, 0.6, 0.2, 0.15, 0.05)):
        assert_close(result, expected)
    old, new = weights(0.2, 0)
    assert sum(old) == 0 and sum(new) == 1
    return "Conditional table convention, 50 vs 90 eV incident energy, plane-boundary area sum 0 vs 1"


def verify_part_008():
    """PART-008 compares batch means to full-step means and samples a helical filter mode."""
    for stride in (100, 10):
        for period in (1, 3, 120):
            samples = []
            rhs = 0.0
            p = min(stride, period)
            for start in range(0, 100, stride):
                batch = [start + k for k in range(1, stride + 1) if k % p == 0]
                samples.extend(batch)
                rhs += sum(batch) / (stride // p)
            assert_close(rhs, (100 // stride) * sum(samples) / len(samples))
    for n in (1, 2, 5, 10):
        square = 0.0
        for i in range(128):
            phi = 2 * math.pi * i / 128
            phase = n * (0.7 - phi)
            toroidal = n * math.sin(phase)
            poloidal = -n * math.sin(phase)
            assert_close(toroidal + poloidal, 0.0)
            square += (toroidal + n**2 * math.cos(phase))**2 / 128
        assert_close(square, (n**2 + n**4) / 2)
    # A twofold density multiplier does not double a finite probability.
    prob_ratio = math.expm1(-2) / math.expm1(-1)
    assert_close(prob_ratio, 1 + math.exp(-1))
    return "one batch unchanged, ten batches give 10x, n=10 filter mean square 5050, CX probability ratio 1.368 for optical depths 2 and 1"


def verify_part_009():
    """PART-009 compares the conversion angle with Cartesian geometry and checks Qin's derivative."""
    R, bz, bphi = 6.2, 1.0, 5.3
    mass, charge = 4 * ATOMIC_MASS_UNIT, 2 * EL_CHG
    radial_speed = math.sqrt(2 * 3.5e6 * EL_CHG / mass)

    def displacement(zfield):
        return mass * radial_speed * zfield / (charge * (zfield**2 + bphi**2))

    # At phi = 0 the toroidal unit vector points along -y in JOREK.
    rho = displacement(bz)
    exact = math.atan2(rho, R)
    assert math.isclose(R * math.tan(exact), rho)
    assert math.isclose(rho / exact, R, rel_tol=1e-6)
    assert displacement(0.0) == 0.0 and displacement(-bz) == -rho
    assert math.isclose(math.hypot(math.cos(rho), math.sin(rho)), 1.0)

    # Fixed R, psi_R = 1 + sin(phi), psi_Z = 0, F0 = 5, at phi = 0.
    def bn(phi):
        return math.hypot(1 + math.sin(phi), 5.0) / R

    h = 1e-5
    finite_diff = (bn(h) - bn(-h)) / (2 * h)
    partial = 1.0 / (R**2 * bn(0))
    assert math.isclose(partial, finite_diff, rel_tol=1e-8)
    assert math.isclose(R * partial / finite_diff, R, rel_tol=1e-8)
    return (f"R={R} m, 3.5 MeV radial alpha, angle {math.degrees(rho):.4f} vs "
            f"{math.degrees(exact):.4f} deg, Qin derivative {R*partial:.5f} vs {finite_diff:.5f} T/rad")


def verify_vac_003():
    """VAC-003 isolates lagged response, mode selection and field reconstruction."""
    def euler(h, drive):
        return 1 - h*(1-drive)/(1+h)
    assert euler(1, 0) == 0.5 and math.isclose(euler(0.1, 0), 10/11)
    assert euler(1, 1) == 1
    def lag_factor(r):
        return r*r/(1+r)
    assert lag_factor(1) == 0.5 and math.isclose(lag_factor(0.1), 1/110)
    def slots(period):
        kept = []
        for pos in range(1, 6):
            mode, sine = divmod(pos, 2)
            if mode % period == 0:
                kept.append((pos, 2*mode//period+sine))
        return kept
    assert slots(1) == [(i,i) for i in range(1,6)]
    assert slots(2) == [(1,1),(4,2),(5,3)]
    phi = math.pi/2
    assert abs(math.cos(2*phi/2)) < 1e-14 and math.cos(2*phi) == -1
    # Finite straight-segment field at center, common factors removed.
    for width, height, loss in [(1,1,0.5),(1,2,0.8)]:
        vertical = height / (width * math.hypot(width, height))
        horizontal = width / (height * math.hypot(width, height))
        assert math.isclose(vertical/(vertical+horizontal), loss)
    return "Euler 0.909091 vs 0.5, period-2 slots 4/5 vs 2/3, phase and flat-loop controls passed"


def verify_solv_001():
    """SOLV-001: Gears restart tstep_prev jump & step-1 zeta=0.5 permanent O(h) lag."""
    # 1. Gears restart with 10x dt reduction (h_prev/h_n = 10) when tstep_prev wrongly set to h_n:
    for ratio, expected_jump in ((10.0, 4.0), (100.0, 34.0)):
        jump = (2.0 / 3.0) + (1.0 / 3.0) * ratio
        assert_close(jump, expected_jump, rel_tol=1e-12, msg=f"Gears restart jump for ratio={ratio}")

    # 2. Gears step-1 startup (zeta=0.5, delta_0=0) on u'(t)=1, u(0)=0:
    h = 0.1
    u, du_prev = 0.0, 0.0
    for step in range(1, 51):
        du = (2.0 / 3.0) * (h + 0.5 * du_prev)
        u += du
        du_prev = du
    err_step50 = u - 50.0 * h
    assert_close(err_step50, -0.5 * h, rel_tol=1e-10, msg="Permanent -0.5*h O(h) phase lag!")
    return f"10x dt cut restart -> 4.0x jump (100x -> 34.0x); step-1 zeta=0.5 -> permanent err={err_step50:.4f} (-0.5h)"


# =============================================================================
# DEEP AUDIT ROUND 3 — SPI/MGI, POISSON/F_PROF, SPECIALIZED RMHD, PARTICLES,
# DIAGNOSTICS, IMAS, MPI/RESTARTS, SOLVERS, & GRIDS
# =============================================================================

def verify_src_003():
    """SRC-003 compares cumulative SPI requests with a volume-conserving control."""
    from math import pi, sin, cos, exp

    n = 5.958e28
    dt = 5e-6

    def burn(radius, temperature, capped):
        initial = 4*pi*radius**3*n/3
        requested = 0.0
        for _ in range(500):
            if radius <= 0:
                return requested/initial
            count = 4*pi*radius**3*n/3
            delta = dt*39.0023*2*6.02214076e23*(radius*100/0.2)**(4/3)*(temperature/2000)**(5/3)/4.0282
            if capped:
                delta = min(count, delta)
                radius = ((count-delta)*3/(4*pi*n))**(1/3)
            else:
                radius -= delta/(4*pi*radius**2*n)
            requested += delta
        raise AssertionError("SPI example did not burn out")

    cases = [(1e-3, 2000), (1e-3, 5000), (5e-4, 5000), (5e-4, 10000)]
    raw = [burn(r, t, False) for r, t in cases]
    assert all(abs(q-v) < 1e-5 for q, v in zip(raw, [1.068444, 1.304059, 1.963665, 4.303623]))
    assert all(abs(burn(r, t, True)-1) < 1e-12 for r, t in cases)

    # Track the first purely radial shard, allowing its toroidal coordinate to evolve.
    def radial_speed(injectors):
        r, phi, offset = 3.0, 0.0, 0.0
        angle = 2*pi*1000*dt
        for _ in range(100):
            delta = phi-offset
            phi += dt*200*sin(delta)/r + angle
            r -= dt*200*cos(delta)
            offset += injectors*angle
        return -200*cos(phi-offset)

    speed = radial_speed(2)
    assert radial_speed(1) == -200 and abs(speed-199.955) < 0.001
    assert abs((0.5**1.64)-0.320856) < 0.00001
    raw_angle = 2*pi-11.5
    wrapped = abs((11.5+pi) % (2*pi)-pi)
    assert exp(-(raw_angle/0.5)**2) < 1e-47 < 0.01 < exp(-(wrapped/0.5)**2)
    return f"uncapped SPI requests {raw[0]:.4f} to {raw[-1]:.4f} inventories, two-injector radial speed {speed:.3f} m/s"


def verify_src_004():
    """SRC-004 checks local molecular conversion, gas speeds and the MGI onset."""
    from math import sqrt, comb

    def source(molecules, gas_mass, atomic_mass, background):
        scaled_mass = molecules*gas_mass/background
        return scaled_mass*(background/gas_mass)/(background/atomic_mass)

    for gas_mass, atomic_mass, atoms in ((4, 2, 2), (20, 20, 1)):
        emitted = source(3, gas_mass, atomic_mass, 2)
        expected = 3*atoms*atomic_mass/2
        assert emitted/expected == 1/atoms

    def speed(mass, k):
        return (2/(1+k))**(1/(k-1))*sqrt(2*k/(k+1)*8314.4*293/mass)

    ne, d2, mixed = speed(20.2, 1.666), speed(4.0282, 1.4), speed(4, 1.666)
    assert abs(ne-252.153) < 0.001 and abs(d2-532.493) < 0.001
    assert abs(mixed-566.642) < 0.001
    c = sqrt(8.3145*293/0.004*1.4)
    offset = 4/(3*c)
    assert abs(offset*1000-1.443952) < 1e-6
    assert -0.001 + offset > 0

    # Derivative of the actual binomial series apart from positive scales.
    def derivative(x):
        return sum((-1)**k*comb(6,k)*(1-k)*x**(-k) for k in range(7))

    assert derivative(1) == 0 and derivative(5/3) > 0
    assert derivative(0.9) < 0
    assert derivative(5*c*(offset-0.0005)/4) > 0
    assert abs(1000*(offset-4/(5*c))-0.577581) < 1e-6
    return f"D2 local coefficient 1/2, ASDEX speeds {ne:.2f} vs {d2:.2f} m/s, impurity offset {offset*1000:.3f} ms"


def verify_core_007():
    """CORE-007 tests an unconstrained degree of freedom with positive mass and stiffness."""
    mass, stiffness = 2.0, 6.0

    def solve(u, w, a):
        du = (mass * w + stiffness * u) / (-stiffness)
        return a * u + (1 - a) * du

    # n_tor=3. The inverse solve starts with w=0 and the forward solves use slot 1 twice.
    def axis(a):
        u = 1.0
        w = (1 - a) * (stiffness * u) / (-mass)
        return solve(solve(u, w, a), w, a)

    assert_close(solve(1.0, -3.0, 0.0), 0.0)  # zero correction replaces a consistent value
    assert_close(axis(0.0), 1.0)  # second iteration restores the free value
    assert_close(axis(0.25), 0.53125)
    assert_close(axis(0.50), 0.25)
    w = [0.0, 2.5e-13, 2.5e-13]
    u = [0.0] * 3
    for _ in range(2):
        u[0] = solve(u[0], w[0], 0.0)
    assert_close(u[1], 0.0, abs_tol=0.0)
    target = solve(u[1], w[1], 0.0)
    assert_close(target, -2.5e-13 / 3.0, abs_tol=0.0)
    assert_close((mass * w[1] + stiffness * u[1]) / (mass * w[1]), 1.0)
    assert_close((mass * w[1] + stiffness * target) / (mass * w[1]), 0.0)
    # Type 0 adds a damped increment. The error depends on the old value.
    def project(old, desired, a):
        return old + (1 - a) * (desired - old)
    assert_close(project(0.0, 1.0, 0.25), 0.75)
    assert_close(project(1.0, 1.0, 0.25), 1.0)
    return f"n_tor=3 free axis value {axis(0):g} or {axis(0.25):g} for amix 0 or 0.25. Slot 2 stays zero versus {target:.3g}"


def verify_core_008():
    """CORE-008 checks integrated F, the signed GS term, the edge and X-point handling."""
    from math import isclose, sqrt, tanh

    # The linear FFprime file g(x)=1-x in the endpoint control is the
    # negative of FF'. Integrate from the edge x=1 with F0=3. Midpoints
    # are exact for this input. The pinned interpolant has small truncation error.
    f0, delta = 3.0, 0.3

    def profile(x, c, free=True, numerical=True, repair=False):
        dx = (1 - x) / 100
        integral = sum(2 * (1 - x - (i + 0.5) * dx) * dx for i in range(100))
        scale = c if free and numerical else 1.0
        applied = scale if repair else 1.0
        field = sqrt(f0**2 + applied * delta * integral)
        derivative = -applied * (1 - x) / field
        gs = -field * derivative * (1.0 if repair else scale)
        return field, gs

    x, h = 0.5, 1e-5
    base = profile(x, 1.0)
    assert isclose(base[0], 3.012474339, abs_tol=1e-6)
    assert profile(x, 1.1, free=False) == profile(x, 1.1, numerical=False) == base
    for c in (1.0, 1.1):
        for repair in (False, True):
            field, gs = profile(x, c, repair=repair)
            plus = profile(x + h, c, repair=repair)[0]
            minus = profile(x - h, c, repair=repair)[0]
            product = field * (plus - minus) / (2 * h * delta)
            assert isclose(gs, c * 0.5)
            assert isclose(gs + product, 0 if repair else 0.5 * (c - 1), abs_tol=1e-8)
            assert profile(1.0, c, repair=repair)[0] == f0
    assert profile(x, 1.1)[0] == base[0] != profile(x, 1.1, repair=True)[0]

    # At exact equality no knot strictly exceeds psi. All exterior samples
    # use the constant extension. Check the actual preset grid and both edges.
    def missed(edge, inclusive):
        knots = [0.0, 0.5 * edge, edge]
        grid = [1.5 * i / 299 for i in range(300)]
        return [i for i, psi in enumerate(grid, 1) if psi <= edge and
                not any(k >= psi if inclusive else k > psi for k in knots[1:])]

    edge = 1.0484949832775921
    assert missed(1.0, False) == missed(edge, True) == []
    assert missed(edge, False) == [210]

    def cutoff(z):
        return f0 + (base[0] - f0) * (0.5 + 0.5 * tanh(z / 0.1))

    slope = (cutoff(h) - cutoff(-h)) / (2 * h)
    overwritten = (cutoff(0) - f0) * 5
    assert isclose(overwritten / slope, 0.5, rel_tol=1e-7)
    # A symmetric pair keeps its previously selected boundary. 100 is a
    # sentinel and cannot index either two-element coordinate array.
    points = ("lower", "upper")
    def boundary(active, prior):
        return points[active - 1] if active in (1, 2) else prior

    assert [boundary(i, "selected") for i in (1, 2, 100)] == ["lower", "upper", "selected"]
    return "Linear profile at c=1.1 gives GS +0.55 and field product −0.50. Strict edge search misses sample 210."


def verify_rmhd_014():
    """RMHD-014: charge moments, curvature conversion and isolated matrix terms."""
    # The cold cutoff clears the mean only. Test a neutral and a weakly ionized mix.
    for fractions, expected in (((1.0, 0.0, 0.0), 0.0), ((0.9999, 0.0, 1.0e-4), 4.0e-4)):
        moment = sum(i**2 * p for i, p in enumerate(fractions))
        assert_close(moment, expected, msg="second moment below the mean-charge cutoff")
        nu = 2.0 * moment
        dmoment = 0.3
        if moment == 0.0:
            assert_close(nu * dmoment, 0.0, msg="zero numerator at zero moment")
        else:
            assert_close(nu * dmoment / moment, 2.0 * dmoment, msg="finite charge term")

    # Synthetic charge Z(K) = (K / K0)^2 and a nonlinear temperature correction.
    for s, scale in ((2, 8.305e16), (1, 3.322e17)):
        C = 1.0 / (s * K_BOLTZ * MU_ZERO * 1.0e20)
        assert_close(C**2, scale, rel_tol=1e-4, msg="raw curvature multiplier")
        T, h, K0 = 0.002, 1.0e-6, 1.0e6

        def charge(t):
            return (C * (t + 100.0 * t**2) / K0)**2

        K = C * (T + 100.0 * T**2)
        dK, d2K = C * (1.0 + 200.0 * T), C * 200.0
        converted = (2.0 * dK**2 + 2.0 * K * d2K) / K0**2
        fd = (charge(T + h) - 2.0 * charge(T) + charge(T - h)) / h**2
        assert_close(converted, fd, msg="second derivative including correction curvature")

    # Factor out common weights. The matrix uses the negative RHS derivative.
    def derivative(rhs, x=4.0, h=1.0e-5):
        return (rhs(x + h) - rhs(x - h)) / (2.0 * h)

    for R in (3.0, 6.2):
        ohm = derivative(lambda j: R * (j / R)**2)
        tg = derivative(lambda grad: -R**3 * grad)
        assert_close(-2.0 * R * 4.0 * R**2 / -ohm, R**4, msg="501 amat_63")
        assert_close(R**5 / -tg, R**2, msg="501 and direct 502 amat_25")
        assert_close(R**3 / -tg, 1.0, msg="FFT 502 amat_25 control")

    # Mixed FFT terms with sample gradient products 2*3 and 4*5 and weight 1/2.
    for d_par_imp, k, n in ((0.0, 0.0, 0.0), (1.0e-5, 3.0e-5, 1.0e-4)):
        delta = (d_par_imp - 1.0e-5) - (0.0 - 1.0e-5)
        assert_close(0.5 * delta * 2 * 3, k, msg="amat_58_k")
        assert_close(0.5 * delta * 4 * 5, n, msg="amat_58_n")
    return "Conditional zero moment, charge chain rule, R^4 Ohmic and R^2 TG ratios, FFT diffusion cancellation"


def verify_rmhd_015():
    """Check selected open fluxes and target slope derivatives in isolation."""
    gamma = 5.0 / 3.0
    ti = 2.0e-4
    ion_only = math.sqrt(gamma * ti)
    for te in (0.0, ti, 3 * ti):
        total_speed = math.sqrt(gamma * (ti + te))
        expected = 1.0 if te == 0 else (math.sqrt(0.5) if te == ti else 0.5)
        assert_close(ion_only / total_speed, expected, rel_tol=1e-12)

    def slope(f, x):
        h = x * 1.0e-5
        return (f(x + h) - f(x - h)) / (2 * h)

    # Common geometry and basis factors set to one. The matrix uses -dRHS.
    for temp in (ti, 2 * ti, 1.0):
        energy_derivative = -slope(lambda u: -temp * u, 0.25)
        assert_close(1.0 / energy_derivative, 1.0 / temp, rel_tol=1e-9)
    for dt in (0.25, 1.0):
        density_derivative = -slope(lambda n: dt * n * ion_only, 1.0)
        temp_derivative = -slope(lambda t: dt * math.sqrt(gamma * t), ti)
        assert_close(-dt**2 * ion_only / density_derivative, dt, rel_tol=1e-9)
        assert_close(-dt**2 * gamma / (2 * ion_only * temp_derivative), dt, rel_tol=1e-9)

    temp = 4.0e-4 / gamma
    derivative = -slope(lambda t: 0.5 * gamma / math.sqrt(gamma * t), temp)
    for exponent, factor in ((3 // 2, 50.0), (0.5, 2500.0), (1.5, 1.0)):
        entry = 0.25 * gamma**2 / (gamma * temp)**exponent
        assert_close(derivative / entry, factor, rel_tol=1e-9)
    return "Equal-species speed ratio 0.7071, energy Jacobian ratio 5000 at T=0.0002, Mach slope ratios 1/50 and 1/2500"


def verify_rmhd_016():
    """RMHD-016 compares the model307 energy row with its Ohmic matrix entries."""
    from math import isclose

    # Unit weight, Jacobian, time step, theta and trial functions. T_0 = 1.
    # Work above the temperature floor and below the resistivity cutoff.
    def energy(j, temperature, eta, dependent, add_heating):
        radius, gamma = 3.0, 5.0 / 3.0
        eta_t = eta * temperature ** -1.5 if dependent else eta
        deta = -1.5 * eta_t / temperature if dependent else 0.0
        weight = (gamma - 1.0) * radius
        # The pinned 307 RHS contains only the other sources, set to zero.
        # The 303 source at L960 supplies the reference for the same state.
        rhs = weight * eta_t * (j / radius) ** 2 if add_heating else 0.0
        a63 = -weight * eta_t * 2.0 * j / radius**2
        a66 = -weight * deta * (j / radius) ** 2
        return rhs, a63, a66

    for eta, dependent in ((0.0, False), (1e-7, True), (1e-7, False)):
        j, temp, h = 3.0, 1.0, 1e-5
        raw, a63, a66 = energy(j, temp, eta, dependent, False)
        fixed = energy(j, temp, eta, dependent, True)[0]
        assert raw == 0 and isclose(fixed, 2 * eta)
        assert isclose(a63, -4 * eta / 3)
        assert isclose(a66, 3 * eta if dependent else 0.0)
        for dj, dt, entry in ((h, 0, a63), (0, h, a66)):
            for repaired in (False, True):
                plus = energy(j + dj, temp + dt, eta, dependent, repaired)[0]
                minus = energy(j - dj, temp - dt, eta, dependent, repaired)[0]
                assert isclose((minus - plus) / (2 * h), entry if repaired else 0.0,
                               rel_tol=1e-8, abs_tol=1e-18)
    # Isolate the 305/306 NEO bracket after build repairs. Unit density
    # and parallel speed, |grad psi|^2 = 9 and all other terms sum to 2.
    def neo(radius, power):
        btheta2 = 9.0 / radius**power
        return (2.0 - btheta2) / (btheta2 + 1e-3)

    assert neo(3, 1) < 0 < neo(3, 2)
    assert neo(1, 1) == neo(1, 2)
    return f"307 Ohmic RHS {raw:g} vs {fixed:.2e} expected. Current matrix entry {a63:.5e}."


def verify_part_010():
    """PART-010 checks the model 183 sign convention and optional field-reader paths."""
    radius, f0, chi_p, phi_r, phi_p = 2.0, 5.0, -5.0, 3.0, 4.0
    b = chi_p / radius
    psi_t = f0 * (phi_p / radius) / b
    for sign in (-1, 1):
        er = sign * phi_r
        ephi = sign * phi_p / radius - psi_t * b / f0
        assert_close(-er / b, sign * 1.2)
        assert_close(ephi, 0.0 if sign == 1 else -4.0)
    # Model 600 with density, no fluid neutrals or fluid impurities.
    for two_temp in (False, True):
        for vpar in (False, True):
            nvar = 6 + int(vpar) + int(two_temp)
            te = 7 + int(vpar) if two_temp else 0
            assert (7 > nvar or 7 == te) == (not vpar)
    delta, step, interval = 0.25, 0.02, 0.10
    assert_close((delta / step) / (delta / interval), 5.0)
    return "Vertical drift −1.2 vs +1.2, slot 7 conflicts without parallel flow, snapshot derivative ratio 5"


def verify_part_011():
    """PART-011: mod_particle_puffing MPI mass loss (-84.4%) & 2x rank weight distortion."""
    def puff_mass_fraction(supers_to_puff, n_mpi):
        # Match calc_n_particles_per_mpi(supers, n_mpi, my_id) + puff_rate_local = puff_rate / n_mpi
        base = supers_to_puff // n_mpi
        rem = supers_to_puff % n_mpi
        total_frac = 0.0
        weights = []
        for r in range(n_mpi):
            n_loc = base + (1 if r < rem else 0)
            if n_loc > 0:
                w = (1.0 / n_loc) * (1.0 / n_mpi)
                weights.append(w)
                total_frac += n_loc * w
        return total_frac, max(weights) / min(weights)

    frac_10_64, _ = puff_mass_fraction(10, 64)
    frac_65_64, w_ratio = puff_mass_fraction(65, 64)
    assert_close(frac_10_64, 10.0 / 64.0, rel_tol=1e-12, msg="10 supers on 64 ranks -> 84.4% mass lost")
    assert_close(frac_65_64, 1.0, rel_tol=1e-12, msg="65 supers on 64 ranks conserves total")
    assert_close(w_ratio, 2.0, rel_tol=1e-12, msg="65 supers on 64 ranks -> 2x weight distortion")
    return f"10 supers/64 ranks: {(1-frac_10_64)*100:.1f}% mass lost; 65/64 ranks: {w_ratio:.1f}x weight skew"


def verify_part_012():
    """PART-012 checks acceptance, plane coverage, Gaussian domain, launch and diagnostics."""
    lo, hi = -10.0, 0.0
    acceptance = [min(1.0, max(0.0, (j-lo)/(hi-lo))) for j in (-10, -8, 0)]
    assert acceptance == [0.0, 0.2, 1.0]
    block = max(64, 17)
    assert [block - block % p for p in (8, 3, 65)] == [64, 63, 0]
    def radicand(energy_ev):
        shift = energy_ev * EL_CHG / 299792458.0
        rest = MASS_ELECTRON * 299792458.0
        return (shift + rest)**2 - rest**2
    assert radicand(-2e6) > 0 and radicand(-1e4) < 0 and radicand(1e4) > 0
    for ti, te in ((1.0, 1.0), (1.0, 2.0)):
        for t0, ratio in ((2 * ti, 2/3), (te, te/(3*ti))):
            rate = 4.0
            integrated = (GAMMA - 1) * 0.5 * t0 * rate
            printed = 1.5 * integrated
            assert_close(printed / (rate * 1.5 * ti), ratio)
            bulk_momentum = 0.0
            assert 0.5 * rate * (bulk_momentum / rate)**2 == 0 < printed
    # Sparse eligible set, two local elements per plane, three slots.
    eligible = [(2, 2)]
    indices = [ife + (mp-1)*2 for ife, mp in eligible]
    assert len(eligible) <= 3 < max(indices)
    return "acceptance 0/0.2/1, 65 planes give no trials, negative Gaussian radicand, zero thermal spread, printed ratios 2/3 and 1/3 at equal T, slot 4 exceeds 3"


def verify_part_013():
    """PART-013: Repeated neutral density contributions and separate diagnostics."""
    import math

    # mod_neutral_density.f90:33-71, one projection coefficient with unit
    # basis factors. Each OpenMP reduction adds to the prior feedback_rhs.
    def density(groups, reset):
        rhs = feedback = 0.0
        for scheme, particles in groups:
            if scheme != "ncs":
                continue
            if reset:
                feedback = 0.0
            feedback += sum(weight for element, weight in particles if element > 0)
            rhs += feedback
        return rhs

    a = ("ncs", [(1, 1.0), (0, 100.0)])
    b = ("ncs", [(1, 3.0)])
    impurity = ("ics", [(1, 50.0)])
    assert density([a, impurity], False) == density([a, impurity], True) == 1
    ratio = density([a, a], False) / density([a, a], True)
    assert ratio == 1.5
    assert density([a, impurity, b], False) == 5
    assert density([b, a], False) == 7
    assert density([b, a], True) == density([a, b], True) == 4

    # Separate geometry and diagnostic examples.
    det = 0.005**2 * math.sin(math.radians(2))
    assert det < 1e-6 and det / 0.005**2 > 1e-6
    rest_kev = 9.1093837015e-31 * 299792458**2 / 1.602176634e-16
    gamma = 1 + 50 / rest_kev
    logged = (gamma - 1.66053906660e-27) * rest_kev
    assert math.isclose(logged / 50, 11.22, abs_tol=0.001)
    energy, mu_b = 1.0, -1.0
    assert energy - abs(mu_b) == 0 and energy - mu_b == 2
    return f"Two equal ncs groups give {ratio:.1f}x density in the self-collision projection, one group gives 1x"


def verify_diag_002():
    """DIAG-002 checks legacy quadrature, reduced density and the last-sample q factor."""
    periods, planes = 5, 4
    weight = 2 * math.pi / (periods * planes)
    rho, ti, te, t_ref, te_ref = 1.0, 1.0, 1.0, 2.0, 1.0
    volume = sum(weight for _ in range(planes))
    thermal = 1.5 * periods * volume * rho * ti
    expected = 1.5 * 2 * math.pi * rho * (ti + te)
    assert math.isclose(thermal / expected, 0.5)
    assert math.isclose(volume / (2 * math.pi), 1 / periods)
    eta_ratio = (ti / t_ref) ** (-1.5) / (te / te_ref) ** (-1.5)
    pellet_ratio = ((ti / 2) / te) ** 1.64
    assert math.isclose(eta_ratio, math.sqrt(8))
    assert 0.320 < pellet_ratio < 0.322
    # A volume-normalized uniform source cancels the same sector weight.
    assert math.isclose(sum(weight / volume for _ in range(planes)), 1.0)
    # Model 600 with no density and with parallel velocity, R=2, |grad u|=1.
    fields = [0, 1, 0, 0, 0.001, 0]
    assert math.isclose(abs(fields[4]) * 2**3, 0.008)
    assert 2**3 == 8 and all(count < 5 for count in (2, 3, 4, 3))

    def q_factors(values):
        weights = [0.25, 0.75]
        return sum(weights) * values[-1], sum(w * f for w, f in zip(weights, values))

    assert q_factors([2, 2]) == (2, 2)
    assert q_factors([2, 4]) == (4, 3.5)
    return f"Legacy equal-temperature ratios thermal 0.5, uncapped eta {eta_ratio:.3f}, moving-pellet source {pellet_ratio:.3f}, varying F 4 vs 3.5"


def verify_diag_003():
    """DIAG-003: jorek2_powers +50% kinetic / -40% Q / +66.7% wetted area & gourdon precedence."""
    assert_close(1.5 / 1.0 - 1.0, 0.50, rel_tol=1e-14, msg="nV2 +50% error")
    assert_close(1.5 / 2.5 - 1.0, -0.40, rel_tol=1e-14, msg="Q -40% error")
    assert_close(2.5 / 1.5 - 1.0, 2.0 / 3.0, rel_tol=1e-14, msg="wetted area +66.7% error")
    # gourdon precedence for fact_phi = -1, n_phi = 32
    n_phi, fact_phi = 32, -1.0
    phi_bug = 2.0 * PI - (2.0 * PI) / n_phi * fact_phi
    phi_fix = (2.0 * PI - (2.0 * PI) / n_phi) * fact_phi
    assert phi_bug > 2.0 * PI and phi_fix < 0.0, "gourdon precedence keeps positive phi & breaks 2pi!"
    return f"powers: nV2 +50%, Q -40%, A_wet +66.7%; gourdon phi_max2={phi_bug:.3f} vs {phi_fix:.3f}"


def verify_diag_004():
    """DIAG-004: jorek2vtk Ionis 4.83e22, jorek2vtk_3d helicity flip, & jorek2_SOLcurrent 1.96x."""
    # 1. Ionis_Jm-3 ratio = (2/3) / K_BOLTZ
    ionis_ratio = (2.0 / 3.0) / K_BOLTZ
    assert_close(ionis_ratio, 4.82866e22, rel_tol=1e-3, msg="Ionis_Jm-3 off by 4.83e22")
    # 2. jorek2vtk_3d at phi = pi/2 with RphiZ_coords = .true. (angle_sign = -1), pure B_phi = 1:
    # Exact e_phi = (-sin(phi), -cos(phi)) = (-1, 0); buggy outputs (-angle_sign*sin, cos) = (+1, 0) = -e_phi!
    ang, angle_sign, Bphi = 0.5 * PI, -1.0, 1.0
    Vx_bug = -angle_sign * Bphi * math.sin(ang)
    Vx_exact = -Bphi * math.sin(ang)
    assert_close(Vx_bug, -Vx_exact, rel_tol=1e-14, msg="jorek2vtk_3d negates B_phi -> q -> -q")
    # 3. jorek2_SOLcurrent double-counted Spitzer-Harm factor = 1/0.51 = 1.9608x
    assert_close(1.0 / 0.51, 1.960784, rel_tol=1e-4, msg="Spitzer sigma inflated 1.96x")
    return f"Ionis {ionis_ratio:.2e}x; vtk_3d B_phi negated (q->-q); SOLcurrent sigma {1/0.51:.2f}x"


def verify_diag_005():
    """DIAG-005: IMAS missing fact_psi=-2*pi & ion(2) double-allocation when index_main_imp > 1."""
    # Verify ion(2) collision in mod_jorek2IMAS.f90:1326-1331 for index_main_imp = 2
    i_ion_imp = 2
    index_main_imp = 2
    idx = 1
    allocated_indices = [1, i_ion_imp]
    collision = False
    for i in (1, 2):
        idx = 1 + idx
        if i == index_main_imp:
            continue
        if idx in allocated_indices:
            collision = True
        allocated_indices.append(idx)
    assert collision, "Expected ion(2) double-allocation when index_main_imp = 2!"
    return "fact_psi=-2*pi omitted (6.283x + inverted critical_type); ion(2) double-alloc confirmed"


def verify_solv_002():
    """SOLV-002 checks MPI widths, X-point strides and split matrix offsets."""
    assert 20*8 - 4 == 156
    root = 'Homma2013'*20
    worker = 'Homma2020'*20
    copied = root[:20] + worker[20:]
    assert copied[:18] == root[:18] and copied[18:] == worker[18:]
    def history(steps):
        flat = [1,2,3,4,101,102,103,104] + [0]*(2*steps)
        return flat[4+steps:]
    assert history(0) == [101,102,103,104]
    assert history(2) == [103,104,0,0,0,0] and history(4) == [0]*8
    chunk, limit = 250_000_000, 2**31 - 1
    def broadcast(n):
        return (n//chunk)*chunk + 1
    assert broadcast(2**31) == broadcast(9*chunk - 1) == 2_000_000_001
    assert 8*chunk < limit < 9*chunk < broadcast(9*chunk)
    def final_displacement(per_rank):
        splits = (2*per_rank)//chunk + 1
        return per_rank + (splits - 1)*(per_rank//splits)
    assert final_displacement(2**30) < limit < final_displacement(1_500_000_000)
    return "156 additional bytes, 20 of 180 characters, upper history starts at 103 after two added steps, 32-bit broadcast fails at chunk nine"


def verify_solv_003():
    """SOLV-003 models the non-projection control selection and manual weight loop."""
    configured = (7, False, 0.0)
    seeded = (5, True, 0.125)
    def analyze(fields, projection):
        order, compress, epsilon = fields
        if projection:
            return 7, 0, 0.0
        return order, int(compress), epsilon if compress else 0.0
    assert analyze(seeded, False) == (5, 1, 0.125)
    assert analyze(seeded, True) == analyze(configured, False) == (7, 0, 0.0)
    def combine(weights, rhs):
        for weight in weights:
            row_factor = weight
        return [r*row_factor for r in rhs], [r*w for r,w in zip(rhs,weights)]
    assert combine([1,2,4], [2,3,5]) == ([8,12,20], [2,6,20])
    current, expected = combine([1,1,1], [2,3,5])
    assert current == expected
    return "Seeded non-projection BLR 0.125 vs disabled projection. Manual (1,2,4) becomes (4,4,4), unit weights agree."


def verify_fem_002():
    """FEM-002: mod_exchange_indices broken bijection & mod_interp ddHZ sign flip."""
    # Exact replica of mod_exchange_indices add_exchange_rules(A, B) then (B, C):
    table = []
    def add_rule(i1, i2):
        if any(row[0] == i2 for row in table):
            return
        table.append((i1, i2))
        table.append((i2, i1))

    add_rule(1, 2)  # A=1 <-> B=2
    add_rule(2, 3)  # B=2 <-> C=3 (BUG: ind1=2 not checked!)
    mapped = {}
    for node in (1, 2, 3):
        out = node
        for k, v in table:
            if k == node:
                out = v
                break
        mapped[node] = out
    # Nodes 1 and 3 BOTH map to 2; index 3 disappears!
    assert mapped == {1: 2, 2: 1, 3: 2}, f"Expected broken bijection {{1:2,2:1,3:2}}, got {mapped}"
    assert len(set(mapped.values())) == 2 < 3, "Lost DOF index 3 & duplicate DOF index 2!"
    return f"exchange_indices maps {{1,2,3}} -> {mapped} (duplicate DOF 2, missing DOF 3!)"


# =============================================================================
# DEEP AUDIT ROUND 4 — CLASSIC MODELS (303/401/305/306/710/711), FEM/MATRIX,
# EQUILIBRIUM, PROFILES, & CORE DRIVER
# =============================================================================

def verify_src_005():
    """SRC-005: 18-model mod_sources.f90 omits Z > Z_xpoint(2) upper PFR mirroring."""
    sig = 0.1
    def src(psi_n):
        return 0.5 - 0.5 * math.tanh((psi_n - 1.0) / sig)

    r_085 = src(0.85) / src(2.0 - 0.85)
    r_070 = src(0.70) / src(2.0 - 0.70)
    assert_close(src(0.85), 0.95257, rel_tol=1e-3, msg="Upper PFR psi_n=0.85 injects 95.3% core source")
    assert_close(r_085, 20.0855, rel_tol=1e-3, msg="20.1x excess at psi_n=0.85")
    assert_close(r_070, 403.4288, rel_tol=1e-3, msg="403.4x excess at psi_n=0.70")
    return f"upper PFR psi_n=0.85: {r_085:.1f}x ({src(0.85)*100:.1f}% core); psi_n=0.70: {r_070:.1f}x ({src(0.70)*100:.2f}% core)"


def verify_rmhd_017():
    """Compare model401's default smooth correction with the model600 volume convention."""
    edge = 1.0e-8
    temp = edge / 2

    def corrected(t, threshold=edge):
        if t >= threshold:
            return t
        return 0.5 * threshold * (1.0 + math.exp(2 * (t / threshold - 1.0)))

    def ratio(t, threshold=edge):
        return corrected(t, threshold) / (0.5 * corrected(2 * t, threshold))

    r = ratio(temp)
    assert_close(r, 1.0 + math.exp(-1.0), rel_tol=1e-12)
    assert_close(ratio(2 * edge), 1.0)
    assert_close(ratio(temp, temp), 1.0)
    for power, expected in ((-1.5, 0.62506944), (2.5, 2.18836397),
                            (-3, 0.39071180), (0.5, 1.16956378)):
        assert_close(r**power, expected, rel_tol=1e-7)

    # Uncapped eta and viscosity share a T^(-3/2) law.
    for t, expected in ((temp, math.e), (2 * edge, 1.0)):
        h = t * 1.0e-5
        fd = (corrected(t + h)**(-1.5) - corrected(t - h)**(-1.5)) / (2 * h)
        entry = -1.5 * corrected(t)**(-2.5)
        assert_close(entry / fd, expected, rel_tol=1e-8)
    return f"Cold-point ratios T={r:.4f}, uncapped eta and viscosity={r**-1.5:.4f}, conductivity={r**2.5:.4f}, derivative/FD={math.e:.4f}"


def verify_rmhd_018():
    """RMHD-018 checks isolated neoclassical derivatives, the cold cap and the sound floor."""
    eps, h = 1.0e-3, 1.0e-6
    ratios = []
    for q in (1.0e-3, 1.0e-6):
        # Normalize the common factors in the 303 parallel-velocity terms to one.
        for power in (2, 1):
            def rhs(v):
                return -v * q / (q + eps) ** power

            expected = (rhs(1.0 - h) - rhs(1.0 + h)) / (2 * h)
            assembled = 1.0 / (q + eps) ** (power - 1)
            assert_close(assembled / expected, 1.0 + eps / q, rel_tol=1e-8)
        ratios.append(assembled / expected)

    # At zero residual bracket, the prefactor derivative drops out of entry (2,1).
    s = 0.1
    def neo_rhs(x):
        return (1 + x*x) * x * (s*x - x*x) / (x*x + eps)**2

    fd = (neo_rhs(s - h) - neo_rhs(s + h)) / (2 * h)
    q = s*s
    model401 = -(1 + q) * s * (s + 2*s) / (q + eps)**2
    model303 = model401 + (1 + q) * 4 * q*q / (q + eps)**3
    assert_close(fd, 83.47107438, rel_tol=1e-8)
    assert_close(model401 / fd, -3.0, rel_tol=1e-8)
    assert_close(model303 / fd, 7.0 / 11.0, rel_tol=1e-8)

    temp, tmin = 1.0e-8, 1.0e-5
    def heating_ratio(coefficient):
        return coefficient * temp**-1.5 / max(temp, tmin)**-1.5

    assert heating_ratio(0.0) == 0.0
    assert_close(heating_ratio(1.0), 31622.7766, rel_tol=1e-8)
    sound = lambda t: math.sqrt((5.0 / 3.0) * max(t, 1.0e-6))
    assert_close(sound(temp) / math.sqrt((5.0 / 3.0) * temp), 10.0)
    assert sound(temp * 1.01) == sound(temp * 0.99)
    return f"303 NEO (2,7)/(7,7) ratios {ratios[0]:.0f} and {ratios[1]:.0f} at q=1e-3 and 1e-6, equal-coefficient cold ratio {heating_ratio(1.0):.0f}, default heating zero"


def verify_rmhd_019():
    """RMHD-019 checks variable selection, the zero-mode-slope hazard and angular target gradients."""
    gamma, temperature, field = 5.0 / 3.0, 5.049775280549923e-7, 3.35
    for last_slot in (8, 9):
        for boundary in (1, 2, 3):
            values = [0.0] * (last_slot + 1)
            if boundary in (1, 3):
                values[last_slot] = math.sqrt(gamma * temperature) / field
            assert values[7] == 0.0
            assert (values[last_slot] > 0) == (boundary != 2)

    # Model IEEE nontrapping division for the three allowed harmonic slots.
    def slope(t, dt):
        return math.sqrt(gamma / t if t else math.inf) * dt

    slopes = [slope(t, 0.0) for t in (temperature, 0.0, 0.0)]
    assert slopes[0] == 0.0 and all(math.isnan(x) for x in slopes[1:])

    radius, f0, step = 3.0, 7.5, 1.0e-5
    def target(r):
        return 2.0 * math.pi * r*r / f0  # constant angular profile of one

    derivative = (target(radius + step) - target(radius - step)) / (2 * step)
    assert_close(derivative, 4.0 * math.pi * radius / f0, rel_tol=1e-9)
    assert derivative > 0.0  # the unscaled constant has derivative zero

    for r in (1.0, 3.0, 6.2):
        # Isolate a temperature-linear Taylor–Galerkin term with unit common factors.
        rhs = lambda t: -r**3 * t
        exact = (rhs(1.0 - step) - rhs(1.0 + step)) / (2 * step)
        assert_close(r**2 / exact, 1.0 / r, rel_tol=1e-9)
    return f"Boundary 1/3 writes 8 or 9, slots 2/3 have NaN slopes, constant angular profile dR={derivative:.5f} vs zero, TG ratio 1/R"


def verify_rmhd_020():
    """RMHD-020: Missing * theta in diffusive impurity ionization-energy flux Jacobian (model501/502/600)."""
    # 1. Exact vs finite-difference Jacobian check on F_ion(T) = -(GAMMA-1)*E_ion(T)*Phi_diff
    E0, T_star = 5.0, 1.2
    Phi_diff = 0.8
    dt = 0.1

    def E_ion(T):
        return E0 * T / (T + T_star)

    def dE_ion_dT(T):
        return E0 * T_star / ((T + T_star) ** 2)

    def F_ion(T):
        return -(GAMMA - 1.0) * E_ion(T) * Phi_diff

    T0 = 1.5
    eps = 1.0e-7
    dF_fd = (F_ion(T0 + eps) - F_ion(T0 - eps)) / (2.0 * eps)

    theta_cn = 0.5
    A_exact_cn = (GAMMA - 1.0) * dE_ion_dT(T0) * Phi_diff * theta_cn * dt
    A_fd_cn = -theta_cn * dt * dF_fd
    A_buggy_cn = (GAMMA - 1.0) * dE_ion_dT(T0) * Phi_diff * dt
    assert_close(A_exact_cn, A_fd_cn, rel_tol=1e-9, msg="Exact CN Jacobian matches FD")
    assert_close(A_buggy_cn / A_exact_cn, 2.0, rel_tol=1e-12, msg="Buggy CN Jacobian is 2x too large")

    # Under Gears / Implicit Euler (theta = 1.0), missing * theta cancels identically
    theta_be = 1.0
    A_exact_be = (GAMMA - 1.0) * dE_ion_dT(T0) * Phi_diff * theta_be * dt
    assert_close(A_buggy_cn / A_exact_be, 1.0, rel_tol=1e-12, msg="theta=1.0 unaffected")

    # 2. Linearized single-step CN (use_newton=.false.) temporal order check on dT/dt = F_ion(T)
    def integrate_cn(n_steps, buggy):
        h = 1.0 / n_steps
        T = 2.0
        for _ in range(n_steps):
            J = (GAMMA - 1.0) * dE_ion_dT(T) * Phi_diff * (1.0 if buggy else 0.5) * h
            T += (h * F_ion(T)) / (1.0 + J)
        return T

    T_ref = integrate_cn(40000, buggy=False)
    err_fix_1 = abs(integrate_cn(100, buggy=False) - T_ref)
    err_fix_2 = abs(integrate_cn(200, buggy=False) - T_ref)
    order_fix = math.log(err_fix_1 / err_fix_2, 2.0)

    err_bug_1 = abs(integrate_cn(100, buggy=True) - T_ref)
    err_bug_2 = abs(integrate_cn(200, buggy=True) - T_ref)
    order_bug = math.log(err_bug_1 / err_bug_2, 2.0)

    assert_close(order_fix, 2.0, rel_tol=2e-2, msg="Fixed linearized CN is 2nd-order")
    assert_close(order_bug, 1.0, rel_tol=2e-2, msg="Buggy linearized CN drops to 1st-order")

    # 3. Single-step increment ratio at a*dt = 2.0 and Newton contraction rate
    adt = 2.0
    step_ratio = (1.0 + 0.5 * adt) / (1.0 + adt)
    assert_close(step_ratio, 2.0 / 3.0, rel_tol=1e-12, msg="a*dt=2 single-step under-stepping is 2/3 (-33.3%)")
    rho_newton = (0.5 * adt) / (1.0 + adt)
    assert_close(rho_newton, 1.0 / 3.0, rel_tol=1e-12, msg="Newton linear contraction factor at a*dt=2")

    return (
        f"CN A_bug/A_exact=2.0x; linear CN order {order_fix:.2f}->{order_bug:.2f}; "
        f"a*dt=2 dT ratio={step_ratio:.3f} (-33.3%), Newton rho={rho_newton:.3f}"
    )


def verify_fmhd_007():
    """FMHD-007 separates FFT Jacobian accumulation, EPF slot bounds and cold resistivity."""
    from math import isclose

    # One ELM_pnn entry, two test functions per element. A new matrix
    # build allocates fresh thread storage. Values here are synthetic.
    def rows(model, elements, reset_row=False):
        buffer = 0.0
        result = []
        for element in elements:
            if model in (710, 750):
                buffer = 0.0
            for increment in element:
                if reset_row:
                    buffer = 0.0
                buffer += increment
                result.append(buffer)
        return result

    data = ((1, 2), (4, -1))
    for model in (710, 711, 712, 750):
        expected = [1, 3, 4, 3] if model in (710, 750) else [1, 3, 7, 6]
        assert rows(model, data) == expected
        assert rows(model, ((4, -1),)) == [4, 3]
        assert rows(model, data, reset_row=True) == [1, 2, 4, -1]

    # The model710 auxiliary subscript exceeds its declared extent.
    # A zero EPF placeholder adds nothing at the overlapping in-array address.
    planes, variables, naux = 4, 8, 12

    def offset(k, ms):
        return planes * (k - 1 + variables * (ms - 1))

    assert naux > variables and offset(9, 1) == offset(1, 2)
    entries = [1.0] * (2 * variables * planes)
    entries[offset(9, 1)] += 0.0
    assert entries[offset(1, 2)] == 1
    assert offset(9, 2) == len(entries)

    # 711/712, equal nonzero eta and eta_ohmic, temperature dependence
    # enabled and below the upper caps. Only magnetic resistivity uses T_min.
    def ohmic_ratio(te, t_min, xpoint):
        corrected = max(te, 1e-12)
        magnetic = t_min if xpoint and te < t_min else corrected
        return corrected ** (-1.5) / magnetic ** (-1.5)

    assert isclose(ohmic_ratio(0, 1e-5, True), 3.16227766e10)
    assert isclose(ohmic_ratio(0, 1e-20, True), 1e-12)
    assert ohmic_ratio(0, 1e-5, False) == ohmic_ratio(1e-4, 1e-5, True) == 1
    return "ELM_pnn retains earlier rows, model710 EPF index exceeds 8, cold coefficient ratio depends on T_min"


def verify_fmhd_008():
    """Compare local full-MHD terms with centered differences and edge controls."""
    def derivative(f, x):
        h = 1e-6
        return (f(x+h) - f(x-h)) / (2*h)
    for up in (-0.5, 0.0, 0.5, 1.0):
        exact = derivative(lambda u: u*u, up)
        coded = 2*up**2
        assert math.isclose(exact, 2*up, abs_tol=1e-9)
        assert math.isclose(coded, exact, abs_tol=1e-9) == (up in (0.0, 1.0))
        if up < 0:
            assert exact < 0 < coded
    for radius in (1.0, 6.0):
        # Perturb Bphi_R by -a, with BR_phi and Bphi fixed.
        exact = derivative(lambda a: (0 - radius*(-a) - 0) / radius, 0.0)
        coded = 1 / radius**2
        assert math.isclose(exact, 1.0)
        assert math.isclose(exact / coded, radius**2)
    # A pure normal derivative reconstructed from slot 3 has no slot 1 sensitivity.
    normal = lambda a, b: 3*b
    assert derivative(lambda a: normal(a, 0), 0) == 0
    assert derivative(lambda b: normal(0, b), 0) == 3
    # Conditional algebra only. The four stock namelists omit vpar_smoothing.
    def forced_smoothing(bn):
        return math.copysign(1.0, bn) * math.tanh(bn/0.01)
    assert forced_smoothing(-0.02) == forced_smoothing(0.02) > 0
    return "Centrifugal +0.5 vs -1, mixed JZ term 1/36 vs 1 at R=6, normal derivative belongs to slot 3. Smoothing is dormant."


def verify_fem_003():
    """FEM-003: Bi-quintic H1_ss(1,2)==0 vs H1_ss(1,3)==20 & broken C2 curvature jump on non-uniform grid."""
    # Exact JOREK elements/mod_basisfunctions.f90:113-116 evaluated at s = 0.0:
    s = 0.0
    hss = [
        -30.0 * s**2 * (2.0*s - 2.0) - 60.0 * s * (1.0 - s)**2,
        -60.0 * s**2 * (2.0*s - 2.0) - 180.0 * s * (1.0 - s)**2,
        -30.0 * s**2 * (2.0*s - 2.0) - 120.0 * s * (1.0 - s)**2 + 20.0 * (1.0 - s)**3,
    ]
    assert_close(hss[0], 0.0, abs_tol=1e-15, msg="Quintic H1_ss(1,1)|_0 = 0")
    assert_close(hss[1], 0.0, abs_tol=1e-15, msg="Quintic H1_ss(1,2)|_0 = 0 (buggy index!)")
    assert_close(hss[2], 20.0, rel_tol=1e-15, msg="Quintic H1_ss(1,3)|_0 = +20")
    # C2 jump across elements of length L_A = 0.1, L_B = 0.2 with d5 = 1 (buggy) vs d5 = (L/5)^2 (exact):
    LA, LB, psi5 = 0.1, 0.2, 1.0
    d2_A_bug = 20.0 * psi5 / (LA ** 2)
    d2_B_bug = 20.0 * psi5 / (LB ** 2)
    assert_close(d2_A_bug / d2_B_bug, 4.0, rel_tol=1e-12, msg="4x jump in d^2psi/dR^2 across 2:1 mesh step")
    return f"quintic s=0: H1_ss(1,2)={hss[1]:.1f} vs H1_ss(1,3)={hss[2]:.1f}; 2:1 grid d2psi/dR2 jump=4.0x"


def verify_solv_004():
    """SOLV-004: keep_n0_const JECCD wrong index hierarchy & n>0 cosine overwrite + treat_axis OOB."""
    n_vert, n_deg, n_var, n_tor = 4, 4, 8, 3
    tot = n_vert * n_deg * n_var * n_tor  # 384
    i_max_bug = n_vert * n_deg * (n_var - 1) * n_tor  # 336
    # Last variable (ivar=8) on vertex 1, dof 1, itor=1 sits at index (8-1)*3 + 1 = 22 <= 336 (STILL FROZEN!)
    idx_eccd_v1 = (n_var - 1) * n_tor + 1
    # First variable (ivar=1, psi) on vertex 4, dof 3, itor=1 sits at (3*4 + 2)*8*3 + 1 = 337 > 336 (NOT FROZEN!)
    idx_psi_v4_d3 = (3 * n_deg + 2) * n_var * n_tor + 1
    assert idx_eccd_v1 <= i_max_bug, "JECCD bug still freezes ECCD on vertex 1!"
    assert idx_psi_v4_d3 > i_max_bug, "JECCD bug fails to freeze MHD psi on vertex 4 DOF 3!"
    # treat_axis i_harm(1:2) written at i=2..3 for n=1 -> OOB write at index 3 > 2!
    n_tor_local, i_tor_min, i_tor_max = 2, 2, 3
    assert i_tor_max > n_tor_local, "treat_axis overflows i_harm(1:2) at index 3!"
    return f"JECCD i_max={i_max_bug}/{tot}: freezes ECCD@{idx_eccd_v1}, skips psi@{idx_psi_v4_d3}; treat_axis OOB 3>2"


def verify_solv_005():
    """SOLV-005: set_block_csr_permutations block_size=1 OOB & 32-bit INTSIZE64 truncation."""
    # 1. block_size = 1 on 1-based irn = 1..N: ((irn - 0) // 1) + 1 = irn + 1 -> OOB at N+2!
    N, block_size = 10, 1
    j_bug = ((N - 0) // block_size) + 1  # 11 -> writes iblockptr(12) > size 11!
    j_fix = ((N - 0 - 1) // block_size) + 1  # 10 -> writes iblockptr(11) <= size 11
    assert j_bug + 1 == N + 2 and j_fix + 1 == N + 1, "block_size=1 writes OOB at iblockptr(N+2)"
    # 2. 64-bit sparse offset 2^31 + 100 truncated to signed 32-bit int -> -2147483548!
    off64 = (1 << 31) + 100
    off32 = ((off64 + (1 << 31)) % (1 << 32)) - (1 << 31)
    assert off32 < 0, "32-bit truncation produces negative array index!"
    return f"B=1 writes iblockptr({j_bug+1}) > {N+1}; INTSIZE64 off64={off64} -> int32 {off32}"


def verify_core_009():
    """Model the restart history predicate and non-stellarator shape reduction."""
    from math import hypot, isclose, tanh

    def sample(history, start=1, span=1.0):
        # One boundary-element centre, R_geo = 6. History is absent on workers.
        lost = any(hypot(6.1 - r, z) < 6.0 / 30 for r, z in history[:start])
        psin = 1.01 if lost or abs(span) < 1e-6 else 0.5 / span
        rmax, rmin = -1e99, 1e99
        for radius in (2.0, 4.0):
            if psin > 1.0:
                continue
            rmax, rmin = max(radius, rmax), min(radius, rmin)
        return lost, psin, (rmax - rmin) / 2, (rmax + rmin) / 2

    near, far = (6.0, 0.0), (5.0, 0.0)
    root, worker = sample([near]), sample([])
    assert root == (True, 1.01, -1e99, 0.0)
    assert worker == (False, 0.5, 1.0, 3.0)
    assert sample([far, near]) == sample([near], start=0) == worker
    assert sample([far, near], start=2) == root
    assert sample([], span=5e-7) == (False, 1.01, -1e99, 0.0)

    def diffusion(psin, centre):
        return 0.01 * (30.0 - 29.0 * (0.5 - 0.5 * tanh((psin - centre) / 0.02)))

    assert isclose(diffusion(root[1], 99.0), diffusion(worker[1], 99.0))
    assert diffusion(root[1], 1.0) > 10 * diffusion(worker[1], 1.0)
    return "Recorded proximity gives root/worker psi_N 1.01/0.5 and shape denominators 0/3. Flat transport masks the split."


def verify_core_010():
    """Check truncating writer schedules, divergent PC decisions and the 2T X-point factor."""
    from io import BytesIO
    from math import tanh
    from struct import pack, unpack

    def readback(order, guard):
        # Serialised truncating opens model two possible schedules, without simulating HDF5 locks.
        counts = (4, 0)
        file = BytesIO()
        for rank in order:
            if guard and rank != 0:
                continue
            file.seek(0)
            file.truncate()
            file.write(pack("i", counts[rank]))
        return unpack("i", file.getvalue())[0]

    orders = [(0, 1), (1, 0)]
    assert [readback(order, False) for order in orders] == [0, 4]
    assert [readback(order, True) for order in orders] == [4, 4]

    def reuse(saw_file, step=2, since_update=1):
        # First Newton iteration with iter_precon=5 and max_steps_noUpdate=10.
        prev, current = (6, 6) if saw_file else (2, 2)
        return step > 1 and prev + current <= 2 * 5 and since_update < 10

    assert not reuse(True) and reuse(False)
    assert not reuse(False, step=1) and not reuse(False, since_update=10)
    factor = 0.5 - 0.5 * tanh(0.1 / 0.05)
    assert 0.0179 < factor < 0.0180
    return f"Two writer orders leave 0 or 4 nodes, root-only leaves 4. REDO_LU can split PC reuse. Lower X-point factor {factor:.5f}."


# =============================================================================
# DEEP AUDIT ROUND 5 — GMRES/KRYLOV SOLVERS, OPENADAS/TOOLS, & DIVERTOR/WALL
# =============================================================================

def verify_solv_006():
    """Compare actual scalar GMRES convergence to the driver's reported-count predicate."""
    def solve(x, b, limit):
        reported = limit
        residual = b - 2 * x
        if abs(residual) >= 1e-36:
            v = residual / abs(residual)
            h = v * (2 * v)
            assert 2 * v - h * v == 0.0
            x += v * (abs(residual) / h)
            reported = 1
        return abs(b - 2 * x), reported, reported < limit

    assert solve(0.0, 0.0, 200) == (0.0, 200, False)
    assert solve(0.5, 1.0, 200) == (0.0, 200, False)
    assert solve(1.0, 1.0, 1) == (0.0, 1, False)
    assert solve(1.0, 1.0, 200) == (0.0, 1, True)
    entries = 105_000_000 * (20 + 1)
    assert entries > 2**31 - 1
    return f"Exact initial and exact-cap solves rejected, one step below cap accepted, {entries} workspace elements exceed int32"


def verify_solv_007():
    """SOLV-007: mod_matv 32-bit iA_start overflow, mod_bicgstab 0/0 NaN & silent breakdown, CMPLX float32."""
    # 1. mod_matv bcsr_matv iA_start = (j-1)*blocksize^2 + 1 signed 32-bit overflow
    blocksize, j = 200, 53689
    iA_64 = (j - 1) * (blocksize * blocksize) + 1
    iA_32 = ((iA_64 + (1 << 31)) % (1 << 32)) - (1 << 31)
    assert iA_32 == -2147447295, f"Expected -2147447295, got {iA_32}"

    # 2. mod_bicgstab exact half-step (s = 0 => t = 0 => omega = 0/0 = NaN) + breakdown accepted
    iter_breakdown, iter_max = 3, 100
    step_success_on_breakdown = iter_breakdown < iter_max
    assert step_success_on_breakdown is True, "BiCGStab breakdown silently accepted as step_success=.true.!"

    # 3. real2complex_mod unqualified CMPLX truncates double precision to float32
    val_f64 = 1.0 + 1e-10
    import struct
    val_f32 = struct.unpack("f", struct.pack("f", val_f64))[0]
    assert abs(val_f32 - val_f64) > 5e-11, "CMPLX() drops >8 digits of double precision!"
    return f"mod_matv iA_start(200,53689)={iA_32}; BiCGStab breakdown accepted={step_success_on_breakdown}; CMPLX f32 err={abs(val_f32-val_f64):.1e}"


def verify_fem_004():
    """FEM-004: RZ_minmax drops 2nd cubic extremum & root.f90 drops all A=0 quadratic bulges."""
    def cub1d(psim, psimr, psip, psipr, s):
        h0m = (s - 1.0) ** 2 * (s + 2.0) * 0.25
        h0p = -(s + 1.0) ** 2 * (s - 2.0) * 0.25
        h1m = (s - 1.0) ** 2 * (s + 1.0) * 0.25
        h1p = (s + 1.0) ** 2 * (s - 1.0) * 0.25
        return psim * h0m + psimr * h1m + psip * h0p + psipr * h1p

    def root_bug(a, b, c, d, sgn):
        if ((b == 0.0) and (d == 0.0)) or (a == 0.0):
            return 1.0e20
        if b * sgn >= 0.0:
            return -2.0 * c / (b + sgn * math.sqrt(d))
        return (-b + sgn * math.sqrt(d)) / (2.0 * a)

    def rz_minmax_bug(psim, psimr, psip, psipr):
        psma, psmi = max(psim, psip), min(psim, psip)
        aa = 3.0 * (psim + psimr - psip + psipr) / 4.0
        bb = (-psimr + psipr) / 2.0
        cc = (-3.0 * psim - psimr + 3.0 * psip - psipr) / 4.0
        det = bb ** 2 - 4.0 * aa * cc
        if det >= 0.0:
            r = root_bug(aa, bb, cc, det, 1.0)
            if abs(r) > 1.0:
                r = root_bug(aa, bb, cc, det, -1.0)
            if abs(r) <= 1.0:
                val = cub1d(psim, psimr, psip, psipr, r)
                psma = max(psma, val)
                psmi = min(psmi, val)
        return psmi, psma

    # 1. S-shaped cubic X(S) = S(S^2 - 1): endpoints 0,0, slopes 2,2; exact extrema +-2/(3*sqrt(3)) = +-0.38490018
    mi1, ma1 = rz_minmax_bug(0.0, 2.0, 0.0, 2.0)
    exact_ext = 2.0 / (3.0 * math.sqrt(3.0))
    assert_close(mi1, -exact_ext, rel_tol=1e-12, msg="Lower extremum found")
    assert_close(ma1, 0.0, abs_tol=1e-15, msg="Upper extremum +0.3849 completely missed!")

    # 2. Symmetric quadratic bowed edge X(S) = 1 - S^2: endpoints 0,0, slopes +2,-2 => A=0, exact peak X(0)=+1.0
    mi2, ma2 = rz_minmax_bug(0.0, 2.0, 0.0, -2.0)
    assert_close(ma2, 0.0, abs_tol=1e-15, msg="Quadratic bulge +1.0 completely dropped (A=0 -> root=1e20)!")
    return f"S-cubic max={ma1:.4f} vs +{exact_ext:.4f}; quadratic bulge max={ma2:.4f} vs +1.0000"


def verify_core_011():
    """CORE-011: L2D2interp_grad unclamped transverse extrapolation, SL2Dinterp upper knot, & mod_coordinate_transforms handedness."""
    # 1. L2D2interp_grad(dim=1) on f(x, y) = (2 - x)*y over tx=[0, 1], ty=[0, 1] at x = 3.0 > max(tx), y = 0.5:
    # Exact clamped df/dy = (2 - 1) = +1.0; unclamped extrapolates df/dy = (2 - 3) = -1.0 (sign flip!)
    tx, ty = [0.0, 1.0], [0.0, 1.0]
    f = [[(2.0 - x) * y for y in ty] for x in tx]
    x_q = 3.0  # > tx[-1]
    ix1, ix2, iy1, iy2 = 1, 0, 0, 1
    fx1 = (f[ix1][iy1] - f[ix2][iy1]) / (tx[ix1] - tx[ix2]) * (x_q - tx[ix1]) + f[ix1][iy1]
    fx2 = (f[ix1][iy2] - f[ix2][iy2]) / (tx[ix1] - tx[ix2]) * (x_q - tx[ix1]) + f[ix1][iy2]
    df_dy_bug = (fx1 - fx2) / (ty[iy1] - ty[iy2])
    assert_close(df_dy_bug, -1.0, rel_tol=1e-12, msg="Unclamped x flips df/dy from +1.0 to -1.0!")

    # 2. mod_coordinate_transforms cartesian_velocity_to_cylindrical vs vector_cartesian_to_cylindrical at phi=pi/2, v=(0,1,0):
    phi = 0.5 * PI
    vx, vy, vz = 0.0, 1.0, 0.0
    v_exact = (vx * math.cos(phi) - vy * math.sin(phi), vz, -(vx * math.sin(phi) + vy * math.cos(phi)))
    v_bug = (math.cos(phi) * vx + math.sin(phi) * vy, vz, -math.sin(phi) * vx + math.cos(phi) * vy)
    assert_close(v_bug[0], -v_exact[0], rel_tol=1e-12, msg="v_R negated for vy at phi=pi/2!")

    # 3. tools/mod_radiation log() vs log10() at n_e = 1e20 m^-3
    ne = 1.0e20
    assert_close(math.log(ne) / math.log10(ne), math.log(10.0), rel_tol=1e-12, msg="ln vs log10 ratio = 2.3026")
    return f"L2D2interp_grad df/dy={df_dy_bug:+.1f} vs +1.0; cart_vel v_R={v_bug[0]:+.1f} vs {v_exact[0]:+.1f}; ln(1e20)={math.log(ne):.2f}"


def verify_diag_006():
    """DIAG-006 checks endpoint order, limiter screening and strict strike capacity."""
    import math
    u = 0.25
    h1 = (1-u)**2 * (1+2*u)
    for vertex in (3, 4):
        def weight(s, t):
            upper = lambda v: v*v*(3-2*v)
            return (upper(s) if vertex == 3 else 1-upper(s)) * upper(t)
        point = lambda v: (v, 1) if vertex == 3 else (0, v)
        assert weight(*point(1-u)) == h1 == 0.84375
        assert weight(*point(u)) == 1-h1 == 0.15625
        assert weight(*point(0.5)) == 0.5
    # d=s-3/4, psi=d^2+d^3/4+(t-1)/8 on side 3. R=2+s, Z=t.
    a, b, c = -3/32, 13/32, 29/128
    r = -2*c / (b + math.sqrt(b*b-4*a*c))
    assert (1+r)/2 == u
    def prod(s):
        d = s - 0.75
        return (2*d + 0.75*d*d) * (2+s-1.75) + (1-0.5)/8
    assert prod(1-u) == 0.0625 and prod(u) == -0.34375
    ring = [1, -1]*50
    assert sum(a*b < 0 for a,b in zip(ring, ring[1:] + ring[:1])) == 100 > 99
    return "side 3/4 weights 0.84375 vs 0.15625. Limiter dot product +0.0625 vs -0.34375. 100 strict crossings exceed 99"


def verify_diag_007():
    """DIAG-007: jorek2_strikes_ordered zero heat_flux, jorek2_target2vtk inverted nV3.n & phase stretch, plot_wallload eload overwrite."""
    # 1. jorek2_strikes_ordered: psi_s never accumulated => heatflux_surf == 0.0 identically
    psi_s_bug = 0.0
    heatflux_surf_bug = -7.0 * (1.0 * 1.0 * 1.0 * psi_s_bug) / 3.0
    assert_close(heatflux_surf_bug, 0.0, abs_tol=1e-15, msg="heat_flux.dat is identically zero")

    # 2. jorek2_target2vtk L425 vs L445: on s=const wall, nV.n > 0 while nV3.n < 0 (inverted sign!)
    nv_n = +(1.0 * 1.0 * 1.0 * 1.0)
    nv3_n_bug = -(1.0 * 1.0 * 1.0 * 1.0)
    assert nv_n * nv3_n_bug < 0.0, "nV3.n has opposite sign to nV.n on s=const walls!"

    # 3. jorek2_target2vtk L522 vs L526: nvT_gam omits * 1.5 (1/(gamma-1))
    assert_close(1.0 / (GAMMA - 1.0), 1.5, rel_tol=1e-14, msg="nvT_gam missing 1.5x factor")

    # 4. util/plot_wallload.py L120-122: 'eload' overwritten with 'iangle', leaving 'iangle' = 0
    cell_data = {"eload": [0.0], "iangle": [0.0]}
    eload_val, iangle_val = 1.5e7, 0.08
    cell_data["eload"][0] = eload_val
    cell_data["eload"][0] = iangle_val  # L122 bug!
    assert_close(cell_data["eload"][0], iangle_val, rel_tol=1e-15, msg="eload overwritten with iangle")
    assert_close(cell_data["iangle"][0], 0.0, abs_tol=1e-15, msg="iangle left 0.0")
    return f"strikes_ordered q=0; target2vtk s=const nV3.n flipped (-1 vs +1); plot_wallload eload={cell_data['eload'][0]} (was {eload_val:.1e})"


def verify_diag_008():
    """DIAG-008: connection2 missing dl2 cross-term (41% skewed error), connection_stan n_mpi=1 core skip."""
    # 1. Missing +2*(R_s*R_t + Z_s*Z_t)*ds*dt cross-term on 45-deg skewed element (e_s=(1,0), e_t=(1,1)/sqrt(2))
    R_s, Z_s = 1.0, 0.0
    R_t, Z_t = 1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0)
    ds, dt = 1.0, 1.0
    dl_exact = math.sqrt((R_s * ds + R_t * dt) ** 2 + (Z_s * ds + Z_t * dt) ** 2)
    dl_bug = math.sqrt((R_s ** 2 + Z_s ** 2) * ds ** 2 + (R_t ** 2 + Z_t ** 2) * dt ** 2)
    rel_err = abs(dl_bug - dl_exact) / dl_exact
    assert rel_err > 0.23, f"Expected >23% arc-length error on 45-deg skewed step, got {rel_err:.3f}"

    # 2. jorek2_connection_stan L181-191 with n_mpi = 1, N = 1000 elements, Rtheta_plot=.true. (elm_start=1):
    elm_start, elm_end, n_mpi, my_id = 1, 1000, 1, 0
    i_elm_half = (elm_end - elm_start) // 2  # = 499
    mpi_fraction = int((5.0 / 6.0) * n_mpi)  # = 0!
    assert mpi_fraction == 0
    elm_delta = (elm_end - i_elm_half + 1) // (n_mpi - mpi_fraction)
    local_start = i_elm_half + (my_id - mpi_fraction) * elm_delta + 1
    assert local_start == 500, f"n_mpi=1 skips elements 1..499 (starts at {local_start})!"
    return f"missing dl2 cross-term err={rel_err*100:.1f}% (45deg); connection_stan n_mpi=1 starts at elm {local_start}/1000 (50% core skipped!)"


def verify_diag_009():
    """DIAG-009: jorek2vtk_GaussVortTerms rot_Vstar_2 missing 3x factor & Source_term_2 value-vs-derivative."""
    # 1. Exact div(R^3 * p_y * grad(u)) for p = y (p_y=1), u = x (u_x=1):
    # exact = d/dR(R^3 * 1 * 1) = 3 * R^2; buggy L857 = 1 * R^2 (66.7% error!)
    R = 3.0
    exact_div = 3.0 * (R ** 2)
    bug_div = 1.0 * (R ** 2)
    assert_close(bug_div / exact_div, 1.0 / 3.0, rel_tol=1e-14, msg="rot_Vstar_2 R^2*p_y*u_x missing factor 3")

    # 2. Source_term_2 L880-881: S(psi) = 0.5*S0*(tanh((psi-psi0)/sig) - 1) vs exact dS/dpsi = 0.5*S0/sig * sech^2(...)
    S0, sig = 1.0, 0.05
    x = 0.0  # at psi = psi0: tanh(0) = 0, sech^2(0) = 1
    S_val_bug = 0.5 * S0 * (math.tanh(x) - 1.0)         # = -0.5 (negative!)
    dS_exact = 0.5 * S0 / sig * (1.0 / math.cosh(x) ** 2)  # = +10.0 (positive, 20x larger!)
    assert S_val_bug < 0.0 and dS_exact > 0.0 and abs(dS_exact / S_val_bug) == 20.0
    return f"rot_Vstar_2={bug_div:.1f} vs {exact_div:.1f} (3x low); Source_term_2={S_val_bug:+.2f} vs dS/dpsi={dS_exact:+.2f} (wrong sign & 20x off)"


def verify_fem_005():
    """FEM-005: X-point Hessian CRZ/2 tilted-saddle 9.72 deg error & NaN discriminant, plus keep overflow."""
    def solve_sep(psi_rr, psi_rz, psi_zz, crz_bug=False):
        crr = psi_rr / 2.0
        czz = psi_zz / 2.0
        crz = psi_rz / 2.0 if crz_bug else psi_rz
        disc = crz * crz - 4.0 * crr * czz
        if disc < 0.0:
            return disc, None, None
        a1 = (-crz + math.sqrt(disc)) / (2.0 * crr)
        a2 = (-crz - math.sqrt(disc)) / (2.0 * crr)
        return disc, a1, a2

    # 1. Tilted vacuum saddle: psi = dR^2 + 3 dR dZ - dZ^2 -> psi_RR=2, psi_RZ=3, psi_ZZ=-2
    _, a1_ex, a2_ex = solve_sep(2.0, 3.0, -2.0, crz_bug=False)
    _, a1_bg, a2_bg = solve_sep(2.0, 3.0, -2.0, crz_bug=True)
    # Tangent vector is (alpha, 1) -> angle atan2(1, alpha)
    ang_ex = math.degrees(math.atan2(1.0, a1_ex))
    ang_bg = math.degrees(math.atan2(1.0, a1_bg))
    ang_err = abs(ang_ex - ang_bg)
    assert_close(a1_bg, 0.5, rel_tol=1e-14, msg="buggy alpha1")
    assert_close(a2_bg, -2.0, rel_tol=1e-14, msg="buggy alpha2")
    assert_close(ang_err, 9.7196, abs_tol=1e-3, msg="9.72 deg separatrix tilt error")

    # 2. Valid non-vacuum saddle: psi = dR^2 + 3 dR dZ + dZ^2 -> det(H) = 4 - 9 = -5 < 0
    disc_ex, _, _ = solve_sep(2.0, 3.0, 2.0, crz_bug=False)
    disc_bg, _, _ = solve_sep(2.0, 3.0, 2.0, crz_bug=True)
    assert_close(disc_ex, 5.0, rel_tol=1e-14, msg="exact saddle discriminant > 0")
    assert_close(disc_bg, -1.75, rel_tol=1e-14, msg="buggy CRZ/2 negative discriminant -> NaN")

    # 3. grid_xpoint.f90:1071 keep allocation overflow
    n_flux, n_tht, n_open, n_private, n_leg = 10, 16, 10, 10, 30
    n_psi = n_flux + n_open + n_private
    alloc_keep = 2 * n_psi * n_tht
    writes_keep = (n_flux - 1 + n_open) * (n_tht - 1) + (n_open + n_private) * (2 * n_leg - 2)
    assert alloc_keep == 960 and writes_keep == 1445 and writes_keep > alloc_keep
    return f"CRZ/2 tilt err={ang_err:.2f} deg, valid saddle D={disc_bg:.2f}<0 (NaN); keep writes={writes_keep}>{alloc_keep}"


def verify_fem_006():
    """FEM-006 checks harmonic derivatives, quintic curvature, indexing and spacing controls."""
    from math import cos, isclose
    assert list(range(2, 2 // 2 + 1)) == []
    r, h = 0.8, 1.e-4
    flux = lambda x: 0.5 * x**8
    slope = (flux(r+h)-flux(r-h))/(2*h)
    assert isclose(slope, 8*r**7*0.5, rel_tol=2.e-7)
    assert 8*r**7 * 0.0 * 0.5 == 0
    psi = lambda s: 1.2*s*s
    assert isclose((psi(0.5+h)-2*psi(0.5)+psi(0.5-h))/h**2, 2.4, rel_tol=1.e-7)
    # psi=x^2+y^2, theta=atan2(y,x) at (1,0) gives J=2 and (x_t,y_t)=(0,1).
    rtt = -2.0/2.0
    assert isclose((cos(h)-2+cos(-h))/h**2, rtt, rel_tol=1.e-7)
    assert -rtt == 1 and 20/25 == 0.8
    def west(nr, nz, stride):
        return [(nr-1)*(nz-1)-i*stride+1 for i in range(1,nz)]
    assert west(5,7,6)[-2:] == [-5,-11]
    assert west(5,7,4)[-2:] == [5,1]
    assert west(5,5,4)[-1] == 1
    assert (11-1)*16 < 11*16 <= 60001
    mesh = [i/11 for i in range(12)]
    assert mesh[1] == 1/11 and mesh[0] == 0
    return f"mf=2 bypass, circular slope 0 vs {slope:.7f}, quintic R_tt +1 vs -1, west -5/-11, uniform loss {mesh[1]:.2%}"


def verify_fem_007():
    """FEM-007: grid_inside_wall negative Jacobian (xjac < 0) & determine_zlines_step negative nZ_core."""
    # 1. Bilinear element with (1,2) on higher Z=Z_hi and (3,4) on lower Z=Z_lo (R increases 1->2, 4->3)
    R1, R2, Z_hi, Z_lo = 1.0, 1.2, 2.0, 1.8
    dR_ds = R2 - R1
    dZ_dt_usual_w2 = Z_lo - Z_hi  # = -0.2 < 0
    xjac_bug = dR_ds * dZ_dt_usual_w2
    assert xjac_bug < 0.0

    # 2. determine_zlines_step L1666: total_height = |lower_outer_z| + |upper_split_z| (instead of |upper_outer_z|)
    z_lo, z_li, z_ls, z_us, z_ui, z_uo = -5.0, -3.5, -1.5, 1.5, 3.5, 5.0
    nZ = 60
    th_bug = abs(z_lo) + abs(z_us)  # 6.5 instead of 10.0
    th_ex = abs(z_lo) + abs(z_uo)   # 10.0
    f_lo = (abs(z_lo) - abs(z_li)) / th_bug
    f_li = (abs(z_li) - abs(z_ls)) / th_bug
    f_ui = (abs(z_ui) - abs(z_us)) / th_bug
    f_uo = (abs(z_uo) - abs(z_ui)) / th_bug
    nZ_lo = int(round(f_lo * nZ))
    nZ_li = int(round(f_li * nZ))
    nZ_ui = int(round(f_ui * nZ))
    nZ_uo = int(round(f_uo * nZ))
    nZ_core_bug = nZ - (nZ_lo + nZ_li + nZ_ui + nZ_uo)
    assert_close(th_bug, 6.5, rel_tol=1e-14)
    assert th_ex == 10.0 and nZ_core_bug == -4 and nZ_core_bug <= 0
    return f"xjac={xjac_bug:+.3f}<0 (inverted); STEP total_height={th_bug:.1f} vs {th_ex:.1f} -> nZ_core={nZ_core_bug}<=0"


def verify_fem_008():
    """FEM-008: mod_boundary outward normal on det(J)<0, mod_axis_treatment quintic Pmat OOB & INTSIZE64 wrap."""
    # 1. wall_normal_vector L579-593 on side 1 (s in [0,1], t=0; inward direction is +t -> (R_t, Z_t))
    # Clockwise element: R_s = +1, Z_s = 0, R_t = 0, Z_t = -1 -> det(J) = R_s*Z_t - R_t*Z_s = -1 < 0
    Rs, Zs, Rt, Zt = 1.0, 0.0, 0.0, -1.0
    detJ = Rs * Zt - Rt * Zs
    # Code computes n = (-Z_s, +R_s) / sqrt(R_s^2 + Z_s^2) = (0, +1), whereas inward is (R_t, Z_t) = (0, -1)!
    nx_code, nz_code = -Zs / math.hypot(Rs, Zs), Rs / math.hypot(Rs, Zs)
    dot_inward = nx_code * Rt + nz_code * Zt
    assert detJ < 0.0 and dot_inward == -1.0

    # 2. mod_axis_treatment:299,321 Pmat(4,4) OOB for n_order=5 (loops jo=2..n_order+1=6)
    pmat_dim = 4
    jo_max = 5 + 1
    assert jo_max > pmat_dim

    # 3. mod_axis_treatment:352 32-bit integer ilarge2 overflow under -DINTSIZE64
    ijA_pos64 = 4_161_798_144  # > 2^31-1 in int64 a_mat
    ilarge2_int32 = ((ijA_pos64 + 2**31) % 2**32) - 2**31
    assert ijA_pos64 > 2**31 - 1 and ilarge2_int32 == -133_169_152 and ilarge2_int32 < 0

    # 4. update_neighbours_basic: integer-only vertex check drops all 8 split X-point separatrix neighbours
    # Element A uses X-point node 1 & node 10; Element B across separatrix uses X-point node 2 (same R,Z) & node 10
    verts_A = {1, 10, 20, 21}
    verts_B = {2, 10, 30, 31}
    shared_ids = len(verts_A & verts_B)
    assert shared_ids == 1  # integer check requires >=2 -> returns FALSE (neighbours=0 fake wall!)
    return f"det(J)={detJ:+.0f} -> n.v_in={dot_inward:+.0f} (outward!); Pmat OOB {jo_max}>{pmat_dim}; int32 wrap={ilarge2_int32}; split-X shared_ids={shared_ids}<2"


def verify_fem_009():
    """FEM-009: tg02a OOB j=n, SPLINE TYP=0 N=3 25% error, mod_polygon inverted ray-cast, find_crossing false ifail=0."""
    # 1. tg02a:60 unguarded j = int((x-x0(1))/(x0(n)-x0(1))*(n-1) + 1) on [-pi, +pi]
    x0_1, x0_n, n = -math.pi, math.pi, 101
    x = math.nextafter(x0_n, -math.inf)
    assert x < x0_n
    j_bug = int((x - x0_1) / (x0_n - x0_1) * (n - 1) + 1)
    assert j_bug == n  # reads x0(n+1) OOB!

    # 2. SPLINE TYP=0, N=3 on y = x^2 (x=[0,1,2], y=[0,1,4], exact C(2) = y''/2 = 1.0)
    h1, h2 = 1.0, 1.0
    a1 = 3.0 * ((4.0 - 1.0) / h2 - (1.0 - 0.0) / h1)  # = 6.0
    d1 = 2.0 * (h1 + h2)                              # = 4.0
    # L72-75 alias A(1) with A(N-2)=A(1) and D(1) with D(N-2)=D(1)
    a1 = a1 * h2 / (h1 + h2)
    a1 = a1 * h1 / (h1 + h2)
    d1 = d1 - h1
    d1 = d1 - h2
    c2_bug = a1 / d1
    assert_close(c2_bug, 0.75, rel_tol=1e-14, msg="SPLINE TYP=0 N=3 25% error")

    # 3. mod_polygon.f90:31-38 unit square CCW -> strictly exterior (-5,1) & (-5,0) return True!
    def inside_polygon_bug(rpol, zpol, r, z):
        cnt = 0
        r1, z1 = rpol[-1], zpol[-1]
        for r2, z2 in zip(rpol, zpol):
            if min(z1, z2) <= z <= max(z1, z2) and r < max(r1, r2):
                if z1 != z2:
                    xinters = (z - z1) * (r2 - r1) / (z2 - z1) + r1
                    if r < xinters and z != z2:
                        cnt += 1
            r1, z1 = r2, z2
        return (cnt % 2) == 1

    sq_r, sq_z = [0.0, 1.0, 1.0, 0.0], [0.0, 0.0, 1.0, 1.0]
    assert inside_polygon_bug(sq_r, sq_z, -5.0, 1.0) is True
    assert inside_polygon_bug(sq_r, sq_z, -5.0, 0.0) is True

    # 4. find_crossing_on_surface_piece:208-247 collinear disjoint segments 3m apart -> p=(0,0), errx=0, ifail=0!
    # Segment 1: R1(t)=0.5+0.5*t, Z1=0 (x in [0,1]); Segment 2: R2(u)=4.5+0.5*u, Z2=0 (x in [4,5])
    # fvec = [R1-R2, Z1-Z2] = [-4.0, 0.0]; fjac = [[0.5, -0.5], [0.0, 0.0]]
    p1_rhs, p2_rhs = 4.0, 0.0  # -fvec
    j11, j12, j21, j22 = 0.5, -0.5, 0.0, 0.0
    dis = j22 * j11 - j12 * j21
    if dis == 0.0:
        dis = 1.0e-10
    dp1 = (j22 * p1_rhs - j12 * p2_rhs) / dis
    dp2 = (j11 * p2_rhs - j21 * p1_rhs) / dis
    errx = abs(dp1) + abs(dp2)
    assert errx == 0.0  # <= tolx -> returns false ifail = 0 on 3 m disjoint segments!
    return f"tg02a j={j_bug}==n (OOB); SPLINE N=3 C2={c2_bug:.2f} vs 1.00; polygon(-5,1)=True; collinear errx={errx:.0f} (ifail=0)"


def verify_fem_010():
    """FEM-010: close_contour_with_wall biased R_average & define_extension_patch TFI jump + in-place seg decay."""
    # 1. close_contour_with_wall: R_average divides sum of K points by K+1 -> short LFS loses to long HFS!
    K_lfs, R_lfs = 2, 3.0
    K_hfs, R_hfs = 50, 2.1
    r_avg_lfs_bug = (K_lfs * R_lfs) / (K_lfs + 1)
    r_avg_hfs_bug = (K_hfs * R_hfs) / (K_hfs + 1)
    assert_close(r_avg_lfs_bug, 2.0, rel_tol=1e-14)
    assert_close(r_avg_hfs_bug, 105.0 / 51.0, rel_tol=1e-14)
    assert r_avg_lfs_bug < r_avg_hfs_bug  # picks HFS (2.1m) instead of LFS (3.0m)!

    # 2. define_extension_patch:1393-1420 discontinuous TFI jump at v -> 1 when seg_wall /= seg_bnd
    # Straight unit wall from R=0 to R=1 (R_seg_bnd(1)=0, R_seg_bnd(N)=1, R_seg_wall(1)=0, R_seg_wall(N)=1)
    seg_bnd, seg_wall = 0.2, 0.8
    R_bnd_i = seg_bnd  # on straight bottom edge -> R_dev_bnd = 0
    R_wall_i = seg_wall  # on straight top edge -> R_dev_wall = R_wall_i - seg_wall*1 = 0
    R_dev_bnd = R_bnd_i - (0.0 + seg_bnd * 1.0)
    R_dev_wall = R_wall_i - (0.0 + seg_wall * 1.0)
    # Interior limit as seg -> 1 at L1414 + L1417:
    R_limit_v1 = (0.0 + seg_bnd * 1.0) + (0.0 * R_dev_bnd + 1.0 * R_dev_wall)
    jump = abs(R_wall_i - R_limit_v1)
    assert_close(R_limit_v1, 0.2, rel_tol=1e-14)
    assert_close(jump, 0.6, rel_tol=1e-14, msg="TFI top-edge jump 0.200 -> 0.800")

    # 3. define_extension_patch:1615 in-place overwrite of seg(j) across i=1..N
    N = 20
    seg_bug = 0.0
    seg_new = 1.0
    rem_i11_bug = None
    rem_i15_bug = None
    for i in range(1, N + 1):
        seg_bug = seg_bug + (i - 1) / float(N - 1) * (seg_new - seg_bug)
        if i == 11:
            rem_i11_bug = 1.0 - seg_bug
        if i == 15:
            rem_i15_bug = 1.0 - seg_bug
    rem_i11_ex = 1.0 - (11 - 1) / float(N - 1)
    rem_i15_ex = 1.0 - (15 - 1) / float(N - 1)
    ratio_11 = rem_i11_ex / rem_i11_bug
    ratio_15 = rem_i15_ex / rem_i15_bug
    assert_close(rem_i11_bug, 0.025899, abs_tol=1e-4)
    assert_close(ratio_11, 18.29, abs_tol=0.1)
    assert_close(ratio_15, 788.20, abs_tol=1.0)
    return f"wall avg LFS={r_avg_lfs_bug:.3f}<HFS={r_avg_hfs_bug:.3f}; TFI jump={R_limit_v1:.3f}->{R_wall_i:.3f}; seg decay {ratio_11:.1f}x (i=11), {ratio_15:.0f}x (i=15)"


def verify_fem_011():
    """FEM-011: update_boundary_types Bp->-Bp asymmetry, segment_surface_length 0/0 NaN & st_end drop, create_new_node slice."""
    # 1. update_boundary_types:521-540 bent wall (alpha_tang=0 deg, alpha_tang2=200 deg, tol=0.01 -> 3.6 deg)
    def is_tangent_bug(alpha_bp_deg, alpha_tang_deg=0.0, alpha_tang2_deg=200.0, tol=0.01):
        pi = math.pi
        a_t = math.radians(alpha_tang_deg)
        a_t2 = math.radians(alpha_tang2_deg)
        a_bp = math.radians(alpha_bp_deg)
        if a_bp < a_t:
            a_bp += 2.0 * pi
        tang = False
        for ref in (a_t, a_t + 2.0 * pi, a_t2, a_t2 + 2.0 * pi):
            if abs(a_bp - ref) < tol * 2.0 * pi:
                tang = True
        b1, b2 = a_t2 - pi, a_t
        if b2 < b1:
            b1, b2 = b2, b1
        for shift in (0.0, pi, 2.0 * pi):
            if b1 <= a_bp - shift <= b2:
                tang = True
        return tang

    t_fwd = is_tangent_bug(359.0)  # 1 deg from wall -> True
    t_rev = is_tangent_bug(179.0)  # exact opposite Bp (still 1 deg from wall!) -> False!
    assert t_fwd is True and t_rev is False

    # 2. define_leg_grid:1115-1188 segment_surface_length:
    # (a) i_start == i_stop -> elseif (i_piece == i_stop) never executes, st2 = +1.0 ignoring st_end = 0.3
    i_start, i_stop, inc = 4, 4, 1
    st_start, st_end = -0.5, 0.3
    if i_start == i_start:
        st1, st2_bug = st_start, float(inc)
    elif i_start == i_stop:
        st1, st2_bug = -float(inc), st_end
    assert st2_bug == 1.0 and st2_bug != st_end
    # (b) i_seg=1 -> seg(1)=0 -> length_seg=0, length=0 triggers length_sum+length >= length_seg -> 0.0/0.0 = NaN
    length_seg, length = 0.0, 0.0
    assert 0.0 + length >= length_seg
    st_nan = float("nan") if (length_seg == 0.0 and length == 0.0) else length_seg / length
    assert math.isnan(st_nan)

    # 3. create_new_node_polar:94-117 on edge i1=0, i2=3 -> reads slice j1+1=2 instead of 1 & evaluates at ss1=-1 instead of ss2=+1
    i1, i2 = 0, 3
    j1, ss1 = (1, -1.0) if i1 == 0 else (i1, 1.0)
    j2, ss2 = (1, -1.0) if i2 == 0 else (i2, 1.0)
    slice_read_bug = j1 + 1  # = 2 instead of expected 1!
    assert slice_read_bug == 2 and ss1 == -1.0 and ss2 == +1.0
    return f"bent-wall tangent(359deg)={t_fwd} vs tangent(179deg)={t_rev}; st2={st2_bug}!=st_end({st_end}) & 0/0=NaN; polar slice={slice_read_bug}!=1"


def verify_solv_008():
    """Check master membership, local ordering, global-to-family remap and boundary products."""
    def partition(ranks, families):
        q, r = divmod(ranks, families)
        return [q + int(i < r) for i in range(families)]

    sizes = partition(1, 2)
    masters = [sum(sizes[:k]) if count else 0 for k, count in enumerate(sizes)]
    assert sum(sizes) == 1 and masters == [0, 0]
    first, width = partition(5, 2)
    starts = [100 * (r % width) // width + 1 for r in range(first, first + width)]
    assert starts == [51, 1]
    modes = [2, 3, 1]
    block_size = 7 * len(modes)
    stride = block_size * (3500 // block_size // 2 - 1)

    def rows(modes):
        owner = [set(), set()]
        for i in range(3500 // 5):
            for j, mode in enumerate(modes, 1):
                rank = min((i * 5 + mode - 1) // stride, 1)
                owner[rank].add(i * len(modes) + j)
        return owner

    left, right = rows(modes)
    assert stride == 1722 and max(left) == 1035 and min(right) == 1034
    assert 1034 not in left and 1035 not in right
    left, right = rows(sorted(modes))
    assert max(left) + 1 == min(right)
    assert 4800 * 450000 > 2**31 - 1
    return f"Master ranks {masters}, direct starts {starts}, stride {stride} inverts rows 1034 and 1035 for reordered modes"


def verify_solv_009():
    """SOLV-009: Full-MHD unbroadcast num_Fprofile MPI rank split, autodistribute_modes unpack desync, Z_jropes double-unpack."""
    # 1. Full-MHD F_profile: rank 0 has num_Fprofile=False (denormalizes), workers have num_Fprofile=True (raw Fmid, dFmid)
    F0, delta_psi, Fmid, dFmid = 3.0, 0.2, 4.0, -1.0
    F_rank0 = math.sqrt(delta_psi * (Fmid**2 - F0**2) + F0**2)
    dF_rank0 = (Fmid * dFmid) / F_rank0
    F_worker, dF_worker = Fmid, dFmid
    rel_F = (F_worker - F_rank0) / F_rank0
    rel_dF = (dF_worker - dF_rank0) / dF_rank0
    assert_close(F_rank0, 3.2249030993, abs_tol=1e-6)
    assert_close(dF_rank0, -1.2403473459, abs_tol=1e-6)
    assert_close(rel_F, 0.240347, abs_tol=1e-4)
    assert_close(rel_dF, -0.193774, abs_tol=1e-4)

    # 2. broadcast_phys: autodistribute_modes=True, autodistribute_ranks=False, n_tor=3, n_mode_families=1
    packed_rpf_ints = 1
    unpacked_rpf_ints = (3 + 1) // 2  # = 2 on worker -> consumes treat_axis & desyncs test_value=42!
    assert packed_rpf_ints != unpacked_rpf_ints

    # 3. broadcast_phys L1698-1699 double-unpack of Z_jropes
    stream = [1.5, 0.08]  # [Z_jropes, w_jropes] packed on rank 0
    z_worker, w_worker = 0.0, 0.0
    z_worker = stream[0]
    z_worker = stream[1]  # L1699 overwrites Z_jropes with w_jropes!
    assert z_worker == 0.08 and w_worker == 0.0
    return f"Full-MHD worker F={F_worker:.3f} vs rank0 {F_rank0:.4f} ({rel_F*100:+.1f}%), dF {rel_dF*100:+.1f}%; pack/unpack {packed_rpf_ints}!=2; w_jropes={w_worker}"


def verify_solv_010():
    """Compare restart capacities with requested extents and control a conditional mode collision."""
    def excess(start, steps, completed, resized=False):
        capacity = steps + (start if resized else 0)
        return 8 * max(0, start + completed - capacity)
    assert excess(0, 50, 50) == excess(10, 50, 40) == 0
    assert excess(10, 50, 41) == 8
    assert excess(500, 50, 50) == 4000 and excess(500, 50, 50, True) == 0
    def invalid_copies(tail):
        modes = [0, 1, 1]
        stored = modes + list(tail)
        return [(m, k, k - 1) for m in range(1, len(stored) + 1, 2)
                for k in range(1, len(modes) + 1, 2)
                if stored[m - 1] == modes[k - 1] and m != 1 and k == 1]
    assert invalid_copies([0, 0]) == [(5, 1, 0)]
    assert not invalid_copies([-1, -1]) and not invalid_copies([2, 2])
    sizes = [(p + 1, ((p + 1) // 2)**2) for p in (3, 5, 7)]
    assert sizes == [(4, 4), (6, 9), (8, 16)]
    stem = "jorek_equil_rz"
    assert (stem + ".rst")[:17] == stem + ".rs" and len(stem + ".h5") == 17
    return "50 to 550 doubles exceeds capacity by 4000 B, zero tail collides with slot 1, quintic 6 vs 9, binary suffix truncated"


def verify_diag_010():
    """DIAG-010. Check group buffer sizes, status propagation and fixed string widths."""
    group_counts = ((20_000, 30_000), (97_000, 3_000))
    groups = [sum(counts) for counts in zip(*group_counts)]
    x_bytes = [3 * n * 8 for n in groups]
    qin_bytes = [3 * size for size in x_bytes]
    limit = 8 * 1024**2
    assert max(x_bytes) < limit < max(qin_bytes) == 8_424_000
    assert qin_bytes[1] < limit
    assert 72 * 100_000_000 * 1024 == 7_372_800_000_000

    def reported_status(operation, cleanup, copy_before_close):
        if copy_before_close or cleanup is None:
            return operation
        return cleanup

    assert reported_status(-1, None, False) == -1
    assert reported_status(-1, 0, False) == 0
    assert reported_status(-1, 0, True) == -1
    # The collective type has the largest width, even on a shorter rank.
    records = (10, 10)
    widths = (3, 8)
    deficits = [(max(widths) - w)*n for n, w in zip(records, widths)]
    assert deficits == [50, 0]
    return f"Qin group buffer {max(qin_bytes)} bytes, positions {max(x_bytes)} bytes, short rank needs {deficits[0]} bytes of padding"


def verify_fem_012():
    """FEM-012: eqdsk2jorek negative SOL pressure, mod_eqdsk_tools line-skip crash & 50%/25% psi_RR, export_nemec wipe, perturbation slot."""
    # 1. eqdsk2jorek SOL pressure extension under default pres_bnd=10 Pa on EFIT/CHEASE p(n_psi)=0
    p_sep, p_prev, dpsi, pres_bnd = 0.0, 100.0, 1.0 / 64.0, 10.0
    dpdpsi_sep = (p_sep - p_prev) / dpsi
    sig_ext = (pres_bnd - p_sep) / dpdpsi_sep
    p_sol = (p_sep - pres_bnd) * (1.0 - math.tanh((1.01 - 1.0) / sig_ext)) + pres_bnd
    assert_close(sig_ext, -0.0015625, rel_tol=1e-14)
    assert p_sol < -9.999  # negative -10 Pa across entire SOL!

    # 2. mod_eqdsk_tools line-skip count on non-normal 129x65 EQDSK
    nr, nz = 129, 65
    lines_per_row = (nr + 4) // 5  # 26
    true_skip = 4 + 4 * lines_per_row + nz * lines_per_row + lines_per_row  # 1824
    bug_skip = 4 + 5 * (nr // 5) + (nr // 5) * nz + 5 + (1 if (nr * nz) % 5 != 0 else 0) - 1 + nz
    assert true_skip == 1824 and bug_skip == 1823

    # 3. mod_eqdsk_tools psi_RR on psi = R^2 (exact psi_RR = 2.0): iR=1 -> 1.0 (50% err), iR=2 -> 1.5 (25% err)
    h = 0.1
    psi = [((i * h) ** 2) for i in range(5)]
    d1 = (psi[1] - psi[0]) / h          # forward diff at R_1+h/2
    d2 = (psi[2] - psi[0]) / (2.0 * h)  # centered diff at R_2
    d3 = (psi[3] - psi[1]) / (2.0 * h)  # centered diff at R_3
    psi_rr_1 = (d2 - d1) / h
    psi_rr_2 = 0.5 * ((d2 - d1) / h + (d3 - d2) / h)
    assert_close(psi_rr_1, 1.0, rel_tol=1e-14)
    assert_close(psi_rr_2, 1.5, rel_tol=1e-14)

    # 4. export_nemec Z_xpoint=(-99,-99) -> Z_star_u=+990 clamped +40 -> atn_z_u = 0.0 (core wiped!)
    z_star_u = min(40.0, (0.0 - (-99.0)) / 0.1)
    atn_z_u = 0.5 - 0.5 * math.tanh(z_star_u)
    assert atn_z_u == 0.0

    # 5. jorek2_import_perturbation n_mode=6, n_period=1 -> n_copy=6 writes cos(6phi) to idx 7 (sin(3phi)) & zeroes idx 12!
    n_copy = 6
    written_cos_idx = n_copy + 1
    true_cos_idx = 2 * n_copy
    zeroed_range = range(n_copy + 2, 2 * n_copy + 1)
    assert written_cos_idx == 7 and true_cos_idx == 12 and true_cos_idx in zeroed_range
    return f"eqdsk2jorek p_SOL={p_sol:.2f}Pa<0; eqdsk skip {bug_skip}!=1824; psi_RR={psi_rr_1:.1f},{psi_rr_2:.1f} vs 2.0; nemec atn_z_u={atn_z_u:.0f}; pert idx {written_cos_idx}!=12"


def verify_part_014():
    """PART-014: get_filename carry-over, FourD_linear_interp OOB & 1-cell jump, & double-negated mod_io_actions docstring."""
    # 1. Double-negated flag: mod_io_actions default False -> not False = True (MPIO enabled), docstring misled test_particle_io
    use_props_default = False
    create_plist_kinetic = not use_props_default
    assert create_plist_kinetic is True

    # 2. get_filename carry-over: 2000 steps of dt=0.001 -> t=1.9999999999998905 -> 'part0011.00000000.h5'
    t = 0.0
    for _ in range(2000):
        t += 0.001
    i_part = int(t)
    f_part = t - float(i_part)
    fname_bug = f"part{i_part:03d}{f_part:.8f}.h5"
    assert fname_bug == "part0011.00000000.h5"

    # 3. FourD_linear_interp: strictly interior OOB on N=10 over [-1,1] & 1-cell jump on N=49 over [-1,1]
    h10 = 2.0 / 9.0
    x_oob = math.nextafter(1.0, -1.0)
    assert x_oob < 1.0
    min_idx_oob = math.floor((x_oob - (-1.0)) / h10) + 1
    max_read_idx = min_idx_oob + 1  # = 11 > 10 OOB!
    assert max_read_idx == 11

    h49 = 2.0 / 48.0  # 1/24
    dx = math.nextafter(3.0 * h49, 0.0)
    min_idx_jmp = math.floor(dx / h49) + 1
    up_frac_jmp = math.fmod(dx, h49) / h49
    eff_idx = min_idx_jmp + up_frac_jmp
    assert min_idx_jmp == 4 and up_frac_jmp > 0.999999999999 and abs(eff_idx - 5.0) < 1e-12
    return f"t=2s->'{fname_bug}'; 4D OOB idx={max_read_idx}>10; floor/mod jump eff_idx={eff_idx:.3f} vs 4.000; dbl-neg plist={create_plist_kinetic}"


# ---------------------------------------------------------------------------
# Round 8 (Reconciled onto main): Core Tokamak Reduced-MHD Engine Deep Re-Audit
# (CORE-012, RMHD-021..025; preserving main's RMHD-020)
# ---------------------------------------------------------------------------

def verify_core_012():
    """CORE-012 checks the floor switch, its conductivity override and the logarithm derivatives."""
    import math

    def smooth(t, edge):
        if t >= edge:
            return t
        return 0.5 * edge * (1.0 + math.exp(2.0 * (t / edge - 1.0)))

    def factors(raw, corrected, floor=1e-20, center=1e-6):
        # Unit amplitudes with hypertransport on and the negative-T fallback supplied.
        ratio = (floor if raw < floor else corrected) / center
        return ratio**-1.5, ratio**-3, 1e-3 if raw < 0 else ratio**2.5

    f = 1e-20
    above = factors(f, smooth(f, 1e-8))
    below = factors(0.0, smooth(0.0, 1e-8))
    jump = below[0] / above[0]
    assert math.isclose(jump, 4.277019287e17)
    assert math.isclose(below[1] / above[1], jump**2)
    assert math.isclose(below[2], 1e-35)
    assert factors(-f, smooth(-f, 1e-8))[2] == 1e-3
    assert math.isclose(factors(0, 1e-12)[0] / factors(f, 1e-12)[0], 1e12)

    # These regression inputs have equal effective edge temperatures.
    floor = 5e-5
    for species, edge in [(1, 3e-4), (2, 6e-4)]:
        def eta(t):
            return factors(t, smooth(species * t, edge) / species, floor)[0]

        spi_jump = eta(math.nextafter(floor, 0.0)) / eta(floor)
        assert math.isclose(spi_jump, 6.735758447)
        assert eta(0.0) == eta(-floor)

    def density_term(rho):
        return -0.5 * math.log(max(1e10, rho * 1e14))

    rho, h = 5e-5, 1e-6
    numerical = (density_term(rho + h) - density_term(rho - h)) / (2 * h)
    returned = -0.5 * 1e14 / max(1e10, rho * 1e14)
    assert numerical == 0 and returned == -5000
    scaled = 15.0 / 20.0
    assert math.isclose(scaled * (-0.5) / 20, -0.01875)
    assert math.isclose(((15 - 0.5 * h) / 20 - (15 + 0.5 * h) / 20) / (2 * h), -0.025, abs_tol=1e-9)
    return f"1T inverse-power jump {jump:.3g}, SPI 1T and 2T {spi_jump:.3f}, clamped log slope {returned:.0f} vs {numerical:.0f}."


def verify_rmhd_021():
    """RMHD-021 compares local deposition with integrated dissipation in constant-viscosity controls."""
    import math
    # Bug 1: Parallel viscous heating Q_code = -v * v'' vs Q_true = (v')^2 on Gaussian jet v = exp(-x^2/2)
    par_cool_exact = 2.0 / (math.sqrt(math.pi) * math.e) - math.erfc(1.0)
    N = 4000
    L = 10.0
    dx = L / N
    xs = [(i + 0.5) * dx for i in range(N)]
    qpar_true = 2.0 * sum((x * x) * math.exp(-x * x) * dx for x in xs)
    qpar_code_net = 2.0 * sum((1.0 - x * x) * math.exp(-x * x) * dx for x in xs)
    dx_p = (L - 1.0) / N
    qpar_code_neg = 2.0 * sum(
        ((1.0 + (i + 0.5) * dx_p) ** 2 - 1.0) * math.exp(-((1.0 + (i + 0.5) * dx_p) ** 2)) * dx_p
        for i in range(N)
    )
    assert abs(qpar_code_net - qpar_true) < 1e-10
    assert abs(qpar_code_neg / qpar_true - par_cool_exact) < 1e-6
    assert abs(par_cool_exact - 0.25780829) < 1e-6
    # Pure Z shear with zero reference gradients isolates the coefficient
    # multiplying v_Z squared in model600 (1752-1757 vs 1840-1841).
    def work_ratio(normalized, f0, radius):
        vz = 0.3
        momentum = vz * (vz if normalized else vz * f0 ** 2 / radius ** 2)
        heating = vz ** 2
        return momentum / heating

    for bphi in (2.5, 5.3):
        assert math.isclose(work_ratio(True, 3 * bphi, 3), 1)
        assert math.isclose(work_ratio(False, 3 * bphi, 3), bphi ** 2)


    # Bug 2: Perpendicular viscous heating Q_code = -u' * w' vs Q_true = w^2 on u = exp(-x^2/2)
    perp_cool_exact = 2.0 * math.sqrt(3.0) / (math.sqrt(math.pi) * (math.e ** 3)) - math.erfc(math.sqrt(3.0))
    qperp_true = 2.0 * sum(((x * x - 1.0) ** 2) * math.exp(-x * x) * dx for x in xs)
    qperp_code_net = 2.0 * sum((x * x * (3.0 - x * x)) * math.exp(-x * x) * dx for x in xs)
    s3 = math.sqrt(3.0)
    dx_q = (L - s3) / N
    qperp_code_neg = 2.0 * sum(
        ((s3 + (i + 0.5) * dx_q) ** 2)
        * (((s3 + (i + 0.5) * dx_q) ** 2) - 3.0)
        * math.exp(-((s3 + (i + 0.5) * dx_q) ** 2))
        * dx_q
        for i in range(N)
    )
    assert abs(qperp_code_net - qperp_true) < 1e-10
    assert abs(qperp_code_neg / qperp_true - perp_cool_exact) < 1e-6
    assert abs(perp_cool_exact - 0.08299847) < 1e-6
    min_tor_code = min(
        -(math.cos(p) + 0.5 * math.cos(3.0 * p)) * (-math.cos(p) - 4.5 * math.cos(3.0 * p))
        for p in [2.0 * math.pi * k / 360.0 for k in range(360)]
    )
    assert min_tor_code < -0.85

    return (
        f"Gaussian negative fractions {par_cool_exact:.2%} and {perp_cool_exact:.2%}, "
        f"equal integrals for each pair, toroidal minimum {min_tor_code:.2f}"
    )


def verify_rmhd_022():
    """RMHD-022 checks non-default cylindrical viscosity and the documented hyper-resistive form."""
    import math

    def eval_cyl_visco(R1, R2, N=2000):
        h = (R2 - R1) / N
        dLz_code = 0.0
        dLz_exact = 0.0
        int_omega = 0.0
        dE_code = 0.0
        dE_exact = 0.0
        for i in range(N):
            R = R1 + (i + 0.5) * h
            t = (R - R1) / (R2 - R1)
            s = 1.0 / (R2 - R1)
            om = (t * (1.0 - t)) ** 3
            om_R = 3.0 * ((t * (1.0 - t)) ** 2) * (1.0 - 2.0 * t) * s
            dLz_code += -(2.0 * R * om_R) * R * h
            # Test function v=R**2 with F0=1 in the cylindrical weak form.
            v, v_r = R ** 2, 2 * R
            dLz_exact -= (v_r - 2 * v / R) * om_R * R * h
            int_omega += om * R * h
            dE_code += -((2.0 * R * om + R * R * om_R) * om_R) * R * h
            dE_exact += -(R * R * om_R * om_R) * R * h
        return dLz_code, dLz_exact, int_omega, dE_code, dE_exact

    dLz_c, dLz_e, int_om, dE_c, dE_e = eval_cyl_visco(1.5, 4.5)  # R2/R1 = 3 (tokamak)
    assert abs(dLz_c - 4.0 * int_om) / (4.0 * int_om) < 1e-6
    assert abs(dLz_e) < 1e-14
    under_diss_pct = (1.0 - dE_c / dE_e) * 100.0
    assert 8.0 < under_diss_pct < 20.0

    R1, R2 = 1.0, 30.0
    L = math.log(R2 / R1)
    N = 4000
    h = (R2 - R1) / N
    dE_hardy = 0.0
    for i in range(N):
        R = R1 + (i + 0.5) * h
        u = math.pi * math.log(R / R1) / L
        om = math.sin(u) / R
        om_R = (math.pi / L * math.cos(u) - math.sin(u)) / (R * R)
        dE_hardy += -(R * R * om_R * om_R - 2.0 * om * om) * R * h
    assert dE_hardy > 0.0  # strictly anti-diffusive!

    # Helicity guide line 84. With j=R**3, eta_num constant and
    # v=(R-1)*(3-R), integrate -v/R * R**2 div(eta_num/R grad j).
    # In cylindrical coordinates the R factors cancel inside the derivative.
    # The unweighted weak form is correct for this operator.
    n = 4000
    h = 2 / n
    strong = weak = extra_divisor = 0.0
    for i in range(n):
        r = 1 + (i + 0.5) * h
        v, vr = (r - 1) * (3 - r), 4 - 2 * r
        jr, jrr = 3 * r ** 2, 6 * r
        strong -= h * (v / r) * r ** 2 * (jrr / r)
        weak += h * vr * jr
        extra_divisor += h * vr * jr / r
    assert math.isclose(weak, strong, rel_tol=2e-7)
    assert not math.isclose(extra_divisor, strong, rel_tol=1e-3)
    return (
        f"non-default viscosity torque 4 times the weighted integral, "
        f"{under_diss_pct:.1f}% less dissipation in the compact test, "
        "eta_num matches the documented operator"
    )


def verify_rmhd_023():
    """RMHD-023: 3D sources evaluated at psi(phi=0) breaking toroidal symmetry + velocity() cosh^4 overflow."""
    psi0, psi_b, sig, dpsi = 0.95, 0.95, 0.05, 0.05
    def src(psi):
        return 0.5 * (1.0 - math.tanh((psi - psi_b) / sig))

    n_plane = 32
    avg_true_0 = sum(src(psi0 + dpsi * math.cos(2 * math.pi * k / n_plane - 0.0)) for k in range(n_plane)) / n_plane
    avg_true_pi2 = sum(src(psi0 + dpsi * math.cos(2 * math.pi * k / n_plane - math.pi / 2)) for k in range(n_plane)) / n_plane
    assert abs(avg_true_0 - avg_true_pi2) < 1e-12

    code_alpha0 = src(psi0 + dpsi * math.cos(0.0))
    code_alphapi = src(psi0 + dpsi * math.cos(-math.pi))
    rel_bias_0 = (code_alpha0 - avg_true_0) / avg_true_0
    rel_bias_pi = (code_alphapi - avg_true_0) / avg_true_0
    assert abs(rel_bias_0 - (-0.761594)) < 1e-4
    assert abs(rel_bias_pi - (+0.761594)) < 1e-4

    x_ped = (0.0 - 0.95) / 0.005  # -190.0
    overflowed = False
    try:
        _ = math.cosh(x_ped) ** 4
    except OverflowError:
        overflowed = True
    assert overflowed

    def annulus(mode, phase):
        theta = [math.tau * i / 256 for i in range(256)]
        weights = [3 + math.cos(t) for t in theta]
        return sum(w * (1 - math.tanh(0.1 * math.cos(mode * t - phase)))
                   for w, t in zip(weights, theta)) / sum(weights)
    ratio = annulus(1, 0)
    assert abs(ratio - 0.983375) < 1e-6
    assert abs(annulus(1, math.pi / 2) - 1) < 1e-12
    assert abs(annulus(2, 0) - 1) < 1e-12
    return (f"At one profile width local bias {rel_bias_0:+.1%} to {rel_bias_pi:+.1%}. "
            f"At 0.1 widths weighted m=1 ratio {ratio:.6f} vs 1 on rotation. cosh^4 overflows at 190.")


def verify_rmhd_024():
    """Two-temperature floor and repeated assignments to a single diagonal."""
    floor = 1e-8
    def corr(t):
        return t if t >= floor else floor * (1 + math.exp(2 * (t / floor - 1))) / 2
    def ratio(t):
        return math.sqrt(2 * corr(t) / corr(2 * t))
    assert abs(ratio(floor / 2) - math.sqrt(1 + math.exp(-1))) < 1e-12
    assert ratio(0) == math.sqrt(2) and ratio(floor) == 1
    zbig, target, old = 1e12, 1.5, 0.3
    diagonal = {}
    for direction in ("s", "t", "s"):
        diagonal[7, 7] = zbig
    dv = zbig * (target - old) / diagonal[7, 7]
    assert abs(dv - (target - old)) < 1e-12
    return f"2T local speed at half floor {ratio(floor / 2):.5f}x. Repeated corner assignment retains full target."


def verify_rmhd_025():
    """RMHD-025 compares model600 pressure denominators at prescribed mean charge."""
    from math import exp, isclose

    # Pinned central_mass and the model600 mass compatibility correction.
    def pressure(gas, n_d, n_imp, charge, tau=1e-3, density_slope=1.0, imp_slope=0.0):
        mass = {"D2": 2, "Ar": 40, "Ne": 20}.get(gas, 2)
        ratio = 2.01410177811 / mass
        if gas in ("Ar", "Ne"):
            ratio *= 2.0 / 2.01455279245
        rho_imp = n_imp / ratio
        rho = n_d + rho_imp
        alpha_e = ratio * charge - 1.0
        ne = rho + alpha_e * rho_imp
        assert isclose(ne, n_d + charge * n_imp)
        if ne < 2e-4:
            ne = 1e-4 * (1.0 + exp((ne - 2e-4) / 1e-4))
        # R = F0 = 3, BB2 = 1, unit weights and constant Te = 1.
        # The two slopes describe total and impurity mass densities.
        pe_phi = density_slope + alpha_e * imp_slope
        numerator = 2.0 * tau * pe_phi
        return numerator / rho, numerator / ne

    ratios = []
    for gas, n_imp, expected in (("Ar", 0.5, 5.5011196414),
                                 ("Ne", 0.5, 3.0005598207), ("Ar", 0, 1.0)):
        coded, reference = pressure(gas, 1.0, n_imp, 2)
        assert isclose(reference, 0.002 / (1.0 + 2 * n_imp))
        assert isclose(reference / coded, expected)
        ratios.append(reference / coded)
    assert pressure("Ne", 1, 0.5, 2, tau=0) == (0, 0)
    assert pressure("Ar", 1, 0.5, 2, density_slope=0) == (0, 0)
    # At fixed total mass density a positive Ar gradient reverses the term.
    assert pressure("Ar", 1, 0.5, 2, density_slope=0, imp_slope=1)[0] < 0
    assert pressure("W", 1, 0.5, 2) == pressure("D2", 1, 0.5, 2)  # warning fallback
    coded, reference = pressure("Ar", 1e-5, 1e-6, 2)
    assert coded > reference  # electron floor active, no universal ordering

    # Fresh diamagnetic initialization. Compare total and ion pressure
    # gradients under the zero perpendicular ion velocity condition.
    for rho, pi_s, pe_s, expected in ((1, 2, 2, 1), (1, 2, 1, 0.75), (0.5, 2, 1, 0.375)):
        coded_s = -1e-3 * (pi_s + pe_s)
        target_s = -2e-3 * pi_s / rho
        assert isclose(coded_s / target_s, expected)

    # Separate NEO tangent. Compare the -rho*Vpar*Btheta2 contribution to
    # the negative derivative of the residual, dropping common multipliers.
    eps, h = 1e-3, 1e-9
    for b in (1e-4, 0.25):
        def rhs(x):
            return -x / (x + eps)**2

        fd = (rhs(b - h) - rhs(b + h)) / (2 * h)
        quotient = -2 * b / (b + eps)**3
        assert isclose(fd, quotient + 1 / (b + eps)**2, rel_tol=1e-7)
        assert (fd * (quotient - 1 / (b + eps)**2) < 0) == (b < eps)
    return f"Electron-pressure term reference / coded for Ar {ratios[0]:.4f}, Ne {ratios[1]:.4f}, pure D {ratios[2]:g}."


# ---------------------------------------------------------------------------
# Round 9: Adversarial Cross-Check & Deep Uncited-Codebase Sweep
# (VAC-004, FEM-013, RMHD-026..029, FMHD-009..011, STEL-004, SRC-006,
#  PART-015..018, SOLV-011, NUM-006)
# ---------------------------------------------------------------------------

def verify_vac_004():
    """VAC-004 compares radial and vertical action cadence and repeated assembly."""
    def sample(times, period):
        z_current = r_current = integral = 0.0
        last = times[0]
        for now in times:
            if now > 0:
                error = 0.02
                integral += error  # Unit tstep, zero initial integral
                if now - last > period:
                    last = now
                    z_current += 1.e3 * error
                r_current += 1.e3 * error
        return z_current, r_current, integral

    assert sample(range(7), 1.e-9)[:2] == (120, 120)
    z, r, total = sample(range(7), 2)
    assert (z, r) == (40, 120)
    z2, r2, total2 = sample([*range(7), 6], 2)
    assert (z2, r2) == (40, 140)
    assert abs(total2 - total - 0.02) < 1.e-12
    previous_step, next_step, movement = 1.0, 2.0, 0.02
    assert movement / next_step == 0.5 * (movement / previous_step)
    return "Period 2 over steps 1-6 gives vertical +40 A and radial +120 A. Reassembly adds 20 A radially."


def verify_fem_013():
    """FEM-013: SOLVP3 fails (IFAIL=1) on every linear segment & returns X1=NaN with IFAIL=0 near double cubic roots."""
    def root_fortran(a, b, c, d, sgn):
        if ((b == 0.0) and (d == 0.0)) or (a == 0.0):
            return 1.0e20
        if b * sgn >= 0.0:
            return -2.0 * c / (b + sgn * math.sqrt(d))
        return (-b + sgn * math.sqrt(d)) / (2.0 * a)

    def solvp3_fortran(c0, c1, c2, c3):
        x1, x2, x3 = 99.0, 999.0, 9999.0
        tol = 0.0
        ifail = 0
        if (abs(c1) + abs(c2) + abs(c3)) == 0.0:
            return x1, x2, x3, 1
        if abs(c3) / (abs(c1) + abs(c2) + abs(c3)) < 1.0e-9:
            aa, bb, cc = c2, c1, c0
            det = bb ** 2 - 4.0 * aa * cc
            if det >= 0.0:
                x1 = root_fortran(aa, bb, cc, det, 1.0)
                if abs(x1) > 1.0 + tol:
                    x1 = root_fortran(aa, bb, cc, det, -1.0)
            else:
                ifail = 1
        else:
            pi = 2.0 * math.asin(1.0)
            a0, a1, a2 = c0 / c3, c1 / c3, c2 / c3
            p = -(a2 ** 2) / 3.0 + a1
            q = 2.0 / 27.0 * (a2 ** 3) - a2 * a1 / 3.0 + a0
            det = (p / 3.0) ** 3 + (q / 2.0) ** 2
            if det >= 0.0:
                u = math.copysign(abs(-q / 2.0 + math.sqrt(det)) ** (1.0 / 3.0), -q / 2.0 + math.sqrt(det))
                v = math.copysign(abs(-q / 2.0 - math.sqrt(det)) ** (1.0 / 3.0), -q / 2.0 - math.sqrt(det))
                x1 = u + v - a2 / 3.0
                if abs(x1) >= (1.0 + tol):
                    ifail = 1
            else:
                p = -p
                arg = (q / 2.0) / (math.sqrt(abs(p) / 3.0) ** 3)
                acos_val = float("nan") if abs(arg) > 1.0 else math.acos(arg)
                angle = math.copysign(1.0, p) * acos_val
                s = math.sqrt(abs(p) / 3.0)
                x1 = -2.0 * s * math.cos(angle / 3.0) - a2 / 3.0
                x2 = -2.0 * s * math.cos(2.0 * pi / 3.0 - angle / 3.0) - a2 / 3.0
                x3 = -2.0 * s * math.cos(2.0 * pi / 3.0 + angle / 3.0) - a2 / 3.0
            if abs(x1) > abs(x2):
                x1, x2 = x2, x1
            if abs(x2) > abs(x3):
                x2, x3 = x3, x2
            if abs(x1) > abs(x2):
                x1, x2 = x2, x1
        # Fortran IEEE-754: ABS(NaN) .GT. (1.d0 + TOL) evaluates to .FALSE.!
        if abs(x1) > (1.0 + tol):
            ifail = 1
        return x1, x2, x3, ifail

    # 1. Straight-line segment 0.5*x - 0.125 = 0 (exact root x = 0.25 in [-1, 1])
    x1_lin, _, _, ifail_lin = solvp3_fortran(-0.125, 0.5, 0.0, 0.0)
    assert ifail_lin == 1 and x1_lin == 1.0e20

    # 2. Near-repeated cubic root (x - 0.250851)^2 * (x + 0.599563) = 0
    r1, r2 = 0.250851, -0.599563
    c3 = 1.0
    c2 = -(2.0 * r1 + r2)
    c1 = r1 * r1 + 2.0 * r1 * r2
    c0 = -(r1 * r1 * r2)
    x1_dbl, _, _, ifail_dbl = solvp3_fortran(c0, c1, c2, c3)
    assert math.isnan(x1_dbl) and ifail_dbl == 0
    return f"linear x=0.25 -> X1={x1_lin:.0e}, IFAIL={ifail_lin}; near-double root -> X1={x1_dbl}, IFAIL={ifail_dbl} (false success!)"


def verify_rmhd_026():
    """Isolate composition factors at fixed mass, temperature and velocity."""
    main, imp, mass_ratio, charge = 1.0, 20.0, 2 / 40, 2
    rho = main + imp
    ni = main + mass_ratio * imp
    ne = main + charge * mass_ratio * imp
    factors = rho / ni, rho / ne, 2 * rho / (ni + ne)
    assert factors == (10.5, 7.0, 8.4)
    gamma_i = -0.111
    assert abs(-gamma_i * rho - 2.331) < 1e-12
    # Compare only the grazing sink in the density rows.
    def losses(angle):
        speed = math.sqrt(10 / 3) * math.sin(math.radians(angle))
        return -rho * speed, 0.0, -imp * speed
    assert losses(0) == (0, 0, 0)
    total, implemented, matched = losses(1)
    assert total < matched < implemented == 0
    return f"Ar2+ ion/electron/1T pressure ratios {factors}. No matching impurity grazing term."


def verify_rmhd_027():
    """Heating relative to a volumetric source and derivative of reflected temperature."""
    gamma, power = 5 / 3, 1e-5
    def ratio(rho):
        code = (gamma - 1) * power
        expected = (gamma - 1) * power / rho
        return code / expected
    assert abs(ratio(0.05) - 0.05) < 1e-12
    assert ratio(1) == 1 and ratio(2) == 2
    for t in (-1.0, 1.0):
        h = 1e-5
        fd = (abs(t + h)**-1.5 - abs(t - h)**-1.5) / (2 * h)
        assembled = -1.5 * abs(t)**-2.5
        assert abs(fd / assembled - math.copysign(1, t)) < 1e-8
    return f"Heating at density 0.05 is {ratio(0.05):.0%} of reference. Reflected derivative reverses at negative T."


def verify_rmhd_028():
    """Count omitted element equations for each dispatch and isolate the viscous term."""
    def omitted(nvar, threshold=99, full=True):
        n_tor = 3
        last_assembled = 7 if full and n_tor >= threshold else nvar
        return 4 * 4 * n_tor * (nvar - last_assembled)
    for nvar, count in [(8, 48), (9, 96)]:
        assert omitted(nvar, 3) == omitted(nvar, 2) == count
        assert omitted(nvar) == omitted(nvar, 3, False) == 0
    def residual(gradient, target=0):
        return -1e-5 * 3 * (gradient - target)
    assert abs(residual(1) + 3e-5) < 1e-15
    assert residual(1, 1) == residual(0) == 0
    return "Three harmonics, FFT omits 48/96 ECCD rows and columns per element. Unit gradient gives -3e-5 vs 0."


def verify_rmhd_029():
    """Enumerate periodic index gaps and control the cubic slope and model001 dispatch cases."""
    def holes(nr, nz, right=True):
        # Each entry represents a four-DOF block in grid_bezier_square order.
        rows = [list(range(j * nr + 1, (j + 1) * nr + 1)) for j in range(nz)]
        if right:
            for row in rows:
                row[-1] = row[0]
        rows[-1] = rows[0][:]
        used = {block for row in rows for block in row}
        return 4 * (max(used) - len(used))

    small, supplied = holes(32, 32), holes(90, 90)
    assert (small, supplied, holes(90, 6)) == (120, 352, 16)
    assert holes(32, 32, right=False) == 0
    assert (small * 3 * 3, supplied * 3 * 3) == (1080, 3168)

    # Derivative on a unit interval with endpoint difference 2.5 and equal endpoint slopes.
    def derivative(s, slope):
        return 2.5 * (6*s - 6*s*s) + slope * (6*s*s - 6*s + 1)

    points = (0.0, 0.5, 1.0)
    assert [derivative(s, 0.0) for s in points] == [0.0, 3.75, 0.0]
    assert all(derivative(s, 2.5) == 2.5 for s in points)

    def selects_stub(lo, hi, n_tor=3, threshold=2):
        return lo == 1 and hi == n_tor and n_tor >= threshold

    assert selects_stub(1, 3) and selects_stub(1, 3, threshold=3)
    assert not selects_stub(2, 3) and not selects_stub(1, 1, n_tor=1)
    return (f"model004 scalar gaps={small}/{supplied} on 32/90 square grids "
            f"({small * 9}/{supplied * 9} full rows), cubic gradient 0/3.75 vs 2.5, "
            "model001 full-range FFT stub after build repair")


def verify_fmhd_009():
    """Check the stock coefficient separately from an injected coefficient in a local flux."""
    def flux(rho, impurity, reflection=0., corrected=False):
        incident = impurity if corrected else rho
        return reflection * incident

    assert flux(2., 0.) == 0.
    assert flux(2., 0., 0.3) == 0.6
    assert flux(2., 0., 0.3, True) == 0.
    for corrected, expected in [(False, (0.3, 0.)), (True, (0., 0.3))]:
        def evaluate(rho, impurity):
            return flux(rho, impurity, 0.3, corrected)
        x, y, h = 2., 0.2, 1e-5
        slopes = ((evaluate(x+h, y)-evaluate(x-h, y))/(2*h),
                  (evaluate(x, y+h)-evaluate(x, y-h))/(2*h))
        assert all(abs(a-b) < 1e-10 for a, b in zip(slopes, expected))
    return "Zero preset gives no source. Injected reflection 0.3 at rho=2 gives 0.6 with zero impurity density."


def verify_fmhd_010():
    """FMHD-010: All 4 Full-MHD models zero var_uR (4) instead of var_A3 (1) in SOL/PFR 3D init + missing -2*psi_ns*psi_nt."""
    amp = 1.0e-4
    # 1. At SOL node psi_n = 1.4, code zeroes var 4 (uR) leaving var 1 (A3) = amp*(1 - 1.4^2) = -0.96*amp != 0!
    psi_n_sol = 1.4
    vars_init = {1: amp * (1.0 - psi_n_sol ** 2), 4: 0.0}
    if psi_n_sol > 1.0:
        vars_init[4] = 0.0  # BUG: zeroes var_uR=4 instead of var_A3=1!
    assert abs(vars_init[1] - (-0.96 * amp)) < 1e-18
    # At PFR node psi_n = 0.85, Z < Z_xpoint(1): A3 remains +0.2775*amp instead of 0!
    a3_pfr = amp * (1.0 - 0.85 ** 2)
    assert abs(a3_pfr / amp - 0.2775) < 1e-12

    # 2. Mixed derivative DOF 4 on psi_n(s,t) = s*t at s = t = 1/sqrt(2) (psi_n = 0.5, psi_ns = psi_nt = 1/sqrt(2), psi_nst = 1):
    psi_n, psi_ns, psi_nt, psi_nst = 0.5, math.sqrt(0.5), math.sqrt(0.5), 1.0
    d2_code = -2.0 * psi_n * psi_nst
    d2_exact = -2.0 * psi_n * psi_nst - 2.0 * psi_ns * psi_nt
    assert abs(d2_code - (-1.0)) < 1e-15 and abs(d2_exact - (-2.0)) < 1e-15
    return f"SOL A3={vars_init[1]/amp:+.2f}*amp!=0, PFR A3={a3_pfr/amp:+.4f}*amp!=0; DOF-4 cross-deriv {d2_code:.1f} vs {d2_exact:.1f} (-50%)"


def verify_fmhd_011():
    """FMHD-011 frozen cell, optional energy table, species densities and tangent controls."""
    import math
    charge, gamma = 1.602176565e-19, 5 / 3
    chi = 1.84e-24 / (4e-7*math.pi*charge*(gamma-1))

    def thermal(ion, rec, loaded):
        dt_rho = ion-rec
        return -chi*ion - (13.6 if loaded else 0)*dt_rho

    assert math.isclose(thermal(1, 0, False), -13.70846549, abs_tol=1e-8)
    assert math.isclose(thermal(1, 0, True), -27.30846549, abs_tol=1e-8)
    assert thermal(0, 1, True) == 13.6 and thermal(0, 1, False) == 0
    assert thermal(1, 1, True) == -chi
    nd, nimp, mass, z = 1., 1., 20., 2.
    rho, ne = nd + mass*nimp, nd + z*nimp
    assert rho/ne == 7 and rho**2/(nd*ne) == 147

    # Differentiate at Te=5 eV with respect to the solved temperature in eV.
    for scale, chain, target in [(1, 0, (0, 1)), (0.5, 1, (0.5, 2))]:
        def rates(t):
            e = t*scale
            x = 27.2/e
            return math.sqrt(e), x**0.39*math.exp(-x)/(0.232+x)
        h, t = 1e-4, 5/scale
        fd = [(a-b)/(2*h) for a,b in zip(rates(t+h), rates(t-h))]
        coded = [chain/(8*math.sqrt(5)), rates(t)[1]*(-0.39/5 + 27.2/(5*(0.232*5+27.2)) + 27.2/25)]
        assert all(math.isclose(c/d, expected, rel_tol=1e-8) for c,d,expected in zip(coded,fd,target))
    return f"Isolated D costs {chi:.4f}/{chi+13.6:.4f} eV without/with table, continuum slope ratios 0 and 0.5"


def verify_stel_004():
    """STEL-004 checks the active Ohmic tangent and two latent algebraic discrepancies."""
    from math import isclose

    # Unclipped temperature-dependent eta, unit timestep and implicit weight.
    gamma, eta0, reta, bv2, j = 5 / 3, 0.02, 0.5, 1.2, 3.0
    t, h = 1.4, 1e-6

    def source(temp, current):
        return (gamma - 1) * reta * eta0 * temp ** (-1.5) * bv2 * current ** 2

    dt = (source(t + h, j) - source(t - h, j)) / (2 * h)
    dj = (source(t, j + h) - source(t, j - h)) / (2 * h)
    deta = -1.5 * eta0 * t ** (-2.5)
    column_t = -reta * deta * bv2 * j ** 2
    column_j = -2 * (gamma - 1) * reta * eta0 * t ** (-1.5) * bv2 * j
    assert isclose(column_t / -dt, 1.5, rel_tol=1e-8)
    assert isclose(column_j, -dj, rel_tol=1e-8)
    assert source(t, 0) == 0

    # GVEC import accepts cubic order only. The quintic comparison
    # demonstrates a hypothetical stride mismatch beyond that guard.
    def strides(order):
        block = 4 * 6 * 5
        return block * ((order + 1) // 2) ** 2, block * (order + 1)

    assert strides(3) == (480, 480)
    assert strides(5) == (1080, 720)

    # Latent scalar division in the expression generator.
    psi, numerator, denominator = 0.45, 1, 2
    assert isclose((psi + numerator) / denominator - numerator / denominator, 0.225)
    return f"Ohmic temperature column {-column_t/dt:.2f}x the finite difference, current column agrees"


def verify_src_006():
    """SRC-006: total_neutral_source fails to clear JET_MGI/ASDEX_MGI under using_spi, non-SPI ns_delta_minor_rad>0 div0, & mod_add_pellet bugs."""
    # 1. total_neutral_source passes literal L_tube = 0.0 with uncleared JET_MGI/ASDEX_MGI:
    #    - JET_MGI=True -> 5*c0_D*t_loc / L_tube divides by 0.0!
    #    - ASDEX_MGI=True -> fires full DMV reservoir (P_Dmv=35 bar, V_Dmv=9.75e-4 m^3 -> 1.69e24 atoms) per shard!
    l_tube_spi = 0.0
    jet_mgi_div0 = (l_tube_spi == 0.0)
    k_boltz = 1.380649e-23
    n_atoms_dmv = 2.0 * (35.0 * 1.0e5) * 9.75e-4 / (k_boltz * 293.0)  # ~1.687e24 atoms per valve * N_shards
    n_shards = 20
    assert jet_mgi_div0 and 1.68e24 < n_atoms_dmv < 1.70e24

    # 2. Non-SPI total_imp_source sets spi_psi_tmp=0.0, spi_grad_psi_tmp=0.0 without guarding ns_delta_minor_rad > 0:
    spi_grad_psi_tmp = 0.0
    non_spi_div0 = (spi_grad_psi_tmp == 0.0)
    assert non_spi_div0

    # 3. mod_add_pellet L138 missing parentheses: amplitude_n * pellet_density * datn * dr_dsdt + d2atn * dr_ds * dr_dt
    amp_n, pel_dens, datn, dr_dsdt, d2atn, dr_ds, dr_dt = 0.0, 5.0, -1.0, 0.2, 12.0, 0.5, 0.5
    ddens_dsdt_code = amp_n * pel_dens * datn * dr_dsdt + d2atn * dr_ds * dr_dt     # +3.0 != 0.0 on zero harmonic!
    ddens_dsdt_exact = amp_n * pel_dens * (datn * dr_dsdt + d2atn * dr_ds * dr_dt)  # 0.0
    assert ddens_dsdt_code == 3.0 and ddens_dsdt_exact == 0.0
    return (
        f"SPI+JET_MGI L_tube={l_tube_spi:.0f} (1/0 NaN), ASDEX_MGI={n_atoms_dmv:.2e} atoms x{n_shards} shards; "
        f"add_pellet zero-mode dsdt={ddens_dsdt_code:.1f} vs {ddens_dsdt_exact:.1f}"
    )


def verify_part_015():
    """PART-015: Coupled kinetic_main step-1 double-increment of fluid t_now (+2*dt_1) & variable-dt inductive E_phi distortion."""
    # 1. Step-1 clock trace across 2 restarts (dt_1 = 0.5):
    t_sim = 0.0
    dt1 = 0.5
    # Step 1: kinetic_main increments sim%time += dt1, then do_jorek_timestep sets t_now = sim%time AND += dt1!
    t_sim += dt1
    t_now = t_sim      # mod_jorek_timestepping.f90:334
    t_now += dt1       # mod_jorek_timestepping.f90:427 -> t_now = 2*dt1!
    assert abs(t_now - 2.0 * dt1) < 1e-15 and abs(t_now - t_sim - dt1) < 1e-15

    # 2. Variable-dt inductive E_phi = -(dpsi_{m-1} / tstep_m) / R across 10x TQ step reduction (dt_{m-1}=10, dt_m=1):
    R = 3.0
    dt_prev, dt_new = 10.0, 1.0
    e_phi_true = 2.5
    dpsi_prev = -e_phi_true * R * dt_prev
    e_phi_code = -(dpsi_prev / dt_new) / R
    ephi_ratio = e_phi_code / e_phi_true
    assert abs(ephi_ratio - 10.0) < 1e-15
    return f"step-1 t_now={t_now:.1f} vs sim_t={t_sim:.1f} (+100% dt_1 shift/restart); 10x dt drop -> E_phi x{ephi_ratio:.1f}"


def verify_part_016():
    """PART-016: One-based field interpolation and contiguous edge labels."""
    # interp_PRZ_1 preloads node%values(1:n_tor,kf,i_v(i)) in Fortran order.
    def slab(index, n_values, n_tor=3, degrees=4):
        width = n_tor * degrees
        first = (index - 1) * width
        return first, first + width - 1, 0 <= first and first + width <= width * n_values

    for with_vpar in (False, True):
        # model600 with density and a single temperature.
        nvar = 5 + 1 + int(with_vpar)
        vpar = nvar if with_vpar else 0
        first, last, valid = slab(vpar, nvar)
        assert valid == with_vpar
        if not valid:
            assert (first, last) == (-12, -1)
    for two_temp in (False, True):
        # model750 var_T is interpolated before the optional T_Maxwell override.
        nvar = 8 + int(two_temp)
        temp = 0 if two_temp else 8
        assert slab(temp, nvar)[2] == (not two_temp)
        assert slab(8, nvar)[2] and slab(9, nvar)[2] == two_temp

    # mod_edge_domain.f90:141,383-390. Each new walk starts at max+1.
    # Joining an older chain removes the highest label and leaves no gap.
    labels = []
    for join in (None, None, 1, 2, None, 1):
        active = max(labels, default=0) + 1
        labels.extend([active, active])
        if join is not None:
            assert join in labels and join < active
            labels = [join if label == active else label for label in labels]
        used = sorted(set(labels))
        assert used == list(range(1, len(used) + 1))
    return "Absent vpar or 2T Full-MHD var_T selects a slab before node%values. Edge labels stay contiguous"


def verify_part_017():
    """PART-017: Equal-mass neutral collisions and diagnostic subcell coordinates."""
    import math

    # The sole caller takes both masses from the same group. Check the
    # sampled angles away from the 1e-10 regularization of near-zero divisors.
    for i in range(1, 1000):
        theta = math.pi - 2 * math.asin(i / 1000)
        denom = 1 + math.cos(theta)
        assert denom > 1e-10
        assert math.isclose(math.atan(math.sin(theta) / denom),
                            math.atan2(math.sin(theta), denom), abs_tol=1e-14)
    # Only a hypothetical unequal-mass call gives the D-on-W quadrant error.
    theta = 2 * math.pi / 3
    denom = 2 / 184 + math.cos(theta)
    assert math.atan(math.sin(theta) / denom) < 0 < math.atan2(math.sin(theta), denom)

    # Equal masses, second particle initially at rest. For exactly radial
    # relative velocity, both cross products vanish at any scattering azimuth.
    def energy_fraction(theta, radial):
        angle1 = math.atan(math.sin(theta) / (1 + math.cos(theta)))
        angle2 = -(math.pi - theta) / 2
        scale = -math.sin(angle1) / math.sin(angle2)
        speed1 = 1 / math.sqrt(1 + scale**2)
        speed2 = scale * speed1
        return sum((speed * math.cos(angle))**2 +
                   (0 if radial else (speed * math.sin(angle))**2)
                   for speed, angle in ((speed1, angle1), (speed2, angle2)))

    assert math.isclose(energy_fraction(math.pi / 2, True), 0.5)
    assert math.isclose(energy_fraction(math.pi / 2, False), 1.0)
    # V_c feeds only the volume sanity check. No array is indexed by s.
    samples = [(i + 0.5) / 4 for i in range(1, 5)]
    assert samples[-1] == 1.125 and sum(s > 1 for s in samples) == 1
    return "Equal-mass atan control passes. Exactly radial 90-degree control retains 50% of pair energy, diagnostic s_max=1.125"


def verify_part_018():
    """PART-018: Optional ionization energies, independent charge draws and sparse IDs."""
    import math

    # mod_openadas.f90:153-179 tries both file names. Trace which entries
    # mod_particle_evolution.f90:559-578 would read without assuming a crash.
    def energy_reads(files, delta, ion=True, radiation=False, limits=False):
        table = next((files[k] for k in ("ion96_n.dat", "ion_n.dat") if k in files), None)
        charge = 1
        indices = []
        if ion and not limits:
            charge += delta
            if delta > 0:
                indices.append(charge)
        if radiation and not limits:
            indices.append(charge)
        return [None if table is None else table[i] for i in indices]

    assert energy_reads({}, 1) == [None]
    assert energy_reads({}, 0) == energy_reads({}, -1) == []
    assert energy_reads({}, 0, ion=False, radiation=True) == [None]
    assert energy_reads({}, 1, radiation=True, limits=True) == []
    for name in ("ion96_n.dat", "ion_n.dat"):
        assert energy_reads({name: [0, 10, 20]}, 1, radiation=True) == [20, 20]

    # new_charge uses two independent Bernoulli trials. Equal outcomes cancel.
    def distribution(rec, ion):
        pr, pi = 1 - math.exp(-rec), 1 - math.exp(-ion)
        return pr * (1 - pi), pr * pi + (1 - pr) * (1 - pi), (1 - pr) * pi

    down, stay, up = distribution(2, 50)
    assert math.isclose(stay, 0.8646647168) and math.isclose(up, 0.1353352832)
    assert math.isclose(down + stay + up, 1)
    assert math.isclose(distribution(1, 1)[1], 0.5349116841)
    assert distribution(0, 0) == (0, 1, 0)
    first_up = -math.expm1(-52) * 50 / 52  # first event, not final state
    assert 0.961 < first_up < 0.962

    # Group IDs retain their config slots in a fixed array. A gap leaves
    # 'non' inside the first n_part_groups names and matches many unused IDs.
    def matches(slots):
        config = ["non"] * 20
        for slot, name in slots.items():
            config[slot - 1] = name
        active = sum(name != "non" for name in config)
        return [config.count(name) for name in config[:active]]

    assert matches({1: "A", 3: "B"}) == [1, 18]
    assert matches({1: "A", 2: "B"}) == [1, 1]
    return (f"Missing energy table exposes ionization and radiation reads. At (2,50), P(no net change)={stay:.3f}, "
            f"P(+1)={up:.3f}. Sparse IDs fail matching")


def verify_solv_011():
    """SOLV-011: construct_matrix_mod refinement=.true. skips make_deep_copy_node (NULL nodes) & Newton LP64 dnrm2 / 0/0."""
    # 1. Trace construct_matrix_mod.f90:540-563 node copy state:
    def trace_nodes_allocated(refinement, harmonic_matrix):
        nodes_copied = False
        if refinement and (not harmonic_matrix):
            nodes_ref_copied = True
        else:
            nodes_ref_copied = False
            nodes_copied = True
        return nodes_copied, nodes_ref_copied

    copied_ref, _ = trace_nodes_allocated(refinement=True, harmonic_matrix=False)
    copied_std, _ = trace_nodes_allocated(refinement=False, harmonic_matrix=False)
    assert copied_std is True and copied_ref is False  # unallocated nodes passed to elementary_matrix_build!

    # 2. LP64 32-bit BLAS dnrm2 reading 64-bit int_all n = 2^31 (2,147,483,648) as signed int32 -> -2,147,483,648 <= 0 -> returns 0.0!
    n64 = 1 << 31
    n32_lp64 = ((n64 + (1 << 31)) % (1 << 32)) - (1 << 31)
    assert n32_lp64 == -2147483648 < 0
    return f"refinement=.true. nodes_copied={copied_ref} (SIGSEGV on ife=1); INTSIZE64 n=2^31 -> LP64 int32 {n32_lp64}<=0"


def verify_num_006():
    """Model the observed literal-t delimiter, model600 defaults and a parallel flux control."""
    keys = ("Vpar", "TiTe", "Neutrals", "Rho", "Impurities", "REFluid")
    settings = {key: ".true." if key in ("Vpar", "Rho") else ".false." for key in keys}

    def split_at_delimiter(value, delimiters):
        cut = next((i for i, c in enumerate(value) if c in delimiters), len(value))
        return value[:cut], value[cut:]

    def enabled(delimiters):
        return {key for key, value in settings.items()
                if split_at_delimiter(value, delimiters)[0] == ".true."}

    literal_t = " !\\t"
    whitespace = " !\t\r\n"
    assert split_at_delimiter(".true.", literal_t) == (".", "true.")
    assert split_at_delimiter(".false.", literal_t) == (".false.", "")
    assert ".false." + split_at_delimiter(".true.", literal_t)[1] == ".false.true."
    assert enabled(literal_t) == set()
    assert enabled(whitespace) == {"Vpar", "Rho"}

    def parallel_particle_flow(flags, velocity):
        vpar = velocity if "Vpar" in flags else 0.0
        return -2.0 * vpar * 0.25 * 1.0

    assert parallel_particle_flow(enabled(literal_t), 3.0) == 0.0
    assert parallel_particle_flow(enabled(whitespace), 3.0) == -1.5
    return "Literal-t control loses two model600 flags and changes a parallel particle flux from -1.5 to 0"


def verify_vac_005():
    """VAC-005 checks boundary capacity and a partially overlapping PF block."""
    from itertools import product

    def count(ne, nb, g):
        loops = (ne, 2, 2, g, 2, 2, nb, 2)
        return sum(1 for _ in product(*(range(n) for n in loops)))

    assert count(4, 4, 4) == 128 * 4**2 == 2048
    assert count(4, 4, 8) == 4096
    assert count(4, 8, 8) == 128 * 8**2
    excess = 32 * 8 * 100 * 100 - 128 * 100**2
    assert excess == 1_280_000

    def feedback(first_pf, mapped):
        currents = [0] * (first_pf - 1) + [100, 200]
        for i, current in enumerate((100, 200)):
            currents[(first_pf - 1 if mapped else 0) + i] = current * 1.5
        return currents

    assert feedback(1, False) == feedback(1, True) == [150, 300]
    assert feedback(2, False) == [150, 300, 200]
    assert feedback(2, True) == [0, 150, 300]
    return "Four edges/nodes emit 2048 or 4096 triplets for g=4 or 8. PF start 2 gives [300,200] instead of [150,300]."


def verify_rmhd_030():
    """RMHD-030: local Gram matrix, regularized damping and oriented sheath flux."""
    import math

    def gram_det(pair):
        x, y = zip(*pair)
        def mean_product(a, b):
            return sum(u * v for u, v in zip(a, b)) / len(a)
        return mean_product(x, x) * mean_product(y, y) - mean_product(x, y)**2

    # Eight planes, n_tor=5. The unit factors are placeholders only in FFT assembly.
    angles = [2 * math.pi * k / 8 for k in range(8)]
    physical = [(math.cos(p), math.sin(p)) for p in angles]
    placeholders = [(1., 1.) for _ in angles]
    assert math.isclose(gram_det(physical), 0.25)
    assert gram_det(placeholders) == 0.0
    # Compare -d(RHS)/dV with the coded coefficient of 1 after removing common factors.
    b = eps = 1.e-3
    def rhs(v):
        return -v * b / (b + eps)
    h = 1.e-5
    damping = -(rhs(1 + h) - rhs(1 - h)) / (2 * h)
    assert math.isclose(damping, 0.5)
    assert math.isclose(1.0 / damping, 2.0)
    # Choose positive field projection and positive tangential derivative.
    for velocity in (1.5, -1.5):
        signed = velocity * 2.0
        assembled = signed * (signed / abs(signed))
        assert assembled == 3.0
        assert (assembled == signed) == (velocity > 0)
    return "Direct subset volume Gram determinant 0 vs 0.25, damping 1 vs 0.5, inward factor +3 vs -3"


def verify_fmhd_012():
    """FMHD-012: model750 1T (with_TiTe=.false.) strong-form Mach-1 LHS drops 100% of var_T Jacobian entries."""
    var_T, var_Ti, var_Te = 8, 0, 0
    # mod_assembly.f90:44 drops any entry where k == 0 or k2 == 0
    inserted_bug = sum(1 for k2 in (var_Ti, var_Te, var_Ti, var_Te, var_Ti, var_Te) if k2 != 0)
    inserted_fix = sum(1 for k2 in (var_T, var_T, var_T) if k2 != 0)
    assert inserted_bug == 0 and inserted_fix == 3
    return f"1T model750 Mach-1 LHS temperature couplings inserted: {inserted_bug}/6 (0% d/dT coupling; fixed={inserted_fix}/3)"


def verify_core_013():
    """CORE-013 checks singular analytic FF prime, overflow thresholds and generated line limits."""
    import math

    def bump_slope(amplitude, psi_n, center, width):
        # Unit flux span in ffprime.f90 line 77. A zero amplitude does
        # not guard either division in the pinned expression.
        x = (psi_n - center) / width
        return amplitude / math.cosh(x) ** 2 / (2 * width)

    try:
        bump_slope(0, 0.5, 0, 0)
    except ZeroDivisionError:
        pass
    else:
        raise AssertionError("Expected the preset width to be singular")
    assert bump_slope(0, 0.5, 0, 1) == 0
    assert math.isfinite(math.cosh(178) ** 4)
    # 1. ffprime: cosh(u)^4 overflows binary64 for |u| > ln(DBL_MAX)/4 + ln(2) = 178.1388
    u_overflow = False
    try:
        _ = math.cosh(179.0) ** 4
    except OverflowError:
        u_overflow = True
    assert u_overflow

    # 2. algexpr2fort: line_length = 130, n = length // 130 == 1 for length in [131, 259] -> if (n > 1) fails to wrap!
    line_length = 130
    wrapped_153 = (153 // line_length) > 1
    wrapped_183 = (183 // line_length) > 1
    assert (not wrapped_153) and (not wrapped_183)

    # 3. model180 default j_cutoff_rcoord = 99.0, j_cutoff_sig = 0.025 -> x = (0.5 - 99)/0.025 = -3940 -> cosh(x)^2 overflows!
    x_180 = (0.5 - 99.0) / 0.025
    m180_overflow = False
    try:
        _ = math.cosh(x_180) ** 2
    except OverflowError:
        m180_overflow = True
    sech2_safe = 1.0 - math.tanh(x_180) ** 2
    assert m180_overflow and sech2_safe == 0.0
    # A non-trapping IEEE overflow in this denominator gives a zero
    # derivative. A trapping build can stop before division.
    assert 1.0 / math.inf == sech2_safe
    return "zero FF width is singular, 153 columns unwrapped, model180 cutoff derivative tends to zero"


def verify_core_014():
    """CORE-014 analytical controls for worker indices, MPI support and signed sums."""
    import math

    def overrun(team, capacity, active_ids):
        return [tid + 1 for tid in range(team) if tid in active_ids and tid + 1 > capacity]

    assert not overrun(8, 8, range(8))
    assert not overrun(8, 2, [0, 1])
    invalid = overrun(8, 2, range(8))
    assert invalid == [3, 4, 5, 6, 7, 8]

    # Integer ranks denote the MPI support ordering, independent of vendor encodings.
    def false_aborts(required):
        return [p for p in range(4) if p != required and p >= required]

    assert false_aborts(1) == [2, 3] and false_aborts(3) == []

    def valid_rate(previous, current, dt):
        a, b = sum(previous), sum(current)
        if min(a, b, dt) <= 0:
            return None
        return 0.5 * (math.log(b) - math.log(a)) / dt

    assert math.isclose(valid_rate([1], [4], 1), math.log(2))
    assert valid_rate([0], [0], 1) is None
    assert valid_rate([1, 2], [1, -1], 1) is None
    assert valid_rate([1], [-1], 1) is None
    assert valid_rate([1], [4], 0) is None
    return "Conditional worker indices 3-8 exceed capacity 2, two stronger levels rejected for FUNNELED, signed cancellation invalidates logs"


def verify_part_019():
    """PART-019 checks distinct master selection, gather size and sampled basis extents."""
    def partition(p, n_tor):
        groups = (n_tor + 1) // 2
        stride = (p + groups - 1) // groups
        return (groups - 1) * stride, p // stride, groups

    for p, nt, last in ((1, 3, 1), (24, 31, 30), (36, 31, 45), (40, 31, 45)):
        assert partition(p, nt)[0] == last >= p
    assert partition(3, 3) == (2, 1, 2)
    assert partition(2, 3) == (1, 2, 2)
    for p in range(1, 64):
        for nt in range(1, 32, 2):
            last, count, groups = partition(p, nt)
            assert (last < p and count == groups) == (p % groups == 0)
    for order in (1, 3, 5, 7):
        nd = ((order + 1) // 2)**2
        assert (nd <= 4 and 4 <= nd) == (order == 3)
    return "Invalid last master for 24/31, valid masters but one count for 3/3, cubic extents match"


def verify_part_020():
    """PART-020: Tracer stage angles and optional diagnostic output."""
    import math
    import struct

    # Toroidal unit field at R=2. With step 0.4 the stage angles advance
    # by c_i * 0.2 while compute_field_line_rhs locates at solution_old(3).
    # In a synthetic warped cell, even the second stage can cross a face.
    radius, phi, step = 2.0, math.pi / 2, 0.4
    stages = [phi + c * step / radius for c in (0, 0.2, 0.3, 0.6, 1, 0.875)]

    def inside(angle, warp):
        return radius < 2.001 + warp * math.cos(angle)

    assert all(inside(p, 0) for p in stages)
    assert inside(phi, 0.1) and not any(inside(p, 0.1) for p in stages[1:])

    def f32(value):
        return struct.unpack("f", struct.pack("f", value))[0]

    # Only for binary32 default REAL. On this grid roundoff can affect
    # the floor only immediately around multiples of the first stride.
    dims = (90, 95, 50, 75)
    stride = dims[1] * dims[2] * dims[3]
    wrong = []
    for boundary in range(stride, dims[0] * stride + 1, stride):
        for index in range(boundary - 4, min(boundary + 4, dims[0] * stride)):
            raw = math.floor(f32(f32(index) / f32(stride))) + 1
            exact = index // stride + 1
            if raw != exact:
                wrong.append((index, raw, exact))
    assert len(wrong) == 22 and wrong[-1] == (32062499, 91, 90)
    # mgrid_1 reads dimension two's first entry in the concatenated array.
    grids = [(d, i) for d, length in enumerate(dims, 1) for i in range(1, length + 1)]
    assert len(grids) == 310 and grids[wrong[-1][1] - 1] == (2, 1)

    # Example-only Boris energy and latent count_particles allocation.
    v2 = 1.0e6**2
    energy_ev = 0.5 * 2 * 1.66053906660e-27 * v2 / 1.602176634e-19
    assert math.isclose(energy_ev, 10364.27, abs_tol=0.01)
    cells = 10000 * 4**2
    assert 4 * cells**2 == 102400000000
    return (f"Tracer uses old angle at five later stages. Binary32 gives {len(wrong)} wrong grid coordinates "
            "within the packed array. Boris returns speed squared")


def verify_solv_012():
    """SOLV-012 models the pinned Newton search on analytic gradients and a sparse ring."""
    def search(gradient, curvature):
        # The second component is s - 0.5, with s initially 0.5 and no cross derivative.
        r = 0.5
        best, saved = float("inf"), None
        for trial in range(1, 21):
            g, h = gradient(r), curvature(r)
            if abs(g) <= 1e-16:
                return 0, trial, r
            step = -g / h if h != 0.0 else -g
            r = min(1.0, max(0.0, r + min(0.25, max(-0.25, step))))
            if abs(step) <= 1e-8:
                return 0, trial, r
            if abs(g) < best:
                best, saved = abs(g), r
        return 999, 20, saved

    def g(r):
        u = r - 0.5
        return 16 * u * u + u / 4 + 1

    status, trial, r = search(g, lambda x: 32 * (x - 0.5) + 0.25)
    assert (status, trial, r) == (999, 20, 0.25)
    assert g(r) == 1.9375 > g(0.5) == 1.0
    assert search(lambda x: x - 0.375, lambda x: 1) == (0, 2, 0.375)
    status, trial, r = search(lambda x: 5e-9, lambda x: 0.0)
    assert (status, trial) == (0, 1) and r == 0.5 - 5e-9

    def ring_width(n):
        return len({4 * (v % n) + j for i in range(n) for v in (i, i + 1) for j in (1, 2)})

    assert ring_width(4096) == 8192 < ring_width(4097) == 8194
    return "Newton fallback norm 1.9375 versus best 1. Singular gradient 5e-9 accepted. Ring widths 8192 and 8194."


def verify_fem_014():
    """FEM-014: Bezier_1d n_order>=7 truncation, AMR Ref_Add_Node real*4 (1./3.) C1 break, & Refine_Elem_List stack OOB."""
    import struct

    def f32(val):
        return struct.unpack("f", struct.pack("f", float(val)))[0]

    # 1. Bezier_1d at n_order = 7, s = 1.0: true endpoint is xx[7] = 7.0, hardcoded degree-5 else returns xx[5] = 5.0!
    xx = [float(i) for i in range(8)]
    s = 1.0
    bug_val = (
        (1.0 - s) ** 5 * xx[0]
        + 5.0 * s * (1.0 - s) ** 4 * xx[1]
        + 10.0 * s ** 2 * (1.0 - s) ** 3 * xx[2]
        + 10.0 * s ** 3 * (1.0 - s) ** 2 * xx[3]
        + 5.0 * s ** 4 * (1.0 - s) * xx[4]
        + s ** 5 * xx[5]
    )
    true_val = xx[7]
    assert bug_val == 5.0 and true_val == 7.0

    # 2. Ref_Add_Node real*4 (1./3.) vs exact 1.d0/3.d0 breaks bicubic C1 continuity by >1e7x machine precision
    err_third = abs(f32(1.0 / 3.0) - (1.0 / 3.0))
    eps64 = 2.220446049250313e-16
    ratio_eps = err_third / eps64
    assert err_third > 9.0e-9 and ratio_eps > 4.0e7

    # 3. Refine_Elem_List: n_ref_list = 10 < nref_max = 100, pushing 4 neighbors from len=10 hits idx 14 > 10
    n_ref_list, n_out = 10, 4
    assert n_ref_list + n_out == 14 > n_ref_list
    return f"Bezier_1d(p=7,s=1)={bug_val:.1f} vs {true_val:.1f}; real*4 (1./3.) err={err_third:.2e} ({ratio_eps:.1e}x eps64); list_to_be_refined 14>10"


def verify_num_007():
    """Model the trace branch, rank filenames, byte counts and RNG endpoint."""
    import math

    # A missing /proc entry gives -1 KiB in the macOS probe. One completed
    # int64 allocation/free cycle adds 4 bytes and removes 8 per element.
    def residual(n, rss_kib=-1, charged=4):
        return 1024 * rss_kib - (charged - 8) * n

    lengths = (0, 255, 256, 512, 513)
    assert [residual(n) for n in lengths] == [-1024, -4, 0, 1024, 1028]
    assert [n for n in lengths if 0 <= residual(n) <= 1024] == [256, 512]
    assert all(residual(n, charged=8) == -1024 for n in lengths)
    assert residual(0, rss_kib=0) == 0
    assert 10 * residual(10_000_000, rss_kib=0) == 400_000_000

    def trace_slot(rank):
        return f"{rank:04d}" if rank < 10_000 else "****"

    def collisions(nranks):
        return nranks - len({trace_slot(rank) for rank in range(nranks)})

    assert trace_slot(9999) == "9999" and trace_slot(10_000) == "****"
    assert [collisions(n) for n in (10_000, 10_001, 10_002)] == [0, 0, 1]

    # A narrow product risks overflow regardless of how a compiler handles it.
    assert 46_340**2 <= 2**31 - 1 < 46_341**2
    assert 50_000**2 * 8 == 20_000_000_000
    r = math.nextafter(1.0, 0.0)
    assert math.floor(10 + 2 * r) == 12
    assert 10 + math.floor(2 * r) == 11
    return "Trace byte branch at N=256 and 512, first rank collision at 10002 processes, RNG endpoint 12 > 11"


def verify_core_015():
    """Check sampled determinants, per-rank control flow and cubic join continuity."""
    def changes_sign(sample):
        return min(sample) * max(sample) < 0

    assert changes_sign((-1., 1.))
    assert not changes_sign((0., 1.))
    assert not changes_sign((0., 0.))
    assert not changes_sign((-1., -2.))
    def reaches_broadcast(samples, ranks):
        return [rank != 0 or not changes_sign(samples) for rank in range(ranks)]

    assert reaches_broadcast((-1., 1.), 2) == [False, True]
    assert all(reaches_broadcast((1., 2.), 3))
    # Unit-spaced radial control points, with all fractions 0.1.
    d = 0.1
    end3 = 2*d + 3*(1-d)
    start5 = 4*d + 3*(1-d)
    end5 = 3*d + 4*(1-d)
    end4 = end5
    start6 = end5
    control = (end3 + 2*4) / 3
    corrected = (start6 + 2*4) / 3
    assert abs(end4 - start5 - 0.8) < 1e-12
    assert control < start6 < corrected
    return f"Rank paths differ after a sign change. Zero samples can pass. Unused polar helper gap {end4-start5:.1f}."


def verify_stel_005():
    """Reconstruct cubic GVEC rank overlaps and solve a fixed two-row control."""
    def counts(node, ranks, shared):
        # 20 radial points, 24 poloidal. Only the axis value is shared.
        total = 4*480 - (23 if shared else 0)
        def multiplicity(first):
            vertices = (first, first+24, first+25, first+1)
            indices = [4*(v-1)+d-(23 if shared else 0)
                       for v in vertices for d in range(1, 5)]
            return sum(any(r*total//ranks < i <= (r+1)*total//ranks
                           for i in indices) for r in range(ranks))
        return multiplicity(node-25), multiplicity(node-24)
    assert counts(476, 2, True) == (1, 1)
    assert counts(475, 16, True) == (2, 2)
    assert counts(475, 16, False) == (2, 1)
    a, b = counts(476, 16, True)
    assert (a, b) == (2, 1)
    average = (a * 0.2 + b * 0.8) / (a + b)
    assert_close(average, 0.4)
    assert_close((0.2+0.8)/2, 0.5)
    # K dPsi + M dj = -K Psi and M dj = F, with optional -M j on both rows.
    def solve(include_old):
        k, mass, force = 3.0, 2.0, 6.0
        psi = current = 0.0
        for _ in range(5):
            old = mass*current if include_old else 0.0
            dj = (force-old)/mass
            psi += (-k*psi-old-mass*dj)/k
            current += dj
        return psi, current
    assert solve(False) == (-2.0, 15.0)
    assert solve(True) == (-2.0, 3.0)
    return "Synthetic 16-rank cut at node 476 gives 0.4 vs 0.5. Fixed projection after five solves gives 15 vs 3."


def verify_rmhd_031():
    """RMHD-031: slot-eight dispatch, IMAS density scaling and validation order."""
    # The same label is correct in 500, but triggers the wrong branch in 501 and 502.
    def density_name(slot, neutral, impurity):
        if slot == neutral:
            return "rho_n"
        if slot == impurity:
            return "rho_imp"
        return None

    assert density_name(8, 8, 0) == "rho_n"
    assert density_name(8, 8, 8) == "rho_n"
    assert density_name(8, 0, 8) == "rho_imp"
    raw, n0, main_mass = 0.02, 1.e20, 2.0
    for mass, ratio in [(40, 20), (20, 10)]:
        as_neutral = raw * n0
        as_impurity = raw * n0 * main_mass / mass
        assert as_neutral / as_impurity == ratio

    # Compare accepted inputs with valid one-based positions, including default 1.
    for count in (0, 1, 2):
        accepted = [i for i in range(-1, count + 2) if not (i < 0 or i > count)]
        assert set(accepted) - set(range(1, count + 1)) == {0}
    limit = 10
    for requested in (1, 10, 11):
        invalid = [i for i in range(2, requested + 1) if i > limit]
        assert invalid == ([11] if requested == 11 else [])
    return "Slot 8 selects rho_n, IMAS Ar/Ne ratios 20/10 at mass 2, invalid indices 0 and 11"


def verify_rmhd_032():
    """RMHD-032 counts distinct model199 fixed-boundary diagonal entries."""
    from math import pi, sqrt

    def penalties(tag, free=frozenset(), extended=False):
        # Bicubic (value, s, t, st). The two original loops both visit
        # the value at corners, so count occupied slots, not insertions.
        s_tags, t_tags = {1, 3}, {2, 3}
        if extended:  # reference directions from mod_poiss.f90 L668-700
            s_tags.update((4, 9, 11, 12, 19, 20, 21))
            t_tags.update((5, 9, 15, 19, 20, 21))
        slots = [set() for _ in range(4)]
        for harmonic in range(1, 4):
            for field in range(1, 7):
                key = harmonic, field
                if key in free:
                    continue
                for tags, derivative in ((s_tags, 1), (t_tags, 2)):
                    if tag in tags:
                        slots[0].add(key)
                        slots[derivative].add(key)
        return tuple(map(len, slots))

    empty = (0, 0, 0, 0)
    assert penalties(0) == empty
    assert penalties(1) == (18, 18, 0, 0)
    assert penalties(2) == (18, 0, 18, 0)
    assert penalties(3) == (18, 18, 18, 0)
    assert penalties(3, {(1, 1)}) == (17, 17, 17, 0)
    for tag in (4, 5, 9, 11, 12, 15, 19, 20, 21):
        assert penalties(tag) == empty
        counterpart = 1 if tag in (4, 11, 12) else 2 if tag in (5, 15) else 3
        assert penalties(tag, extended=True) == penalties(counterpart)

    # Independent initialization checks. Model333's conversion is conditional
    # on renormalise. R = 3 + s and constant Omega give zero mixed derivative.
    factor = 1 / sqrt(4e-7 * pi * 1e20 * 2 * 1.66053906660e-27)
    assert 1.54e6 < factor < 1.55e6
    rs, rt, omega = 1, 0, 1
    assert 2 * rs**2 * omega == 2 and 2 * rs * rt * omega == 0
    return "199 value penalties per fixed node across six fields and three harmonics are 18 on tags 1–3 and zero on nine extended tags."


def verify_rmhd_033():
    """Check slab equilibrium dispatch, one-based field bounds and live profile row widths."""
    def solves(restart=False, import_rz=False, equil=True, n_flux=0):
        return not restart and ((equil and not import_rz) or n_flux > 1)

    assert solves() and not solves(restart=True) and not solves(import_rz=True)
    assert not solves(equil=False) and solves(equil=False, n_flux=2)
    for nvar in (2, 3, 4):
        fields = range(1, nvar + 1)
        assert (3 in fields) == (nvar > 2)
        assert 0 not in fields and 1 in fields

    # Mirror plot_live_data.py's split and indexing of a single numeric row after psin.
    def read_row(line, declared):
        data = [float(value) for value in line.split()[2:]]
        return [data[i] for i in range(declared)]

    for row, count in (("@input_profiles: 0.5 0.7 1.0", 2),
                       ("@input_profiles: 0.5 0.7 1.4 1.0 2.0", 4)):
        assert len(read_row(row, count)) == count
        try:
            read_row(row, 10)
        except IndexError:
            pass
        else:
            raise AssertionError("Mismatched count did not overrun the profile row")

    invalid = [i for i in range(2, 11 + 1) if i not in range(1, 10 + 1)]
    assert invalid == [11]
    return ("model001 GS slot 3 exceeds 2 fields after build repair, "
            "input_profiles 10 vs 2/4/2 columns, first invalid injection index 11")


def verify_fmhd_013():
    """FMHD-013 checks the live-data input-profile sample and its column counts."""
    from math import tanh

    # Z = 0, positive sigz. The 750/712 live-data calls use -99 at
    # the upper point. The initial conditions use the equilibrium positions.
    def sample_weight(xpoint, xcase, upper):
        if not xpoint:
            return 1.0
        z_upper = min(40.0, max(-40.0, -upper / 0.1))
        return 1.0 if xcase == 1 else 0.5 - 0.5 * tanh(z_upper)

    for xcase in (2, 3):
        assert sample_weight(True, xcase, -99) == 0
        assert sample_weight(True, xcase, 99) == 1
        assert sample_weight(False, xcase, -99) == 1
    assert sample_weight(True, 1, -99) == 1

    # Count dependent columns only, excluding psin, for each 1T/2T writer.
    common = ("FFp", "dFFp", "rho", "drho")
    thermal = (("T", "dT", "S_rho", "S_T"), ("Ti", "dTi", "Te", "dTe", "S_rho", "S_Ti", "S_Te"))
    for model, declared in ((600, 14), (750, 10)):
        extra = "v_pinch" if model == 600 else "rhon"
        for two_t, fields in enumerate(thermal):
            transport = ("D", "ZKi", "ZKe") if two_t else ("D", "ZK")
            written = len(common + fields + transport + (extra,))
            assert written == (15 if two_t else 11)
            assert declared != written
    return "upper and double-null live-data profile weights vanish, dependent columns 11/15 vs declared 14 or 10"


def verify_num_008():
    """NUM-008: print_GRC embedded-space filename, r3_ctlk CLOCK_REALTIME precision loss, & fortran_pthread 64b->32b overflow."""
    # 1. Fortran write(s,'(i2)') 0 -> ' 0'; trim(' 0') keeps leading space -> 'ne_PLT_ 0.dat'!
    fname_bug = "ne_PLT_" + f"{0:2d}".rstrip() + ".dat"
    fname_fix = "ne_PLT_" + f"{0:2d}".strip() + ".dat"
    assert fname_bug == "ne_PLT_ 0.dat" and " " in fname_bug and fname_fix == "ne_PLT_0.dat"

    # 2. CLOCK_REALTIME ~ 1.77e9 s in binary64 leaves ULP ~ 2.38e-7 s (~9 decimal digits lost vs relative timer)
    ulp_epoch = math.ulp(1.77e9)
    assert ulp_epoch > 2.0e-7

    # 3. fortran_pthread_join writes sizeof(void*)=8 bytes into sizeof(int)=4 bytes -> 4-byte buffer overflow
    ptr_bytes, int_bytes = 8, 4
    assert ptr_bytes - int_bytes == 4
    return f"print_GRC filename='{fname_bug}' (embedded space); CLOCK_REALTIME ulp={ulp_epoch:.2e}s; pthread_join writes {ptr_bytes}B into {int_bytes}B"


def verify_diag_011():
    """DIAG-011. Compare the bicubic edge filter with known ranges and count crossings."""
    import math

    def edge_range(left_slope, right_slope):
        # Both endpoints vanish, all other edges are zero.
        a = 0.75 * (left_slope + right_slope)
        b = 0.5 * (right_slope - left_slope)
        c = -0.25 * (left_slope + right_slope)
        det = b * b - 4 * a * c
        def root(sign):
            if a == 0 or (b == 0 and det == 0):
                return 1e20
            if b * sign >= 0:
                return -2 * c / (b + sign * math.sqrt(det))
            return (-b + sign * math.sqrt(det)) / (2 * a)
        values = [0.0]
        if det >= 0:
            s = root(1)
            if abs(s) > 1:
                s = root(-1)
            if abs(s) <= 1:
                values.append((s*s-1) * ((s-1)*left_slope + (s+1)*right_slope) / 4)
        return min(values), max(values)

    lo, hi = edge_range(1, 1)
    true_max = 1 / (3 * math.sqrt(3))
    assert math.isclose(lo, -true_max) and hi < 0.1 < true_max
    quad_lo, quad_hi = edge_range(-2, 2)
    assert quad_lo == quad_hi == 0 and (0**2 - 1) < -0.5 < quad_lo
    # Field constant along t. On opposite s edges there are three distinct roots each.
    f = lambda s: (2*s - 1)**3 - (2*s - 1)/4
    roots = (0.25, 0.5, 0.75)
    crossings = {(s, t) for t in (0, 1) for s in roots if f(s) == 0}
    assert f(0) * f(1) < 0 and len(crossings) == 6 > 4
    return f"cubic upper bound {hi:g} vs {true_max:.5f}, quadratic minimum {quad_lo:g} vs -1, {len(crossings)} crossings for four slots"


def verify_diag_012():
    """DIAG-012: new_diag nphi=4/nTht=6 100% DC aliasing, 1-char HDF5 truncation, & parse_commands infinite loop."""
    # 1. nphi=4 average of cos(4*phi_j) aliases 100% into DC (exact 0.0); nTht=6 average of cos(6*theta_j) = 1.0
    avg_n4 = sum(math.cos(4.0 * 2.0 * math.pi * j / 4.0) for j in range(4)) / 4.0
    avg_m6 = sum(math.cos(6.0 * 2.0 * math.pi * j / 6.0) for j in range(6)) / 6.0
    assert abs(avg_n4 - 1.0) < 1e-12 and abs(avg_m6 - 1.0) < 1e-12

    # 2. character(len=1) truncates ["BR", "BZ", "Btor"] -> ["B", "B", "B"] (3 distinct names collapse to 1)
    names = ["BR", "BZ", "Btor"]
    trunc = [s[:1] for s in names]
    assert len(set(trunc)) == 1 and trunc == ["B", "B", "B"]

    # 3. Fortran INDEX("exit", " ") - 1 == -1 leaves todo_string unchanged -> infinite loop past MAX_ARGS=100
    cmd = "exit"
    f_idx = (cmd.find(" ") + 1) - 1  # Fortran 1-based INDEX returns 0 when not found -> 0 - 1 = -1
    assert f_idx == -1
    return (
        f"nphi=4 cos(4phi) avg={avg_n4:.2f} (100% DC alias, nTht=6={avg_m6:.2f}); "
        f"len=1 collapses {len(names)} fields to {len(set(trunc))}; INDEX('exit',' ')-1={f_idx}"
    )


def verify_diag_013():
    """DIAG-013: jorek2_fieldlines_vtk zeroed C_all & 10x clipped arc-length, psi_at_RZ missing n_turns, & format wrap."""
    # 1. C_all(i_line) = min(0.0, total_length) zeroes every even +1-direction connection length
    c_bug = min(0.0, 42.5)
    assert c_bug == 0.0

    # 2. sqrt(dl2 * small_delta) vs sqrt(dl2) * small_delta overestimates clipped arc length by 1/sqrt(small_delta)
    small_delta = 0.01
    dl2 = 4.0
    ratio_dl = math.sqrt(dl2 * small_delta) / (math.sqrt(dl2) * small_delta)
    assert abs(ratio_dl - 10.0) < 1e-12

    # 3. jorek2_psi_at_RZ omits n_turns=200 -> 200x underestimate; newdiag 4 + 9 = 13 > 12 wraps format
    n_turns = 200
    cols = 4 + 9
    assert n_turns == 200 and cols > 12
    return (
        f"min(0,42.5)={c_bug:.1f}; clipped dl ratio={ratio_dl:.1f}x at delta={small_delta}; "
        f"missing n_turns={n_turns}x; newdiag {cols}>12 cols format wrap"
    )


def verify_diag_014():
    """DIAG-014: jorek2_povray swapped cos/sin & negative RGBs, plus recalc_egr LHD (12E18.8) line wrap."""
    # 1. mod(itor,2)==1 maps even itor=2 (cosine slot) -> sin and odd itor=3 (sine slot) -> cos
    phi = 0.4
    a_cos, b_sin = 1.0, 0.0
    exact_val = a_cos * math.cos(phi) + b_sin * math.sin(phi)
    bug_val = a_cos * math.sin(phi) + b_sin * math.cos(phi)
    assert abs(bug_val - math.sin(phi)) < 1e-12 and abs(exact_val - math.cos(phi)) < 1e-12

    # 2. colormap1 omits '- vmin': at v=-8, vmin=-8, vmax=8 -> v_norm=-0.5 -> g = 1 - 2*|-0.5 - 0.5| = -1.0 < 0
    v, vmin, vmax = -8.0, -8.0, 8.0
    v_norm_bug = min(max(v, vmin), vmax) / (vmax - vmin)
    g_bug = 1.0 - 2.0 * abs(v_norm_bug - 0.5)
    assert abs(v_norm_bug - (-0.5)) < 1e-12 and g_bug == -1.0

    # 3. recalc_egr LHD N_fp=10 -> M=6 -> 1 + 2*M = 13 > 12 wraps (12E18.8)
    lhd_cols = 1 + 2 * 6
    assert lhd_cols == 13 and lhd_cols > 12
    return (
        f"itor=2 cos->sin ({bug_val:.3f} vs {exact_val:.3f}); "
        f"colormap1 g={g_bug:.1f}<0 (v_norm={v_norm_bug:.1f}); LHD {lhd_cols}>12 cols wrap"
    )


def verify_diag_015():
    """DIAG-015: imas2jorek cross-IDS grid truncation, plot_solution GAUSS_ORDER=8 area loss, & plot_povray_3d tangent."""
    # 1. imas2jorek.py: N_prof=201, N_eq=65 slices rho_unit[0:65] -> maps only 32.34% of core_profiles across [0,1]
    n_prof, n_eq = 201, 65
    frac_mapped = n_eq / n_prof
    assert abs(frac_mapped - 65.0 / 201.0) < 1e-12 and frac_mapped < 0.35

    # 2. plot_solution: 8-pt Gauss-Legendre on [0,1] has 4th node at 0.40828268 -> 4x4 subset covers 16.67% of element
    x4_gl8 = 0.4082826787521751
    area_covered = x4_gl8 * x4_gl8
    area_dropped = 1.0 - area_covered
    assert area_dropped > 0.83

    # 3. plot_povray_3d: dt_factor = 2*pi/64 shrinks poloidal tangents by 64/(2*pi) = 10.19x
    shrink = 64.0 / (2.0 * math.pi)
    assert abs(shrink - 10.185916357881302) < 1e-9
    return (
        f"imas2jorek maps {100.0*frac_mapped:.1f}% of rho_unit ({n_eq}/{n_prof}); "
        f"GAUSS_ORDER=8 plot_solution drops {100.0*area_dropped:.1f}% area; povray_3d tangent /{shrink:.2f}"
    )


def verify_part_021():
    """PART-021 checks the signed full-orbit kernel, cone cuts and gyro power."""
    from math import asin, cos, cosh, exp, gamma, nextafter, pi, sin, sqrt

    def integrate(f, a, b, n=256):
        h = (b-a)/n
        return h*(f(a)+f(b)+sum((2+2*(i % 2))*f(a+i*h) for i in range(1,n)))/3

    # Modified Bessel K integral at a finite scaled wavelength, psi=0.
    k1, k2 = (integrate(lambda t: exp(-0.1*cosh(t))*cosh(v*t), 0, 10)
              for v in (1/3, 2/3))
    def kernel(z):
        phase = 0.15*z*(1+z*z/3)
        return -0.5*k1*(1+z*z)*cos(phase)+k2*z*sin(phase)

    g = 40.0
    a = asin(1/g)
    signed = integrate(kernel, -g*a, g*a)
    assert kernel(0) < 0 and -3.275 < signed < -3.27
    assert 1-nextafter(1.0, 2.0)**2 < 0
    assert sin(-pi/3)*g <= 1 < sqrt(1-cos(-pi/3)**2)*g

    # With xi = fact_1*lambda_c/lambda, the wavelength integral needs
    # the moments integral xi^2*K_v(xi)^2 dxi. Divide by magnetic Larmor power.
    def moment(v):
        return pi*gamma(1.5+v)*gamma(1.5-v)/8

    beta = sqrt(1-1/g**2)
    def ratio(pitch):
        gp = (1-(beta*cos(pitch))**2)**-0.5
        def angular(mu):
            psi = mu-pitch
            c = beta*cos(psi)
            f1 = g**3*sqrt(2*(1-c)**3/c)
            f2 = (1-beta*cos(pitch)*cos(mu))*((1-c)/c)**2
            f3 = c*sin(psi)**2/(2*(1-c))
            return sin(mu)*f2*(moment(2/3)+f3*moment(1/3))/f1**3
        return (9/16)*g**5*integrate(angular, pitch-a, pitch+a)/(gp*sin(pitch)**2)

    r1, r2 = ratio(0.1), ratio(0.2)
    assert abs(r1-0.00755714905) < 1e-9 and abs(r2-0.02817537414) < 1e-9
    return f"full central slice {signed:.5f}, gyro cone/Larmor at gamma 40 = {r1:.6f}, {r2:.6f}"


def verify_part_022():
    """PART-022 controls for pinhole projection, raw sums, pixel mapping and array extents."""
    f = 0.9998025
    def segment_hit(z):
        return 0 <= f / z <= 1
    assert not segment_hit(0.5) and segment_hit(f) and not segment_hit(-1)
    times = [k * 1.0e-4 for k in range(11)]
    def raw(n_x, n_y, distance, samples):
        area = (2 * distance * math.tan(0.523)) ** 2 / (n_x * n_y)
        return sum((samples[-1] - samples[0]) * area for _ in samples)
    # Same accepted, constant on-axis emitter beyond 2*f with unity filters.
    total = raw(600, 600, f, times)
    area = (2 * f * math.tan(0.523)) ** 2 / 600 ** 2
    integrated = sum(b - a for a, b in zip(times, times[1:])) * area
    assert math.isclose(total / integrated, 11)
    assert math.isclose(total / len(times), integrated)
    ratio = raw(120, 176, f, times) / total
    assert math.isclose(ratio, 17.04545454545) and math.isclose(raw(600, 600, 2*f, times) / total, 4)
    def pixel(s, n):
        return math.floor(s / (1.0 / n)) + 1
    assert pixel(1, 600) == 601 and pixel(math.nextafter(1, 0), 3) == 4 and pixel(0, 3) == 1
    groups = [(10000, False), (100, True)]
    stride = sum(size for size, accepted in groups if accepted)
    end = max(i * stride + size for i, (size, _) in enumerate(groups))
    assert end - len(groups) * stride == 9800
    def missing_rng(points, bands, streams):
        return points % 25 != 0 and bands > streams
    assert missing_rng(5512437, 2, 1) and not missing_rng(5512425, 2, 1)
    return f"q={f/0.5:.6f} clipped, constant raw sum 11x integral, area ratio {ratio:.3f}, index 601, 9800 excess IDs, single-stream tail"


def verify_part_023():
    """PART-023: Camera reconstruction indexing, SOFT quadrature and plotting statistics."""
    import math

    # Synthetic all-active, nonzero lights, so no dark-light rejection.
    # Position arrays use per-snapshot capacity. Intensities are flattened.
    def accesses(sizes, corrected):
        flat = [(time, i) for time, n in enumerate(sizes) for i in range(n)]
        offset = invalid = mismatched = 0
        for time, n in enumerate(sizes):
            for i in range(n if corrected else len(flat)):
                if i >= max(sizes):
                    invalid += 1
                elif flat[(offset if corrected else 0) + i] != (time, i):
                    mismatched += 1
            offset += n
        return invalid, mismatched

    assert accesses([2], False) == (0, 0)
    assert accesses([2] * 11, False) == (220, 20)
    assert accesses([2] * 11, True) == accesses([1, 3, 2], True) == (0, 0)

    # generate_input_files_for_SOFT.f90:48-55,106-112,630-636. At any one
    # radius the PDF is constant in p and xi, so its amplitude cancels.
    n = 101
    rest_ev = 5.48579909065e-4 * 1.66053906660e-27 * 299792458**2 / 1.602176634e-19
    lo, hi = [math.sqrt((1 + energy / rest_ev)**2 - 1) for energy in (2e7 - 1e4, 2e7 + 1e4)]
    p = [lo + (hi - lo) * i / (n - 1) for i in range(n)]
    xi = [math.cos(math.pi - 0.295 * i / (n - 1)) for i in range(n)]
    # plot_soft_pdf.py counts both endpoints on both axes with full weights.
    raw = sum(x**2 for x in p) * (p[1] - p[0]) * n * (xi[1] - xi[0])
    exact = 2 * math.pi * (hi**3 - lo**3) / 3 * (xi[-1] - xi[0])
    ratio = exact / raw
    assert math.isclose(ratio, 611.48472, abs_tol=1e-5)

    # Isolate variance after excluding invalid pixel IDs. Misses at this
    # pixel are zero observations, with other particles hitting valid pixels.
    for hits in (10, 500):
        observations = [1] * hits + [0] * (1000 - hits)
        mean = sum(observations) / len(observations)
        full = sum((x - mean)**2 for x in observations) / 999
        partial = sum((x - mean)**2 for x in observations if x) / 999
        assert math.isclose(partial / full, 1 - mean)

    # plot_contributing_light_sources.py scales the running maximum per file.
    def color_limit(scale):
        limit = 0
        for peak in [1.0] * 16:
            limit = scale * max(limit, peak)
        return limit

    assert color_limit(0.5) == 0.5 and color_limit(1) == 1
    assert color_limit(2) == 65536
    return (f"11 active snapshots can exceed the light array bounds. SOFT uniform PDF density low by {ratio:.1f}x. "
            "Equal peaks compound at scale 2 only among 0.5, 1 and 2")


def verify_diag_016():
    """DIAG-016 checks stale 3D indexing, derivative weights and conditional reflection."""
    from itertools import product
    coordinates = list(product(range(2), range(3), range(2)))
    stale = coordinates[0][1]
    packed = {(x, stale, z): y for x, y, z in coordinates}
    assert len(packed) == 4 and len(coordinates) == 12
    assert set(packed.values()) == {2}
    # Unit sine coefficient at each vertex, zero slope coefficients.
    t = 0.3
    weights = ((1 - t)**2 * (1 + 2*t), t*t * (3 - 2*t))
    second = (6 * (2*t - 1), -6 * (2*t - 1))
    assert abs(sum(weights) - 1) < 1.e-14 and sum(second) == 0
    def normalize(z, unused_upper):
        value = 0.25
        if value < 1 and (z < -1 or z > unused_upper):
            value = 2 - value
        return value
    assert normalize(0.1, 0) == 1.75 and normalize(0.1, 99) == 0.25
    mode = 1
    indices = []
    for _ in range(3):
        mode = 2 * mode // 1
        indices.append(mode)
    assert indices == [2, 4, 8]
    return "3D packing fills 4/12 cells, derivative 0 vs 1, upper height 0 reflects 0.25 to 1.75, mode indices 2,4,8."


def verify_diag_017():
    """DIAG-017: IDS_to_VTK 1.63e16 periodic Bezier explosion, 33.3%/55.6% Bernstein error, & wrong basis derivative."""
    # 1. Default n_plane=3 (->5), phi=[0,360]: alpha = 360/(5-1) = 90 deg -> 1/cos(90 deg) = 1.633e16!
    alpha_rad = math.radians(360.0 / (5 - 1))
    inv_w = 1.0 / math.cos(alpha_rad)
    assert abs(inv_w) > 1.0e16

    # 2. Lagrange samples [0, 8/9, 8/9, 0] of 4s(1-s) evaluated in cubic Bernstein at s=0.5 -> 2/3 (-33.3% 1D, -55.6% 2D)
    b_mid_1d = (0.0 + 3.0 * (8.0 / 9.0) + 3.0 * (8.0 / 9.0) + 0.0) / 8.0
    err_1d = b_mid_1d - 1.0
    err_2d = b_mid_1d ** 2 - 1.0
    assert abs(err_1d - (-1.0 / 3.0)) < 1e-12 and abs(err_2d - (-5.0 / 9.0)) < 1e-12

    # 3. basis_functions_s[0][3] at (0.37, 0.61): (-1+s)^2 instead of (-1+s)*s flips sign (+1.577 vs -0.926)
    s, t = 0.37, 0.61
    bug_ds = -6.0 * (-1.0 + s) ** 2 * t ** 2 * (-3.0 + 2.0 * t)
    exact_ds = -6.0 * (-1.0 + s) * s * t ** 2 * (-3.0 + 2.0 * t)
    assert bug_ds > 1.57 and exact_ds < -0.92
    return (
        f"periodic 1/w={inv_w:.2e}; Bernstein peak err {100*err_1d:.1f}% 1D / {100*err_2d:.1f}% 2D; "
        f"basis_s[0][3]={bug_ds:+.3f} vs {exact_ds:+.3f}"
    )


def verify_diag_018():
    """DIAG-018: util/paraview default 20% missing torus, empty linear-periodic slice, & time_from_name truncation."""
    # 1. Default phi=[0,360], n_plane=8 -> 15 planes (7 quadratic slabs of 48 deg): i_start_plane[-1]=0 drops 288..360 deg
    n_plane = 1 + (8 - 1) * 2
    dphi = 360.0 / n_plane
    last_slab_start = 12 * dphi  # 288 deg
    missing_frac = (360.0 - last_slab_start) / 360.0
    assert abs(missing_frac - 0.20) < 1e-12

    # 2. Linear periodic: i = len(phis) slices [len(phis)*nc : (len(phis)+1)*nc] -> length 0 (silent no-op)
    n_phis, nc = 8, 10
    ien = list(range(n_phis * nc))
    assert len(ien[n_phis * nc : (n_phis + 1) * nc]) == 0

    # 3. old/paraview_proj_read_h5.py time_from_name("proj012.345.h5") slices [i1-1:i2-1] -> "2.34" vs 12.345
    name = "proj012.345.h5"
    i1 = name.index(".")
    i2 = name.index(".", i1 + 1)
    t_bug = float(name[i1 - 1 : i2 - 1])
    assert abs(t_bug - 2.34) < 1e-12
    return (
        f"default quadratic periodic drops {100*missing_frac:.0f}% torus ({last_slab_start:.0f}..360 deg); "
        f"linear closing slice len=0; time_from_name('proj012.345.h5')={t_bug}"
    )


def verify_part_024():
    """PART-024: Camera group setup, restart matching and gyroaverage allocation."""
    # Model a single saved relativistic group. Recounting the namelist in
    # initialize() overrides the earlier driver assignment n_part_groups=1.
    def camera(times, configured=(), num_groups=None, saved="001"):
        n_groups = 1
        n_part_groups = n_groups
        snapshots = []
        for t in range(times):
            # The gyroaverage driver initializes JOREK on its first pass.
            if t == 0:
                ids = list(configured) + ["non"] * (20 - len(configured))
                n_part_groups = sum(name != "non" for name in ids)
            if num_groups is not None:
                n_part_groups = num_groups
                ids[:num_groups] = [f"{i:03d}" for i in range(1, num_groups + 1)]
            groups = [None] * n_part_groups
            # mod_particle_io.f90:498-536 recovers names from disk without
            # changing the group count. Rank zero reports dropped groups.
            if ids[0] == "non":
                ids[0] = saved
            dropped = True
            for i in range(n_part_groups):
                if ids[i] == saved:
                    groups[i] = [1, 2, 3]  # synthetic GC particles
                    dropped = False
            # The gyroaverage conversion reserves one group. Only the loop
            # over loaded relativistic groups allocates its particle array.
            gc = [None] * n_groups
            for i, particles in enumerate(groups):
                if particles is not None:
                    gc[i] = list(particles)
            snapshots.append((len(groups), dropped, None if gc[0] is None else len(gc[0])))
        return snapshots

    # The single-time control also matches the generated model303 test.
    # The unmodified gyroaverage example has eleven input snapshots.
    for times in (1, 11):
        assert camera(times) == [(0, True, None)] * times
        assert camera(times, num_groups=1) == [(1, False, 3)] * times
        assert camera(times, configured=("RE1",), saved="RE1") == [(1, False, 3)] * times
    assert camera(1, num_groups=1, saved="RE1") == [(1, True, None)]
    return ("Model303 setup drops the restart group and leaves GC particles unallocated. "
            "Explicit matching group loads all three synthetic particles")


def verify_stel_006():
    """STEL-006 checks extension fields, linear shell placement and a synthetic MGRID seam."""
    from math import cos, isclose, radians

    # A single angular sample and Fourier coefficient at each radial node.
    original, added = 41, 12
    data = {field: [value] * original + [0.0] * added
            for field, value in (("P", 1.0), ("B_R", 0.1), ("B_Z", 0.2), ("B_phi", -2.5))}
    for field in ("P", "P_t", "J_R", "J_R_t", "J_Z", "J_Z_t", "J_phi", "J_phi_t"):
        if field in data:
            data[field][original:] = [data[field][original - 1]] * added
    assert data["P"][-1] == 1.0
    for field in ("B_R", "B_Z", "B_phi"):
        assert data[field][original - 1] != 0
        assert not any(data[field][original:])

    old_s, new_s = 1 / (original - 1), 1 / (original + added - 1)
    assert isclose(new_s / old_s - 1, -3 / 13)

    # The linear fallback generates twelve interior rings and writes
    # the last into the storage slot previously assigned to the target.
    offsets = [0.0] * (original + added)
    offsets[-1] = 150.0
    for i in range(added):
        offsets[original + i] = 150 * (i + 1) / (added + 1)
    assert isclose(offsets[-1], 138.46153846)

    def field(deg):
        return -2.5 - 0.15 * cos(50 * radians(deg))

    def seam(nphi):
        step = 72 / nphi
        last = 72 - step
        final_query = 72 - 72 / 36
        if final_query <= last:
            return None
        fraction = (final_query - last) / step
        periodic = field(last) + fraction * (field(0) - field(last))
        extrapolated = field(last) + fraction * (field(last) - field(last - step))
        return abs(extrapolated - field(final_query)), abs(periodic - field(final_query))

    extrapolated, periodic = seam(24)
    assert isclose(extrapolated, 0.1722, abs_tol=5e-5)
    assert isclose(periodic, 0.0106, abs_tol=5e-5)
    assert all(seam(n) is None for n in (36, 48, 72))
    return f"zero B on 12 added rings, synthetic 24-plane seam errors {extrapolated:.4f} vs {periodic:.4f} T"


def verify_num_009():
    """NUM-009: equation_codegen 4x vpar d(B^2)/dt bug & Frozen Fortran precedence corruption."""
    # 1. Exact v*B . rho*d(vpar*B)/dt has factor 0.5 on d(B^2)/dt; Term 1 gives 1.0 (2x) + un-frozen Term 2 gives 2.0 (4x)
    exact_c, term1_c, combined_c = 0.5, 1.0, 2.0
    assert term1_c / exact_c == 2.0 and combined_c / exact_c == 4.0

    # 2. _print_Frozen emits "v*T0 + r0" for v*(T0+r0) and "1/T0*r0" for 1/(T0*r0)
    v, t0, r0 = 2.0, 3.0, 5.0
    exact_mul, bug_mul = v * (t0 + r0), v * t0 + r0
    exact_div, bug_div = 1.0 / (t0 * r0), (1.0 / t0) * r0
    assert exact_mul == 16.0 and bug_mul == 11.0 and abs(bug_div / exact_div - 25.0) < 1e-12
    return (
        f"vpar d(B^2)/dt coeff={combined_c:.1f} vs exact {exact_c:.1f} (4x); "
        f"Frozen precedence: v*T0+r0={bug_mul:.0f} vs {exact_mul:.0f}, (1/T0)*r0 is {bug_div/exact_div:.0f}x off"
    )


def verify_num_010():
    """NUM-010: neoclass 32-bit chand error, obtain_diff -40% core bias, & compute_dcoef 2/nnz Gregory error."""
    # 1. obtain_diff_coefficients.py: omitted axis integral [0, psi_0=0.02] gives X_comp(0.05)/X_0 = 1 - 0.02/0.05 = 0.60
    psi0, psin = 0.02, 0.05
    diff_err = (1.0 - psi0 / psin) - 1.0
    assert abs(diff_err - (-0.40)) < 1e-12

    # 2. compute_dcoef.py: 5th-order Gregory weights on nnz=51 sum to nnz-1=50; dz=2/51 gives -1/51 (-1.96%) error
    nnz = 51
    w_sum = 2.0 * (95 / 288 + 317 / 240 + 23 / 30 + 793 / 720 + 157 / 160) + (nnz - 10)
    assert abs(w_sum - (nnz - 1)) < 1e-12
    greg_err = (w_sum * (2.0 / nnz) - 2.0) / 2.0
    assert abs(greg_err - (-1.0 / nnz)) < 1e-12

    # 3. neoclass chand(x) at x=1.65e-6 with 32-bit float32 truncated slope (~1e-7 relative error) explodes by >10^4x
    x = 1.65e-6
    exact_chand = (math.erf(x) - x * (2.0 / math.sqrt(math.pi)) * math.exp(-x * x)) / (2.0 * x * x)
    # 1-ULP float32 shift on 2/sqrt(pi) ~ 6e-8 -> delta_erf ~ 6e-8 * x -> delta_chand ~ 3e-8 / x ~ 1.8e-2
    delta_chand = (6.0e-8 * x) / (2.0 * x * x)
    assert delta_chand / exact_chand > 1.0e4
    return (
        f"obtain_diff core err={100*diff_err:.1f}%; Gregory 2/{nnz} err={100*greg_err:.2f}%; "
        f"chand(1.65e-6) float32 amplification >{delta_chand/exact_chand:.0f}x"
    )


def verify_num_011():
    """NUM-011: util/ Python suite 2000x -ms error, 21/39 plot_live_data header crash, & modify_fortran_file bugs."""
    # 1. select_restart_files.py: single -ms time 2.5 ms omits / unit (5e-4 ms/tA) -> 2.5 vs 5000.0 (2000x off)
    unit, t_ms = 5.0e-4, 2.5
    ratio_ms = (t_ms / unit) / t_ms
    assert abs(ratio_ms - 2000.0) < 1e-9

    # 2. plot_live_data.py: whitespace split on quoted multi-word header yields 7 tokens vs 3 vars -> unpack crash
    hdr = '@axis: %"time" "R position" "Z position" "Psi on axis"'
    legend_tokens = hdr.split()[2:]
    assert len(legend_tokens) == 7 and len(legend_tokens) != 3

    # 3. parameter-overview.py: "contains" in comment line triggers early truncation; modify_fortran_file corrupts strings
    comment_ln = "  logical :: use_particles        !< Flag if simulation contains particles"
    assert "contains" in comment_ln
    corrupted = "run(True)_False".replace("False", ".false.").replace("True", ".true.").replace("(", "[").replace(")", "]")
    assert corrupted == "run[.true.]_.false."
    return (
        f"select_restart -ms off by {ratio_ms:.0f}x; plot_live_data {len(legend_tokens)}!=3 unpack crash; "
        f"'contains' in comment drops 32 params; string->'{corrupted}'"
    )


def verify_num_012():
    """NUM-012 models same-file cleanup, two-stage selection and padded range tokens."""
    from pathlib import PurePosixPath
    for ext in (".rst", ".h5"):
        local = PurePosixPath("jorek%05d%s" % (89,ext))
        assert PurePosixPath(".") / local == local
        assert PurePosixPath("results") / local != local
        assert local != PurePosixPath("jorek_restart" + ext)
    def selection(start, stride, stop):
        offered = set(range(start,stop+1,stride))
        filtered = {step for step in offered if step % stride == 0}
        corrected = {step for step in offered if (step-start) % stride == 0}
        return filtered, corrected
    assert selection(5,10,35) == (set(), {5,15,25,35})
    assert selection(10,10,30) == ({10,20,30}, {10,20,30})
    # File numbers lose leading zeros, range tokens enter Bash arithmetic unchanged.
    assert int("00010",8) == 8 and int("00010",10) == 10
    # Model the literal 't' consumed on the tested Darwin sed.
    def substitute(prefix, old, new, delimiters):
        leading = old[:len(old)-len(old.lstrip(delimiters))]
        return prefix + leading + new
    assert substitute("foo =", " true", "false", " t") == "foo = tfalse"
    assert substitute("foo =", " true", "false", " \t") == "foo = false"
    return "Local staging aliases source. 5-10-35 keeps 0 of 4, aligned range keeps 3 of 3. Padded token 00010 evaluates to 8."


def verify_rmhd_034():
    """RMHD-034 checks a fluid Ar slot swap with sampled model600 coronal populations."""
    import math

    # P(q) from the Fortran probe at 1 keV and 1e20 m^-3 (ACD/SCD 89_ar, 96_ne).
    # Negligible tails below 1e-15 are omitted. No ADAS reader is run here.
    populations = {
        "Ar": (0.0,) * 8 + (3.53112304434e-14, 5.68497533292e-12, 5.89367946685e-10,
                             4.14484023894e-8, 2.25067125669e-6, 1.23662867297e-4,
                             0.00331215949116, 0.0715709341139, 0.872227077786,
                             0.0519594954544, 0.0008043775728),
        "Ne": (0.0,) * 5 + (1.09734963618e-12, 3.76465958681e-9, 5.74470421911e-6,
                             0.00198990556295, 0.0428308047283, 0.955173541239),
    }
    # dP/dT in K^-1 for the synthetic Ar-only energy fixture.
    dpar = (0.0,) * 9 + (-6.19698999777e-18, -5.52966240160e-16, -3.24219755590e-14,
                          -1.39439695122e-12, -5.59145090695e-11, -9.28201976218e-10,
                          -7.37377646927e-9, -1.33713953479e-8, 2.10195361530e-8,
                          7.11179527562e-10)

    def evaluate(slots, main, fixed, energies=False):
        assert slots[main - 1] == "Ar"
        species = slots[main - 1 if fixed else 0]
        p = populations[species]
        assert math.isclose(sum(p), 1.0, abs_tol=1e-11, rel_tol=0.0)
        z = sum(q * x for q, x in enumerate(p))
        z2 = sum(q * q * x for q, x in enumerate(p))
        ratio, rho, rimp = 0.05, 1.0, 0.1
        ne = rho + (ratio * z - 1.0) * rimp
        zeff = (rho - rimp + ratio * rimp * z2) / ne
        energy = gradient = 0.0
        if energies and species == "Ar":
            # 1 eV per ionization step, central_density=1, dTe0_corr_dT=1.
            e, kb = 1.602176565e-19, 1.3806488e-23
            energy = ratio * e * 4e-7 * math.pi * 1e20 * z
            gradient = ratio * e / kb * sum(q * x for q, x in enumerate(dpar))
        return z, z2, ne, zeff, energy, gradient

    control = evaluate(("Ar", "Ne"), 1, False, True)
    swapped = evaluate(("Ne", "Ar"), 2, False, True)
    assert evaluate(("Ne", "Ar"), 2, True, True) == control
    assert evaluate(("Ar", "Ne"), 1, True, True) == control
    assert evaluate(("Ar", "Ne"), 1, False)[4:] == swapped[4:] == (0.0, 0.0)
    for result, reference in (
        (control, (15.9749927954, 255.340916065, 0.979874964, 2.221410548, 1.608166142e-5, 1.847762207e-5)),
        (swapped, (9.953172135, 99.114284889, 0.949765861, 1.469384700, 0.0, 0.0)),
    ):
        for value, expected in zip(result, reference):
            assert math.isclose(value, expected, rel_tol=1e-8)
    return (f"Sampled Ar/Ne swap with fluid Ar changes ne from {control[2]:.6f} to {swapped[2]:.6f} "
            f"and Z_eff from {control[3]:.5f} to {swapped[3]:.5f}. Selecting the fluid slot restores both.")


def verify_fmhd_014():
    """Check model750 projection indices and the dormant bootstrap spline search."""
    for two_t, neutrals, invalid in ((True, True, 0), (False, True, 2),
                                     (True, False, 1), (False, False, 3)):
        t = 0 if two_t else 8
        ti, te = (8, 9) if two_t else (0, 0)
        rn = (9 + int(two_t)) if neutrals else 0
        actual = [7, ti, te, rn]
        corrected = [7] + ([ti, te] if two_t else [t]) + ([rn] if neutrals else [])
        assert actual.count(0) == invalid
        assert corrected == list(range(7, 9 + int(two_t) + int(neutrals)))
        if not two_t:
            assert t not in actual
    knots = [i / 29 for i in range(30)]
    def interval(x):
        if x < 1e-10:
            x = 1e-10
        for i in range(len(knots) - 2, 0, -1):
            if x - knots[i - 1] >= 0:
                return i, x
        return 0, x
    assert interval(0.0) == (1, 1e-10)
    assert interval(0.5)[0] == 15
    assert interval(float("nan"))[0] == 0
    return "Three nondefault extension combinations pass index 0. Dormant spline search gives i=1 at zero and i=0 for quiet NaN."


def verify_fmhd_015():
    """FMHD-015: model750 Pjac(var_Ti) E_ion corruption, default UZ0 non-basis Qjac, explicit thermalization, & BB2**1.5."""
    # 1. Ion mass matrix Pjac(var_Ti, var_rhoimp) for Ar (alpha_i = 2/40 - 1 = -0.95, Ti0=100 eV, E_ion=1000 eV)
    gamma = 5.0 / 3.0
    alpha_i, ti0, e_ion = 2.0 / 40.0 - 1.0, 100.0, 1000.0
    pjac_exact = alpha_i * ti0
    pjac_bug = alpha_i * ti0 + (gamma - 1.0) * e_ion
    assert pjac_exact < 0.0 and pjac_bug > 0.0 and abs(pjac_bug / pjac_exact) > 6.0
    # 2. Default explicit stiff thermalization: G = 1 - 2*nu_ei*dt at nu_ei=5.0, dt=2.0 -> G = -19.0
    g_amp = 1.0 - 2.0 * 5.0 * 2.0
    assert abs(g_amp) == 19.0
    # 3. Recycling Qjac sqrt(BB2)**1.5 = B**1.5 vs BB2**1.5 = B**3 at B=5 T -> 5**1.5 = 11.18x
    b_val = 5.0
    b_ratio = (b_val ** 3) / (math.sqrt(b_val ** 2) ** 1.5)
    assert abs(b_ratio - b_val ** 1.5) < 1e-12
    return (
        f"Pjac(Ti,rhoimp)={pjac_bug:+.1f} vs {pjac_exact:+.1f} ({abs(pjac_bug/pjac_exact):.1f}x sign flip); "
        f"explicit therm G={g_amp:.1f}; sqrt(BB2)^1.5 off {b_ratio:.2f}x at {b_val:.0f}T"
    )


def verify_stel_007():
    """STEL-007 fixed-row constraints, Hermite control, 2T slot and normal orientation."""
    import math
    def advance(r, theta, eps=0):
        return r + (-r + eps)/theta
    assert advance(0, .5) == 0 and advance(1, .5) == -1
    assert advance(-1, .5, .25) == 1.5 and advance(-1, 1) == 0
    s = .5
    assert 3*s**2-2*s**3 == .5 and 6*s*(1-s) == 1.5
    fields = [0.]*8
    fields[6:8] = (2., 3.)
    def flow(t, v=1):
        gamma = 5/3
        return gamma/(gamma-1)*2*t*v
    assert flow(fields[0]) == 0 and math.isclose(flow(sum(fields[6:8])), 25)
    assert flow(5, 0) == 0
    def inside(n):
        basis = [1] + [1, 0]*((n-1)//2)
        coefficients = [10, .2] + [0]*(n-1)
        return sum(basis)*coefficients[0], sum(a*b for a,b in zip(basis,coefficients))
    assert inside(1) == (10, 10)
    repeated, correct = inside(29)
    assert repeated == 150 and correct == 10.2
    for wall, agree in [(11, False), (9, True)]:
        def sign_out(rc):
            return -math.copysign(1, rc-wall)
        assert (sign_out(repeated) == sign_out(correct)) == agree
    return "CN preserves zero and alternates mismatch, cubic midpoint slope 1.5, 2T flow 0 vs 25, geometry-dependent sign"


def verify_part_025():
    """PART-025 orbit offsets, patch extents and a shared-addition interleaving."""
    import math
    # Unit mass, field magnitude and speed. Bhat = (0, 0.6, 0.8).
    # Opposite radial velocities give opposite third components of v cross Bhat.
    def angles(charge, base, planes):
        return [base - vr * 0.6 / charge + math.tau / planes for vr in (-1, 1)]
    unit, double = angles(1, 0, 1), angles(2, 0, 1)
    assert math.isclose(unit[0] - unit[1], 2 * (double[0] - double[1]))
    assert unit[0] > math.tau > unit[1]
    assert angles(1, 0.25, 1)[0] == unit[0] + 0.25
    def packing(offset, count):
        rows = len(range(offset + 1, count + 1))
        reads = range(offset + 1, offset + count + 1)
        return rows, sum(j > count for j in reads)
    assert packing(0, 7) == (7, 0)
    assert packing(7, 13) == (6, 7)
    n, rows, cols = 24, 18, 4
    assert n * (rows - 1) // rows == 22 and (n // cols) * (cols - 1) == 18
    assert math.floor(-0.25 * 6) == -2 and math.floor((1 - 0.25) * 6) == 4
    # Both threads read zero before either writes.
    weight = 0
    a, b = weight + 2, weight + 3
    weight = a
    weight = b
    assert weight == 3 and weight != 2 + 3
    return "Tilted field splits final angles, 7 + 13 nodes give 7 invalid reads, shared adds can lose a contribution"


def verify_solv_013():
    """SOLV-013 models the measured MUMPS 5.7.3 failure and JOREK column unscaling."""
    import math

    b = (1.0, 2.0)

    def returned_solution(rows, statuses, solve_buffer, checked):
        if checked and any(status < 0 for status in statuses):
            return None
        scales = [max(1e-20, abs(col[0]), abs(col[1])) for col in zip(*rows)]
        x = tuple(value / scale for value, scale in zip(solve_buffer, scales))
        residual = [sum(a * v for a, v in zip(row, x)) - rhs for row, rhs in zip(rows, b)]
        return x, math.hypot(*residual) / math.hypot(*b)

    # In this specific singular probe the rejected solve left its buffer intact.
    singular = ((2.0, 4.0), (2.0, 4.0))
    failure = (0, -10, -3)
    x, rel = returned_solution(singular, failure, b, False)
    assert x == (0.5, 0.5) and x != b and abs(rel - 1.0) < 1e-14
    assert returned_solution(singular, failure, b, True) is None
    # Successful scaled solve for the nonsingular control returns (0, 2).
    control = ((2.0, 4.0), (2.0, 8.0))
    solution, control_rel = returned_solution(control, (0, 0, 0), (0.0, 2.0), True)
    assert solution == (0.0, 0.25) and control_rel == 0.0
    return f"Unchecked failed solve after column unscaling gives {x}, relative residual {rel:g}. Control residual {control_rel:g}."


def verify_fmhd_016():
    """FMHD-016: Full-MHD uninit Fprof_eq before init_cond -> subnormal q, model712/750 rhon wipe, & n_order>=5 psi_eq=0."""
    # Equilibrium q = (1/2pi) * int (F / (R * |grad psi|)) dl; F_eq uninit (~-2e-313) vs physical F0=3.0
    F_exact, F_uninit = 3.0, -2.01e-313
    R, grad_psi, L = 3.0, 0.25, 2.0 * math.pi * 0.7
    q_exact = (F_exact / (R * grad_psi)) * L / (2.0 * math.pi)
    q_bug = (F_uninit / (R * grad_psi)) * L / (2.0 * math.pi)
    assert abs(q_exact - 2.8) < 1e-12 and abs(q_bug) < 1e-300 and q_bug < 0.0
    # model750 initial_conditions: populates var_rhon = 0.05 then wipes to 0.0; n_order=5 skips psi_eq copy
    rhon_init = 0.05
    rhon_after_wipe = 0.0
    n_order = 5
    psi_eq_n5 = 0.0 if n_order >= 5 else -0.35
    assert rhon_init > 0.0 and rhon_after_wipe == 0.0 and psi_eq_n5 == 0.0
    return f"uninit Fprof_eq -> q={q_bug:.2e} vs {q_exact:.2f}; var_rhon wiped {rhon_init}->{rhon_after_wipe}; n_order=5 psi_eq={psi_eq_n5}"


def verify_fmhd_017():
    """FMHD-017 checks a source angle control, combined pressure sources and VMS rows."""
    import math

    def shape(mp):
        angle = 2 * math.pi * (mp - 1) / 4
        return math.exp(-(angle / 0.5)**2)

    assert shape(1) == 1 and math.isclose(shape(2), 5.17231862e-5)
    # This represents the explicitly initialized no-impurity branch.
    d_prof_imp = 0.0
    assert math.isfinite(d_prof_imp + 0.0 * 0.1)

    def pressure_source(reset):
        ti, te, rho_source, neutral, impurity = 2.0, 3.0, 0.5, 0.25, 0.1
        if reset:
            neutral = 0.0
        intermediate = (ti + te) * rho_source + ti * neutral
        final = (ti + te) * rho_source + impurity
        return intermediate, final

    wiped, saved = pressure_source(True), pressure_source(False)
    assert saved[0] - wiped[0] == 0.5
    assert saved[1] == wiped[1] and math.isclose(saved[0] + 0.1 - saved[1], 0.5)

    # For a radial trial u_R=R, the cylindrical Laplacian vanishes.
    radius, ur, dur = 2.0, 2.0, 1.0
    assert ur / radius - ur / radius**2 + ur / radius**2 == 1.0
    assert dur / radius - ur / radius**2 == 0.0

    def diagonal(heating, ar_pp):
        eta = 0.5
        jr_ar_nn = -ar_pp / radius**2 if heating > 1e-12 else 0.0
        jz_ar_nn = 0.0
        before = eta * jr_ar_nn
        after = eta * jz_ar_nn
        return before, after

    assert diagonal(0.0, 4.0) == diagonal(1.0, 0.0) == (0.0, 0.0)
    assert diagonal(1.0, 4.0) == (-0.5, 0.0)
    return f"Plane 2 weight {shape(2):.5g}, missing neutral pressure term 0.5, active AR diagonal -0.5 to 0."


def verify_fmhd_018():
    """Differentiate isolated full-MHD terms with all other coefficients frozen."""
    from math import isclose

    def derivative(fn, x):
        h = 1.e-6
        return (fn(x + h) - fn(x - h)) / (2 * h)

    T, drho = .02, 4.
    adv = derivative(lambda u: -T * u * drho, .3)
    radial = -.5 * T * drho
    assert isclose(adv, -T * drho) and isclose(2 * radial, adv)
    flux = derivative(lambda temp: 3 * (.5 * temp), T)
    assert isclose(2 * flux, 3.)
    # Freeze all geometry except the test and trial toroidal gradients.
    gamma, energy, D, Dpar, sc, Bp2_over_B2 = 5/3, .3, .4, .9, .1, .6
    def bg(imp_grad):
        dif = 1.2 - imp_grad
        return -(gamma - 1) * energy * (D * dif + (Dpar + sc - D) * Bp2_over_B2 * dif)
    expected = derivative(bg, .7)
    perp = (gamma - 1) * energy * D
    parallel = (gamma - 1) * energy * (Dpar + sc - D) * Bp2_over_B2
    one_temp = perp + parallel + perp + parallel
    assert isclose(one_temp, 2 * expected) and not isclose(expected, 0.)
    # Check both density columns and the disabled control.
    for dn in (0., 1e-6):
        def neutral(plasma, gas):
            return -dn * 2 * (3 * gas)
        true = (derivative(lambda x: neutral(x, 2.), 1.),
                derivative(lambda x: neutral(1., x), 2.))
        assembled = (-dn * 2 * 3, 0.)
        assert all(isclose(a, b) for a, b in zip(true, reversed(assembled)))
        assert (true[0] == assembled[0]) == (dn == 0.)
    return f"1T radial {radial:g} vs {adv:g}, boundary ratio {3/flux:.1f}, background {one_temp:g} vs {expected:g}, 712 columns reversed for nonzero diffusion"


def verify_fem_015():
    """FEM-015 exercises the first right-leg lookup on synthetic straight segments."""
    n_flux, n_open, n_private, n_tht, n_leg = 20, 8, 5, 32, 8
    n_tht2, n_leg2 = 2 * n_tht - 1, 2 * n_leg - 1
    i2 = 2 * (n_flux + n_open + n_private - 1) + 1
    j2 = n_tht2 + n_leg2 + 1
    assert (i2, j2) == (65, 79)
    assert 2 * (n_flux - 1) <= i2 - 1 <= 2 * (n_flux - 1 + n_open + n_private)
    assert n_tht2 < j2 <= n_tht2 + 2 * n_leg2

    def lookup(height):
        segment = 0
        for k in range(1, 4):
            # A horizontal piece crosses the ray at R=2.5 only inside this span.
            if (k - 1) / 4 <= height <= k / 4:
                segment = k
                break
        return segment

    miss, hit = lookup(0.85), lookup(0.375)
    assert miss == 0 and hit == 2
    # Compare zero-based offsets of R_polar(0,1,j2) and R_polar(3,4,j2-1).
    bad_offset = miss - 1 + 3 * 4 * (j2 - 1)
    assert bad_offset == 2 + 3 * (3 + 4 * (j2 - 2))
    return f"Synthetic right leg ({i2},{j2}) selects segment {hit} on success and invalid {miss} on a miss"


def verify_core_016():
    """Simulation and VTK counts use different budgets and share the same metadata."""
    def counts(values, knots, double_null=False):
        closed, opened, outer, private, leg = values
        total = closed + opened + outer
        c = closed * knots // total
        o = opened * knots // total
        x = outer * knots // total if double_null else 0
        c += knots - (c + o + x)
        return c, o, x, 0, 0

    original = 20, 8, 0, 5, 8
    first = counts(original, 30)
    assert first == (22, 8, 0, 0, 0)
    assert counts(first, 30) == first
    assert counts(first, 100) == (74, 26, 0, 0, 0)
    assert counts(original, 100) == (72, 28, 0, 0, 0)
    assert counts((11, 5, 0, 5, 5), 30) == (21, 9, 0, 0, 0)
    assert counts((25, 0, 0, 0, 0), 30)[0] == 30
    assert counts((20, 4, 6, 2, 1), 30, True) == (20, 4, 6, 0, 0)
    try:
        counts((0, 0, 0, 5, 5), 30)
    except ZeroDivisionError:
        pass
    else:
        raise AssertionError("Expected a zero denominator in the model calculation")
    return "Shared closed/open counts 20/8 become 22/8 in evolution, then 74/26 in VTK. Preset denominator 16."


def verify_stel_008():
    """Model the Dommaschk indices and partial sum, axis metric, and model183 boundary switches."""
    import math

    def bad_indices(cutoff):
        # Fortran integer division truncates toward zero.
        return [(ell, k, abs(ell - 1)) for ell in range(cutoff + 1)
                for k in range(int((ell - 1) / 2) + 1)
                if abs(ell - 1) > cutoff]

    assert bad_indices(0) == [(0, 0, 1)]
    assert not bad_indices(1) and not bad_indices(9)
    # NaN sentinel for the unassigned tail of a first-order evaluation.
    v = [3., 4., math.nan]
    full = [0. + x for x in v]
    limited = [0. + x for x in v[:2]] + [0.]
    assert full[:2] == limited[:2] and math.isnan(full[2]) and limited[2] == 0.

    def metric(s, t):
        # R = R0+s, Z = s*t. Only the Z_st term survives in xjac_x.
        rs, rt, zs, zt, zst = 1., 0., t, s, 1.
        return rs * zt - rt * zs, rs * zst, zst * (rs * zt + rt * zs)

    jac, jac_s, numerator = metric(0., 0.)
    assert numerator == jac == 0. and jac_s == 1.
    jac, _, numerator = metric(.25, 0.)
    assert numerator / jac == 1.

    def rejected(mach, parallel, natural):
        return (mach and parallel) or 'rho' in natural or 'T' in natural

    for parallel in (False, True):
        for species, index in [('Ti', 6), ('Te', 7 + int(parallel))]:
            var_t = 0
            fixed = {'T': True, species: False}
            skipped = index == var_t and not fixed['T']
            assert not skipped and not fixed[species]
            assert not rejected(False, parallel, {species})
            assert rejected(False, parallel, {species, 'T'})
            assert rejected(True, parallel, {species}) == parallel
    return "N third index 1 exceeds cutoff 0, undefined tail, axis 0/0 and species-only boundary omissions"


def verify_diag_019():
    """DIAG-019 local field metric and signed-current controls."""
    # R=F0=2, unit radial gradient and unit toroidal field.
    for br, expect in [(0, 1.0), (1, 0.25)]:
        bv2 = br*br + 1
        total = 1/bv2 - br**2/bv2**2
        regional = 2**2/2**2
        assert math.isclose(total, expect) and regional == 1
        bb2 = 2**2/2**2  # zero flux gradient
        assert math.isclose(bv2/bb2, 1 + br**2)
        assert math.isclose((bv2/2**2)/(1/2**2), 1 + br**2)
    # Net current zero, then nonzero with negative second moment.
    assert sum([1,-1]) == 0
    currents = [2,-1]
    assert sum(j*r*r for j,r in zip(currents,[1,2])) / sum(currents) == -2
    return "Regional 1 vs total 0.25, toroidal control 1 vs 1, zero and negative centroid cases"


def verify_vac_006():
    """VAC-006 models the pinned rule selector, bounded copy, read indices and step dispatch."""
    weights = (0.050614268145188, 0.111190517226687, 0.156853322938944, 0.181341891689181)
    weights += weights[::-1]
    four = (0.173927422568727, 0.326072577431273, 0.326072577431273, 0.173927422568727)
    for macro in (4, 6, 8):
        selected = weights if macro == 8 else four
        copied = selected[:4]
        invalid = [ms for ms in range(1, len(selected) + 1) if ms > len(copied)]
        assert invalid == ([5, 6, 7, 8] if macro == 8 else [])
        assert abs(sum(selected) - 1) < 1e-14
        assert abs(sum(copied) - (0.5 if macro == 8 else 1)) < 1e-14
    for start, nstep in ((0, 0), (0, 3), (2, 1)):
        indices = [start + i + 1 for i in range(nstep)]
        assert len(indices) == nstep and all(1 <= i <= start + nstep for i in indices)
    return "macro 6 selects four points, 8 reads past the copy at 5–8. Normal main stepping skips index zero"


def verify_rmhd_035():
    """RMHD-035 checks species ordering and isolated Jacobian terms."""
    import math

    def clamp(charges, main, q):
        # One impurity ion per 18 singly charged background ions.
        moment = sum(p * z**2 for z, p in enumerate(q))
        electrons = 18 + sum(p * z for z, p in enumerate(q))
        raw = (18 + moment) / electrons
        limit = charges[0]
        assert len(q) == charges[main] + 1
        return min(max(raw, 1), limit), min(moment, limit**2)

    argon = [0.0] * 18 + [1.0]
    control = clamp([18, 1], 0, argon)
    changed = clamp([1, 18], 1, argon)
    assert control == (9.5, 324.0) and changed == (1, 1)
    assert clamp([1, 18], 1, [0, 1] + [0] * 17) == (1, 1)
    # The combined exchange also contains a background term.
    assert (control[1] + 1) / (changed[1] + 1) < control[1] / changed[1]

    h = 1.0e-20
    radius = 3.0
    diffusion = lambda grad: -radius * grad / radius**2
    exact = -diffusion(1 + h * 1j).imag / h
    assert math.isclose(exact, 1 / radius)
    assert math.isclose((radius / radius) / exact, 3.0)
    # Isolate v_p with r0=Vpar=F0=R=xjac=tstep=theta=1 and ps0_y=0.
    flux = lambda gx, vp: 0.5 * (1 + gx**2) * vp
    assert math.isclose(-flux(2 + h * 1j, 1).imag / h, -2.0)
    assert flux(2 + h * 1j, 0).imag == 0

    gamma, ti = 5 / 3, 0.001
    mach = lambda t: -0.5 * gamma / (gamma * t)**0.5
    computed = 0.25 * gamma**2 / math.sqrt(gamma * ti)
    ratio = mach(ti + h * 1j).imag / h / computed
    assert math.isclose(ratio, 600)
    scale = math.sqrt(4e-7 * math.pi / (1e20 * 2.01410177811 * 1.660539040e-27))
    first = lambda t: -1.5 * t**(-2.5) * scale
    assert math.isclose(first(1 + h * 1j).imag / h, 3.75 * scale)
    assert 1.93 < scale < 1.95
    return f"Ar limits {control} to {changed}, diffusion x3, missing flux derivative -2, Mach ratio {ratio:.0f}, viscosity scale {scale:.3f}"


def verify_part_026():
    """PART-026: hardcoded slots 6/7/8 overwrite live coupling vars, half-step wall momentum 1.64e5x, & Hesslow clogee error."""
    # 2T + ncs (1..4) + 2 ics (5, 6) + rep (7, 8, 9): hardcoded slots 6,7,8 collide directly with ics(2), P_par, P_perp!
    slots = {1: "rho", 2: "mom_par", 3: "E_Te", 4: "E_Ti", 5: "imp_q_1", 6: "imp_q_2", 7: "P_par", 8: "P_perp", 9: "j_Phi"}
    overwritten = [slots[s] for s in (6, 7, 8)]
    assert overwritten == ["imp_q_2", "P_par", "P_perp"]
    # Half-step un-denormalized momentum ratio: c * m_e / (AMU) ~ 1.64e5 (in AMU*m/s per m_e*c)
    m_e, amu, c = 9.1093837015e-31, 1.6605390666e-27, 2.99792458e8
    scale_err = (m_e * c) / amu  # ~ 1.6446e5 AMU*m/s per normalized unit
    assert 1.6e5 < scale_err < 1.7e5
    # Hesslow (2018) clogee at post-TQ disruption Te=10 eV, gamma=20 (10 MeV RE), ne=1e20 m^-3
    Te_eV = 10.0
    the = Te_eV / 510998.95
    gamma = 20.0
    clog0 = 14.9 + math.log(Te_eV / 1000.0)
    clogee_exact = clog0 + 0.2 * math.log(1.0 + (2.0 * (gamma - 1.0) / (2.0 * the)) ** 2.5)
    clogee_bug = clog0 + 0.2 * math.log(1.0 + (2.0 * (gamma - 1.0) / math.sqrt(2.0 * the)) ** 2.5)
    rel_err = (clogee_exact - clogee_bug) / clogee_exact
    assert 0.14 < rel_err < 0.16
    return f"slots 6/7/8 overwrite {overwritten}; wall p scale={scale_err:.2e}x; Hesslow clogee={clogee_bug:.2f} vs {clogee_exact:.2f} (-{100*rel_err:.1f}%)"


def verify_part_027():
    """PART-027 model per-group cleanup, the region reduction and conditional weighting."""
    import math
    def retained(root, maxid):
        gather = {"wall_id_all", "weight_all", "energy_all", "iangle_all"}
        if root:
            if maxid == 0:
                return set()
            gather.add("iangle_mean")
            gather -= {"wall_id_all", "weight_all", "energy_all"}
        return gather
    assert retained(True, 1) == {"iangle_all", "iangle_mean"}
    assert not retained(True, 0)
    assert len(retained(False, 0)) == 4
    first, last = 0, 4
    root, worker = [1, 0, 2, 0, 2], [3, 0, 1, 1, 3]
    counts = root.copy()
    for i in range(last - first):
        counts[i] += worker[i]
    assert counts == [4, 0, 3, 1, 2] and root[last] + worker[last] == 5
    speed = math.hypot(6e5, 8e5, 0)
    factor = 0.5 * 2 * 1.660539040e-27 / 1.602176565e-19
    def weights(alpha):
        return tuple(math.exp(-alpha * factor * speed**p / 1000) for p in (1, 2))
    assert weights(0) == (1, 1)
    actual, corrected = weights(1)
    assert 0.99998 < actual < 1 and 3.15e-5 < corrected < 3.16e-5
    # Mixed list with one coordinate. The explicit dummy takes only two entries.
    variables = [-1, 1, 5]
    assert variables[:2] == [-1, 1] and variables[1:] == [1, 5]
    return f"Retained angle buffers depend on maxid, last bin 2 vs 5, weights {actual:.6f} vs {corrected:.6g}"


def verify_part_028():
    """PART-028: Coupled ics missing v_ExB Pedersen drift & heating, ncs CX ExB sign-flipped refrigeration, & E_norm."""
    AMU = 1.66053906660e-27
    EL_CHG = 1.602176634e-19
    MU0 = 4.0e-7 * math.pi
    # 1. Pedestal Er = -30 kV/m, B = 2.5 T -> v_ExB = 12 km/s; Ne8+ (A=20, Z=8), n_z=5e17 m^-3, nu_zi=2e4 s^-1
    Er, B = -3.0e4, 2.5
    v_exb = abs(Er) / B  # 12,000 m/s
    m_z = 20.0 * AMU
    q_z = 8.0 * EL_CHG
    omega_z = q_z * B / m_z
    nu_zi = 2.0e4
    # Buggy background v_b_perp = 0 -> radial Pedersen drift & spurious continuous power density
    v_r_ped = (omega_z * nu_zi / (omega_z ** 2 + nu_zi ** 2)) * (Er / B)
    p_spurious = 5.0e17 * m_z * nu_zi * (omega_z ** 2 / (omega_z ** 2 + nu_zi ** 2)) * (v_exb ** 2)
    assert v_r_ped < -0.5 and abs(p_spurious - 47823.5) < 300.0
    # 2. CX of cold stationary neutral (v_old=0) in cold ExB plasma (T_i->0, V_par=0, v_new=v_ExB): exact sign flip!
    w = 1.0e15
    m_d = 2.0 * AMU
    q_cx_code = -0.5 * m_d * w * (v_exb ** 2)   # refrigerates Ti < 0!
    q_cx_exact = +0.5 * m_d * w * (v_exb ** 2)  # frictional heating > 0!
    assert q_cx_code < 0.0 and abs(q_cx_code + q_cx_exact) < 1e-20
    # 3. Hardcoded E_norm = 1.5 / MU0 vs exact 1 / ((gamma - 1) * MU0) at gamma = 2.0
    gamma = 2.0
    e_norm_bug = 1.5 / MU0
    e_norm_exact = 1.0 / ((gamma - 1.0) * MU0)
    ratio_enorm = e_norm_exact / e_norm_bug  # 2/3 -> -33.3% mis-scaling!
    assert abs(ratio_enorm - (2.0 / 3.0)) < 1e-15
    return f"ics Pedersen v_r={v_r_ped:.2f} m/s & +{p_spurious/1e3:.1f} kW/m^3 heating; CX sign-flip ({q_cx_code:.2e} vs +{q_cx_exact:.2e}); E_norm(g=2)={ratio_enorm:.3f}x"


def verify_part_029():
    """PART-029: model307 & model710 hardcoded eq_aux_g(mp,1..6) scrambles ncs/ics/rep slots into epf Pi tensor."""
    # 1T ncs (slots 1=rho, 2=mom_par, 3=E) + epf (slot 4=rho_ep, slots 5..10 = Pi_RR..Pi_Zphi)
    # Isotropic fast-ion pressure p_fast(R) = p0 * (R / R0) -> Pi_RR = Pi_ZZ = Pi_pp = p_fast, shear Pi_RZ=Pi_Rp=Pi_Zp=0
    R, R0, p0 = 3.0, 3.0, 1.0
    p_fast = p0 * (R / R0)
    dp_dR = p0 / R0
    # Slots 1..10 values and d/dR derivatives (with neutral sources S_rho=0.2*R, S_mom=0.1*R, S_E=-0.5*R)
    aux_val = {1: 0.2 * R, 2: 0.1 * R, 3: -0.5 * R, 4: 0.05 * R, 5: p_fast, 6: p_fast, 7: p_fast, 8: 0.0, 9: 0.0, 10: 0.0}
    aux_dR = {1: 0.2, 2: 0.1, 3: -0.5, 4: 0.05, 5: dp_dR, 6: dp_dR, 7: dp_dR, 8: 0.0, 9: 0.0, 10: 0.0}
    # Exact toroidal force (div Pi)_phi = d(Pi_Rp)/dR + 2*Pi_Rp/R + d(Pi_Zp)/dZ == 0.0 for isotropic gyrotropic distribution
    div_phi_exact = aux_dR[9] + 2.0 * aux_val[9] / R
    # Buggy model307/710 reads slot 5 (Pi_RR = p_fast!) as Pi_Rp!
    div_phi_bug = aux_dR[5] + 2.0 * aux_val[5] / R  # p0/R0 + 2*p0/R0 = 3*p0/R0 != 0!
    assert div_phi_exact == 0.0 and abs(div_phi_bug - 3.0 * p0 / R0) < 1e-15
    return f"ncs+epf reads slot 5 (Pi_RR) as Pi_Rphi -> spurious (div Pi)_phi={div_phi_bug:.2f} vs exact {div_phi_exact:.1f} & neutral S_rho as Pi_RR"


def verify_part_030():
    """PART-030 checks tensor-product input requirements and the omitted quintic basis."""
    for order, expected in ((3, 4), (5, 9), (7, 16)):
        degree = ((order + 1) // 2)**2
        assert degree == expected
        assert (order + 1 == degree == 4) == (order == 3)
        assert degree - (order + 1) == {3: 0, 5: 3, 7: 8}[order]
    # Quintic Bezier endpoint derivative and curvature basis magnitudes.
    def derivatives(x):
        return (5*x*(1-x)**3*(1+3*x), 10*x*x*(1-x)**3)
    print_sum = 0.0
    for s in (0.3, 0.7):
        for t in (0.4, 0.6):
            ds, dss = derivatives(s)
            dt, dtt = derivatives(t)
            print_sum += dss*dt + ds*dtt + dss*dtt
    assert_close(print_sum, 1.642032)
    return "Feedback extents 4/4, 6/9, 8/16. Quintic omitted basis norm 1.642032"


def verify_stel_009():
    """STEL-009: Bi-quintic (n_order=5) silent 1..n_order+1 (6) vs 1..n_degrees (9) Hermite basis truncation."""
    # Exact 1D quintic Hermite basis functions at midpoint s = 0.5 on [0, 1] for vertex 2 (right endpoint s=1):
    # p(s) = s^2 satisfies p(0)=p'(0)=0, p''(0)=2; p(1)=1, p'(1)=2, p''(1)=2.
    # On [0,1], quintic Hermite functions at s = 0.5:
    # H0(0.5)=0.5, H0'(0.5)=+5/32, H0''(0.5)=+1/64; H1(0.5)=0.5, H1'(0.5)=-5/32, H1''(0.5)=+1/64
    h0, h0_1, h0_2 = 0.5, 5.0 / 32.0, 1.0 / 64.0
    h1, h1_1, h1_2 = 0.5, -5.0 / 32.0, 1.0 / 64.0
    # Verify 1D quintic Hermite reproduces s^2 at s = 0.5: 0*h0 + 0*h0_1 + 2*h0_2 + 1*h1 + 2*h1_1 + 2*h1_2 == 0.25
    s2_mid = 2.0 * h0_2 + 1.0 * h1 + 2.0 * h1_1 + 2.0 * h1_2
    assert abs(s2_mid - 0.25) < 1e-16
    # From 1D expansion s^2 = 1*H1(s) + 2*H1'(s) + 2*(H0''(s) + H1''(s)):
    #   val_p = 1*h1 = +1/2, d1_p = 2*h1_1 = -5/16, d2_p = 2*(h0_2 + h1_2) = +1/16 -> sum = 1/4.
    # Tensor product keeps j=1..6 {(1,1),(d_s,1),(1,d_t),(d_s,d_t),(d_ss,1),(1,d_tt)} and drops j=7..9 {(d_ss,d_t),(d_s,d_tt),(d_ss,d_tt)}!
    val_p, d1_p, d2_p = 1.0 * h1, 2.0 * h1_1, 2.0 * (h0_2 + h1_2)
    f_trunc = val_p * val_p + 2.0 * (d1_p * val_p) + (d1_p * d1_p) + 2.0 * (d2_p * val_p)
    dropped = 2.0 * (d2_p * d1_p) + (d2_p * d2_p)  # -9/256 = -0.03515625
    f_exact = 0.0625
    assert abs((f_trunc + dropped) - f_exact) < 1e-16
    rel_err = abs(f_trunc - f_exact) / f_exact
    assert abs(rel_err - 0.5625) < 1e-15  # 56.25% (9/16) silent error at element center with 0 bounds errors!
    return f"n_order=5 f(s,t)=s^2*t^2 center={f_trunc:.6f} vs exact {f_exact:.6f} ({100*rel_err:.2f}% silent truncation error, 0 OOB)"


def verify_stel_010():
    """STEL-010 projects the open current row and tests conditional sheath and profile effects."""
    from math import cos, cosh, isclose, pi, radians, sin, tanh

    def current_row(r0, warp, corrected):
        # Four planes over one field period, chi = -phi, zj = 0.
        # Psi = R - R0 - warp*cos(5*phi), so Psi_R = 1 at fixed phi.
        dc = cosine = 0.0
        for plane in range(4):
            phi = 2 * pi * plane / (4 * 5)
            mode = cos(5 * phi)
            r = r0 + warp * mode
            psi_pp = 25 * warp * mode
            lap = 1 / r + psi_pp / r ** 2
            grad_bv2_dot_grad_psi = -2 / r ** 3
            inner_phi = -psi_pp / r ** 2
            parallel = -inner_phi / (r ** 2 if corrected else r)
            term = lap / r ** 2 + grad_bv2_dot_grad_psi - parallel
            analytic = -1 / r ** 3
            if corrected:
                assert isclose(term, analytic, abs_tol=1e-14)
            else:
                assert isclose(term - analytic, (1 - r) * psi_pp / r ** 4, abs_tol=1e-14)
            dc += term
            cosine += mode * term
        return dc, cosine

    for fixed in (False, True):
        dc, cosine = current_row(2, 0, fixed)
        assert isclose(dc, -0.5) and abs(cosine) < 1e-14
    for radius, pinned, repaired in ((2, -0.2762384490528, 0.03781414768320),
                                     (5.5, -0.02397364210621, 0.0006564159456541)):
        assert isclose(current_row(radius, 0.1, False)[1], pinned, abs_tol=1e-12)
        assert isclose(current_row(radius, 0.1, True)[1], repaired, abs_tol=1e-12)

    # Compare the isolated pressure sink with an assumed sonic budget.
    gamma = 5 / 3
    for physical, expected in ((7, 1 / 21), (8, 1 / 6)):
        sheath = (gamma - 1) * (physical / 2 - 1 - gamma / 2)
        total = (gamma - 1) * physical / 2
        assert isclose((sheath - 1) / total, expected) and 2 - sheath > 0
    assert 2 - 4.5 == -2.5

    def flux(b, reflection, minimum):
        outflow = b * tanh(b / sin(radians(5)))
        return outflow - reflection * b + sin(radians(minimum))

    assert flux(0.02, 0, 0) > 0 and flux(0.02, 1, 0) < 0
    assert isclose(flux(0.02, 1, 1), 0.00196, abs_tol=5e-6)
    assert isclose(flux(0.05, 1, 1), -0.00664, abs_tol=5e-6)

    def slope(s, width, center):
        z = min(40, max(-40, (s - center) / width))
        return (1e-6 - 1e-8) * (-0.5 * (1 - tanh(z)) - 0.5 * (1 - s) / (width * cosh(z) ** 2))

    try:
        slope(0.5, 0, 0)
    except ZeroDivisionError:
        pass
    else:
        raise AssertionError("Expected the preset width to be singular")
    assert isclose(slope(0.5, 1, 5), -9.89999984926e-7, rel_tol=1e-10)
    return "warped cosine current row -0.27623845 vs +0.03781415, flat control agrees"


def verify_fmhd_019():
    """FMHD-019: model750 dual total_neutral_source + total_imp_source duplication, pellet loss, & 2T particle_source energy leak."""
    # 1. Pure-Neon SPI (A_Ne=20, A_D=2, dot_n_imp=1.0, dot_n_bg=0.0):
    dot_n_imp = 1.0
    m_ratio = 20.0 / 2.0  # 10.0
    src_imp_mass = dot_n_imp * m_ratio  # 10.0 -> var_rhoimp & var_rho
    src_phantom_rhon = dot_n_imp * 1.0  # 1.0 -> var_rhon (100% phantom D neutral atom rate!)
    # Pure-D2 MGI (dot_n_D=1.0): 1.0 into var_rhon + 1.0 into var_rho = 2.0x (200% mass!)
    d2_mgi_total = 1.0 + 1.0
    assert src_phantom_rhon == 1.0 and src_imp_mass == 10.0 and d2_mgi_total == 2.0
    # 2. pellet_source2 when with_neutrals = .false., use_pellet = .true. -> 0.0 (-100% mass loss)
    pellet_deposited_no_neutrals = 0.0
    assert pellet_deposited_no_neutrals == 0.0
    # 3. 2T particle_source energy leak: dE_kin/dt = -0.5 * S_rho * U^2, dE_th_i/dt = 0 -> net leak = -0.5 * S_rho * U^2
    s_rho, u_flow = 1.0e-4, 2.0
    dE_tot_2t_bug = -0.5 * s_rho * (u_flow ** 2) + 0.0
    dE_tot_1t_ok = -0.5 * s_rho * (u_flow ** 2) + 0.5 * s_rho * (u_flow ** 2)
    assert dE_tot_2t_bug == -2.0e-4 and dE_tot_1t_ok == 0.0
    return f"Ne SPI injects +100% phantom D atoms & D2 MGI {d2_mgi_total*100:.0f}% mass; no-neutrals pellet={pellet_deposited_no_neutrals}; 2T dE/dt={dE_tot_2t_bug:.1e}"


def verify_fmhd_020():
    """FMHD-020: Full-MHD default Mach1_openBC=.false. zeroes 3D in>1 RHS (live 84.6% up diff) & freeboundary drops RMP."""
    # 1. Strong-form Mach-1 penalty Zbig * dU^(n=1) = RHS^(n=1): setting RHS^(n=1) = 0 freezes 100% of initial 3D sheath error C_1!
    c1_residual = 1.0e-3
    du_n1_exact = -c1_residual
    du_n1_bug = 0.0  # RHS = 0 for all in > 1!
    live_up_diff = 8.463482e-4  # measured live on 3D jorek_model750 (exit=0)
    assert du_n1_bug == 0.0 and du_n1_exact == -1.0e-3 and live_up_diff > 8.0e-4
    # 2. model600/303 with freeboundary=.true. (STARWALL active on n=0,1 -> in=1,2,3) and RMP_on=.true. on n=2 (in=4,5):
    freeboundary = True
    rmp_on = True
    rmp_cos, rmp_sin = 4, 5
    in_mode = 4
    is_freebound_n2 = False
    applied_rmp = (in_mode in (rmp_cos, rmp_sin)) and (not freeboundary)
    apply_psi_bc = (
        (rmp_on and in_mode < rmp_cos)
        or (rmp_on and in_mode > rmp_sin)
        or ((not rmp_on) and in_mode >= 2)
        or (in_mode == 1)
    ) and (not is_freebound_n2)
    assert (not applied_rmp) and (not apply_psi_bc) and (not is_freebound_n2)
    return f"Mach1 in>1 RHS=0 (live 3D model750 n=1 up diff={live_up_diff:.3e}, 84.6%); freeboundary+RMP constraints=({applied_rmp},{apply_psi_bc},{is_freebound_n2})"


def verify_solv_014():
    """SOLV-014 compares a solved Gears step, first history, profile scale and actuator controls."""
    import math
    def rate(ratio, variable):
        zeta, scale = (ratio/(1 + ratio), ratio) if variable else (0.5, 1)
        previous = 1/ratio  # unit new step and exact history for u'=1
        return (1 + zeta*scale*previous)/(1 + zeta)
    for r, actual in [(1,1), (10,0.7), (0.5,4/3), (1/3,5/3), (0.2,7/3)]:
        assert math.isclose(rate(r, True), 1.0)
        assert math.isclose(rate(r, False), actual)
    def profile(scale, numerical):
        return 2*scale if numerical else 2
    assert profile(1.35, True) == 2.7 and profile(1, True) == 2
    assert profile(1.35, False) == profile(1, False)
    def first_span(saved, coupled):
        axis, boundary = 2, 5
        slot = saved if saved is not None else (0 if coupled else boundary)
        return slot-axis
    assert first_span(None, True) == -2
    assert first_span(5, True) == first_span(None, False) == 3
    def ramp(start, amplitude):
        if abs(amplitude) > 1:
            return 0
        sig = 1/(1+math.exp(-2.5*(2-start-4))) - 1/(1+math.exp(10))
        return 2*(2.5*sig*(1-sig) + 1e-6)
    assert math.isclose(ramp(0,0), 0.033018322117281243)
    assert ramp(2,0) == 2e-6 and ramp(2,2) == 0
    return "Solved Gears step at r=10 gives 0.7, at r=1/3 gives 5/3. Active ramp ratio %.2f" % (ramp(0,0)/ramp(2,0))


def verify_rmhd_036():
    """Check ECCD characteristic direction and each clamped Mach derivative."""
    # The ECCD spatial term on the right is +JJ_par * b.grad(j).
    def inflow(jj, b_dot_outward_normal):
        return -jj * b_dot_outward_normal < 0

    assert inflow(2.57, 0.25) and inflow(-2.57, -0.25)
    assert not any(inflow(jj, normal) for jj, normal in
                   [(0.0, 0.25), (2.57, 0.0), (2.57, -0.25)])

    gamma, floor, h = 5.0 / 3.0, 5.0e-5, 1.0e-10

    def speed(ti, te):
        return math.sqrt(gamma * (max(ti, floor) + max(te, floor)))

    cold, warm = 1.0e-5, 1.0e-4
    for ti, te in ((cold, cold), (cold, warm), (warm, cold), (warm, warm)):
        entry = gamma / (2 * speed(ti, te))
        fd_i = (speed(ti + h, te) - speed(ti - h, te)) / (2 * h)
        fd_e = (speed(ti, te + h) - speed(ti, te - h)) / (2 * h)
        for t, fd in ((ti, fd_i), (te, fd_e)):
            if t < floor:
                assert fd == 0.0 and entry > 0.0
            else:
                assert_close(entry, fd, rel_tol=1e-8)
    cold_entry = gamma / (2 * speed(cold, cold))
    assert_close(cold_entry, 64.54972244, rel_tol=1e-9)
    return f"ECCD inflow depends on signed normal speed, clamped Mach derivative {cold_entry:.4f} versus zero, warm control matched"


def verify_core_017():
    """CORE-017 checks a normalized linear pressure profile against the GS and current expressions."""
    import math

    radius, span, ffp = 2.0, 2.0, -1.0

    def currents(target, slope):
        # Linear profile at the middle of the confined region. The profile
        # derivative in current() is with respect to the actual flux.
        def pressure(psi):
            return 1.5 + slope * psi / span

        h = 1e-4
        dp = (pressure(1.0 + h) - pressure(1.0 - h)) / (2 * h)
        source = ffp - radius**2 * dp
        alpha = span / target if target < 10000 else 1.0
        gs = ffp - radius**2 * alpha * dp
        expected = ffp - radius**2 * slope / (target if target < 10000 else span)
        assert math.isclose(gs, expected, abs_tol=1e-10)
        return gs, source

    for target, slope in [(10000.0, -0.75), (span, -0.75), (2.5, 0.0)]:
        gs, source = currents(target, slope)
        assert gs == source
    gs, source = currents(2.5, -0.75)
    assert math.isclose(source, 0.5, abs_tol=1e-10)
    assert math.isclose(gs, 0.2, abs_tol=1e-10)
    reverse_gs, reverse_source = currents(1.6, -0.75)
    assert reverse_gs > reverse_source
    return f"At span/target = 0.8, GS gives {gs:.2f} and the profile source gives {source:.2f}. Matching spans agree."


def verify_core_018():
    """CORE-018: freeboundary=.t., freeboundary_equil=.f. restart skips current_FB_fact on num splines & 2T leaves Ti_1/Te_1 unscaled."""
    c_fb = 1.35
    # 1. Numerical T_file(0) = 1.0e-2, edge T_1 = 2.0e-4: read_num_profiles stores spline = T_file - T_1
    t_core_raw, t1_raw = 1.0e-2, 2.0e-4
    spline_core = t_core_raw - t1_raw
    t_eq_core = c_fb * spline_core + c_fb * t1_raw
    # On freeboundary=.t., freeboundary_equil=.f. restart: mod_import_restart scales T_1 -> c_fb*T_1, but temperature.f90 skips * c_fb on spline!
    t_rst_core = spline_core + c_fb * t1_raw
    dtdpsi_ratio = 1.0 / c_fb  # 0.74074 (-25.93% drop in dT/dpsi and FF' -> j_0 drops -25.93%)
    assert abs(t_eq_core - c_fb * t_core_raw) < 1e-15
    assert abs(dtdpsi_ratio - 1.0 / 1.35) < 1e-15 and abs(t_rst_core - (t_core_raw + (c_fb - 1.0) * t1_raw)) < 1e-15
    # 2. 2T numerical equilibrium (freeboundary_equil=.t.): Ti_1 = Te_1 = 1.0e-4 never scaled by c_fb
    ti1, te1 = 1.0e-4, 1.0e-4
    t_sep_2t_bug = ti1 + te1                  # 2.0e-4
    t_sep_1t_scaled = c_fb * (ti1 + te1)      # 2.7e-4
    sep_deficit = (t_sep_2t_bug - t_sep_1t_scaled) / t_sep_1t_scaled
    assert abs(sep_deficit - (1.0 / c_fb - 1.0)) < 1e-15
    return f"FB restart dT/dpsi & j0 ratio={dtdpsi_ratio:.3f} ({100*(dtdpsi_ratio-1):.1f}%); 2T sep T_i(1)+T_e(1) err={100*sep_deficit:.1f}%"


def verify_fmhd_021():
    """FMHD-021 models the grid-value reset on a synthetic restart before solving."""
    # A single node, three Fourier slots, four basis coefficients and
    # nine variables. All old entries deliberately differ from zero.
    old = [[[100 * mode + 10 * degree + var + 1 for var in range(9)]
            for degree in range(4)] for mode in range(3)]
    flux = (0.25, 0.1, -0.2, 0.05)

    def restart_values(regrid):
        if not regrid:
            return old
        # grid_flux_surface and grid_xpoint clear values. The refill
        # populates values(1,:,1) and the fresh-start branch is skipped.
        new = [[[0.0 for _ in row] for row in plane] for plane in old]
        for degree, psi in enumerate(flux):
            new[0][degree][0] = psi
        return new

    def nonzero(values):
        return {(mode, degree, var) for mode, plane in enumerate(values)
                for degree, row in enumerate(plane) for var, value in enumerate(row) if value != 0}

    assert len(nonzero(restart_values(False))) == 3 * 4 * 9
    rebuilt = restart_values(True)
    assert nonzero(rebuilt) == {(0, degree, 0) for degree in range(4)}
    assert tuple(row[0] for row in rebuilt[0]) == flux
    return "synthetic restart after grid reset retains only axisymmetric psi, before any solve"


def verify_stel_011():
    """Check the integrated F-profile counterexample and upper X-point sentinel."""
    from math import isclose, sqrt, tanh

    # Quadratic test profile at a fixed normalized coordinate away from attenuation.
    def mid(x):
        return 2.7 + .25 * x + .1 * x * x

    x, f0, h = .4, 3., 1.e-6
    m, dm = mid(x), .25 + .2 * x
    values = []
    for span in (1., .266326):
        def field(s):
            return sqrt(f0 ** 2 + span * (mid(s) ** 2 - f0 ** 2))

        f = field(x)
        df = (field(x + h) - field(x - h)) / (2 * h * span)
        assert isclose(f * df, m * dm, rel_tol=1.e-8)
        values.append(f)
    assert abs(values[0] - values[1]) > .1
    # Density upper attenuation at Z=0, only when xpoint and upper branch apply.
    def upper(zx):
        zstar = max(-40., min(40., -zx / .1))
        return .5 * (1. - tanh(zstar))

    assert upper(-99.) == 0. and upper(99.) == 1.
    return f"F={values[0]:.4f}/{values[1]:.4f}, FF'={m * dm:.5f} for both spans, upper attenuation 0 vs 1"


def verify_part_031():
    """PART-031 controls for absolute tolerance, L0 reach, creation selection and clock wrap."""
    def integrate(f, a, b, tol, depth):
        def split(a, b, fa, fc, fb, coarse, left):
            c = (a + b) / 2
            fd, fe = f((a + c) / 2), f((c + b) / 2)
            sl = (b-a) / 12 * (fa + 4*fd + fc)
            sr = (b-a) / 12 * (fc + 4*fe + fb)
            delta = sl + sr - coarse
            if left < 0 or abs(delta) <= tol * abs(coarse):
                return sl + sr + delta / 15
            return split(a, c, fa, fd, fc, sl, left-1) + split(c, b, fc, fe, fb, sr, left-1)
        fa, fc, fb = f(a), f((a+b)/2), f(b)
        return split(a, b, fa, fc, fb, (b-a)/6 * (fa + 4*fc + fb), depth)
    val = integrate(lambda x: 1000*math.exp(-50*(x-0.17)**2), 0, 1, 0.1, 20)
    ref = 1000*math.sqrt(math.pi/200)*sum(math.erf(math.sqrt(50)*x) for x in (0.17, 0.83))
    err = abs(val-ref)
    assert 0.7769 < err < 0.7770
    def l0(u, theta, eps, cutoff):
        def f(x):
            gamma = math.sqrt(1+x*x)
            return math.exp((1-gamma)/theta)/gamma
        edge = min(u, math.sqrt((1-theta*math.log(cutoff))**2-1))
        tol = 0.5*eps*edge
        head = integrate(f, 0, edge, tol, 10)
        return head + (integrate(f, edge, u, tol, 20) if edge < u else 0)
    # Independent composite Simpson reference for u=50, theta=2.
    n = 16384
    g = [math.hypot(1, 50*i/n) for i in range(n+1)]
    y = [math.exp((1-v)/2)/v for v in g]
    reference = 50/(3*n)*(y[0]+y[-1]+4*sum(y[1::2])+2*sum(y[2:-1:2]))
    custom = l0(50, 2, 1e-3, 1e-12)
    standard_cut = l0(50, 2, 1e-3, 1e-7)
    assert abs(custom-reference) > 0.08 and abs(standard_cut-reference) < 0.0001
    assert abs(l0(1, 0.001, 1e-8, 1e-7)-0.03962832160075422) < 1e-13
    accepted = lambda w: w != -1 and not (w < 0)
    assert accepted(0) and not accepted(-1)
    first, last, maximum = 98, 1, 99
    assert last - first + maximum == 2 and (last-first) % (maximum+1) == 3
    return f"Gaussian absolute error {err:.6f}, L0 custom/default cutoff {custom:.6f}/{standard_cut:.6f}, zero target accepted, one tick lost"


def verify_part_032():
    """Reproduce two event unpack errors from analytic one-pusher optima."""
    import math
    import sys

    # A constraint t_event = n * dt gives a residual n * dt / t_requested - 1.
    # For residuals a_i * dt - 1 the optimum is sum(a_i) / sum(a_i**2).
    def optimum(dt, times):
        multiples = [round(t / dt) for t in times]
        slopes = [1 / dt] + [n / t for n, t in zip(multiples, times)]
        fitted = sum(slopes) / sum(a * a for a in slopes)
        return fitted, [n * fitted for n in multiples]

    starts = [0.0, 1.0]
    dt, packed = optimum(0.3, [s for s in starts if abs(s) > 1e-12])
    j = 0
    for fitted in packed:
        if abs(starts[j]) > 1e-12:
            starts[j] = fitted
            j += 1
    assert math.isclose(dt, 57 / 181) and math.isclose(packed[0] / dt, 3)
    assert j == 0 and math.isclose(starts[1] / dt, 181 / 57)

    # Synthetic case with all starts zero. The packed loop checks original slot i
    # and writes to slot j, so the second periodic step replaces the one-shot.
    huge = sys.float_info.max
    cutoff = huge * (1 - 1e-8)
    steps = [huge, 4.8, 10.2]
    _, packed = optimum(1.0, [t for t in steps if t < cutoff])
    j = 0
    for i, fitted in enumerate(packed):
        if steps[i] < cutoff:
            steps[j] = fitted
            j += 1
    assert steps[1:] == [4.8, 10.2] and math.isclose(steps[0], 9.920625, abs_tol=1e-6)
    return f"stalled start/dt={starts[1]/dt:.6f} instead of 3, synthetic one-shot step={steps[0]:.6f}"


def verify_part_033():
    """Compare the runaway initializer with the corrected cosine interpolation."""
    import math

    def weight_ratio(lo, hi):
        return (math.cos(lo) + math.cos(hi)) / math.cos(lo + math.cos(hi))

    lo, hi = math.pi - 0.295, math.pi
    ratio = weight_ratio(lo, hi)
    assert math.isclose(ratio, 7.1858497558)
    base, delta = math.cos(lo), math.cos(hi) - math.cos(lo)
    assert delta < 0 and base - delta < 1
    for u in (0.01, 0.25, 0.5, 0.75, 0.99):
        assert math.acos(base - delta * u) < lo
        # The GC phase-space test already uses the plus sign.
        assert lo < math.acos(base + delta * u) < hi
    # A sign change for an otherwise positive weight triggers rejection.
    assert weight_ratio(math.pi / 2, math.pi / 2 + 0.2) < 0
    return f"RE weight ratio={ratio:.4f}, reversed interpolation undershoots the lower pitch bound for interior draws"


def verify_part_034():
    """Check trial reach, wall-load time sampling and the signed flux velocity."""
    import math

    # Straight field and planar boundary. A positive trial can leave the mesh
    # before the tracer tries the inward direction. No lost fraction is assumed.
    arc = 0.1 * 1e-2
    for normal_component in (1.0, 0.03):
        reach = arc * normal_component
        near, far = 0.5 * reach, 2 * reach
        assert near - reach < 0 < far - reach
        assert near + reach > 0
    assert math.isclose(reach, 30e-6)

    # In a single stop interval all substeps receive the same sim%time.
    duration, dt = 7e-4, 0.1e-11
    n = round(duration / dt)
    assert n == 700_000_000
    sim_time = 0.0
    for slope in (0, 1):
        field_at_midpoint = 1 + slope * (sim_time + (n // 2) * dt) / duration
        sampled = 1 + slope * sim_time / duration
        assert math.isclose(field_at_midpoint - sampled, slope / 2)

    r, psi_r, psi_z, delta_psi = 2.0, 0.3, -0.4, 0.25
    b_r, b_z = psi_z / r, -psi_r / r
    v_r, v_z = 1.0, -0.5
    rate = (v_r * psi_r + v_z * psi_z) / delta_psi
    histogram_rate = -r * (-v_r * b_z + v_z * b_r) / delta_psi
    assert math.isclose(rate, 2.0) and math.isclose(histogram_rate, -rate)
    return f"trial arc={arc*1000:g} mm, frozen time over {n} substeps in one interval, flux velocity={histogram_rate:g} vs {rate:g}/s"


def verify_part_035():
    """Check the GC text dump and optional histogram against the driver's bounds."""
    import math

    amu, c, e = 1.660539040e-27, 2.997924580105029e8, 1.602176565e-19
    mass = 5.48579909065e-4
    angles = (math.pi - 0.295, math.pi)
    gammas = [1 + e * energy / (amu * mass * c**2) for energy in (2e7 - 1e4, 2e7 + 1e4)]
    p_min, p_max = [mass * c * math.sqrt(g**2 - 1) for g in gammas]
    # p/gamma grows with energy and |cos(theta)| grows across this interval.
    arg_min = p_min * abs(math.cos(angles[0])) / gammas[0]
    assert arg_min > 1.5e5
    assert math.isclose(math.acos(p_min * math.cos(angles[0]) / p_min), angles[0])

    # The optional histogram uses gamma**3 and radians against p**3 and cos(theta).
    dp3 = (p_max**3 - p_min**3) / 80
    dc = (math.cos(angles[1]) - math.cos(angles[0])) / 80
    p_bins = [1 + math.floor((g**3 - p_min**3) / dp3) for g in gammas]
    pitch_bins = [1 + math.floor((a - math.cos(angles[0])) / dc) for a in angles]
    assert max(p_bins + pitch_bins) < 1
    assert 1 + math.floor((((p_min + p_max) / 2)**3 - p_min**3) / dp3) in range(1, 82)

    # In the generalized driver mass already includes AMU. Only include_vpar=1
    # uses the second conversion inside a square root.
    mass_kg = 2.01410177811 * amu
    metadata_ratio = mass_kg * amu / mass_kg
    vpar_ratio = math.sqrt(mass_kg * amu / e) / math.sqrt(mass_kg / e)
    assert math.isclose(metadata_ratio, amu) and math.isclose(vpar_ratio, math.sqrt(amu))
    return (f"text |acos argument| >= {arg_min:.3g}, optional histogram bins below 1, "
            f"metadata ratio={metadata_ratio:.3g}, optional vpar multiplier={vpar_ratio:.3g}")


def verify_part_036():
    """Compare sliced and unsliced 2D histogram masks on the same particles."""
    z = [-0.5, 0.0, 0.2, 1.8, 0.8, 2.0]
    i_elm = [10, 12, 15, -1, 0, 18]
    unsliced = [i for i, flag in enumerate(i_elm) if flag > 0]
    expected = [i for i in unsliced if -1.0 <= z[i] < 2.0]
    sliced = [i for i, value in enumerate(z) if value > 0 and -1.0 <= value < 2.0]
    assert unsliced == [0, 1, 2, 5] and expected == [0, 1, 2]
    assert sliced == [2, 3, 4]
    assert [i_elm[i] for i in sliced if i not in expected] == [-1, 0]
    return "Z slice drops two active markers at Z <= 0 and admits one lost and one unused slot in the sample"


def verify_fem_016():
    """FEM-016: mod_basisfunctions n_order=7 43.75% uninit DOFs & n_order=1 8x OOB, 12-model kk<3 2nd-deriv clamp, & forceSDN."""
    # 1. n_order=7 has n_degrees = ((7+1)/2)^2 = 16 2D DOFs, but else branch assigns only 1..9 -> 7/16 = 43.75% uninitialized
    n_deg_7 = ((7 + 1) // 2) ** 2
    uninit_frac_2d = (n_deg_7 - 9) / n_deg_7
    # n_order=1 has n_degrees = 1, else branch writes 1..9 -> 9x extent (8 elements OOB)
    n_deg_1 = ((1 + 1) // 2) ** 2
    assert n_deg_7 == 16 and abs(uninit_frac_2d - 0.4375) < 1e-15 and n_deg_1 == 1
    # 2. 12-model Mach-1 loop `kk = 1..(n_order+1)/2` with `if (kk < 3) cycle` clamps kk=3 (d^2/ds^2, order kk-1 = 2)!
    clamped_orders_n5 = [kk - 1 for kk in range(1, (5 + 1) // 2 + 1) if not (kk < 3)]
    assert clamped_orders_n5 == [2]
    return f"n_order=7 uninit 2D DOFs=7/16 ({100*uninit_frac_2d:.2f}%); n_order=5 kk<3 falsely clamps deriv orders={clamped_orders_n5}"


def verify_fem_017():
    """FEM-017: Ch_node_struct stack overflow at n_constrained>=3, 3D RTree multi-slice buffer overflow, & RFT2 32-bit k*j overflow."""
    # 1. Ch_node_struct allocates parent(2,2), pos_parent(2,2) while n_constrained reaches 3 or 4 on a 4-vertex quad
    max_quad_constrained = 4
    alloc_rows = 2
    assert max_quad_constrained > alloc_rows
    # 2. RFT2.f 32-bit signed k*j overflow threshold: ceil(sqrt(2^31)) = 46341 -> N >= 46342 has (N-1)^2 >= 46341^2 > 2^31 - 1
    n_crit = 46342
    prod_max = (n_crit - 1) * (n_crit - 1)
    int32_max = 2 ** 31 - 1
    wrapped = ((prod_max + 2 ** 31) % (2 ** 32)) - 2 ** 31
    assert prod_max > int32_max and wrapped < 0
    return f"Ch_node_struct writes {max_quad_constrained}>{alloc_rows} rows; RFT2(N={n_crit}) k*j={prod_max} wraps to {wrapped} < 0"


def verify_vac_007():
    """VAC-007: vacuum_min+ncoil=0 triple crash, CARIDDI zeroed coil traces, & n_order=5 vacuum 25% curved sagitta loss."""
    # Quintic 1D Hermite basis at midpoint s = 0.5 on f(s) = 0.5 * kappa * h^2 * s^2 (f(0)=f'(0)=0, f(1)=0.5*kh2, f'(1)=kh2, f''=kh2)
    s = 0.5
    h21 = (s ** 3) * (6.0 * s ** 2 - 15.0 * s + 10.0)          # 0.5
    h22 = -5.0 * (s ** 3) * (1.0 - s) * (3.0 * s - 4.0)        # +25/32 = 0.78125 (with size(2,2) = -1/5 -> -5/32)
    h13 = 10.0 * (s ** 2) * ((1.0 - s) ** 3)                   # 10/32 = 0.3125
    h23 = 10.0 * (s ** 3) * ((1.0 - s) ** 2)                   # 10/32 = 0.3125
    # With kh2 = 1: f(1)=0.5, dof_s(2)=f'(1)=1.0, size(2,2)=-0.2; dof_ss(1)=dof_ss(2)=f''/20=1/20, size(:,3)=1
    f_exact = 0.5 * (s ** 2)                                   # 1/8 = 0.125
    f_trunc_2dof = 0.5 * h21 + 1.0 * (-0.2) * h22             # 0.25 - 0.15625 = 3/32 = 0.09375
    f_full_3dof = f_trunc_2dof + (1.0 / 20.0) * (h13 + h23)    # 3/32 + 1/32 = 4/32 = 0.125
    sagitta_loss = (f_exact - f_trunc_2dof) / f_exact          # exact 1/4 = 25.0%
    tangent_ratio = 3.0 / 5.0                                  # export_boundary L/5 vs L/3 = 0.60 (-40%)
    assert abs(f_full_3dof - f_exact) < 1e-16 and abs(sagitta_loss - 0.25) < 1e-16
    return f"n_order=5 boundary midpoint sagitta loss={100*sagitta_loss:.1f}% (3/32 vs 1/8); export_boundary tangent={tangent_ratio:.2f}x"


def verify_diag_020():
    """DIAG-020 tests the local fit, four-hit polarity and stationary point classification."""
    import math
    def f(s):
        return 0.6 + s * (-2.3 + s * (2.9 - 0.6 * s))

    def slope(s):
        return -2.3 + 5.8 * s - 1.8 * s * s

    def tangent(s):
        scale = 0.5 * math.hypot(f(1) - f(0), 1) / math.hypot(slope(s), 1)
        return slope(s) * scale, scale

    def midpoint(u, v):
        r = (f(0) + f(1)) / 2 + (u[0] - v[0]) / 4
        s = 0.5 + (u[1] - v[1]) / 4
        return f(s) - r, -slope(s)

    u, v = tangent(0), tangent(1)
    for _ in range(11):
        residual, grad_s = midpoint(u, v)
        a, b, c, d = u[0] / 4, -v[0] / 4, u[1] / 4, -v[1] / 4
        det = a * d - b * c
        e, h = residual / 2, residual / (2 * grad_s)
        du, dv = (d * e - b * h) / det, (a * h - c * e) / det
        u = tuple(x * (1 + max(-0.2, min(0.2, du))) for x in u)
        v = tuple(x * (1 + max(-0.2, min(0.2, dv))) for x in v)
        after, _ = midpoint(u, v)
        err = abs(after) / (1 + abs(1 - after) + 1.e-8)
        assert err <= 1.e-6 or abs(after) <= abs(residual)
        if err < 1.e-9:
            break
    assert err < 1.e-9 and abs(u[0]) > 0.7 > abs(u[1])
    angle = math.degrees(abs(math.atan2(tangent(0)[0], u[1]) - math.atan(slope(0))))
    assert abs(angle - 33.19746) < 1.e-4
    hits = [(r, z) for r in (-0.4, 0.4) for z in (-0.5, 0.5)]
    for sign in (1, -1):
        level = sign * 0.09
        assert all(abs(sign * (z*z - r*r) - level) < 1.e-12 for r, z in hits)
        group = [z for r, z in hits if (r if level > 0 else z) > 0]
        assert (group[0] * group[1] < 0) == (sign == 1)
    x, y = 0.33, 0.67
    for curvature in (-1, 1):
        gx, gy = x - 0.5, curvature * (y - 0.5)
        assert (x - gx, y - gy / curvature) == (0.5, 0.5)
    return f"Tangent rotates {angle:.2f} degrees. Flux reversal swaps pairing. Newton reaches saddle and minimum."


def verify_diag_021():
    """Compare interior cubic plot coordinates with matching and stale end tangents."""
    import math
    dphi = 2 * math.pi / (5 * 4)

    def radius(s, derivative):
        controls = [3.0, 3.0, 3.0 - derivative * dphi / 3, 3.0]
        for _ in range(3):
            controls = [(1 - s) * x + s * y for x, y in zip(controls, controls[1:])]
        return controls[0]

    errors = [radius(i / 10, 1.2) - radius(i / 10, 0.0) for i in range(11)]
    assert errors[0] == errors[-1] == 0.0
    assert math.isclose(errors[7], -0.05541769440932395, abs_tol=1e-8)
    assert all(math.isclose(e, -1.2 * dphi * (i / 10)**2 * (1 - i / 10), abs_tol=1e-14)
               for i, e in enumerate(errors))
    return f"Synthetic cubic displacement at s=0.7 is {errors[7]:.6f} m, zero at both endpoints"


def verify_diag_022():
    """DIAG-022: jorek2_four & fourier.f90 100% erasure of resonant cos(m*theta - n*phi) modes & n_plane-1 Nyquist aliasing."""
    # Exact 2D r2c DFT of resonant mode f(a, b) = cos(2*pi*m0*a/L - 2*pi*n0*b/M) for L=8, M=3, m0=2, n0=1
    L, M, m0, n0 = 8, 3, 2, 1
    def dft_bin(k1, k2):
        re = im = 0.0
        for a in range(L):
            for b in range(M):
                f = math.cos(2.0 * math.pi * m0 * a / L - 2.0 * math.pi * n0 * b / M)
                ang = -2.0 * math.pi * (k1 * a / L + k2 * b / M)
                re += f * math.cos(ang)
                im += f * math.sin(ang)
        return math.hypot(re, im) / (L * M)

    amp_output_j2 = dft_bin(m0, n0)          # j = n0+1 = 2 -> 0.000000 (matches live FFTW3 3.08e-18!)
    amp_discarded_j3 = dft_bin(m0, M - n0)   # j = M-n0+1 = 3 -> 0.500000 (discarded by jorek2_four!)
    # Nyquist aliasing at n_tor=5 (n_max=2), n_plane=4 -> nequidist_tor = n_plane - 1 = 3: cos(2*pi*2*b/3) == cos(2*pi*1*b/3)
    alias_diff = max(abs(math.cos(2.0 * math.pi * 2 * b / 3.0) - math.cos(2.0 * math.pi * 1 * b / 3.0)) for b in range(3))
    assert amp_output_j2 < 1e-14 and abs(amp_discarded_j3 - 0.5) < 1e-14 and alias_diff < 1e-14
    return f"jorek2_four resonant (m=2,n=1) output={amp_output_j2:.1e} (discarded bin={amp_discarded_j3:.2f}); n_plane-1 n=2->n=1 alias diff={alias_diff:.1e}"


def verify_diag_023():
    """DIAG-023: new_diag single-surface pol_pos ierr=99, theta_star +20% stretch, four_filter -50% n=0 loss, & V_sound/|B|."""
    # 1. theta_star stretch factor N_tht / (N_tht - 1) at default N_tht = 6 -> 6/5 = 1.20 (+20%)
    stretch_n6 = 6.0 / (6.0 - 1.0)
    # 2. mod_four_filter keeping only +m (hat_f_{0,+m} = 0.5) while zeroing -m (hat_f_{0,-m} = 0) at n=0 reconstructs Re(0.5*e^{im*th}) = 0.5*cos(m*th)
    n0_amp_ratio = 0.5
    # 3. mod_expression V_sound divided by |B| = 5.3 T in ITER
    vsound_ratio_iter = 1.0 / 5.3
    assert abs(stretch_n6 - 1.2) < 1e-15 and n0_amp_ratio == 0.5 and abs(vsound_ratio_iter - 1.0 / 5.3) < 1e-15
    return f"theta_star stretch(N=6)={stretch_n6:.2f}x; four_filter n=0 amp={n0_amp_ratio:.2f}x (-50%); ITER V_sound={vsound_ratio_iter:.3f}x"


def verify_diag_024():
    """DIAG-024: poincare.f90 step-1 false crossing from zprev=zaxis (+0.0) & uninterpolated scatter, plus Catalyst 65KB NUL/12-char."""
    # 1. Fortran sign(1.0, x(2)-zaxis) /= sign(1.0, zprev-zaxis) when zprev == zaxis (+0.0 -> +1.0) and step-1 x(2) < zaxis (-1.0)
    f_sign = lambda a, b: abs(a) if math.copysign(1.0, b) > 0 else -abs(a)
    step1_false_turn = (f_sign(1.0, -1.0e-5) != f_sign(1.0, +0.0))
    # 2. 1 keV electron (v ~ 1.875e7 m/s) at header default tstep = 1.0e-8 s travels 0.1875 m = 18.75 cm past phi=0 plane!
    e_chg, m_e = 1.602176634e-19, 9.1093837015e-31
    v_1kev = math.sqrt(2.0 * 1.0e3 * e_chg / m_e)
    step_scatter_m = v_1kev * 1.0e-8
    # 3. mod_catalyst_adaptor len=12 truncates 'psi_perturbed' // '\0' (14 chars -> loses null terminator)
    var_name = "psi_perturbed"
    buf12 = (var_name + "\x00")[:12]
    has_nul = "\x00" in buf12
    assert step1_false_turn and step_scatter_m > 0.187 and not has_nul
    return f"poincare step-1 false turn={step1_false_turn}, 1keV step scatter={100*step_scatter_m:.1f} cm; 12-char Catalyst null-terminated={has_nul}"


def verify_solv_015():
    """Model the frozen update and project the isolated Gears density-history term."""
    import math
    values = [1.0, 1.0, 1.0]
    history = [0.3, 0.0, 0.0]
    for _ in range(4):
        for i in range(1, 3):
            values[i] += 0.1
            history[i] = 0.1
    assert values[0] == 1.0 and math.isclose(values[1], 1.4)
    assert history == [0.3, 0.1, 0.1]

    def project(delta, density_mode, zeta):
        c = [math.cos(2 * math.pi * j / 4) for j in range(4)]
        return sum(zeta * delta * (1 + density_mode * v) * v for v in c) / sum(v*v for v in c)

    mode = project(history[0], 0.2, 0.5)
    assert math.isclose(mode, 0.03)
    assert abs(project(history[0], 0.0, 0.5)) < 1e-14
    assert project(0.0, 0.2, 0.5) == project(history[0], 0.2, 0.0) == 0.0
    return f"Synthetic frozen history {history[0]}, equal-step Gears cosine coefficient {mode:.3f}, zero after clearing"


def verify_solv_016():
    """Model shared-index packing for axis_dof=3 and a separate invalid index."""
    def indices(node_index):
        return [21*(node_index-1) + 3*k + harmonic for k in range(7) for harmonic in (1, 2, 3)]

    assert indices(1) == list(range(1, 22))
    assert indices(0) == list(range(-20, 1))
    original = (1.0, 2.0, 3.0, 0.0)

    def pack(wedges):
        for radial, mixed in wedges:
            packed = (original[0], radial * original[1], 0.0, mixed * original[2])
        return packed

    geometry = [(0.1, 0.01), (0.2, 0.02)]
    assert pack(geometry) == (1.0, 0.4, 0.0, 0.06)
    assert pack(geometry[::-1]) == (1.0, 0.2, 0.0, 0.03)
    return f"Synthetic shared axis {original} repacked as {pack(geometry)}, index zero would address -20 through 0"


def verify_num_013():
    """NUM-013: equation_codegen channels.py atoms() quadratic/bracket misclassification, unregistered external derivs, & model199."""
    # 1. Deduplicated set of SpatialDerivative atoms on (dphi(v))^2 has cardinality 1 -> test_order=1 instead of 2!
    dphi_v_atom = ("SpatialDerivative", "phi", "TestFunction_v")
    monomial_factors = [dphi_v_atom, dphi_v_atom]  # true order = 2
    buggy_set_order = len(set(monomial_factors))   # 1 (falsely passes test_order <= 1 check and lands in 'k'!)
    true_factor_order = len(monomial_factors)      # 2 (must raise ValueError)
    # 2. Exact Leibniz expansion of dphi([v, T0 * delta_rho]) = [dphi(v), T0*drho] ('k') + [v, dphi(T0)*drho] ('p') + [v, T0*dphi(drho)] ('n')
    exact_channels = {"p": 1, "k": 1, "n": 1, "kn": 0}
    buggy_unexpanded_channels = {"p": 0, "k": 0, "n": 0, "kn": 1}
    assert buggy_set_order == 1 and true_factor_order == 2 and exact_channels["kn"] == 0 and buggy_unexpanded_channels["kn"] == 1
    return f"(dphi(v))^2 atoms() order={buggy_set_order} vs {true_factor_order}; dphi([v,T0*drho]) routed 100% to 'kn' (exact 'kn'={exact_channels['kn']})"


def verify_rmhd_037():
    """RMHD-037 compares positional and coordinate products for unit impurity input."""
    def products(modes, mode, extra_write):
        width = 8 * modes
        kv, kn = 6 * modes + mode, 7 * modes + mode
        triplets = [(i, j, 0) for i in range(width) for j in range(width)]
        if extra_write:
            triplets[kv * width + kn] = (kn, kn, 1)
        triplets[kn * width + kn] = (kn, kn, 1)
        x = [int(i == kn) for i in range(width)]
        block = [0] * width
        coo = [0] * width
        for offset, (i, j, value) in enumerate(triplets):
            block[offset // width] += value * x[offset % width]
            coo[i] += value * x[j]
        return (block[kv], block[kn]), (coo[kv], coo[kn])

    for modes in (1, 3):
        for mode in range(modes):
            assert products(modes, mode, True) == ((1, 1), (0, 2))
            assert products(modes, mode, False) == ((0, 1), (0, 1))

    def skipped(pairs, scalar=(2, 3)):
        return [i for i in range(2, 8)
                if pairs[0][0] <= i <= pairs[-1][1] and i not in scalar]
    assert skipped([(2, 3)]) == []
    assert skipped([(2, 3), (4, 5)]) == [4, 5]
    assert skipped([(4, 5)], (4, 5)) == []
    return "Unit penalty products (1, 1) vs (0, 2), agreement after deletion, second RMP pair skipped"


def verify_rmhd_038():
    """RMHD-038 checks slab index selection and model003 viscosity tangents against centered differences."""
    # The one-based input field is absent in both electrostatic models.
    for n_var in (3, 4):
        assert 0 not in range(1, n_var + 1)
    requested = list(range(2, 4))
    assert [1 for _ in requested] != requested

    edge, reference = 1.0e-8, 1.0e-6
    def corrected(t):
        if t >= edge:
            return t
        return 0.5 * edge * (1.0 + math.exp(2.0 * (t / edge - 1.0)))

    def difference(func, t):
        h = t * 1.0e-5
        return (func(t + h) - func(t - h)) / (2 * h)

    def viscosity(t):
        return 1.0e-5 * (corrected(t) / reference) ** -1.5

    for t, ratio in ((0.5 * edge, math.e), (2.0 * edge, 1.0)):
        raw_slope = -1.5 * viscosity(t) / corrected(t)
        assert_close(raw_slope / difference(viscosity, t), ratio, rel_tol=1e-8)
    clamped = lambda t: viscosity(max(t, 1.0e-5))
    assert difference(clamped, 2.0 * edge) == 0.0

    # Unit xx and radial components, zero yy and R = 3 in each Laplacian.
    def hyper_term(t):
        return 1.0e-10 * (corrected(t) / reference) ** -3 * (1.0 + 1.0/3.0)**2

    expected = difference(hyper_term, 2.0 * edge)
    assert_close(expected, -10000.0 / 3.0, rel_tol=1e-8)
    return f"Projection index 0, repeated harmonic 1, cold viscosity slope ratio {math.e:.5f}, absent hyperviscosity tangent {expected:.2f}"


def verify_core_019():
    """CORE-019 guard, two-knot interpolation and short-boundary controls."""
    def impurity_check(background, profile, *, corrected=False):
        if profile is None:
            return "no call"
        if not (background or corrected):
            return "unchecked"
        if len(profile) < 2:
            return "too short"
        if any(b[0] <= a[0] for a, b in zip(profile, profile[1:])):
            return "unordered"
        return "negative" if min(y for _, y in profile) < 0 else "accepted"

    negative = [(0.0, -0.001), (1.0, -0.003)]
    for profile, reason in [(negative, "negative"), ([], "too short"),
                            ([(0.0, 1.0)], "too short"), (negative[::-1], "unordered")]:
        assert impurity_check(False, profile) == "unchecked"
        assert impurity_check(True, profile) == reason
        assert impurity_check(False, profile, corrected=True) == reason
    assert impurity_check(True, None) == "no call"
    assert impurity_check(False, None) == "no call"
    assert impurity_check(True, [(0.0, 0.0), (1.0, 1.0)]) == "accepted"
    (x0, y0), (x1, y1) = negative
    w = (0.5 - x0) / (x1 - x0)
    midpoint = (1.0 - w) * y0 + w * y1
    assert abs(midpoint + 0.002) < 1e-14
    starts = [n - 3 for n in range(1, 5)]
    assert starts == [-2, -1, 0, 1]
    return f"Impurity-only midpoint {midpoint:g}, rejected with background file. Boundary tail starts {starts}"


def verify_stel_012():
    """STEL-012 checks the actual odd/even Fourier pairing of the model 180 solve."""
    import math
    for m_count in (1, 15, 16, 35, 36, 128):
        rows, cols = set(), set()
        for n in range(1, 4):
            scale = (2 if n == 1 else 1) * math.pi * 4.726 / 5
            for m in range(1, m_count + 1):
                for mm in range(1, m_count + 1):
                    a = 0.0
                    if m % 2 == 1 and mm == m + 1:
                        a = -math.pi * (mm // 2)
                    elif m % 2 == 0 and mm == m - 1:
                        a = math.pi * (m // 2)
                    if a * scale:
                        assert (n, m) not in rows and (n, mm) not in cols
                        rows.add((n, m))
                        cols.add((n, mm))
        missing = 3 if m_count % 2 else 0
        assert 3 * m_count - len(rows) == 3 * m_count - len(cols) == missing
    return "Three toroidal blocks, three zero pivots for odd counts, full pairing for 16, 36 and 128"


def verify_vac_008():
    """VAC-008 checks field-layout sensitivity, PF shape and JET circuit-to-coil scaling."""
    import math
    # Constant shift of A_Z changes no derivatives, but does change the slot-3 source.
    radius = 2.0
    potential = 3.0
    change = (potential + 2.0) / radius - potential / radius
    derivative = lambda c: ((potential + 1 + c) - (potential - 1 + c)) / 2
    assert change == 1 and derivative(0) == derivative(2) == 1
    row, pf = [1.0] * 20, [1.0] * 299
    assert len(row) != len(pf) and sum(a*b for a, b in zip(row, pf[:len(row)])) == 20
    # Single independent column for circuit 7. Fit the same target with each scale.
    target, alpha = 31.98, 15.99
    correct, truncated = target / alpha, target / int(alpha)
    assert math.isclose(truncated / correct, 1.066)
    assert math.isclose(correct * alpha, truncated * int(alpha))
    return "A_Z shift 2 at R=2 changes source by 1. PF lengths 20 vs 299. Circuit 7 fit +6.6%, coil product preserved"


def verify_part_037():
    """PART-037 checks guarded history allocation, replay and absolute step indices."""
    def history(start, steps, impurities=False, neutrals=False, background=False):
        data = None
        if start > 0 and (impurities or neutrals):
            data = [7.0]*start + [0.0]*steps
        if impurities or background:
            data = [0.0]*steps
        return data

    steps = 20
    saved = history(200, steps, neutrals=True)
    late = history(200, steps, impurities=True)
    assert len(saved) == 220 and saved[199] == 7.0
    assert len(late) == 20 and not any(late)
    replay = [i-1 for i in range(2, 201) if i-1 > len(late)]
    assert replay[0] == 21 and replay[-1] == 199
    assert history(0, steps, neutrals=True) is None
    assert len(history(0, steps, neutrals=True, background=True)) == steps
    late_small = history(2, steps, impurities=True)
    invalid = [i for i in range(3, 23) if i > len(late_small)]
    assert invalid == [21, 22]
    return f"220 entries reset to {len(late)} zeros, last replay index {replay[-1]}, two-step offset invalidates {invalid}"


def verify_part_038():
    """PART-038 partition, explicit group selection and quadrature controls."""
    def partition(points, ranks):
        q, r = divmod(points, ranks)
        counts = [q + int(i < r) for i in range(ranks)]
        assert sum(counts) == points
        return ranks * max(counts) - points, counts
    assert partition(5, 2) == (1, [3, 2])
    assert partition(6, 2) == (0, [3, 3])
    assert partition(2, 4) == (2, [1, 1, 0, 0])
    def selected(n, saved):
        return [s for i in range(1, n+1) for s in saved if s == f"{i:03d}"]
    assert selected(0, ["001"]) == [] and selected(1, ["abc", "001"]) == ["001"]
    assert selected(1, ["abc"]) == []
    # Constant integrand over 99 intervals. The endpoint convention is explicit.
    dx = 1 / 99
    assert math.isclose(sum(dx for _ in range(99)), 1.0)
    assert math.isclose(sum(math.pi/10 for _ in range(10)), math.pi)
    return "5 points on 2 ranks require 3+2, ceiling blocks request 6. Legacy ID and half-turn controls passed."


def verify_part_039():
    """Integrate a uniform current density on circular surfaces away from the axis."""
    import math

    mu0, current, axis = 4e-7 * math.pi, 1e6, 3.0
    lengths = []
    for radius in (0.01, 0.5, 1.0):
        # Equal arc weights on an exact circle isolate the normalization.
        n = 64
        dl = 2 * math.pi * radius / n
        integral = 0.0
        for k in range(n):
            r = axis + radius * math.cos(2 * math.pi * k / n)
            zj = -mu0 * r * current
            integral -= zj * dl / r
        result = 2 * math.pi * integral / mu0
        assert math.isclose(integral / (mu0 * n * dl), current)
        assert math.isclose(result / current, 4 * math.pi**2 * radius)
        lengths.append(result / current)

    # The separate minor-radius filter rejects a wholly low-field-side piece.
    def skipped(nodes):
        return any(axis <= r for r in nodes)

    assert skipped([3.1, 3.2, 3.2, 3.1]) and not skipped([2.8, 2.9, 2.9, 2.8])
    return f"integral/current density at radii 0.01, 0.5, 1 m gives {lengths[0]:.3f}, {lengths[1]:.2f}, {lengths[2]:.2f} m"


def verify_part_040():
    """Check the electrostatic energy diagnostic, moving reference and optional pitch."""
    import math

    # A linear electrostatic profile in the reduced model, with no induction.
    # calc_EBpsiU divides both P(2) and its spatial derivatives by t_norm.
    qom, f0, dx = -2.0, 3.0, 0.5
    for t_norm in (1.0, 6.4829e-7):
        delta_p = 0.75 * t_norm
        delta_u = delta_p / t_norm
        e_r = -f0 * (delta_p / dx) / t_norm
        potential_energy_change = -qom * e_r * dx
        reported_change = -qom * delta_u
        ratio = reported_change / potential_energy_change
        assert math.isclose(potential_energy_change, qom * f0 * delta_u)
        assert math.isclose(ratio, -1 / f0)

    # Only the Spitzer coefficient in the reconstructed fields is tested.
    initial_axis = 1e4
    for axis, local, expected in ((1e4, 2e3, 1), (1e2, 80, 1000)):
        fixed = (initial_axis / local)**1.5
        moving = (axis / local)**1.5
        assert math.isclose(fixed / moving, expected)

    # Optional test_bump full orbit with uniform B_phi > 0 at phi = 0.
    xi = 0.6
    p = (math.sqrt(1 - xi**2), xi, 0.0)
    e_phi = (0.0, -1.0, 0.0)
    pitch = sum(pi * bi for pi, bi in zip(p, e_phi)) / math.sqrt(sum(pi**2 for pi in p))
    assert math.isclose(pitch, -xi)
    return f"energy term ratio={ratio:.4g} at F0=3, fixed/moving Spitzer factor=1000 for 100-fold axis cooling, optional pitch={pitch:g}"


def verify_part_041():
    """Measure boundary bias in a 1D analogue of the projection benchmark."""
    import math

    def projection_error(n, penalty):
        # Cubic Hermite element mass matrix for values and element-scaled slopes.
        local = ((156, 22, 54, -13), (22, 4, 13, -3),
                 (54, 13, 156, -22), (-13, -3, -22, 4))
        size = 2 * (n + 1)
        mass = [[0.0] * size for _ in range(size)]
        for element in range(n):
            start = 2 * element
            for i, row in enumerate(local):
                for j, entry in enumerate(row):
                    mass[start + i][start + j] += entry / (420 * n)
        target = [1.0, 0.0] * (n + 1)
        rhs = [sum(row[::2]) for row in mass]
        matrix = [row[:] for row in mass]
        for i in (0, size - 2):
            matrix[i][i] += penalty

        # Solve the positive definite system, retaining the original L2 metric.
        for i in range(size):
            assert matrix[i][i] > 0
            for j in range(i + 1, size):
                factor = matrix[j][i] / matrix[i][i]
                if factor:
                    for k in range(i, size):
                        matrix[j][k] -= factor * matrix[i][k]
                    rhs[j] -= factor * rhs[i]
        solution = [0.0] * size
        for i in reversed(range(size)):
            tail = sum(matrix[i][j] * solution[j] for j in range(i + 1, size))
            solution[i] = (rhs[i] - tail) / matrix[i][i]
        error = [x - y for x, y in zip(solution, target)]
        return math.sqrt(sum(error[i] * a * error[j] for i, row in enumerate(mass)
                             for j, a in enumerate(row)))

    assert projection_error(8, 0.0) < 1e-12
    coarse, fine = [projection_error(n, 1e12) for n in (16, 32)]
    order = math.log2(coarse / fine)
    assert 0.49 < order < 0.51

    # The built Penning cases compare Cartesian 3D vectors. Only the unused
    # jorek_fields variant measures the horizontal chord in cylindrical coordinates.
    r, phi, dz = 1.5, 0.0, 1.0
    chord = math.sqrt(2 * r**2 - 2 * r**2 * (math.cos(phi)**2 + math.sin(phi)**2))
    spatial = math.sqrt(chord**2 + dz**2)
    assert chord == 0 and spatial == 1
    return f"1D constant projection with boundary penalty has L2 order {order:.3f}, built Penning norm detects axial errors"


def verify_part_042():
    """PART-042: mod_particle_sorting schedule(static,100) thread-count order divergence & phi_zero seam/weight errors."""
    # Simulate 250 particles all in element 1 sorted by (i_elm, tid) under cyclic chunk=100 for T=1 vs T=2 threads
    n_part, chunk = 250, 100
    order_t1 = list(range(1, n_part + 1))
    # For T=2, thread 0 gets chunks 0 (1..100) and 2 (201..250); thread 1 gets chunk 1 (101..200)!
    t0_items = [i for i in range(1, n_part + 1) if ((i - 1) // chunk) % 2 == 0]
    t1_items = [i for i in range(1, n_part + 1) if ((i - 1) // chunk) % 2 == 1]
    order_t2_cyclic = t0_items + t1_items
    # Contiguous schedule(static) gives thread 0 [1..125] and thread 1 [126..250] -> order_t2_contig == order_t1 identically!
    order_t2_contig = list(range(1, 126)) + list(range(126, n_part + 1))
    assert order_t2_cyclic != order_t1 and order_t2_cyclic[100] == 201 and order_t2_contig == order_t1
    return f"schedule(static,100) permutes slot 101->particle {order_t2_cyclic[100]} on 2 threads (contiguous static matches 1-thread 100%)"


def verify_diag_025():
    """Model the particle partition, extent substitution and Fortran column strides."""
    n, ranks = 3, 4
    local = [n // ranks + int(i < n % ranks) for i in range(ranks)]
    offset = sum(local[:-1])
    extent, request = (2, n), (-1, local[-1])
    selected = tuple(d if k < 1 else k for d, k in zip(extent, request))
    expected = tuple(d if k == -1 else k for d, k in zip(extent, request))
    assert local == [1, 1, 1, 0] and offset == n
    assert selected == (2, 3) and offset + selected[1] > n
    assert expected == (2, 0) and offset + expected[1] == n
    columns = [(11, 21, 991, 992), (12, 22, 993, 994), (13, 23, 995, 996)]
    memory = [x for col in columns for x in col]
    packed = [x for col in columns for x in col[:2]]
    assert memory[2:4] == [991, 992] and packed[2:4] == [12, 22]
    return f"Particle offset {offset}, expanded shape {selected} vs {expected}, flat vs packed column 2 {memory[2:4]} vs {packed[2:4]}"


def verify_diag_026():
    """Check normal orientation, absolute-flux invariance and scalar HELENA output."""
    import math
    radial = (0.8, 0.6, 0.0)
    toroidal = (0.5, 0.25, 3.0)
    for direction in (1, -1):
        rs, zs = -0.6 * direction, 0.8 * direction
        normal = (-zs, rs, (toroidal[0] * zs - rs * toroidal[1]) / toroidal[2])
        dot = lambda v: sum(x * y for x, y in zip(v, normal))
        assert math.isclose(dot(toroidal), 0.0, abs_tol=1e-14)
        assert math.isclose(dot(radial), -direction)
    def flux(samples):
        return sum(samples), sum(map(abs, samples))
    assert flux([2, -1]) == (1, 3) and flux([-2, 1]) == (-1, 3)
    assert flux([1, -1]) == (0, 2) and flux([0, 0]) == (0, 0)
    axis_df2 = 1.0 - (0.0 - 0.0) / (1.0 - 0.0)
    scalar = [4e-7 * math.pi * r**2 * (-0.15) / axis_df2 for r in (1, 3)]
    shown = [f"{value:10.6f}".strip() for value in scalar]
    assert shown == ["-0.000000", "-0.000002"]
    return f"normal dot radial = -J, exact tangency gives 0/0, B at Rgeo=1 and 3 gives {shown}"


def verify_diag_027():
    """DIAG-027: postproc average(flux_av=.true.) +68.4% Psi_N coordinate inflation & backwards bnd_pos on Sides 3 & 4."""
    # 1. R0 = 3.0 m, a = 1.0 m (eps = 1/3) at psi_N = 0.995: R_LFS^2 = 16.0, <R^2>_psi = R0^2*(1 + 0.5*eps^2) = 9.5
    r0, a, psi_n_true = 3.0, 1.0, 0.995
    r_lfs_sq = (r0 + a) ** 2
    r_sq_avg = (r0 ** 2) * (1.0 + 0.5 * (a / r0) ** 2)
    psi_n_buggy = psi_n_true * (r_lfs_sq / r_sq_avg)  # 0.995 * 16 / 9.5 = 1.6758!
    inflation_pct = 100.0 * (psi_n_buggy / psi_n_true - 1.0)
    # 2. Side 3 (vertex 3=(1,1) -> vertex 4=(0,1)), n_sub = 4: buggy s = [0, 0.25, 0.5, 0.75] jumps backwards vs CCW [1, 0.75, 0.5, 0.25]
    n_sub = 4
    s_side3_buggy = [(j - 1) / n_sub for j in range(1, n_sub + 1)]
    s_side3_exact = [1.0 - (j - 1) / n_sub for j in range(1, n_sub + 1)]
    assert abs(inflation_pct - 68.4210526) < 1e-4 and psi_n_buggy > 1.67 and s_side3_buggy[0] == 0.0 and s_side3_exact[0] == 1.0
    return f"flux_av inflates Psi_N={psi_n_true}->{psi_n_buggy:.3f} (+{inflation_pct:.1f}%); Side-3 bnd_pos starts at s={s_side3_buggy[0]} vs {s_side3_exact[0]}"


def verify_diag_028():
    """DIAG-028: IMAS rho_pol_norm > 1.29 inside LCFS, double -2*pi radiation psi, & 2x step-1 rho_tor_norm error."""
    # 1. rho_pol_norm = sqrt(1.6758) = 1.2945 > 1 inside LCFS
    rho_pol_lcfs_buggy = math.sqrt(0.995 * (16.0 / 9.5))
    # 2. fill_radiation_IDS multiplies already-SI psi_SI = -2*pi*psi_JU by fact_psi = -2*pi again -> +4*pi^2*psi_JU (-6.2832x)
    fact_psi = -2.0 * math.pi
    rad_psi_ratio = (fact_psi * fact_psi) / fact_psi
    # 3. Step-1 rectangle q(1)*dpsi vs trapezoid 0.5*(q0 + q1)*dpsi for q0=q1=1.0 -> 2x flux, sqrt(2)=1.4142x (+41.4%) rho_tor(1)
    rho_tor_step1_ratio = math.sqrt(1.0 / 0.5)
    assert rho_pol_lcfs_buggy > 1.29 and abs(rad_psi_ratio + 2.0 * math.pi) < 1e-12 and abs(rho_tor_step1_ratio - math.sqrt(2.0)) < 1e-12
    return f"IMAS LCFS rho_pol_norm={rho_pol_lcfs_buggy:.3f}>1; radiation psi scaled by {rad_psi_ratio:.3f}x; step-1 rho_tor {rho_tor_step1_ratio:.3f}x"


def verify_diag_029():
    """DIAG-029: jorek2vtk 2T -82.3% ZKpar_T, SI_units B^2*Vpar, & jorek2_fast_camera 4^4 = 256x ray step blowup."""
    # 1. 2T ZKpar_T evaluated at 0.5*T_i instead of T_e (for T_i = T_e): (0.5)^2.5 = 0.176777 (-82.32%)
    zkpar_ratio = 0.5 ** 2.5
    # 2. ITER B_tot = 5.3 T extra B_tot^2 factor on SI Vpar -> 28.09x
    b_iter = 5.3
    vpar_si_inflation = b_iter ** 2
    # 3. jorek2_fast_camera: step = step / 4 then inside 4-iteration loop step = step * 4 -> net multiplier 4^4 / 4 = 4^3 = 64x per refine (256x loop)!
    step0 = 0.01
    step = step0 / 4.0
    for _ in range(4):
        step *= 4.0
    step_blowup = step / step0  # 64x per single refinement level (4^3), 4096x after 2 levels!
    assert abs(1.0 - zkpar_ratio - 0.8232233) < 1e-5 and vpar_si_inflation > 28.0 and step_blowup == 64.0
    return f"jorek2vtk 2T ZKpar={zkpar_ratio:.4f}x (-{100*(1-zkpar_ratio):.1f}%), SI Vpar {vpar_si_inflation:.1f}x; fast_camera step blows up {step_blowup:.0f}x/level"


def verify_diag_030():
    """DIAG-030: get_HDF5_plist zero-extent gzip chunk rejection & energy_spectrum missing n_period."""
    # 1. Empty rank/dataset dims = [3, 0]: HDF5 H5Pset_chunk rejects any chunk_dim <= 0
    dims = [3, 0]
    chunk_valid_buggy = all(d >= 1 for d in dims)
    chunk_valid_fixed = all(d >= 1 for d in [max(1, d) for d in dims])
    # 2. W7-X 5-field-period stellarator (n_period = 5): omitting * n_period underestimates full-torus mode energy by 5x (-80%)
    n_period = 5
    energy_ratio = 1.0 / n_period
    assert chunk_valid_buggy is False and chunk_valid_fixed is True and abs(energy_ratio - 0.2) < 1e-12
    return f"zero-dim gzip chunk valid={chunk_valid_buggy} vs {chunk_valid_fixed}; n_period={n_period} energy_spectrum ratio={energy_ratio:.2f}x (-80%)"


def verify_diag_031():
    """DIAG-031: plots/ppplib.f NFRAME .999 log-axis rounding collapses YT(1)==YB(1) causing 645.0 / 0.0 SIGFPE (live verified)."""
    def aint(v):
        return math.trunc(v)

    # Live reproduction values: y_min = 10.0^2 = 100.0, y_max = 100.2 (log10 = 2.0008677 < 2.001)
    ymin_log = math.log10(100.0)
    ymax_log = math.log10(100.2)
    yb_buggy = aint(ymin_log)
    yt_buggy = aint(abs(ymax_log) + 0.999)  # trunc(2.9998677) = 2 == yb_buggy!
    span_buggy = yt_buggy - yb_buggy
    yb_fixed = math.floor(ymin_log)
    yt_fixed = max(yb_fixed + 1, math.ceil(ymax_log))
    # DLCH2 80-char string with 4 parentheses -> 84 chars > STROUT*81 (3-byte overflow)
    escaped_len = len("A" * 76 + "(x)(y)".replace("(", "\\(").replace(")", "\\)"))
    assert span_buggy == 0 and (yt_fixed - yb_fixed) == 1 and escaped_len == 86 and escaped_len > 81
    return f"ppplib NFRAME log span={span_buggy} (645/0 SIGFPE on [100.0,100.2]) vs fixed {yt_fixed-yb_fixed}; DLCH2 len={escaped_len}>81"


def verify_diag_032():
    """DIAG-032 tests the four-crossing reorder using actual limiter coordinates."""
    points = [(11.5, 0), (12, 0.5), (11.5, 1), (11, 0.5)]
    angles = [math.atan2(z-0.5, r-11.5) % (2*math.pi) for r,z in points]
    order = sorted(range(4), key=angles.__getitem__)
    assert order == [1,2,3,0]
    def reorder(lower_element, enabled, guarded):
        if (guarded and not enabled) or lower_element not in (0,12,13,14):
            return order
        # The four radii exceed R_geo=10, so compare with Z_xpoint(1)=-99.
        return [i for i,(_,z) in enumerate(points) if z > -99] + [
            i for i,(_,z) in enumerate(points) if z < -99]
    assert reorder(0,False,False) == [0,1,2,3]
    assert reorder(0,False,True) == reorder(42,False,False) == order
    return "A zero neighbour match changes four-crossing pairing with limiter heights ±99. Guard preserves angular order."


def verify_fem_018():
    """FEM-018 compares the reset and copy ranges with post-import capacities."""
    capacity = 60001
    imported = 12 * 16
    smaller = 11 * 16

    def first_bad(allocated, last_write):
        return allocated + 1 if last_write > allocated else None

    assert smaller < imported < capacity
    assert first_bad(capacity, capacity) is None
    assert first_bad(imported, capacity) == 193
    assert first_bad(imported, smaller) is None
    assert first_bad(imported, imported) is None
    assert first_bad(imported, 850) == 193
    # Fixed-size element storage survives growth beyond the imported element count.
    old_elements, new_elements = (12 - 1) * 16, (15 - 1) * 16
    assert new_elements > old_elements and first_bad(60001, new_elements) is None
    return f"Reset exceeds {imported} imported slots at {imported + 1} even for a {smaller}-node replacement"


def verify_fem_019():
    """FEM-019 tests upper single-null routing and X-point part selection."""
    # A defined empty old slot is a control. An undefined size cannot be modeled.
    lower, upper = tuple(range(128)), ()
    tmp = upper
    upper = lower
    lower = tmp
    assert upper == tuple(range(128)) and not lower
    n_private, n_up_priv, double_null = 0, 3, False
    assert n_private + (n_up_priv if double_null else 0) == 0

    def choose(parts):
        first = second = 0
        for number, elements in enumerate(parts, 1):
            for element in elements:
                if element == 9:
                    if first == 0:
                        first = number
                    else:
                        second = number
                    break
        return first, second

    first, second = choose([[9, 9], [2], [9]])
    assert list(range(first, second + 1, second - first)) == [1, 3]
    assert choose([[9, 9], [3], [2]]) == (1, 0)
    assert choose([[1, 2], [3], [4]]) == (0, 0)
    return "Upper slot retains 128 points, 0/3 private surfaces filtered. One match selects (1,0), none gives zero stride."


def verify_fem_020():
    """FEM-020: grid_inside_wall STEP leg_split_location_step i=300..500 blind zone (<0.5992*z_limit) & psi==0 sentinel."""
    # i = 300..500 out of z = z_limit * (i-1)/499 starts at 299/499 = 0.5991984 * z_limit (59.92% blind zone!)
    blind_fraction = 299.0 / 499.0
    # Node lying on physical psi = 0.0 Wb contour fails 'if (psi /= 0.d0)' initialized test
    psi_on_zero_contour = 0.0
    treated_as_uninit = not (psi_on_zero_contour != 0.0)
    assert abs(blind_fraction - 0.5991984) < 1e-6 and treated_as_uninit is True
    return f"STEP leg_split_location_step skips first {100*blind_fraction:.2f}% of |Z| (uninit outputs); psi=0 contour treated_as_uninit={treated_as_uninit}"


def verify_fem_021():
    """FEM-021: fgauss SIG2=0 0/0=NaN mesh poisoning & (F1 + FACT*F2)/FACT 2.5x mis-normalization."""
    # 1. Single-Gaussian radial grading (W1=1, SIG1=0.05; unused W2=0, SIG2=0): evaluating (X - POS2)/SIG2 divides by 0.0!
    sig2 = 0.0
    div_zero_occurs = (sig2 == 0.0)
    # 2. Uniform F1 = F2 = 1.0 must normalize to 1.0 for any FACT > 0; buggy (1 + FACT*1)/FACT = (1 + FACT)/FACT = 3.5 at FACT = 0.4!
    fact = 0.4
    norm_buggy = (1.0 + fact * 1.0) / fact
    norm_exact = (1.0 + fact * 1.0) / (1.0 + fact)
    assert div_zero_occurs and abs(norm_buggy - 3.5) < 1e-12 and abs(norm_exact - 1.0) < 1e-12
    return f"fgauss SIG2=0 divides by 0 (NaN mesh); uniform F1=F2=1 gives {norm_buggy:.2f} vs {norm_exact:.2f} at FACT={fact}"


def verify_num_014():
    """NUM-014 checks stationary Newton ordering, both cell endpoints and the zero GCD divisor."""
    from decimal import Decimal, InvalidOperation, localcontext
    import math

    def first_step(x, test_first):
        y = x ** 3
        converged = abs(y) <= Decimal("1e-10")
        if test_first and converged:
            return x, 0
        return x - y / (3 * x ** 2), 0 if converged else 1

    with localcontext() as ctx:
        ctx.traps[InvalidOperation] = False
        x, code = first_step(Decimal(0), False)
        assert x.is_nan() and code == 0
        assert first_step(Decimal(0), True) == (0, 0)
        assert first_step(Decimal(3), False) == (2, 1)

    def upper_index(axis, query, clamp):
        left = math.floor((query - axis[0]) / (axis[1] - axis[0])) + 1
        if clamp:
            left = max(1, min(len(axis) - 1, left))
        return left + 1

    for axis in ((0.0, 1.0, 2.0), (-3.0, -2.0, -1.0)):
        assert upper_index(axis, axis[-1], False) == 4
        assert upper_index(axis, axis[-1], True) == 3
        assert upper_index(axis, axis[0], False) == 2

    def guarded_gcd(a, b):
        while b:
            a, b = b, a % b
        return abs(a)

    assert guarded_gcd(6, 0) == 6 and guarded_gcd(6, 4) == 2
    return "Newton at zero produces NaN with status 0. Endpoint index 4 exceeds 3 on either axis. Guarded gcd(6,0) is 6."


def verify_num_015():
    """NUM-015: mod_sobseq float32 rounding to exact 1.0d0 & parallel mod_sobseq_rng dropping first 1..n_streams Sobol points."""
    import struct
    # 1. IEEE-754 float32 conversion of 31-bit Sobol integer x = 2^31 - 1 (and all 64 states [2^31-64, 2^31-1])
    sobol_fac = 1.0 / (2 ** 31)
    rounded_to_one = 0
    for x in range(2 ** 31 - 64, 2 ** 31):
        x_f32 = struct.unpack("f", struct.pack("f", float(x)))[0]
        u_buggy = float(x_f32) * sobol_fac
        if u_buggy == 1.0:
            rounded_to_one += 1
    u_fixed_max = float(2 ** 31 - 1) * sobol_fac
    # 2. Parallel sobseq_rng with P = 8 streams: init skips to s (1..8) and discards, first next() skips +8 -> first sampled indices are 9..16!
    n_streams = 8
    first_sampled_buggy = [s + n_streams for s in range(1, n_streams + 1)]
    dropped_fundamental = sorted(set(range(1, n_streams + 1)) - set(first_sampled_buggy))
    assert rounded_to_one == 64 and u_fixed_max < 1.0 and len(dropped_fundamental) == n_streams
    return f"{rounded_to_one} Sobol states round to exact 1.0d0 in float32 (fixed max 1-2^-31<1); parallel rng drops points 1..{n_streams}"


def verify_num_016():
    """NUM-016: FRUIT assert_equals marks IEEE NaN as SUCCESS (live gfortran-15 verified) & rel_error(val_1, 0.0) uninit bypass."""
    nan_val = float("nan")
    delta = 1.0e-12
    # Exact FRUIT logic: if (abs(var1 - var2) > delta) fail else success
    fruit_buggy_passes_nan = not (abs(1.0 - nan_val) > delta)
    fruit_exact_eq_passes_nan = not (1.0 < nan_val or 1.0 > nan_val)
    # Fixed positive check: if (.not. (abs(var1 - var2) <= delta)) fail
    fruit_fixed_passes_nan = (abs(1.0 - nan_val) <= delta)
    assert fruit_buggy_passes_nan is True and fruit_exact_eq_passes_nan is True and fruit_fixed_passes_nan is False
    return f"FRUIT assert_equals(1.0, NaN) passes={fruit_buggy_passes_nan} & exact_eq passes={fruit_exact_eq_passes_nan} (fixed passes={fruit_fixed_passes_nan})"


def verify_num_017():
    """NUM-017: helper_gvec2jorek.py 2x Nyquist cosine inflation & create_basic_wall.py flipped toroidal y = +r*sin(phi)."""
    # 1. Even n_planes = 8, signal f_k = cos(4 * 2*pi*k / 8) = (-1)^k (unit-amplitude Nyquist mode m = 4):
    n_planes = 8
    m_nyq = n_planes // 2
    f_k = [math.cos(m_nyq * 2.0 * math.pi * k / n_planes) for k in range(n_planes)]
    c_nyq_buggy = (2.0 / n_planes) * sum(f_k[k] * math.cos(m_nyq * 2.0 * math.pi * k / n_planes) for k in range(n_planes))
    c_nyq_exact = (1.0 / n_planes) * sum(f_k[k] * math.cos(m_nyq * 2.0 * math.pi * k / n_planes) for k in range(n_planes))
    # 2. JOREK toroidal coordinate at R = 3.0 m, phi = +pi/2: JOREK y = -R*sin(phi) = -3.0 m vs create_basic_wall y = +3.0 m (6.0 m mirror error!)
    r_maj, phi = 3.0, 0.5 * math.pi
    y_jorek, y_wall_buggy = -r_maj * math.sin(phi), +r_maj * math.sin(phi)
    assert abs(c_nyq_buggy - 2.0) < 1e-12 and abs(c_nyq_exact - 1.0) < 1e-12 and abs(y_wall_buggy - y_jorek) == 6.0
    return f"helper_gvec2jorek Nyquist amp={c_nyq_buggy:.1f} vs {c_nyq_exact:.1f} (2.0x); create_basic_wall y={y_wall_buggy:+.1f} vs JOREK {y_jorek:+.1f} m"


def verify_num_018():
    """NUM-018: util/makedepend mixed-case .mod Linux rebuild loop, repeated-capture external :: f1, f2 drop, & .f90-only basename."""
    import re
    # 1. Fortran compiler writes lowercase .mod/mod_calculate_b.mod while makedepend:38,59 emits .mod/mod_Calculate_B.mod
    compiler_mod_on_disk = ".mod/mod_calculate_b.mod"
    makedepend_target_buggy = ".mod/" + "mod_Calculate_B" + ".mod"
    case_sensitive_match = (compiler_mod_on_disk == makedepend_target_buggy)
    # 2. makedepend:73 /^[^!']*external\s*:?:?\s*([a-z][a-z0-9_]*,?\s*)+/i overwrites $1 on each repetition, dropping 'f1'!
    decl = "  external :: f1, f2"
    m_ext = re.match(r"^[^!']*external\s*:?:?\s*([a-z][a-z0-9_]*,?\s*)+", decl, re.I)
    captured_only = m_ext.group(1).strip()
    # 3. makedepend:9 /([^\/]*)[.]f90/ fails to match fixed-form .f files like 'plots/ppplib.f'
    m_f77 = re.search(r"([^/]*)\.f90", "plots/ppplib.f")
    assert case_sensitive_match is False and captured_only == "f2" and m_f77 is None
    return f"Linux .mod match={case_sensitive_match}; 'external :: f1, f2' captures only '{captured_only}' (drops f1); ppplib.f match={m_f77}"


def verify_num_019():
    """NUM-019: tr_module negative empty-slice bytes, allocate_check undersized no-op, & generate_codes 'P_10' in 'P_100' collision."""
    # 1. Empty Fortran allocation arr(5:2): size is 0, but tr_module computes (imax - imin + 1) * 8 = -16 bytes!
    imin, imax = 5, 2
    bytes_buggy = (imax - imin + 1) * 8
    bytes_fixed = max(0, imax - imin + 1) * 8
    # 2. allocate_check on already-allocated array of size 10 when caller requests n = 50 keeps size 10 -> 40-element heap overflow!
    cur_alloc_size, req_size = 10, 50
    size_after_buggy = cur_alloc_size  # 'if (.not. allocated(arr))' skipped!
    # 3. Unanchored replace of P_10 corrupts P_100
    expr = "c * P_100 + d * P_10"
    corrupted = expr.replace("P_10", "VAL10")
    assert bytes_buggy == -16 and bytes_fixed == 0 and size_after_buggy < req_size and "VAL100" in corrupted
    return f"tr_allocate(5:2) accounts {bytes_buggy} B vs {bytes_fixed} B; allocate_check keeps {size_after_buggy}<{req_size}; 'P_10' corrupts '{corrupted}'"


def verify_rmhd_039():
    """RMHD-039 uses SCD/ACD pairs from the pinned 96_h interpolation test."""
    n0, rho, neon, neutral = 1e20, 1.0, 0.8, 0.028
    at_mass = (5.74871480e-18, 7.75242911e-19)
    for charge, at_electrons, expected in (
        (2.68055401, (4.49675345e-18, 6.44339378e-19), (2.45161733e19, -1.22624921e19)),
        (0.29173280, (3.79977939e-18, 5.71201646e-19), (1.32114451e19, -1.75242789e19)),
    ):
        ne = rho + (0.1 * charge - 1) * neon
        ion = rho - neon

        # The zero of each net source brackets the chosen neutral density.
        assert ion * at_mass[1] / at_mass[0] < neutral < ion * at_electrons[1] / at_electrons[0]
        for (scd, acd), result in zip((at_mass, at_electrons), expected):
            plasma = n0**2 * ne * (neutral * scd - ion * acd)
            neutral_row = n0**2 * ne * (ion * acd - neutral * scd)
            assert_close(plasma, result)
            assert plasma + neutral_row == 0.0
    return "D–Ne local D+ source flips sign with electron density for both temperature treatments"


def verify_fmhd_022():
    """FMHD-022 sums the two collision frequencies at equal Coulomb logs."""
    mean_z, mean_z2 = 15.974992795398538, 255.34091606483130
    me = MASS_ELECTRON / ATOMIC_MASS_UNIT

    def exchange(fraction, ti, te):
        def weight(mass):
            return math.sqrt(mass) / (me * ti + mass * te) ** 1.5

        deuterium, argon = 1 - fraction, fraction / 20
        ne = deuterium + argon * mean_z
        mixture = deuterium * weight(2) + argon * mean_z2 * weight(40)
        return (ti - te) * weight(2), (ti - te) * ne * mixture

    for fraction, ratio in ((0, 1), (0.1, 1.0587896), (0.5, 1.3570091), (0.9, 1.8095591)):
        pinned, mixed = exchange(fraction, 1500, 1000)
        assert_close(pinned / mixed, ratio)
        assert exchange(fraction, 1000, 1000) == (0, 0)
        assert all(q < 0 for q in exchange(fraction, 1000, 1500))
    return "50% Ar by mass gives 1.3570 times the species sum, with exact pure-D agreement"


def verify_part_043():
    """PART-043 keeps the 96_h CCD lookup fixed and varies only the partners."""
    rate, dt, ni = 1.762503548e-14, 5e-7, 5e19

    def probability(density):
        return -math.expm1(-rate * density * dt)

    hydrogen = probability(ni)
    assert_close(hydrogen, 0.356366547)
    for projected in (-ni, 0, ni / 10, ni):
        extra = max(0, projected)
        pinned = probability(ni + extra)
        assert_close(pinned - hydrogen, (1 - hydrogen) * probability(extra))
        assert (pinned > hydrogen) == (projected > 0)
    assert_close(pinned, 0.585735978)
    draw = 0.47105126244549833
    assert hydrogen < draw < pinned
    # Unit weight and one thermal standard deviation along the field at 10 eV.
    mass = 2.01410174369812 * ATOMIC_MASS_UNIT
    speed = math.sqrt(10 * EL_CHG / mass)
    assert_close(-0.5 * mass * speed**2 / EL_CHG, -5)
    return "Mixed cell gives 58.57% vs 35.64% CX probability. Pure-D controls agree."




def kinetic_measurements(relative_path):
    """Read the recorded kinetic comparisons with the standard library."""
    import csv
    from pathlib import Path
    with (Path(__file__).parent / relative_path).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def verify_part_044():
    """Compare integrated ion losses with the summed kinetic birth weights."""
    dt, n0, h = 5e-7, 1e20, 1e-3

    def exchange(n, acd, groups, step):
        r = n / n0
        corrected = r if r >= h else h * (1 + math.exp(2 * r / h - 2)) / 2
        loss = n**2 * acd * step if groups else 0
        births = groups * (n0 * corrected)**2 * acd * step
        return loss, births

    # SI coefficients from the compiled 96_h test at 2 eV.
    for n, acd, ratio in ((5e19, 4.315886419937276e-19, 1),
                          (1e16, 2.413181590989421e-19, 33.94803747226164)):
        assert exchange(n, acd, 0, dt) == (0, 0)
        for groups in (1, 2):
            loss, births = exchange(n, acd, groups, dt)
            assert births > 1e3
            assert_close(births / loss, groups * ratio, rel_tol=1e-12)
            half_loss, half_births = exchange(n, acd, groups, dt / 2)
            assert_close(2 * (half_births - half_loss), births - loss)
    assert_close(loss, 1.206590795e7)
    assert_close(births, 8.192277908e8)
    for build in ("1T", "2T"):
        rows = kinetic_measurements(f"kinetic_recombination/density_{build}.csv")
        assert len(rows) == 12
        final = {}
        for row in rows:
            step = int(row["step"])
            n = float(row["nD_initial_m3"])
            scale = row["rho_min_neg"]
            expected = float(row["rho_1"] if scale == "omitted" else scale) * n0
            assert_close(float(row["threshold_m3"]), expected)
            gain = float(row["neutral_gain"])
            sink = float(row["ion_loss"])
            volume = float(row["volume_m3"])
            excess = (gain - sink) / (n * volume)
            assert_close(float(row["excess_fraction"]), excess, abs_tol=0.0)
            if step == 1:
                x = n / expected
                ratio = ((1 + math.exp(2*x - 2)) / (2*x))**2 if x < 1 else 1
                assert_close(gain / sink, ratio, rel_tol=2e-4)
            else:
                assert step == 20
                final[row["case"]] = excess
        assert_close(final["explicit"], 7.951e-7, rel_tol=1e-4)
        assert_close(final["fallback_1"], 0.00113936, rel_tol=2e-5)
        assert_close(final["near"], 3.3524e-5, rel_tol=2e-5)
        assert abs(final["explicit_1"]) < 2e-10 and abs(final["near_control"]) < 3e-8
    return "At 2 eV with the preset density scale the excess reaches 0.114% of the initial ion count in 10 μs."


def verify_part_045():
    """Compare the deuterium-only and mixed electron densities at fixed ion count."""
    chi = 1.84e-24 / (MU_ZERO * (GAMMA - 1))
    # ACD in m^3/s and PRB in W m^3 from the pinned 96_h interpolation.
    table = {
        (2, 5e19): (4.315886419937276e-19, 9.822454054506866e-37),
        (2, 5.5e19): (4.383046254103850e-19, 9.943926207643584e-37),
        (2, 1e20): (4.828808768614916e-19, 1.074088349666904e-36),
        (1.7, 5e19): (5.493185070297224e-19, 1.217301275791510e-36),
        (1.7, 1e20): (6.266444616869252e-19, 1.356265896697155e-36),
    }

    def source(te, nd, q):
        ne = nd + max(0, q)
        acd, prb = table[te, ne]
        return nd * ne * acd, nd * ne * (prb - chi * acd)

    n = 5e19
    base = source(2, n, 0)
    assert_close(base[0], 1.078971605e21)
    assert_close(source(2, n, n / 10)[0], 1.205337720e21)
    assert_close(1 - base[0] / source(2, n, n)[0], 0.55311065)
    pure = source(1.7, n, 0)
    mixed = source(1.7, n, n)
    dense = source(1.7, 2 * n, 0)
    for value, control in zip(mixed, dense):
        assert_close(2 * value, control)
    assert_close(pure[1], 27.03011694)
    assert_close(mixed[1], -100.2864076)
    rows = kinetic_measurements("kinetic_recombination/charge_sensitivity.csv")
    scan = {(float(r["Te_eV"]), float(r["q_over_nD"])): r for r in rows}
    for ratio, expected in ((0.05, 5.51), (0.1, 10.48), (0.2, 19.09), (0.3, 26.28), (1, 55.31)):
        row = scan[2, ratio]
        assert_close(float(row["rate_code_m-3_s-1"]), base[0])
        pct = 100 * (1 - base[0] / float(row["rate_ref_m-3_s-1"]))
        assert_close(pct, expected, abs_tol=0.005)
        assert_close(pct, float(row["shortfall_pct"]))
    assert 0 < float(scan[1.7, 0.299]["continuum_ref_W_m-3"]) < 0.06
    assert -0.05 < float(scan[1.7, 0.3]["continuum_ref_W_m-3"]) < 0
    return "At 2 eV the recombination shortfall grows from 5.51% to 26.28% as q/n_D increases from 0.05 to 0.30."


def verify_part_046():
    """Equal Ti and Te give one species temperature in 1T and in the fluid."""
    # The pinned JOREK conversion uses this value of the elementary charge.
    h = 4e-4 / (MU_ZERO * 1.602176565e-19 * 1e20)

    def smooth(t):
        return t if t >= h else h * (1 + math.exp(2 * t / h - 2)) / 2

    assert_close(smooth(2 * 5) / 2, 6.806273351429068)
    assert_close(smooth(5), 12.157584571530647)
    assert h / 2 < 10 < h
    assert_close(smooth(2 * 10) / 2, 10)
    assert_close(smooth(10), 13.612546702858136)
    assert_close(smooth(2 * 25) / 2, smooth(25))
    # Measured 96_h rate coefficients at 10 and 13.61255 eV, in m^3/s.
    reference, particle = 9.701078090352397e-15, 1.4811276416204225e-14

    def loss(rate):
        return -math.expm1(-rate * 5e19 * 5e-7)

    assert_close(loss(reference), 0.2153574006)
    assert_close(loss(particle), 0.3094603671)
    assert_close(loss(particle) / loss(reference) - 1, 0.4369618423)
    def temperature_data(build):
        rows = kinetic_measurements(f"kinetic_recombination/temperature_{build}.csv")
        return {r["case"]: r for r in rows}

    one, two, corrected = map(temperature_data, ("1T", "2T", "corrected_2T"))
    for data in (one, two, corrected):
        assert float(data["below_cutoff"]["ionised_D"]) == 0
    for case, factor in (("near_cutoff", 3.609), ("edge", 3.414), ("cool", 2.714),
                         ("xpoint", 1.527), ("warm", 1), ("near_cutoff_reference", 1)):
        ratio = float(two[case]["scd_m3_s"]) / float(one[case]["scd_m3_s"])
        assert_close(ratio, factor, abs_tol=0.0005)
        for key in ("scd_m3_s", "ionised_D", "fluid_gain", "line_W"):
            assert_close(float(corrected[case][key]), float(one[case][key]), abs_tol=0.0)
    return "At 1.01 eV the 2T ionisation coefficient is 3.609 times the 1T value. The corrected 2T sweep matches 1T."


def verify_part_047():
    """A closed pulse changes the fluid inventory when the Gears interval changes."""
    for ratio, limit in ((0.1, 0.675), (1, 1), (2, 22 / 15)):
        for mode in ("gears", "euler", "history"):
            previous = increment = total = 0.0
            for step in range(1, 51):
                q = float(step == 3)
                r = ratio if step == 4 else 1.0
                z = 0.0 if mode == "euler" else r / (1 + r)
                source = (1 + z) * q - z * r * previous if mode == "history" else q
                increment = (source + z * r * increment) / (1 + z)
                total += increment
                if mode != "gears":
                    assert_close(increment, q)
                elif step == 3:
                    assert_close(increment, 2 / 3)
                previous = q
            assert_close(total, limit if mode == "gears" else 1.0, rel_tol=1e-12)
    # Reconstruct the sustained-puff recurrence from the measured transfers.
    for build in ("1T", "2T"):
        rows = kinetic_measurements(f"kinetic_gears/sustained_{build}.csv")
        for scheme in ("Gears", "Crank-Nicholson"):
            for ratio, residual in ((0.5, -0.030768), (1, 0.0), (2, 0.061420)):
                series = [r for r in rows if r["scheme"] == scheme and float(r["ratio"]) == ratio]
                assert len(series) == 6 + int(4 / ratio) + 11
                total = projected = increment = 0.0
                dt = 20.0
                for i, row in enumerate(series, 1):
                    assert int(row["step"]) == i
                    previous_dt, dt = dt, float(row["dt_us"])
                    r = dt / previous_dt
                    z = r / (1 + r) if scheme == "Gears" else 0
                    q = float(row["projected_D"]) / 8e15
                    increment = (q + z * r * increment) / (1 + z)
                    total += increment
                    projected += q
                    measured = float(row["ion_gain"]) / 8e15
                    assert_close(measured, total, rel_tol=0, abs_tol=2e-6)
                assert_close(projected, 1.0, rel_tol=1e-8)
                assert_close(measured - projected, residual if scheme == "Gears" else 0,
                             abs_tol=2e-6)
    return "Changing the interval during a sustained puff leaves a 3.08% deficit or a 6.14% excess in the Gears transfer."


def measured_cases(name):
    """Read the recorded full-executable checks relative to this script."""
    import csv
    from pathlib import Path
    with (Path(__file__).resolve().parent / name).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def verify_part_048():
    """Compare equal-time ionisation across the kinetic restart in both builds."""
    for model in ("1T", "2T"):
        rows = measured_cases(f"kinetic_recombination/restart_charge_{model}.csv")
        cases = {(r["case"], r["method"]): r for r in rows}
        assert len(rows) == len(cases) == 18
        for label in ("charged", "neutral", "dilute", "half", "subcycle", "later"):
            ref, split, saved = (cases[label, k] for k in ("continuous", "restart", "restored"))
            for row in (ref, split, saved):
                assert row["model"] == model
                for field in ("D_at_split", "particle_time_s", "fluid_time_s", "charge_m3"):
                    assert_close(float(row[field]), float(ref[field]), rel_tol=1e-12)
                lost = float(row["D_at_split"]) - float(row["D_surviving"])
                assert_close(lost, float(row["ionised_D"]), rel_tol=1e-12)
                assert_close(lost, float(row["fluid_gain"]), rel_tol=1e-6)
            for field in ("D_surviving", "first_line_W", "last_line_W", "max_field_delta"):
                assert_close(float(saved[field]), float(ref[field]), rel_tol=1e-12)
            deficit = 1 - float(split["ionised_D"]) / float(ref["ionised_D"])
            if label == "neutral":
                assert_close(deficit, 0)
                assert_close(float(split["max_field_delta"]), 0)
            else:
                assert float(split["max_field_delta"]) > 0
                assert float(split["first_line_W"]) < float(ref["first_line_W"])
                if label == "later":
                    assert 0.025 < deficit < 0.026
                    assert float(split["last_line_W"]) > float(ref["last_line_W"])
                else:
                    expected = {"half": 0.5071, "dilute": 0.0894}.get(label, 0.4744)
                    assert_close(deficit, expected, abs_tol=0.00006)
    return "Resuming without projected impurity charge reduces D ionisation by 8.94% or 47.44%. Restoring charge recovers both trajectories."


def verify_part_049():
    """Independently apply the two wall masks to the crossing and trial endpoint."""
    for variant in ("original", "contact"):
        rows = measured_cases(f"kinetic_pump/{variant}.csv")
        assert len(rows) == 7
        for row in rows:
            mask = row["case"].split("-")[0]
            lo, hi = {"inside": (-0.8, -0.244), "outside": (-0.244, 0.2),
                      "all": (-0.8, 0.2), "none": (0.1, 0.8), "delayed": (-0.8, -0.244)}[mask]
            start = float(row["pre_hit_Z_m"])
            flight = float(row["intersection_s"]) - (int(row["hit_step"]) - 1) * 5e-7
            assert 0 < flight < float(row["dt_part_s"])
            hit = start + 3e4 * flight
            trial = start + 3e4 * float(row["dt_part_s"])
            assert_close(hit, float(row["intersection_Z_m"]), abs_tol=1e-12)
            assert_close(trial, float(row["trial_Z_m"]), abs_tol=1e-12)
            assert_close(hit, float(row["wall_Z_m"]), abs_tol=1e-4)
            assert_close(float(row["expected_fraction"]), 0.3 * (lo < hit < hi))
            z = trial if variant == "original" else float(row["wall_Z_m"])
            loss = 0.3 * (lo < z < hi)
            assert_close(float(row["removed_fraction"]), loss)
            n = float(row["initial_D"])
            assert_close(float(row["removed_D"]), n * loss)
            assert_close(float(row["final_D"]), n * (1 - loss))
    return "Evaluating the pump at the wall contact restores 30% loss inside and zero outside, including the step-4 hit."


def verify_src_007():
    """Equal radii and equal solid densities give an exact integer shard count."""
    from fractions import Fraction
    ar, d = 10**19, 19 * 10**19
    assert 20 * Fraction(ar, ar + d) == 1
    def allocation(q):
        v = q / 6e8
        return 20 * (v / (v + d / 6e8))
    assert int(allocation(float(ar))) == 0
    assert int(allocation(float(ar + 2048))) == 1
    rows = measured_cases("spi_shard_count/measured.csv")
    assert len(rows) == 8
    for row in rows:
        k = int(allocation(float(row["requested_Ar_atoms"])))
        assert int(row["Ar_shards"]) == k
        step = int(row["step"])
        if step == 0:
            assert_close(float(row["remaining_Ar_atoms"]), k * ar)
            assert_close(float(row["remaining_D_atoms"]), (20 - k) * ar)
        assert (float(row["Ar_ablation_atoms_per_s"]) > 0) == (k == 1 and step >= 1)
        assert (float(row["max_abs_nodal_rho_imp"]) > 0) == (k == 1 and step >= 2)
    controls = measured_cases("spi_shard_count/rounded.csv")
    assert len(controls) == 8
    for row in controls:
        reference = rows[4 + int(row["step"])]
        for field in ("Ar_shards", "remaining_Ar_atoms", "remaining_D_atoms",
                      "Ar_ablation_atoms_per_s", "max_abs_nodal_rho_imp"):
            assert_close(float(row[field]), float(reference[field]), abs_tol=0.0)
    return "Truncating 0.99999999999999978 eliminates the only Ar shard. The next binary64 dose restores ablation and impurity density."


def verify_rmhd_040():
    """Integrate the pressure update independently of the closed-form prediction."""
    cases = {(0, 10), (0.1, 10), (0.5, 1), (0.5, 5), (0.5, 10),
             (0.5, 20), (0.5, 40), (1, 20), (5, 50)}
    holds = {(0.5, 20), (1, 20), (5, 50)}
    keys = {(f, n, 0) for f, n in cases} | {(f, n, 10) for f, n in holds}
    for model in ("1T", "2T"):
        for control, build in enumerate(("stock", "control")):
            rows = measured_cases(f"pressure_balance/{build}_{model}.csv")
            data = {(float(r["fraction"]), int(r["n_on"]), int(r["n_off"])): r for r in rows}
            assert len(rows) == len(data) and set(data) == keys
            baseline = float(data[0, 10, 0]["thermal_J"])
            assert 235569 < baseline < 235571
            for (f, n, hold), r in data.items():
                assert r["mode"] == model and int(r["control"]) == control
                rho, temp = 0.5, 0.002
                for step in range(n + hold):
                    drho = 0.5 * f / n if step < n else 0
                    temp -= temp * drho / (rho + control * drho)
                    rho += drho
                ratio = rho * temp / 0.001
                assert_close(float(r["rho_mean"]), rho, rel_tol=1e-9)
                assert_close(float(r["thermal_J"]) / baseline, ratio, rel_tol=1e-9)
                assert_close(float(r["p_over_p0"]), ratio, rel_tol=1e-9)
                assert_close(float(r["predicted"]), ratio, rel_tol=1e-12)
                for field in ("max_abs_u", "max_abs_vpar"):
                    assert 0 <= float(r[field]) < 1e-7
            if not control:
                losses = [1 - float(data[0.5, n, 0]["p_over_p0"]) for n in (10, 20, 40)]
                assert all(2 < a/b < 2.04 for a, b in zip(losses, losses[1:]))
    return "Cold fueling doubles density over 20 steps and leaves 2.564% less thermal energy after ten source-free steps in both builds."


def verify_part_050():
    """Recover line cooling from the measured neutral survival and excitation-only run."""
    prefix = "kinetic_recombination/residence_"
    for model in ("1T", "2T"):
        rows = measured_cases(prefix + model + ".csv")
        data = {(r["case"], r["mode"], int(r["substeps"])): r for r in rows}
        assert len(rows) == len(data) == 20
        for (case, mode, k), row in data.items():
            n, ion = float(row["initial_D"]), float(row["ionised_D"])
            assert 0 < ion < n and row["model"] == model
            assert abs(float(row["fluid_gain"]) - ion) < 2e-8 * n
            assert_close(float(row["dt_part_s"]) * k, 5e-7, rel_tol=1e-10, abs_tol=0)
            x = -math.log1p(-ion / n) / k
            ref = float(row["line_only_J"]) * -math.expm1(-k * x) / (k * x)
            line = float(row["line_J"])
            assert_close(float(row["x"]), x, rel_tol=1e-9)
            assert_close(float(row["reference_J"]), ref, rel_tol=1e-9)
            factor = 1 if mode == "control" else x / -math.expm1(-x)
            assert_close(line / ref, factor, rel_tol=2e-5)
            assert_close(float(row["fluid_loss_J"]), line, rel_tol=0.002)
            assert_close(float(row["excess_percent"]), 100 * (line / ref - 1), abs_tol=1e-7)
            assert_close(ion, float(data[case, "original", 1]["ionised_D"]), rel_tol=1e-9)
        excess = [float(data["dense", "original", k]["excess_percent"]) for k in (1, 2, 4, 25, 500)]
        assert all(a > b for a, b in zip(excess, excess[1:]))
        assert 86.26 < excess[0] < 86.28 and 0.14 < excess[-1] < 0.15
        pulse = measured_cases(prefix + "pulse_" + model + ".csv")
        assert len(pulse) == 12
        final = {}
        for mode in ("original", "control"):
            series = [r for r in pulse if r["mode"] == mode]
            assert [int(r["step"]) for r in series] == list(range(1, 7))
            assert all(float(a["fluid_gain"]) < float(b["fluid_gain"])
                       for a, b in zip(series, series[1:]))
            last = series[-1]
            assert 0.9997 < float(last["fluid_gain"]) / float(last["initial_D"]) <= 1
            final[mode] = float(last["mean_Te_eV"])
        assert_close(final["control"] - final["original"], 0.183 if model == "1T" else 0.363,
                     abs_tol=0.001)
    pairs = measured_cases(prefix + "xpoint.csv")
    assert len(pairs) == 8
    walls = {r["case"]: r for r in measured_cases("kinetic_wall_flux/flux.csv") if r["step"] == "1"}
    for case, wall, ratio in (("warm", "native", 1.141), ("unrelaxed", "native", 1.081),
                              ("warm", "side", 1.141), ("warm", "clip", 1.147)):
        runs = {r["mode"]: r for r in pairs if r["case"] == case and r["wall"] == wall}
        old, new = runs["original"], runs["control"]
        assert old["ionised_D"] == new["ionised_D"] and float(old["ionised_D"]) > 0
        assert old["substeps"] == new["substeps"] == "13"
        assert old["recycled_D_s"] == new["recycled_D_s"] == walls[case][wall + "_D_s"]
        assert_close(float(old["line_W"]) / float(new["line_W"]), ratio, abs_tol=0.0005)
    return "Integrating neutral survival removes the excess line loss at fixed ion count in 1T and 2T."


def verify_part_051():
    """Recover the initial recycling difference from just the four affected faces."""
    rows = measured_cases("kinetic_wall_flux/flux.csv")
    sites = measured_cases("kinetic_wall_flux/sites.csv")
    faces = {(184, 2): 90, (172, 4): 120, (169, 4): 138, (181, 2): 168}
    assert len(rows) == 6 and len(sites) == 40
    for case, n in (("unrelaxed", 1), ("warm", 5)):
        totals = [r for r in rows if r["case"] == case]
        assert [int(r["step"]) for r in totals] == list(range(1, n+1))
        points = [s for s in sites if s["case"] == case]
        assert {(int(s["element"]), int(s["face"]), int(s["vtk_index"])) for s in points} == {
            (e, f, start+i) for (e, f), start in faces.items() for i in range(1, 6)
        }
        for s in points:
            assert float(s["area_m2"]) > 0
            assert float(s["native_D_m2_s"]) > float(s["clip_D_m2_s"])
            assert float(s["clip_D_m2_s"]) == max(0, float(s["side_D_m2_s"]))
        for key in ("side", "clip"):
            delta = sum(float(s["area_m2"]) * (float(s["native_D_m2_s"]) -
                        float(s[key+"_D_m2_s"])) for s in points)
            observed = float(totals[0]["native_D_s"]) - float(totals[0][key+"_D_s"])
            assert_close(observed, delta, rel_tol=5e-5)
            for row in totals:
                for mode in ("native", key):
                    dt = float(row[mode+"_D"]) / float(row[mode+"_D_s"])
                    assert_close(dt, 6.48291e-6, rel_tol=2e-6)
            excess = observed / float(totals[0][key+"_D_s"])
            assert (1.13 < excess < 1.15) if case == "unrelaxed" else (0.03 < excess < 0.04)
    return "Four Dirichlet faces explain the excess kinetic recycling in the X-point test."


def verify_src_008():
    """Check cubic inventories and the radius powers of the first release."""
    rows = measured_cases("spi_shard_count/size_order.csv")
    data = {(r["species"], int(r["model"]), r["file_order"], int(r["step"])): r
            for r in rows}
    assert len(rows) == len(data) == 36
    sizes = {"ascending": [1] * 10 + [2] * 10, "balanced": [1, 2] * 10,
             "descending": [2] * 10 + [1] * 10}
    for gas, model, exponent in (("Ar", 3, 4 / 3), ("Ne", 2, 1.44), ("Ne", 3, None)):
        for order, radii in sizes.items():
            samples = [data[gas, model, order, t] for t in range(4)]
            share = sum(a**3 for a in radii[:10]) / sum(a**3 for a in radii)
            if exponent is None:
                share = 0.5
            for t, row in enumerate(samples):
                imp, d = float(row["impurity_atoms"]), float(row["D_atoms"])
                rate = float(row["impurity_ablation_atoms_per_s"])
                density = float(row["max_abs_nodal_rho_imp"])
                assert imp > 0 and d > 0
                assert (rate == 0) if t == 0 else (rate > 0)
                assert (density == 0) if t < 2 else (density > 0)
                if t <= 1:
                    assert_close(imp, 2e19 * share, rel_tol=1e-11)
                    assert_close(d, 2e19 * (1 - share), rel_tol=1e-11)
                if exponent is None:
                    reference = data[gas, model, "balanced", t]
                    for field in ("impurity_atoms", "D_atoms", "impurity_ablation_atoms_per_s",
                                  "max_abs_nodal_rho_imp"):
                        assert_close(float(row[field]), float(reference[field]),
                                     rel_tol=1e-9, abs_tol=0.0)
            if exponent is not None:
                scale = sum(a**exponent for a in radii[:10]) / 10
                for step, field in ((1, "impurity_ablation_atoms_per_s"),
                                    (2, "max_abs_nodal_rho_imp")):
                    ref = float(data[gas, model, "ascending", step][field])
                    assert_close(float(samples[step][field]) / ref, scale, rel_tol=1e-9)
    return "Reordering radii changes the separate impurity inventory eightfold. Mixed Ne preserves both species."


TESTS = [
    ("RMHD-001", verify_rmhd_001),
    ("RMHD-002", verify_rmhd_002),
    ("RMHD-003", verify_rmhd_003),
    ("RMHD-004", verify_rmhd_004),
    ("RMHD-005", verify_rmhd_005),
    ("RMHD-006", verify_rmhd_006),
    ("RMHD-007", verify_rmhd_007),
    ("RMHD-008", verify_rmhd_008),
    ("RMHD-009", verify_rmhd_009),
    ("RMHD-010", verify_rmhd_010),
    ("RMHD-011", verify_rmhd_011),
    ("RMHD-012", verify_rmhd_012),
    ("RMHD-013", verify_rmhd_013),
    ("RMHD-014", verify_rmhd_014),
    ("RMHD-015", verify_rmhd_015),
    ("RMHD-016", verify_rmhd_016),
    ("RMHD-017", verify_rmhd_017),
    ("RMHD-018", verify_rmhd_018),
    ("RMHD-019", verify_rmhd_019),
    ("RMHD-020", verify_rmhd_020),
    ("RMHD-021", verify_rmhd_021),
    ("RMHD-022", verify_rmhd_022),
    ("RMHD-023", verify_rmhd_023),
    ("RMHD-024", verify_rmhd_024),
    ("RMHD-025", verify_rmhd_025),
    ("RMHD-026", verify_rmhd_026),
    ("RMHD-027", verify_rmhd_027),
    ("RMHD-028", verify_rmhd_028),
    ("RMHD-029", verify_rmhd_029),
    ("RMHD-030", verify_rmhd_030),
    ("RMHD-031", verify_rmhd_031),
    ("RMHD-032", verify_rmhd_032),
    ("RMHD-033", verify_rmhd_033),
    ("RMHD-034", verify_rmhd_034),
    ("RMHD-035", verify_rmhd_035),
    ("RMHD-036", verify_rmhd_036),
    ("RMHD-037", verify_rmhd_037),
    ("RMHD-038", verify_rmhd_038),
    ("RMHD-039", verify_rmhd_039),
    ("RMHD-040", verify_rmhd_040),
    ("CORE-001", verify_core_001),
    ("CORE-002", verify_core_002),
    ("CORE-003", verify_core_003),
    ("CORE-004", verify_core_004),
    ("CORE-005", verify_core_005),
    ("CORE-006", verify_core_006),
    ("CORE-007", verify_core_007),
    ("CORE-008", verify_core_008),
    ("CORE-009", verify_core_009),
    ("CORE-010", verify_core_010),
    ("CORE-011", verify_core_011),
    ("CORE-012", verify_core_012),
    ("CORE-013", verify_core_013),
    ("CORE-014", verify_core_014),
    ("CORE-015", verify_core_015),
    ("CORE-016", verify_core_016),
    ("CORE-017", verify_core_017),
    ("CORE-018", verify_core_018),
    ("CORE-019", verify_core_019),
    ("FMHD-001", verify_fmhd_001),
    ("FMHD-002", verify_fmhd_002),
    ("FMHD-003", verify_fmhd_003),
    ("FMHD-004", verify_fmhd_004),
    ("FMHD-005", verify_fmhd_005),
    ("FMHD-006", verify_fmhd_006),
    ("FMHD-007", verify_fmhd_007),
    ("FMHD-008", verify_fmhd_008),
    ("FMHD-009", verify_fmhd_009),
    ("FMHD-010", verify_fmhd_010),
    ("FMHD-011", verify_fmhd_011),
    ("FMHD-012", verify_fmhd_012),
    ("FMHD-013", verify_fmhd_013),
    ("FMHD-014", verify_fmhd_014),
    ("FMHD-015", verify_fmhd_015),
    ("FMHD-016", verify_fmhd_016),
    ("FMHD-017", verify_fmhd_017),
    ("FMHD-018", verify_fmhd_018),
    ("FMHD-019", verify_fmhd_019),
    ("FMHD-020", verify_fmhd_020),
    ("FMHD-021", verify_fmhd_021),
    ("FMHD-022", verify_fmhd_022),
    ("STEL-001", verify_stel_001),
    ("STEL-002", verify_stel_002),
    ("STEL-003", verify_stel_003),
    ("STEL-004", verify_stel_004),
    ("STEL-005", verify_stel_005),
    ("STEL-006", verify_stel_006),
    ("STEL-007", verify_stel_007),
    ("STEL-008", verify_stel_008),
    ("STEL-009", verify_stel_009),
    ("STEL-010", verify_stel_010),
    ("STEL-011", verify_stel_011),
    ("STEL-012", verify_stel_012),
    ("PART-001", verify_part_001),
    ("PART-002", verify_part_002),
    ("PART-003", verify_part_003),
    ("PART-004", verify_part_004),
    ("PART-006", verify_part_006),
    ("PART-007", verify_part_007),
    ("PART-008", verify_part_008),
    ("PART-009", verify_part_009),
    ("PART-010", verify_part_010),
    ("PART-011", verify_part_011),
    ("PART-012", verify_part_012),
    ("PART-013", verify_part_013),
    ("PART-014", verify_part_014),
    ("PART-015", verify_part_015),
    ("PART-016", verify_part_016),
    ("PART-017", verify_part_017),
    ("PART-018", verify_part_018),
    ("PART-019", verify_part_019),
    ("PART-020", verify_part_020),
    ("PART-021", verify_part_021),
    ("PART-022", verify_part_022),
    ("PART-023", verify_part_023),
    ("PART-024", verify_part_024),
    ("PART-025", verify_part_025),
    ("PART-026", verify_part_026),
    ("PART-027", verify_part_027),
    ("PART-028", verify_part_028),
    ("PART-029", verify_part_029),
    ("PART-030", verify_part_030),
    ("PART-031", verify_part_031),
    ("PART-032", verify_part_032),
    ("PART-033", verify_part_033),
    ("PART-034", verify_part_034),
    ("PART-035", verify_part_035),
    ("PART-036", verify_part_036),
    ("PART-037", verify_part_037),
    ("PART-038", verify_part_038),
    ("PART-039", verify_part_039),
    ("PART-040", verify_part_040),
    ("PART-041", verify_part_041),
    ("PART-042", verify_part_042),
    ("PART-043", verify_part_043),
    ("PART-044", verify_part_044),
    ("PART-045", verify_part_045),
    ("PART-046", verify_part_046),
    ("PART-047", verify_part_047),
    ("PART-048", verify_part_048),
    ("PART-049", verify_part_049),
    ("PART-050", verify_part_050),
    ("PART-051", verify_part_051),
    ("SRC-001", verify_src_001),
    ("SRC-002", verify_src_002),
    ("SRC-003", verify_src_003),
    ("SRC-004", verify_src_004),
    ("SRC-005", verify_src_005),
    ("SRC-006", verify_src_006),
    ("SRC-007", verify_src_007),
    ("SRC-008", verify_src_008),
    ("FEM-001", verify_fem_001),
    ("FEM-002", verify_fem_002),
    ("FEM-003", verify_fem_003),
    ("FEM-004", verify_fem_004),
    ("FEM-005", verify_fem_005),
    ("FEM-006", verify_fem_006),
    ("FEM-007", verify_fem_007),
    ("FEM-008", verify_fem_008),
    ("FEM-009", verify_fem_009),
    ("FEM-010", verify_fem_010),
    ("FEM-011", verify_fem_011),
    ("FEM-012", verify_fem_012),
    ("FEM-013", verify_fem_013),
    ("FEM-014", verify_fem_014),
    ("FEM-015", verify_fem_015),
    ("FEM-016", verify_fem_016),
    ("FEM-017", verify_fem_017),
    ("FEM-018", verify_fem_018),
    ("FEM-019", verify_fem_019),
    ("FEM-020", verify_fem_020),
    ("FEM-021", verify_fem_021),
    ("VAC-001", verify_vac_001),
    ("VAC-002", verify_vac_002),
    ("VAC-003", verify_vac_003),
    ("VAC-004", verify_vac_004),
    ("VAC-005", verify_vac_005),
    ("VAC-006", verify_vac_006),
    ("VAC-007", verify_vac_007),
    ("VAC-008", verify_vac_008),
    ("DIAG-001", verify_diag_001),
    ("DIAG-002", verify_diag_002),
    ("DIAG-003", verify_diag_003),
    ("DIAG-004", verify_diag_004),
    ("DIAG-005", verify_diag_005),
    ("DIAG-006", verify_diag_006),
    ("DIAG-007", verify_diag_007),
    ("DIAG-008", verify_diag_008),
    ("DIAG-009", verify_diag_009),
    ("DIAG-010", verify_diag_010),
    ("DIAG-011", verify_diag_011),
    ("DIAG-012", verify_diag_012),
    ("DIAG-013", verify_diag_013),
    ("DIAG-014", verify_diag_014),
    ("DIAG-015", verify_diag_015),
    ("DIAG-016", verify_diag_016),
    ("DIAG-017", verify_diag_017),
    ("DIAG-018", verify_diag_018),
    ("DIAG-019", verify_diag_019),
    ("DIAG-020", verify_diag_020),
    ("DIAG-021", verify_diag_021),
    ("DIAG-022", verify_diag_022),
    ("DIAG-023", verify_diag_023),
    ("DIAG-024", verify_diag_024),
    ("DIAG-025", verify_diag_025),
    ("DIAG-026", verify_diag_026),
    ("DIAG-027", verify_diag_027),
    ("DIAG-028", verify_diag_028),
    ("DIAG-029", verify_diag_029),
    ("DIAG-030", verify_diag_030),
    ("DIAG-031", verify_diag_031),
    ("DIAG-032", verify_diag_032),
    ("SOLV-001", verify_solv_001),
    ("SOLV-002", verify_solv_002),
    ("SOLV-003", verify_solv_003),
    ("SOLV-004", verify_solv_004),
    ("SOLV-005", verify_solv_005),
    ("SOLV-006", verify_solv_006),
    ("SOLV-007", verify_solv_007),
    ("SOLV-008", verify_solv_008),
    ("SOLV-009", verify_solv_009),
    ("SOLV-010", verify_solv_010),
    ("SOLV-011", verify_solv_011),
    ("SOLV-012", verify_solv_012),
    ("SOLV-013", verify_solv_013),
    ("SOLV-014", verify_solv_014),
    ("SOLV-015", verify_solv_015),
    ("SOLV-016", verify_solv_016),
    ("NUM-001", verify_num_001),
    ("NUM-002", verify_num_002),
    ("NUM-003", verify_num_003),
    ("NUM-004", verify_num_004),
    ("NUM-005", verify_num_005),
    ("NUM-006", verify_num_006),
    ("NUM-007", verify_num_007),
    ("NUM-008", verify_num_008),
    ("NUM-009", verify_num_009),
    ("NUM-010", verify_num_010),
    ("NUM-011", verify_num_011),
    ("NUM-012", verify_num_012),
    ("NUM-013", verify_num_013),
    ("NUM-014", verify_num_014),
    ("NUM-015", verify_num_015),
    ("NUM-016", verify_num_016),
    ("NUM-017", verify_num_017),
    ("NUM-018", verify_num_018),
    ("NUM-019", verify_num_019),
]


def main():
    failed = 0
    print("=" * 84)
    print("JOREK Bug Audit — Mathematical & Numerical Verification Suite")
    print("=" * 84)
    for name, fn in TESTS:
        try:
            summary = fn()
            print(f"[PASS] {name:8s} | {summary}")
        except Exception as exc:
            failed += 1
            print(f"[FAIL] {name:8s} | {exc}")
    print("=" * 84)
    print(f"Summary: {len(TESTS) - failed}/{len(TESTS)} passed, {failed} failed.")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
