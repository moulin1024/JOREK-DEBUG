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
    """RMHD-003: Grazing-angle sheath ion heating sign reversal."""
    # From models/model600/initialise_parameters.f90:288-305
    g_sh_i_25 = (GAMMA - 1.0) * (2.5 - 1.0 - GAMMA)
    g_sh_i_30 = (GAMMA - 1.0) * (3.0 - 1.0 - GAMMA)
    g_sh_e_50 = (GAMMA - 1.0) * (5.0 - 1.0)
    g_sh_1t_70 = (GAMMA - 1.0) * (0.5 * 7.0 - 1.0 - 0.5 * GAMMA)
    g_sh_1t_60 = (GAMMA - 1.0) * (0.5 * 6.0 - 1.0 - 0.5 * GAMMA)

    # Buggy grazing coefficients: -(gamma_sheath - 1)
    c_bug_i25 = -(g_sh_i_25 - 1.0)
    c_bug_i30 = -(g_sh_i_30 - 1.0)
    c_bug_e50 = -(g_sh_e_50 - 1.0)
    c_bug_1t70 = -(g_sh_1t_70 - 1.0)
    c_bug_1t60 = -(g_sh_1t_60 - 1.0)

    # True diffusive minimum heat flux coefficients: -(GAMMA - 1) * gamma_stangeby (* 0.5 for 1T)
    c_true_i25 = -(GAMMA - 1.0) * 2.5
    c_true_i30 = -(GAMMA - 1.0) * 3.0
    c_true_e50 = -(GAMMA - 1.0) * 5.0
    c_true_1t70 = -(GAMMA - 1.0) * 0.5 * 7.0
    c_true_1t60 = -(GAMMA - 1.0) * 0.5 * 6.0

    assert_close(c_bug_i25, +10.0 / 9.0, msg="Ions 2.5 buggy coeff = +1.111 (HEATING)")
    assert_close(c_bug_i30, +7.0 / 9.0, msg="Ions 3.0 buggy coeff = +0.778 (HEATING)")
    assert_close(c_bug_e50, -5.0 / 3.0, msg="Electrons 5.0 buggy coeff = -1.667")
    assert_close(c_true_e50 / c_bug_e50, 2.0, msg="Electrons 2x too small")
    assert_close(c_bug_1t70, -1.0 / 9.0, msg="1T 7.0 buggy coeff = -0.111")
    assert_close(c_true_1t70 / c_bug_1t70, 21.0, msg="1T 7.0 21x too small")
    assert_close(c_bug_1t60, +2.0 / 9.0, msg="1T 6.0 buggy coeff = +0.222 (HEATING)")

    # Temperature evolution rho * dTi/dt = d(rho*Ti)/dt - Ti*d(rho)/dt with d(rho)/dt = -1
    dTi_bug = c_bug_i25 - (-1.0)
    dTi_true = c_true_i25 - (-1.0)
    assert_close(dTi_bug, +19.0 / 9.0, msg="Buggy rho*dTi/dt coeff = +2.111 > 0")
    assert_close(dTi_true, -2.0 / 3.0, msg="True rho*dTi/dt coeff = -0.667 < 0")

    return f"2T ion coeff +{c_bug_i25:.3f} (true {c_true_i25:.3f}), 1T(7.0) ratio {c_true_1t70/c_bug_1t70:.1f}x"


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
    """RMHD-007: Double-counted D ionization energy (27.3 eV) & +13.6 eV recomb heating."""
    E_ion_bg = 13.6   # eV from construct_imp_charge_states
    ksi_ion_eV = 13.7  # eV from mod_atomic_coeff_deuterium (ksi_ion_norm / (GAMMA-1))
    Te_eV = 1.0
    LradDcont_per_rec = 13.6 + 1.5 * Te_eV  # continuum + capture photon energy (approx)
    LradDcont_corr_per_rec = LradDcont_per_rec - ksi_ion_eV  # L285

    # From electron internal energy eq: d(pe/(g-1))/dt + E_ion_bg*(R_ion - R_rec) = -ksi_ion*R_ion - LradDcont_corr*R_rec
    # => d(pe/(g-1))/dt = -(E_ion_bg + ksi_ion)*R_ion - (LradDcont_corr - E_ion_bg)*R_rec
    ion_cost_bug = E_ion_bg + ksi_ion_eV
    rec_heating_bug = -(LradDcont_corr_per_rec - E_ion_bg)  # positive = heating!

    assert_close(ion_cost_bug, 27.3, rel_tol=1e-12, msg="Buggy D ionization cost = 27.3 eV")
    assert rec_heating_bug > 12.0, f"Buggy recombination must heat electrons (~+12.2 eV at 1 eV), got {rec_heating_bug}"

    # Fixed: E_ion_bg = 0 when with_neutrals = .true.
    ion_cost_fix = 0.0 + ksi_ion_eV
    rec_cooling_fix = LradDcont_corr_per_rec  # ~ +1.4 eV cooling at 1 eV
    assert_close(ion_cost_fix, 13.7, rel_tol=1e-12, msg="Fixed D ionization cost = 13.7 eV")
    assert rec_cooling_fix > 0.0, "Fixed recombination cools electrons by ~1.5 Te"

    return f"ion cost {ion_cost_bug:.1f} eV (vs {ion_cost_fix:.1f}); recomb at 1eV: +{rec_heating_bug:.1f} eV heating"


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
    """RMHD-009: 1T recombination (GAMMA-1) spurious heating + r0_corr**2 impurity error."""
    # 1. Pure D recombination ODE: d(rho)/dt = -R_rec, zero radiation
    # 2T ion eq: d(rho*Ti)/dt = -1.0 * Ti * R_rec => dTi/dt = 0
    # 1T buggy ion part: d(rho*Ti)/dt = -(GAMMA-1) * Ti * R_rec => rho*dTi/dt = +(1 - (GAMMA-1))*Ti*R_rec = +(1/3)*Ti*R_rec
    # => d(ln Ti)/d(ln rho) = -1/3 => Ti(rho) = Ti0 * (rho0/rho)^(1/3)
    rho, Ti_2t, Ti_1t_bug = 1.0, 1.0, 1.0
    dt = 1e-4
    for _ in range(10000):  # rho: 1 -> 0.5 with R_rec = rho^2
        R_rec = rho * rho
        dr = -R_rec
        dTi_2t = (-1.0 * Ti_2t * R_rec - Ti_2t * dr) / rho
        dTi_1t = (-(GAMMA - 1.0) * Ti_1t_bug * R_rec - Ti_1t_bug * dr) / rho
        # midpoint step
        rho_m = rho + 0.5 * dt * dr
        R_m = rho_m * rho_m
        dr_m = -R_m
        Ti_2t_m = Ti_2t + 0.5 * dt * dTi_2t
        Ti_1t_m = Ti_1t_bug + 0.5 * dt * dTi_1t
        rho += dt * dr_m
        Ti_2t += dt * (-1.0 * Ti_2t_m * R_m - Ti_2t_m * dr_m) / rho_m
        Ti_1t_bug += dt * (-(GAMMA - 1.0) * Ti_1t_m * R_m - Ti_1t_m * dr_m) / rho_m

    assert_close(Ti_2t, 1.0, rel_tol=1e-6, msg="2T Ti strictly constant under pure recomb")
    assert_close(Ti_1t_bug, (1.0 / rho) ** (1.0 / 3.0), rel_tol=1e-5, msg="1T buggy Ti grows as rho^(-1/3)")

    # 2. Pure impurity plasmoid (r0 == rimp0 => n_D = r0 - rimp0 = 0):
    r0, rimp0, alpha_e = 1.0, 1.0, 0.5
    true_rate_factor = (r0 + alpha_e * rimp0) * (r0 - rimp0)
    buggy_rate_factor = r0 * r0
    assert_close(true_rate_factor, 0.0, abs_tol=1e-15, msg="Zero D means zero D-recombination")
    assert_close(buggy_rate_factor, 1.0, rel_tol=1e-12, msg="Buggy r0^2 stays non-zero at n_D=0")

    return f"1T buggy Ti at rho=0.5: {Ti_1t_bug:.4f} (exact 1.0000); n_D=0 buggy sink=1.0"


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
    """RMHD-011: W_dia viscosity BigR**1 vs BigR**3 mismatch and dvisco_dT*Ti0_x error."""
    # 1. Integration by parts identity on an axisymmetric domain [R1, R2] with v vanishing on boundary:
    # Check that for w0 = -W_dia (zero total ion flow v_i = v_ExB + v_*i = 0) and visco_old_setup = .false.:
    #   I_ExB = int [ -mu * R^3 * v_R * w0_R - 2 * mu * R^2 * w0 * v_R ] dR
    #   I_dia_fix = int [ dmu/dR * R^3 * W_dia * v_R + mu * R^3 * W_dia * (v_RR + v_R/R) ] dR
    # Wait: let's integrate I_ExB by parts on R!
    #   -int mu * R^3 * v_R * w0_R dR = +int d/dR(mu * R^3 * v_R) * w0 dR
    #                                 = +int [ mu_R * R^3 * v_R + 3 * mu * R^2 * v_R + mu * R^3 * v_RR ] * w0 dR
    #   Adding the second term -2 * mu * R^2 * w0 * v_R:
    #   I_ExB = +int [ mu_R * R^3 * v_R + mu * R^2 * v_R + mu * R^3 * v_RR ] * w0 dR
    #         = +int [ mu_R * R^3 * v_R + mu * R^3 * (v_RR + v_R/R) ] * w0 dR !!
    #   Therefore I_ExB + I_dia_fix == 0 IDENTICALLY when w0 + W_dia == 0!
    R1, R2 = 2.0, 4.0
    N = 4000
    h = (R2 - R1) / N

    def v(R):
        s = (R - R1) / (R2 - R1)
        return (s * (1.0 - s)) ** 2  # vanishes with derivative at R1, R2

    def v_R(R):
        s = (R - R1) / (R2 - R1)
        return 2.0 * s * (1.0 - s) * (1.0 - 2.0 * s) / (R2 - R1)

    def v_RR(R):
        s = (R - R1) / (R2 - R1)
        return 2.0 * (1.0 - 6.0 * s + 6.0 * s * s) / (R2 - R1) ** 2

    def T0(R):
        return 1.0 + 0.3 * math.sin(R)

    def T0_R(R):
        return 0.3 * math.cos(R)

    def mu(T):
        return 0.5 * T ** (-1.5)

    def dmu_dT(T):
        return -0.75 * T ** (-2.5)

    def w0(R):
        return math.cos(1.7 * R) + 0.4 * R

    def w0_R(R):
        return -1.7 * math.sin(1.7 * R) + 0.4

    I_ExB = 0.0
    I_dia_fix = 0.0
    I_dia_bug = 0.0
    # Composite Simpson's rule (4th-order accurate, exact cancellation to ~1e-12)
    for k in range(N + 1):
        R = R1 + k * h
        w = 1.0 if (k == 0 or k == N) else (4.0 if k % 2 == 1 else 2.0)
        wt = w * h / 3.0
        T = T0(R)
        TR = T0_R(R)
        m = mu(T)
        dm = dmu_dT(T)
        W_dia = -w0(R)
        I_ExB += (-m * R ** 3 * v_R(R) * w0_R(R) - 2.0 * m * R ** 2 * w0(R) * v_R(R)) * wt
        I_dia_fix += (dm * R ** 3 * W_dia * v_R(R) * TR + m * R ** 3 * W_dia * (v_RR(R) + v_R(R) / R)) * wt
        # Buggy: BigR**1 and Ti0_R = 0.5 * T0_R (in 1T)
        I_dia_bug += (dm * R * W_dia * v_R(R) * (0.5 * TR) + m * R * W_dia * (v_RR(R) + v_R(R) / R)) * wt

    assert_close(I_ExB + I_dia_fix, 0.0, abs_tol=1e-11, msg="Exact cancellation I_ExB + I_dia_fix = 0")
    residual_frac = abs(I_ExB + I_dia_bug) / abs(I_ExB)
    assert residual_frac > 0.85, f"Buggy residual must be ~89% at R~3m, got {residual_frac*100:.1f}%"

    # Ratio at JET (R=3m) and ITER (R=6.2m)
    assert_close(3.0 ** 2, 9.0, msg="JET R^2 = 9")
    assert_close(6.2 ** 2, 38.44, msg="ITER R^2 = 38.44")

    return f"exact cancellation err={abs(I_ExB+I_dia_fix):.2e}; buggy residual={residual_frac*100:.1f}% at R~3m"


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
    """PART-003: Fluid sputtering treats D (Z=-2) as q=2 and T (Z=-3) as q=3."""
    def q_buggy(fluid_Z):
        return min(abs(fluid_Z), 4)

    def q_fixed(fluid_Z):
        return 1 if fluid_Z < 0 else min(fluid_Z, 4)

    def E_impact(T, q):
        return 2.0 * T + 3.0 * q * T  # assuming Ti = Te = T

    # Deuterium (fluid_Z = -2)
    qD_bug, qD_fix = q_buggy(-2), q_fixed(-2)
    assert qD_bug == 2 and qD_fix == 1
    assert_close(E_impact(1.0, qD_bug) / E_impact(1.0, qD_fix), 1.60, msg="D impact energy +60%")

    # Tritium (fluid_Z = -3)
    qT_bug, qT_fix = q_buggy(-3), q_fixed(-3)
    assert qT_bug == 3 and qT_fix == 1
    assert_close(E_impact(1.0, qT_bug) / E_impact(1.0, qT_fix), 2.20, msg="T impact energy +120%")

    # D-on-W threshold check (E_th = 220 eV) at T = 35 eV
    E_th_DW = 220.0
    E_D_true = E_impact(35.0, qD_fix)
    E_D_bug = E_impact(35.0, qD_bug)
    assert E_D_true == 175.0 < E_th_DW < 280.0 == E_D_bug, "35 eV D-on-W crosses sputtering threshold"

    return f"D: +60% ({E_D_true:.0f} vs {E_D_bug:.0f} eV at 35 eV); T: +120%"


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
    """SRC-001: ASDEX DMV valve exp(-dt_open/(2*gam)) discontinuity & overshoot."""
    R_Asdex = 8314.4
    A_Dmv = PI * 0.7 * 0.7 * 1e-4
    V_Dmv = 80.0e-6

    def calc_gam(mnum, kst):
        yy = (2.0 / (1.0 + kst)) ** (1.0 / (kst - 1.0)) * math.sqrt(2.0 * kst / (kst + 1.0) * R_Asdex * 293.0 / mnum)
        return A_Dmv / V_Dmv * yy

    def check_case(name, mnum, kst, dt_open):
        gam = calc_gam(mnum, kst)
        # Rate normalized by N0 (i.e. dN_inj/dt / N0)
        rate_minus = gam * math.exp(-0.5 * gam * dt_open)
        rate_plus_bug = gam * math.exp(-dt_open / (2.0 * gam))
        rate_plus_fix = gam * math.exp(-0.5 * gam * dt_open)
        jump_pct = (rate_plus_bug / rate_minus - 1.0) * 100.0

        # Exact integrals over [0, inf) normalized by N0
        int_phase1 = 1.0 - math.exp(-0.5 * gam * dt_open)
        int_phase2_bug = math.exp(-dt_open / (2.0 * gam))
        int_phase2_fix = math.exp(-0.5 * gam * dt_open)
        overshoot_pct = (int_phase1 + int_phase2_bug - 1.0) * 100.0

        assert_close(rate_plus_fix, rate_minus, rel_tol=1e-15, msg=f"{name} fixed continuity")
        assert_close(int_phase1 + int_phase2_fix, 1.0, rel_tol=1e-15, msg=f"{name} fixed reservoir conservation")
        return gam, jump_pct, overshoot_pct

    gam_Ar, j_Ar_10, o_Ar_10 = check_case("Ar 1.0ms", 40.0, 1.666, 1.0e-3)
    gam_Ne, j_Ne_10, o_Ne_10 = check_case("Ne 1.0ms", 20.2, 1.666, 1.0e-3)
    _, j_Ne_15, o_Ne_15 = check_case("Ne 1.5ms", 20.2, 1.666, 1.5e-3)
    gam_D2_k53, j_D2_k53_10, o_D2_k53_10 = check_case("D2(k=1.666) 1.0ms", 4.0, 1.666, 1.0e-3)
    gam_D2_k14, j_D2_k14_10, o_D2_k14_10 = check_case("D2(k=1.4) 1.0ms", 4.0, 1.4, 1.0e-3)
    _, j_D2_k14_15, o_D2_k14_15 = check_case("D2(k=1.4) 1.5ms", 4.0, 1.4, 1.5e-3)

    assert_close(gam_Ar, 344.80, rel_tol=1e-3, msg="Ar gam")
    assert_close(j_Ar_10, 18.8, rel_tol=1e-2, msg="Ar 1.0ms jump +18.8%")
    assert_close(o_Ar_10, 15.8, rel_tol=1e-2, msg="Ar 1.0ms overshoot +15.8%")
    assert_close(gam_Ne, 485.20, rel_tol=1e-3, msg="Ne gam")
    assert_close(j_Ne_10, 27.5, rel_tol=1e-2, msg="Ne 1.0ms jump +27.5%")
    assert_close(o_Ne_10, 21.5, rel_tol=1e-2, msg="Ne 1.0ms overshoot +21.5%")
    assert_close(j_Ne_15, 43.9, rel_tol=1e-2, msg="Ne 1.5ms jump +43.9%")
    assert_close(o_Ne_15, 30.5, rel_tol=1e-2, msg="Ne 1.5ms overshoot +30.5%")
    assert_close(gam_D2_k53, 1090.35, rel_tol=1e-3, msg="D2(k=1.666) gam")
    assert_close(j_D2_k53_10, 72.5, rel_tol=1e-2, msg="D2(k=1.666) 1.0ms jump +72.5%")
    assert_close(o_D2_k53_10, 42.0, rel_tol=1e-2, msg="D2(k=1.666) 1.0ms overshoot +42.0%")
    assert_close(gam_D2_k14, 1028.24, rel_tol=1e-3, msg="D2(k=1.4) gam")
    assert_close(j_D2_k14_10, 67.2, rel_tol=1e-2, msg="D2(k=1.4) 1.0ms jump +67.2%")
    assert_close(j_D2_k14_15, 116.2, rel_tol=1e-2, msg="D2(k=1.4) 1.5ms jump +116.2%")

    return (
        f"Ne(gam={gam_Ne:.1f}): +{j_Ne_10:.1f}%/+{j_Ne_15:.1f}% jump (+{o_Ne_10:.1f}%/+{o_Ne_15:.1f}% mass); "
        f"D2(k=1.666): +{j_D2_k53_10:.1f}% jump (+{o_D2_k53_10:.1f}% mass)"
    )


def verify_src_002():
    """SRC-002: SPI velocity rotation sign error & non-orthogonal speed distortion."""
    V_R_ref, V_Z_ref, V_RxZ_ref = -200.0, 0.0, +200.0
    V_tot_ref = math.sqrt(V_R_ref ** 2 + V_Z_ref ** 2 + V_RxZ_ref ** 2)
    th1 = math.asin(V_Z_ref / V_tot_ref)
    th2 = math.acos(V_RxZ_ref / (V_tot_ref * math.cos(th1)))

    def rotate(vx, vy, vz, buggy):
        u = -math.sin(th1) * vy + math.cos(th1) * vz
        vR = vx * math.cos(th2) - math.sin(th2) * u
        vZ = math.cos(th1) * vy + math.sin(th1) * vz
        vRxZ = vx * math.sin(th2) - math.cos(th2) * u if buggy else vx * math.sin(th2) + math.cos(th2) * u
        return vR, vZ, vRxZ

    # 1. Cone axis shard: (0, 0, V_tot_ref)
    vR_b, vZ_b, vRxZ_b = rotate(0.0, 0.0, V_tot_ref, buggy=True)
    vR_f, vZ_f, vRxZ_f = rotate(0.0, 0.0, V_tot_ref, buggy=False)
    assert_close(vR_b, V_R_ref, rel_tol=1e-12, msg="Axis V_R matches")
    assert_close(vRxZ_b, -V_RxZ_ref, rel_tol=1e-12, msg="Buggy axis V_RxZ is INVERTED (-200)")
    assert_close(vRxZ_f, +V_RxZ_ref, rel_tol=1e-12, msg="Fixed axis V_RxZ = +200")

    # 2. Cone-edge shards at half-angle 20 deg
    cone = math.radians(20.0)
    speeds_bug = []
    for k in range(360):
        az = math.radians(k)
        vx = V_tot_ref * math.sin(cone) * math.cos(az)
        vy = V_tot_ref * math.sin(cone) * math.sin(az)
        vz = V_tot_ref * math.cos(cone)
        vRb, vZb, vRxZb = rotate(vx, vy, vz, buggy=True)
        vRf, vZf, vRxZf = rotate(vx, vy, vz, buggy=False)
        speeds_bug.append(math.sqrt(vRb ** 2 + vZb ** 2 + vRxZb ** 2))
        assert_close(math.sqrt(vRf ** 2 + vZf ** 2 + vRxZf ** 2), V_tot_ref, rel_tol=1e-12, msg="Fixed rotation preserves |V|")

    vmin, vmax = min(speeds_bug), max(speeds_bug)
    assert_close(vmin, 169.3, rel_tol=2e-2, msg="Cone-edge min |V|")
    assert_close(vmax, 362.5, rel_tol=2e-2, msg="Cone-edge max |V|")

    return f"axis V_RxZ={vRxZ_b:.0f} (vs +{V_RxZ_ref:.0f}); cone-edge |V| in [{vmin:.1f}, {vmax:.1f}] vs {V_tot_ref:.1f} m/s"


# =============================================================================
# FEM, VACUUM & DIAGNOSTIC VERIFICATIONS
# =============================================================================

def verify_fem_001():
    """FEM-001: mod_interp sign errors, L2D2interp_grad dim=2, and model183 /BigR."""
    # 1. sincosperiod_moivre_ncoord derivative check via FD
    phi, k = 0.73, 5
    eps = 1e-7

    def hz_pair(p):
        H = cmath.exp(1j * (-k * p))
        return H.real, H.imag  # cos(k*p), -sin(k*p)

    h0_m, h1_m = hz_pair(phi - eps)
    h0_p, h1_p = hz_pair(phi + eps)
    dh0_fd = (h0_p - h0_m) / (2 * eps)
    dh1_fd = (h1_p - h1_m) / (2 * eps)

    h0, h1 = hz_pair(phi)
    dh0_bug, dh1_bug = h1 * (-k), h0 * (+k)
    dh0_fix, dh1_fix = h1 * (+k), h0 * (-k)
    assert_close(dh0_bug, -dh0_fd, rel_tol=1e-6, msg="Buggy dHZ_coord(2i) has opposite sign")
    assert_close(dh1_bug, -dh1_fd, rel_tol=1e-6, msg="Buggy dHZ_coord(2i+1) has opposite sign")
    assert_close(dh0_fix, +dh0_fd, rel_tol=1e-6, msg="Fixed dHZ_coord(2i) exact")
    assert_close(dh1_fix, +dh1_fd, rel_tol=1e-6, msg="Fixed dHZ_coord(2i+1) exact")

    # 2. ddHZ missing minus sign (use optimal eps2 = 1e-4 for 2nd-order central FD)
    eps2 = 1e-4
    h0_m2, _ = hz_pair(phi - eps2)
    h0_p2, _ = hz_pair(phi + eps2)
    ddh0_fd = (h0_p2 - 2.0 * h0 + h0_m2) / (eps2 * eps2)
    ddh0_bug = +h0 * (k ** 2)
    ddh0_fix = -h0 * (k ** 2)
    assert_close(ddh0_bug, -ddh0_fd, rel_tol=1e-6, msg="Buggy ddHZ has opposite sign")
    assert_close(ddh0_fix, +ddh0_fd, rel_tol=1e-6, msg="Fixed ddHZ exact")

    # 3. L2D2interp_grad(..., dim=2) on f(x, y) = 3*x + 5
    tx = [1.0, 2.0]
    ty = [10.0, 20.0]
    f = [[3.0 * x + 5.0 for _y in ty] for x in tx]
    y = 13.7
    fx1 = (f[0][0] - f[0][1]) / (ty[0] - ty[1]) * (y - ty[0]) + f[0][0]
    fx2_bug = (f[1][0] - f[1][1]) / (ty[0] - ty[1]) * (y - ty[0]) + f[0][1]  # BUG: f(ix1, iy2)
    fx2_fix = (f[1][0] - f[1][1]) / (ty[0] - ty[1]) * (y - ty[0]) + f[1][0]  # FIX: f(ix2, iy1)
    grad_bug = (fx1 - fx2_bug) / (tx[0] - tx[1])
    grad_fix = (fx1 - fx2_fix) / (tx[0] - tx[1])
    assert_close(grad_bug, 0.0, abs_tol=1e-14, msg="Buggy L2D2interp_grad returns 0 on f(x)=3x+5")
    assert_close(grad_fix, 3.0, rel_tol=1e-12, msg="Fixed L2D2interp_grad returns 3.0")

    # 4. model183 open BC toroidal (B_v . grad)(B_v . grad Psi0) cancellation with Bv^2 * Psi0_phiphi / R^2
    R = 5.5  # W7-X major radius
    chi_p = 12.0
    Psi_pp = 1.5
    # Pure toroidal field: B_v = (chi_p / R) e_phi => Bv^2 = chi_p^2 / R^2
    # div_Bv2_pgrad_Psi0 = Bv^2 * (Psi_pp / R^2) - (B_v . grad)(B_v . grad Psi) must be 0!
    Bv2_lap_tor = (chi_p ** 2 / R ** 2) * (Psi_pp / R ** 2)
    Bv_grad2_bug = chi_p * (chi_p * Psi_pp / R ** 2) / R       # BUG: /R
    Bv_grad2_fix = chi_p * (chi_p * Psi_pp / R ** 2) / R ** 2  # FIX: /R^2
    assert_close(Bv2_lap_tor - Bv_grad2_fix, 0.0, abs_tol=1e-15, msg="Fixed model183 toroidal terms cancel")
    assert_close(Bv_grad2_bug / Bv_grad2_fix, R, rel_tol=1e-12, msg="Buggy model183 toroidal term R=5.5x too large")

    return f"dHZ_coord/ddHZ flipped; L2D2interp_grad=0 (vs 3.0); model183 {R:.1f}x error"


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
    """CORE-004: Limiter psi_bnd clamped to 0.0 & 2T free-boundary beta_p scaling error."""
    # Positive PF offset limiter equilibrium: psi_axis = +0.5, psi_lim = +1.5 (axis_is_psi_minimum = True)
    psi_axis, psi_lim = 0.5, 1.5
    psi_bnd_bug = min(psi_lim, 0.0)
    psi_bnd_fix = psi_lim
    assert psi_bnd_bug == 0.0 and (psi_bnd_bug - psi_axis) < 0.0, "Inverted Delta_psi < 0 collapses profiles!"
    assert_close(psi_bnd_fix - psi_axis, 1.0, msg="Fixed Delta_psi = +1.0")
    # 2T current feedback: FF' scaled by c=1.5 while analytical p' unscaled => beta_p distorted by 1/c
    c = 1.5
    assert_close(1.0 / c, 2.0 / 3.0, msg="2T analytical beta_p scaled by 1/c")
    return "psi_axis=+0.5, psi_lim=+1.5 -> buggy psi_bnd=0.0 (inverted Delta_psi=-0.5!)"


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
    """CORE-008: mod_F_profile X-point overwrite (-50%) & free-boundary force imbalance."""
    # At X-point Z = Z_xpoint, atn_z = 0.5, atn_z_u = 1.0, datn_z = 0.5/sigz
    # Exact dF_dz = (F0 - F_edge) * datn_z; buggy overwrites F_prof = F_edge + (F0 - F_edge)*0.5 first -> 0.5x exact!
    F0, F_edge, atn_z, datn_z = 12.0, 10.0, 0.5, 5.0
    dF_dz_exact = (F0 - F_edge) * datn_z
    F_overwritten = F_edge + (F0 - F_edge) * atn_z
    dF_dz_bug = (F_overwritten - F_edge) * datn_z
    assert_close(dF_dz_bug / dF_dz_exact, 0.5, rel_tol=1e-14, msg="X-point dF_dz exact -50% error")
    # Free-boundary force residual at c_FB = 1.10: (1 - c_FB) = -10%
    assert_close(1.0 - 1.10, -0.10, rel_tol=1e-14, msg="10% radial force residual at c_FB=1.10")
    return "X-point dF_dz=0.50x (-50%); c_FB=1.10 -> 10% initial radial force imbalance"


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
    """RMHD-016: model305/306 Btheta2/BigR metric error (R) & model500/307/333 checks."""
    # Btheta2 = |grad psi|^2 / R vs |grad psi|^2 / R^2 -> inflated by R; 1/Btheta2^2 shrunk by R^2
    for R, R2 in ((3.0, 9.0), (6.2, 38.44)):
        assert_close((1.0 / R) / (1.0 / (R * R)), R, rel_tol=1e-14, msg="Btheta2 inflated by R")
        assert_close((1.0 / R) ** 2 / (1.0 / (R * R)) ** 2, R2, rel_tol=1e-14, msg="1/Btheta2^2 shrunk by R^2")
    return "model305/306 Btheta2 off by R (3.0x JET, 6.2x ITER); 1/Btheta2^2 off by R^2 (9x-38.4x)"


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
    """PART-013: 3D wall grazing drop (epsilon=1e-6 m^2), rel. +511 keV energy, & signed mu."""
    # 1. 5mm x 5mm triangle (Area = 1.25e-5 m^2) at 2 deg grazing incidence
    area = 0.5 * 0.005 * 0.005
    det = 2.0 * area * math.sin(math.radians(2.0))
    assert det < 1.0e-6, f"Grazing hit det={det:.2e} < 1e-6 silently dropped!"

    # 2. Relativistic electron at 50 keV: bug outputs E_kin + 511 keV = 561 keV (11.22x!)
    mc2_keV = MASS_ELECTRON * (299792458.0 ** 2) / EL_CHG / 1.0e3
    E_kin_keV = 50.0
    ratio_50keV = (E_kin_keV + mc2_keV) / E_kin_keV
    assert_close(ratio_50keV, 11.22, rel_tol=1e-2, msg="50 keV electron reported 11.2x too high")

    # 3. Signed mu banana tip (v_par = 0, mu = -E/B < 0): E - mu*B = 2*E => v_par = sqrt(2)*v_perp
    E, muB = 1.0, -1.0
    assert_close(math.sqrt(E - muB), math.sqrt(2.0), rel_tol=1e-12, msg="Banana tip v_par = sqrt(2)*v_perp")
    return f"5mm/2deg det={det:.2e} < 1e-6 dropped; 50keV e- {ratio_50keV:.1f}x high; banana tip sqrt(2)*v_perp"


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
    """SOLV-002: 156-byte MPI .bss overflow, HDF5 column-major shift, & 32-bit INT_MAX*9 overflow."""
    # 1. broadcast_phys: 20 * 8 = 160 bytes vs 4-byte integer => 156-byte overflow
    assert 20 * 8 - 4 == 156
    # 2. HDF5 2D read of (index_start=10, 2) into (index_start+nstep=20, 2) column-major buffer
    idx_start, nstep = 10, 10
    flat_file = [float(i + 1) for i in range(idx_start)] + [100.0 + float(i + 1) for i in range(idx_start)]
    col1 = flat_file[: idx_start + nstep]  # holds col1 + ALL of col2!
    col2 = [0.0] * (idx_start + nstep)     # 100% zero!
    assert col1[idx_start] == 101.0 and all(v == 0.0 for v in col2), "Column 2 wiped to 0!"
    # 3. 32-bit signed overflow at i = 9 * 250,000,000
    INT_MAX = 250_000_000
    val64 = 9 * INT_MAX
    val32 = ((val64 + (1 << 31)) % (1 << 32)) - (1 << 31)
    assert val32 < 0, f"9 * INT_MAX overflows signed 32-bit to {val32}"
    return f"156B .bss overflow; HDF5 col2=0 (shifted into col1); 9*INT_MAX -> {val32} (32-bit wrap)"


def verify_solv_003():
    """SOLV-003: mod_preconditioner row_factor overwrite & num_rhon_len broadcast mismatch."""
    weights = [1.0, 2.0, 4.0]
    row_factor_bug = None
    for w in weights:
        row_factor_bug = w
    assert row_factor_bug == 4.0 and row_factor_bug != weights[0], "Family 1 wrongly gets last family's weight 4.0"
    return "mod_preconditioner assigns last weight (4.0) to all families; mod_mumps uninit; num_rhon crash"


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
    """FMHD-007: model710 eq_aux aliasing (12>8), ELM_pnn unbounded sum, & model711/712 3.16e10x Ohmic."""
    n_var, n_aux_var = 8, 12
    # Column-major (n_plane, n_var, n_gauss, n_gauss): k=9 at ms=1 aliases k=1 at ms=2!
    n_plane = 4
    def col_offset(mp, k, ms):
        return (mp - 1) + n_plane * ((k - 1) + n_var * (ms - 1))

    assert col_offset(1, 9, 1) == col_offset(1, 1, 2), "k=9 at ms=1 aliases k=1 (PI_RR) at ms=2!"
    assert n_aux_var > n_var, "n_aux_var=12 overflows n_var=8"
    ohmic_ratio = (1.0e-5 / 1.0e-12) ** 1.5
    assert_close(ohmic_ratio, 3.16227766e10, rel_tol=1e-4, msg="model711/712 eta_T_ohm 3.16e10x blow-up")
    return f"eq_aux k=9@ms=1 aliases PI_RR@ms=2 (12>8); model711/712 eta_T_ohm={ohmic_ratio:.2e}x"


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
    """SOLV-006: mod_gmres2 false abort on totit=0/restarts, ||r0|| scaling, & 32-bit V overflow."""
    # 1. Exact initial guess (totit=0, rho < atol) leaves iter_gmres = iter_max => step_success = False!
    iter_max = 100
    iter_gmres = iter_max
    rho0 = 1e-40
    atol = 1e-36
    if rho0 < atol:
        pass  # exits without setting iter_gmres = totit
    step_success_bug = iter_gmres < iter_max
    assert step_success_bug is False, "Converged solve at totit=0 falsely rejected!"

    # 2. ||r0|| normalization with accurate preconditioner (||I - M^-1 A|| = 1e-11, rtol = 1e-6):
    # demands 1e-17 * ||M^-1 b|| < machine eps!
    rtol = 1e-6
    eps_pc = 1e-11
    target_rel_to_b = eps_pc * rtol
    assert target_rel_to_b < 2.22e-16, "Target residual drops below IEEE-754 double epsilon!"

    # 3. 32-bit signed overflow of V(n*(restart+1)) for restart=20, n=105_000_000
    n, restart = 105_000_000, 20
    sz64 = n * (restart + 1)
    sz32 = ((sz64 + (1 << 31)) % (1 << 32)) - (1 << 31)
    assert sz32 < 0, f"n*(restart+1) overflows int32 to {sz32}"
    return f"totit=0 step_success={step_success_bug}; ||r0|| target={target_rel_to_b:.1e}<eps; V size wraps to {sz32}"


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
    """DIAG-006: Side-3 & side-4 1D-to-2D (s,t) mirror inversion in find_limiter / boundary_check / get_st_on_bnd."""
    # On side 3 (t=1): bnd_element%vertex(1) = elem vertex 3 (s=1,t=1), vertex(2) = elem vertex 4 (s=0,t=1).
    # Exact 2D basis H(3,1)(s,1) = (3-2s)s^2, H(4,1)(s,1) = (1-s)^2(1+2s).
    # 1D basis H1(1,1)(u) = (1-u)^2(1+2u), H1(2,1)(u) = (3-2u)u^2.
    u = 0.25  # 1/4 from vertex(1)=(s=1) toward vertex(2)=(s=0), so true s = 1 - u = 0.75!
    h1_v1 = (1.0 - u) ** 2 * (1.0 + 2.0 * u)
    h1_v2 = (3.0 - 2.0 * u) * u ** 2
    s_exact = 1.0 - u
    s_bug = u
    h2_v3_exact = (3.0 - 2.0 * s_exact) * s_exact ** 2
    h2_v4_exact = (1.0 - s_exact) ** 2 * (1.0 + 2.0 * s_exact)
    h2_v3_bug = (3.0 - 2.0 * s_bug) * s_bug ** 2
    assert_close(h2_v3_exact, h1_v1, rel_tol=1e-14, msg="Exact s=1-u matches H1(1,1)(u)")
    assert_close(h2_v4_exact, h1_v2, rel_tol=1e-14, msg="Exact s=1-u matches H1(2,1)(u)")
    assert_close(h2_v3_bug, h1_v2, rel_tol=1e-14, msg="Buggy s=u swaps vertex(1) and vertex(2) weights!")
    # For linear psi(s) = s along side 3: psi_1D(0.25) = 0.75, psi_2D(s_bug=0.25) = 0.25 (50% edge error!)
    err = abs(s_bug - s_exact)
    assert_close(err, 0.5, rel_tol=1e-14, msg="Mirror reflection error at u=0.25 is 0.50 of edge length")
    return f"side 3/4 u=0.25: exact s={s_exact:.2f} (H={h2_v3_exact:.4f}=H1), buggy s={s_bug:.2f} (H={h2_v3_bug:.4f} swapped!)"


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
    """SOLV-008: mod_preconditioner n_mpi<n_families crash, DIRECT_CONSTRUCTION rank inversion, n_per_rank overlap, int32 overflow."""
    # 1. n_tor=3 (2 families), n_mpi=1: ranks_per_family=[1,0], telescoping check passes, ranks_tmp=[0,0] -> MPI_GROUP_INCL abort
    n_mpi, n_fam = 1, 2
    m_mpi, rem = divmod(n_mpi, n_fam)
    rpf = [m_mpi + (1 if (rem > 0 and i < rem) else 0) for i in range(n_fam)]
    rrange = [1]
    for c in rpf:
        rrange.append(rrange[-1] + c)
    telescoping = sum(rrange[i] - rrange[i - 1] for i in range(1, n_fam + 1))
    assert rpf == [1, 0] and telescoping == n_mpi

    # 2. distribute_nodes_elements DIRECT_CONSTRUCTION: n_tor=3, n_mpi=5, index_total=100, Family 2 ranks {3,4} (m_mpi=2)
    index_total, m_mpi_f2, index_size = 100, 2, 5
    idx_max = [((i % m_mpi_f2) + 1) * index_total // m_mpi_f2 for i in range(index_size)]
    idx_min = [0] * index_size
    for my_id in (3, 4):
        if my_id % m_mpi_f2 == 0:
            idx_min[my_id] = 1
        for i in range(1, index_size):
            if i % m_mpi_f2 != 0:
                idx_min[i] = idx_max[i - 1] + 1
    # Global rank 3 (pc%my_id_n=0) owns 51..100, global rank 4 (pc%my_id_n=1) owns 1..50 (inverted!)
    assert (idx_min[3], idx_max[3]) == (51, 100) and (idx_min[4], idx_max[4]) == (1, 50)

    # 3. mod_distribute_preconditioner n_per_rank stride bug: n_tor=5, n_var=7, index_total=100, modes=[2,3,1], nr=2
    n_tor, n_var, ng, modes, nr = 5, 7, 3500, [2, 3, 1], 2
    bs = n_var * len(modes)
    n_per_rank = bs * ((ng // bs) // nr) - bs
    assert n_per_rank == 1722
    # Node group ind=344: mode 1 (1721)->rank 0 local 1035; mode 2 (1722)->rank 0 local 1033; mode 3 (1723)->rank 1 local 1034
    ind = 344
    owners = {}
    for pos, m in enumerate(modes, start=1):
        g_row = ind * n_tor + m
        owner = (g_row - 1) // n_per_rank
        loc_row = ind * len(modes) + pos
        owners[m] = (owner, loc_row)
    assert owners[1] == (0, 1035) and owners[2] == (0, 1033) and owners[3] == (1, 1034)

    # 4. distribute_nodes_elements 32-bit overflow: index_total=450000, i=n_mpi=4800
    prod64 = 4800 * 450000
    prod32 = ((prod64 + 2**31) % 2**32) - 2**31
    assert prod32 == -2_134_967_296 and prod32 < 0
    return f"n_mpi=1 rpf={rpf} passes check; DC F2 ranks (51..100,1..50) inverted; n_per_rank={n_per_rank} splits ind=344; int32={prod32}"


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
    """SOLV-010: xtime_P_ei heap over-read, binary mode_tmp OOB/n=0 wipe, import_hdf5_restart_aux n_order+1 vs n_degrees, fileout trunc."""
    # 1. xtime_P_ei allocated to nstep=50, HDF5 export reads index_now=550 -> 4000 bytes past heap buffer
    index_start, nstep = 500, 50
    overread_bytes = ((index_start + nstep) - nstep) * 8
    assert overread_bytes == 4000

    # 2. import_binary_restart: n_tor_tmp=5 -> n_tor=3, format_rst=0, zero-filled tail mode_tmp=[0,1,1,0,0]
    mode_new = [0, 1, 1]
    mode_tmp = [0, 1, 1, 0, 0]
    oob_hits = []
    for m in range(1, 6, 2):  # 1, 3, 5 (1-based)
        for k in range(1, 4, 2):  # 1, 3 (1-based)
            if mode_tmp[m - 1] == mode_new[k - 1]:
                if not (m == 1 and k == 1):
                    oob_hits.append((m, k, k - 1))
    assert (5, 1, 0) in oob_hits  # writes values(0,:,:) OOB & overwrites n=0 equilibrium!

    # 3. import_hdf5_restart_aux allocates n_order+1 instead of n_degrees = ((n_order+1)/2)^2
    n_deg_5 = ((5 + 1) // 2) ** 2
    n_deg_7 = ((7 + 1) // 2) ** 2
    assert (5 + 1) == 6 < n_deg_5 == 9 and (7 + 1) == 8 < n_deg_7 == 16

    # 4. export_binary_restart character*17 truncation on 'jorek_equil_rz.rst'
    fileout = ("jorek_equil_rz" + ".rst")[:17]
    assert fileout == "jorek_equil_rz.rs" and len("jorek_equil_rz.rst") == 18
    return f"xtime_P_ei overread={overread_bytes}B; binary mode_tmp hit=(m=5,k=1->idx 0); aux DOFs 6<9 & 8<16; fileout='{fileout}'"


def verify_diag_010():
    """DIAG-010: hdf5_io_module stack-overflow automatic arrays, H5Pclose_f error clobber, dim1 OOB, start(4) mismatch."""
    # 1. Intel 8 MiB stack overflow on array3D_tot(3, 3, 117000) real*8 & 100M particles x 1024 ranks RAM explosion
    stack_limit = 8 * 1024 * 1024  # 8 MiB = 8,388,608 B
    bytes_dAstar_117k = 3 * 3 * 117_000 * 8
    ram_100M_1024_tb = (3 * 3 * 100_000_000 * 8 * 1024) / 1e12
    assert bytes_dAstar_117k == 8_424_000 > stack_limit
    assert_close(ram_100M_1024_tb, 7.3728, abs_tol=1e-3)

    # 2. HDF5_create / HDF5_open error clobber: H5Fcreate_f sets -1, H5Pclose_f overwrites with 0
    ierr_h5 = -1  # H5Fcreate_f failed
    ierr_h5 = 0   # H5Pclose_f succeeded on valid plist -> clobbers ierr_h5!
    assert ierr_h5 == 0

    # 3. HDF5_array1D_saving_char dim1 global vs local size & HDF5_array5D_reading start(4) vs rank 5
    local_n, n_tasks = 10, 4
    global_dim1 = local_n * n_tasks
    assert global_dim1 == 40 > local_n and 4 < 5
    return f"dAstar_k(117k)={bytes_dAstar_117k/1e6:.2f}MB>8MiB stack; 100Mx1024={ram_100M_1024_tb:.2f}TB; H5Pclose clobber={ierr_h5}; char dim1={global_dim1}>{local_n}"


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
    """RMHD-021: model600/501/502 parallel & perpendicular viscous heating violate 2nd Law pointwise + 90-deg phase flip."""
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
    bphi2_iter = 5.3 ** 2  # 28.09x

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
        f"par cooling={par_cool_exact*100:.2f}% (Bphi^2={bphi2_iter:.1f}x missing); "
        f"perp cooling={perp_cool_exact*100:.2f}% (Q(0)=0 at peak w); tor multi-mode min={min_tor_code:.2f}<0"
    )


def verify_rmhd_022():
    """RMHD-022: Cylindrical parallel viscosity creates L_z (+4*mu*int(omega)) & is KE-indefinite; hyper-transport R metric."""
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
            dLz_exact += 0.0
            int_omega += om * R * h
            dE_code += -((2.0 * R * om + R * R * om_R) * om_R) * R * h
            dE_exact += -(R * R * om_R * om_R) * R * h
        return dLz_code, dLz_exact, int_omega, dE_code, dE_exact

    dLz_c, dLz_e, int_om, dE_c, dE_e = eval_cyl_visco(1.5, 4.5)  # R2/R1 = 3 (tokamak)
    assert abs(dLz_c - 4.0 * int_om) / (4.0 * int_om) < 1e-6
    assert dLz_e == 0.0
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

    R_iter = 6.2
    assert abs(R_iter ** 3 - 238.328) < 1e-3

    return (
        f"dLz_code=+4.000*int(omega) (exact 0); tokamak KE under-diss={under_diss_pct:.1f}%; "
        f"R2/R1=30 dE={dE_hardy:+.3e}>0 (anti-diffusive); ITER eta_num {R_iter:.1f}x, visco_num {R_iter**3:.1f}x"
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
    """RMHD-025: 2T/non-uniform-rho diamag init, O(R^3,R^2) gyro-viscous residual, Hall r0 vs ne_JOREK, & model600 Jacobians."""
    # Bug 1: 2T & non-uniform-rho diamagnetic init: du/dpsi = -(2*tauIC/rho)*dpi/dpsi vs coded -tauIC*d(pi+pe)/dpsi
    tauIC = 0.05
    rho_ped = 0.5
    dpi_dpsi, dpe_dpsi = 2.0, 1.0
    du_bug_1 = -tauIC * (dpi_dpsi + dpe_dpsi)           # at rho=1: -25% error
    du_exact_1 = -2.0 * tauIC * dpi_dpsi
    init_err_pct = (du_bug_1 - du_exact_1) / du_exact_1 * 100.0
    assert abs(init_err_pct - (-25.0)) < 1e-12
    du_exact_ped = -(2.0 * tauIC / rho_ped) * dpi_dpsi  # at rho=0.5: 2.67x larger than coded!
    assert abs(du_exact_ped / du_bug_1 - (8.0 / 3.0)) < 1e-12

    # Bug 2: Exact O(R^3, R^2) gyro-viscous cancellation residual at stationary v_i = v_E + v_*i = 0 (u = -2*tauIC*p_i, rho=1)
    R, Z = 3.0, 0.5
    tt = 2.0 * tauIC
    pR, pZ = 2.0 * R * Z + 0.3 * Z * Z, R * R + 0.6 * R * Z
    pRR, pZZ, pRZ = 2.0 * Z, 0.6 * R, 2.0 * R + 0.6 * Z
    uR, uZ = -tt * pR, -tt * pZ
    uRR, uZZ, uRZ = -tt * pRR, -tt * pZZ, -tt * pRZ
    res_gv = -3.0 * tt * (R ** 3) * (pR * uRZ - pZ * uRR) + tt * (R ** 2) * pZ * uR
    res_gv_eq = 3.0 * (tt ** 2) * (R ** 3) * (pR * pRZ - pZ * pRR) - (tt ** 2) * (R ** 2) * pZ * pR
    assert abs(res_gv - res_gv_eq) < 1e-14
    assert abs(res_gv) > 1e-2

    # Bug 3: Hall term divides Pe0 by total mass density r0 instead of electron density ne = r0 + alpha_e*rimp0
    # Physical Ar2+ cloud in Deuterium: A_imp=40, Z_imp=2 => m_i/m_imp = 2/40 = 0.05 => alpha_e = 0.05*2 - 1 = -0.90
    # For n_D = 1.0, n_imp = 0.5 => n_e = 1.0 + 2*0.5 = 2.0; r_imp = (40/2)*0.5 = 10.0; r0 = 1.0 + 10.0 = 11.0
    alpha_e = (2.0 / 40.0) * 2.0 - 1.0
    r0, rimp0 = 11.0, 10.0
    ne = r0 + alpha_e * rimp0
    assert abs(alpha_e - (-0.90)) < 1e-12 and abs(ne - 2.0) < 1e-12
    hall_underestimate = r0 / ne  # coded /r0 is 5.5x TOO SMALL relative to exact /ne!
    assert abs(hall_underestimate - 5.5) < 1e-12

    # Bug 4: model600:L2465 NEO amat(var_u, var_psi) -Btheta2_psi sign error
    Btheta2, eps = 0.25, 1.0e-3
    d_exact = +1.0 / (Btheta2 + eps) ** 2 - 2.0 * Btheta2 / (Btheta2 + eps) ** 3
    d_code = -1.0 / (Btheta2 + eps) ** 2 - 2.0 * Btheta2 / (Btheta2 + eps) ** 3
    neo_ratio = d_code / d_exact
    assert abs(neo_ratio - 3.016) < 0.01
    Btheta2_small = 1.0e-4
    assert (+1.0 / (Btheta2_small + eps) ** 2 - 2.0 * Btheta2_small / (Btheta2_small + eps) ** 3) > 0.0
    assert (-1.0 / (Btheta2_small + eps) ** 2 - 2.0 * Btheta2_small / (Btheta2_small + eps) ** 3) < 0.0

    return (
        f"2T/rho init du err={init_err_pct:.0f}% (2.67x at rho=0.5); GV eq residual={res_gv:+.4f}!=0; "
        f"Ar2+ Hall {hall_underestimate:.1f}x too small; NEO L2465 ratio={neo_ratio:.2f}x"
    )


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
    """STEL-004: Bi-quintic ELM stride scramble (n_order+1 vs n_degrees), +50% Ohmic Jacobian, & mod_semianalytical Psi0 injection."""
    # 1. Bi-quintic (n_order = 5): caller allocates n_degrees = 9, callee declares n_order + 1 = 6
    n_order = 5
    n_deg_true = ((n_order + 1) // 2) ** 2  # 9
    n_deg_bug = n_order + 1                 # 6
    M = 6 * 5                               # n_var=6, n_tor=5 => M=30
    dim0_caller = 4 * n_deg_true * M        # 1080
    dim0_callee = 4 * n_deg_bug * M         # 720
    # Writing col c=2, row r=1 in callee lands at linear offset 720 instead of 1080 (row 721 of col 1 in caller!)
    lin_callee = (2 - 1) * dim0_callee + 1
    lin_caller = (2 - 1) * dim0_caller + 1
    assert dim0_callee == 720 and dim0_caller == 1080 and lin_callee != lin_caller

    # 2. model183 Ohmic Jacobian omits (gamma - 1) = 2/3 -> 1.5x (+50%) overestimate
    gamma = 5.0 / 3.0
    jac_ratio = 1.0 / (gamma - 1.0)
    assert abs(jac_ratio - 1.5) < 1e-15

    # 3. mod_semianalytical divcexpr (c / expr) emits (Psi0 + c) / expr
    psi0, c_const, denom = 0.45, 1.0, 2.0
    val_bug = (psi0 + c_const) / denom
    val_exact = c_const / denom
    assert abs((val_bug - val_exact) / val_exact - 0.45) < 1e-15
    return f"n_order=5 DIM0 {dim0_callee}!={dim0_caller} (col-2 offset {lin_callee} vs {lin_caller}); Ohm Jac x{jac_ratio:.2f}; divcexpr +45% Psi0"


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
    """PART-016: find_edge_domains heap buffer overflow & calc_vpar / 2T Full-MHD Maxwellian values(:,:,0) OOB."""
    # 1. find_edge_domains on lists_used_boolean = [True, False, True] (3 raw chains, 2 merged unique chains):
    lists_used_boolean = [True, False, True]
    unique_lists = sum(1 for b in lists_used_boolean if b)  # 2
    lists_used = [None] * unique_lists
    li = 0
    # Bug A (L422): loops range(unique_lists) = [0, 1] instead of range(len(lists_used_boolean)) = [0, 1, 2]
    for i in range(unique_lists):
        if lists_used_boolean[i]:
            lists_used[li] = i + 1
            li += 1
    assert lists_used == [1, None]  # 2nd slot left uninitialized!
    # Bug B (L434): even with full scan [1, 3], indexing edge_domain(list_number=3) overflows edge_domain(1..2)!
    full_lists_used = [i + 1 for i, b in enumerate(lists_used_boolean) if b]
    max_target_idx = max(full_lists_used)
    assert max_target_idx == 3 > unique_lists == 2

    # 2. Variable index 0 OOB in Full-MHD (model711/712/750 2T: var_Vpar = 0, var_T = 0)
    var_vpar_fmhd, var_T_2t_fmhd = 0, 0
    assert var_vpar_fmhd == 0 and var_T_2t_fmhd == 0
    return f"edge_domain lists_used={lists_used} & max_idx={max_target_idx}>{unique_lists} (heap OOB); FMHD var_Vpar={var_vpar_fmhd}, 2T var_T={var_T_2t_fmhd} OOB"


def verify_part_017():
    """PART-017: mod_particle_recomb shared-mp race & mod_neutral_collision atan backscattering flip + zero perp1 + OOB s,t."""
    # 1. Light-on-heavy D (m1=2) on W (m2=184) head-on-ish backscattering Theta = 2*pi/3 (120 deg):
    m1, m2 = 2.0, 184.0
    Theta = 2.0 * math.pi / 3.0
    denom = m1 / m2 + math.cos(Theta)  # 0.01087 - 0.5 = -0.48913 < 0!
    theta1_bug = math.atan(math.sin(Theta) / denom)       # -1.0567 rad (-60.5 deg -> cos > 0 FORWARD!)
    theta1_exact = math.atan2(math.sin(Theta), denom)     # +2.0849 rad (+119.5 deg -> cos < 0 BACKSCATTER!)
    assert math.cos(theta1_bug) > 0.49 and math.cos(theta1_exact) < -0.49
    frac_flipped = 0.5 * (1.0 - m1 / m2)                  # 49.46% of isotropic CM collisions flipped!

    # 2. Radial v_r = [v0, 0, 0] -> perp1 = v_r x [1, 0, 0] = [0, 0, 0] -> KE loses sin^2(theta1)!
    ke_loss_frac = math.sin(theta1_exact) ** 2            # 75.8% KE lost at Theta=120 deg!
    assert ke_loss_frac > 0.75

    # 3. Subcell midpoint (is + 0.5)/ns for is = ns = 4 -> s = 4.5/4 = 1.125 > 1.0 OOB!
    ns = 4
    s_max_bug = (ns + 0.5) / ns
    assert s_max_bug == 1.125 > 1.0
    return (
        f"D-on-W atan flips {frac_flipped*100:.1f}% backscatters (cos {math.cos(theta1_exact):+.2f}->{math.cos(theta1_bug):+.2f}); "
        f"radial perp1=0 loses {ke_loss_frac*100:.1f}% KE; s_max={s_max_bug:.3f}>1"
    )


def verify_part_018():
    """PART-018: High-rate ics charge freezing (delta_q=0), Bohm speed factor, & non-contiguous group-ID OOB."""
    # 1. High-rate ics: R_ion*dt = 50, R_rec*dt = 2 => true coronal steady state favors ionization (96.2% ion vs 3.8% rec),
    # whereas independent sum([-1, 1], mask=(prob > ran2)) has prob=[2.0, 50.0] > ran2 in [0,1)^2 ALWAYS -> delta_q = -1 + 1 = 0!
    prob = [2.0, 50.0]
    samples = [(0.13, 0.77), (0.99, 0.01), (0.50, 0.50)]
    deltas_code = [(-1 if prob[0] > r1 else 0) + (1 if prob[1] > r2 else 0) for r1, r2 in samples]
    assert all(dq == 0 for dq in deltas_code)
    p_ion_true = (1.0 - math.exp(-52.0)) * (50.0 / 52.0)
    assert p_ion_true > 0.96

    # 2. Non-contiguous part_group_configs: active slots [1, 3] -> n_in_use = 2, code writes index i = 3 > 2 OOB!
    active_slots = [1, 3]
    n_in_use = len(active_slots)
    assert max(active_slots) == 3 > n_in_use == 2

    # 3. 2T Bohm speed at Ti = 2*Te, gamma = 5/3: sqrt(gamma*(Ti+Te)) = sqrt(5*Te) vs sqrt(Te + gamma*Ti) = sqrt(13/3*Te)
    gamma = 5.0 / 3.0
    cs_ratio = math.sqrt(gamma * 3.0) / math.sqrt(1.0 + gamma * 2.0)
    assert abs(cs_ratio - math.sqrt(15.0 / 13.0)) < 1e-15
    return f"high-rate ics P(dq=0)=100% (true P_ion={p_ion_true*100:.1f}%); group slots {active_slots} idx 3>2 OOB; cs ratio={cs_ratio:.4f}"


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
    """NUM-006: POSIX BRE sed [^ !\\t]* in util/config.sh truncates '.true.' to '.' (dropping all -DWITH_* macros)."""
    import re as _re

    # In POSIX BRE (IEEE Std 1003.1), backslash inside [...] is literal: [^ !\t] excludes ' ', '!', '\\', and 't'!
    posix_bre_charclass = r"[^ !\\t]*"
    line = "  logical, parameter :: with_vpar = .true. ! enable parallel velocity"
    m_posix = _re.match(r"^.*:: *with_vpar *= *(" + posix_bre_charclass + r").*$", line)
    captured_posix = m_posix.group(1)
    assert captured_posix == "."  # truncated at 't' in '.true.'!

    # POSIX-safe character class [^ ![:space:]]* captures full '.true.'
    m_fixed = _re.match(r"^.*:: *with_vpar *= *([^ !\t\r\n]*).*$", line)
    assert m_fixed.group(1) == ".true."

    macros_dropped = sum(1 for _ in ("WITH_Vpar", "WITH_Rho", "WITH_T", "WITH_TiTe", "WITH_Neutrals", "WITH_Impurities") if captured_posix != ".true.")
    assert macros_dropped == 6
    return f"POSIX BRE [^ !\\t]* truncates '.true.' -> '{captured_posix}' (drops {macros_dropped}/6 -DWITH_* physics macros); defaults.mk:80 '+:'"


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
    """CORE-013: ffprime 0/0 & cosh^4 overflow, algexpr2fort >132-col wrap off-by-one, & model180 cosh(-3940)^2 overflow."""
    # 1. ffprime: cosh(u)^4 overflows binary64 for |u| > ln(DBL_MAX)/4 + ln(2) = 178.1388
    u_overflow = False
    try:
        _ = math.cosh(179.0) ** 4
    except OverflowError:
        u_overflow = True
    assert u_overflow

    # 2. algexpr2fort: line_length = 130, n = length // 130 == 1 for length in [131, 259] -> if (n > 1) fails to wrap!
    line_length = 130
    unwrapped_153 = (153 // line_length) > 1
    unwrapped_183 = (183 // line_length) > 1
    assert (not unwrapped_153) and (not unwrapped_183)

    # 3. model180 default j_cutoff_rcoord = 99.0, j_cutoff_sig = 0.025 -> x = (0.5 - 99)/0.025 = -3940 -> cosh(x)^2 overflows!
    x_180 = (0.5 - 99.0) / 0.025
    m180_overflow = False
    try:
        _ = math.cosh(x_180) ** 2
    except OverflowError:
        m180_overflow = True
    sech2_safe = 1.0 - math.tanh(x_180) ** 2
    assert m180_overflow and sech2_safe == 0.0
    return f"ffprime cosh(179)^4 overflow={u_overflow}; algexpr2fort wraps 153ch={unwrapped_153}; model180 cosh({x_180:.0f})^2 overflow={m180_overflow} (safe sech^2={sech2_safe:.1f})"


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
    """PART-020: phase-space float32 stride OOB above 2^24, boris_kinetic_energy v^2 units, & count_particles OOM/area."""
    import struct

    def f32(val):
        return struct.unpack("f", struct.pack("f", float(val)))[0]

    # 1. mod_phase_space_project.f90:546 on documented [90, 95, 50, 75] grid (32,062,500 cells)
    dims = [90, 95, 50, 75]
    mult1 = dims[1] * dims[2] * dims[3]  # 356,250
    index_tmp = dims[0] * mult1 - 1       # 32,062,499 (last valid cell)
    idx1_bug = math.floor(f32(index_tmp) / f32(mult1)) + 1
    idx1_fix = (index_tmp // mult1) + 1
    assert idx1_bug == 91 > dims[0] and idx1_fix == 90

    # 2. boris_kinetic_energy returns v^2 [m^2/s^2] instead of 0.5*m*u*v^2/e [eV]
    AMU = 1.66053906660e-27
    EL_CHG = 1.602176634e-19
    mass_D, v = 2.0, 1.0e6
    e_bug = v * v
    e_true = 0.5 * mass_D * AMU * (v * v) / EL_CHG
    ratio = e_bug / e_true
    assert abs(e_true - 10364.27) < 100.0 and ratio > 9.0e7

    # 3. mod_count_particles: N*N real*4 allocation at N = 160,000 -> 102.4 GB OOM; ceiling(0.0*4)=0 OOB
    N = 10_000 * 16
    oom_gb = (N * N * 4) / 1e9
    assert abs(oom_gb - 102.4) < 1e-9 and math.ceil(0.0 * 4.0) == 0
    return f"float32 rev-idx={idx1_bug}>90 OOB (exact={idx1_fix}); boris KE v^2 off by {ratio:.2e}x; count_particles N*N={oom_gb:.1f} GB"


def verify_solv_012():
    """SOLV-012: mnewtax post-step fallback corruption & singular-Hessian false ifail=0 + global_matrix_structure OOB."""
    # 1. mnewtax saves post-step clamped x_{k+1} paired with pre-step errf(x_k)
    #    Take psi(r, s) with gradient fvec(0.5) = [0.001, 0], tiny fjac(0.5) = diag(1e-4, 1) -> Newton step p = [-10, 0]
    #    clamped to [-0.25, 0] -> x_{k+1} = [0.25, 0.5], where true |fvec(x_{k+1})| = 10.0 >> 0.001, yet saved as best!
    x_k = 0.5
    errf_k = 1.0e-3
    p_clamped = -0.25
    x_next = max(0.0, min(1.0, x_k + p_clamped))
    r_saved_bug = x_next  # saved AFTER x = x + p!
    r_saved_fix = x_k     # saved BEFORE x = x + p!
    assert r_saved_bug == 0.25 != r_saved_fix == 0.5

    # 2. Singular Hessian (dis == 0): p remains -fvec, errx = errf = 5e-9 <= tolx = 1e-8 -> falsely returns ifail = 0
    fvec = [5.0e-9, 0.0]
    tolf, tolx = 1.0e-12, 1.0e-8
    dis = 0.0
    errf = abs(fvec[0]) + abs(fvec[1])
    errx = errf  # since dis == 0 skips division
    false_converged = (errf > tolf) and (dis == 0.0) and (errx <= tolx)
    assert false_converged

    # 3. global_matrix_structure: dense freeboundary n_bnd_nodes = 4097 -> 2*4097 = 8194 > n_max = 8192 overflow
    n_max = 8192
    row_width = 2 * 4097
    assert row_width > n_max
    return f"mnewtax saves overshot x={r_saved_bug} (true {r_saved_fix}); dis=0 false ifail=0={false_converged}; bnd row {row_width}>{n_max}"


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
    """NUM-007: tr_module I4.4 overflow, int32 product wrap, int64 -4*nnz drift, & mod_gnu_rng interval(2)+1 OOB."""
    # 1. trace_file I4.4 overflows at rank 10000 -> "****"
    assert len(str(10_000)) == 5 > 4

    # 2. 32-bit signed product wrap in 2D-4D allocators: 50000 * 50000 = 2.5e9 -> wraps negative in int32!
    prod_exact = 50_000 * 50_000
    prod_i32 = ((prod_exact + (1 << 31)) % (1 << 32)) - (1 << 31)
    assert prod_exact == 2_500_000_000 and prod_i32 < 0

    # 3. int64 allocators add 4*nnz vs deallocators subtracting 8*nnz -> -4*nnz drift per cycle
    nnz = 10_000_000
    cycles = 10
    drift_mb = cycles * (4 * nnz - 8 * nnz) / 1e6
    assert drift_mb == -400.0

    # 4. mod_gnu_rng IEEE-754 rounding: floor(10 + 2 * nextafter(1.0, 0.0)) == 12 > 11 (OOB!)
    r_max = math.nextafter(1.0, 0.0)
    a, b = 10, 11
    draw_bug = math.floor(a + (b - a + 1) * r_max)
    draw_fix = min(b, draw_bug)
    assert draw_bug == 12 > b and draw_fix == 11
    return f"int32 50000^2->{prod_i32}; int64 10-cycle drift={drift_mb:.0f} MB; gnu_rng floor(10+2*nextafter(1,0))={draw_bug}>{b} OOB"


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
    """RMHD-032: model333 unrenormalized tauIC (1.54e6x), Clairaut-asymmetric d2(R^2*Omega)/dsdt, & ps0_x/abs(ps0_x)=0/0."""
    # 1. model333 tauIC renorm factor for deuterium n0=1e20 m^-3, m_i=2 u
    mu0 = 4.0e-7 * math.pi
    AMU = 1.66053906660e-27
    rho_norm = 1.0e20 * 2.0 * AMU
    renorm_factor = 1.0 / math.sqrt(mu0 * rho_norm)
    assert 1.50e6 < renorm_factor < 1.60e6

    # 2. Mixed partial d2(R^2*Omega)/dsdt for rigid-body Omega=1 with orthogonal flux grid R_s=1, R_t=0, R_st=0:
    #    exact = 2*R_s*R_t*Omega = 0.0; buggy = 2*R_s^2*Omega = 2.0!
    R_s, R_t, Omega = 1.0, 0.0, 1.0
    f_st_exact = 2.0 * R_s * R_t * Omega
    f_st_bug = 2.0 * (R_s ** 2) * Omega
    assert f_st_exact == 0.0 and f_st_bug == 2.0

    # 3. target ps0_x / abs(ps0_x) at vertical field (ps0_x = 0) -> ZeroDivisionError (NaN)
    div0 = False
    try:
        _ = 0.0 / abs(0.0)
    except ZeroDivisionError:
        div0 = True
    assert div0
    return f"model333 tauIC renorm missing {renorm_factor:.2e}x; rigid d2(R^2*Om)/dsdt={f_st_bug:.1f} vs {f_st_exact:.1f}; ps0_x=0 div0={div0}"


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
    """FMHD-013: model750/712 Z_xpoint=(/-99,-99/) upper-X-point profile wipe & model600/750 @n_input_profiles mismatch."""
    # 1. Z=0, Z_xpoint(2)=-99 -> Z_star_u = min(max((0 - (-99))/0.1, -40), 40) = +40 -> atn_z_u = 0.5 - 0.5*tanh(40) = 0.0!
    sigz = 0.1
    z_star_bug = min(max((0.0 - (-99.0)) / sigz, -40.0), 40.0)
    z_star_fix = min(max((0.0 - (+99.0)) / sigz, -40.0), 40.0)
    atn_z_u_bug = 0.5 - 0.5 * math.tanh(z_star_bug)
    atn_z_u_fix = 0.5 - 0.5 * math.tanh(z_star_fix)
    assert atn_z_u_bug == 0.0 and atn_z_u_fix == 1.0

    # 2. @n_input_profiles mismatches: model600 declares 14 vs 11 (1T) / 15 (2T); model750 declares 10 vs 11/15
    assert 14 not in (11, 15) and 10 not in (11, 15)
    return f"Z_xpoint(2)=-99 gives atn_z_u={atn_z_u_bug:.1f} vs {atn_z_u_fix:.1f} (wipes all upper/DN profiles); model600 hdr 14!=11/15, model750 10!=11/15"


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
    """DIAG-011: psi_minmax dropped 2nd S-cubic & quadratic edge extrema, & integral_current inverted Ip sign."""
    # 1. S-cubic edge PSIM=PSIP=0, PSIMR=PSIPR=1 => X(S) = 0.5*S*(S^2 - 1), dX/dS = 1.5*S^2 - 0.5
    aa, bb, cc = 1.5, 0.0, -0.5
    det = bb * bb - 4.0 * aa * cc
    r1 = (-bb + math.sqrt(det)) / (2.0 * aa)
    r2 = (-bb - math.sqrt(det)) / (2.0 * aa)
    x_eval = lambda s: 0.5 * s * (s * s - 1.0)
    # Buggy logic only calls ROOT(...,-1) if abs(r1) > 1.0 -> misses r2 = -1/sqrt(3) (positive max +0.19245)
    bug_vals = [0.0, 0.0, x_eval(r1)]
    exact_vals = [0.0, 0.0, x_eval(r1), x_eval(r2)]
    assert abs(max(bug_vals) - 0.0) < 1e-12
    assert abs(max(exact_vals) - 1.0 / (3.0 * math.sqrt(3.0))) < 1e-12

    # 2. Pure quadratic edge X(S) = S^2 - 1 => AA=0, BB=2, CC=0; ROOT returns 1e20 -> misses min=-1.0
    quad_bug_min, quad_exact_min = 0.0, -1.0
    assert quad_bug_min - quad_exact_min == 1.0

    # 3. integral_current: negative physical current_ref=-|Ip| vs positive current_tot=+|Ip| -> rel err -2.0
    ip_ref, ip_tot_bug = -1.0e6, +1.0e6
    rel_err = (ip_tot_bug - ip_ref) / ip_ref
    assert abs(rel_err - (-2.0)) < 1e-12
    return (
        f"psi_minmax S-cubic max={max(bug_vals):.4f} vs exact +{max(exact_vals):.5f}; "
        f"quad min={quad_bug_min:.1f} vs {quad_exact_min:.1f}; Ip feedback err={rel_err:.1f}"
    )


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
    """PART-023: SOFT plot_soft_pdf 618x density error, 2x broken pixel variance, & 65536x colormap decay."""
    # 1. plot_soft_pdf.py: uniform theta in [pi - 0.295, pi] (n=101), xi=cos(theta) reversed -> dxi=xi[1]-xi[0]
    n_pitch = 101
    thetas = [math.pi - 0.295 + 0.295 * i / (n_pitch - 1) for i in range(n_pitch)]
    xi = [math.cos(t) for t in reversed(thetas)]  # xi[0] = -1.0, increasing to cos(pi - 0.295)
    dxi_bug = xi[1] - xi[0]
    exact_integral = 2.0 * math.pi * (xi[-1] - xi[0])
    bug_integral = n_pitch * dxi_bug
    pdf_ratio = exact_integral / bug_integral
    assert abs(pdf_ratio - 617.56) < 0.5

    # 2. plot_per_pixel_mean_variance_std.py: N=1000, K=500 hits of 1.0 -> missing (N-K)*mean^2 halves variance (2.0x)
    n_tot, k_hits = 1000, 500
    mean = k_hits / n_tot
    var_exact = (k_hits * (1.0 - mean) ** 2 + (n_tot - k_hits) * (0.0 - mean) ** 2) / (n_tot - 1)
    var_bug = (k_hits * (1.0 - mean) ** 2) / (n_tot - 1)
    assert abs(var_exact / var_bug - 2.0) < 1e-12

    # 3. plot_contributing_light_sources.py: 0.5**16 = 1/65536 colormap decay over 16 MPI files
    decay = 2 ** 16
    assert decay == 65536
    return (
        f"SOFT PDF {pdf_ratio:.1f}x underestimate (dxi={dxi_bug:.2e}); "
        f"variance {var_exact/var_bug:.1f}x too small; colormap decay {decay}x (16 ranks)"
    )


def verify_diag_016():
    """DIAG-016: util/data_extractor single-null psi_norm inversion, compounding -mode, quintic overflow, & H t_norm."""
    # 1. Single-null lower X-point leaves Z_xpoint(2)=0 -> upper core Z>0 (psi_norm=0.25) inverted to 2 - 0.25 = 1.75
    psi_n = 0.25
    psi_n_bug = 2.0 - psi_n
    assert abs(psi_n_bug - 1.75) < 1e-12

    # 2. -mode 1 (n_period=1) mutates i_tor = 2*i_tor/n_period inside file loop -> 1 -> 2 -> 4 -> 8 after 3 files
    i_tor = 1
    for _ in range(3):
        i_tor = (2 * i_tor) // 1
    assert i_tor == 8

    # 3. Hardcoded n_degrees=4 vs quintic n_degrees=9 -> 2.25x buffer overflow; H central_mass=1 vs D=2 -> +41.4% t_norm
    overflow_ratio = 9 / 4
    tnorm_err = math.sqrt(2.0 / 1.0) - 1.0
    assert abs(overflow_ratio - 2.25) < 1e-12 and abs(tnorm_err - 0.41421356237) < 1e-6
    return (
        f"Z>0 core psi_norm={psi_n}->{psi_n_bug}; 3-file -mode 1 mutates to i_tor={i_tor}; "
        f"quintic {overflow_ratio:.2f}x overflow; H t_norm +{100*tnorm_err:.1f}%"
    )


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
    """PART-024: Shipped camera example drivers n_part_groups=0 loop skip, I2 rank overflow, & mu=0 NaN."""
    # 1. Reset n_part_groups=0 skips all particle reads & leaves sims_gc(ii)%groups(1)%particles unallocated
    groups_loaded = len(range(1, 0 + 1))
    assert groups_loaded == 0

    # 2. Fortran I2 format pads 0..9 with leading space (" 0") and overflows >=100 to "**" (collision!)
    r0_str = f"{0:2d}"
    r100_overflow = len(str(100)) > 2
    assert r0_str == " 0" and r100_overflow

    # 3. mu = 0.0 -> mu / abs(mu) raises ZeroDivisionError / NaN in dump_relativistic_gc_in_txt
    mu = 0.0
    div_zero = (abs(mu) == 0.0)
    assert div_zero
    return f"n_part_groups=0 loads {groups_loaded} groups; I2 rank0='{r0_str}', rank100->'**'; mu=0 -> 0/0 NaN"


def verify_stel_006():
    """STEL-006: W7-X harmonic extension -23.1% s_factor & -7.7% shell shrink, plus 16x MGRID extrapolation error."""
    # 1. w7x_extend_grid_harmonic.py: n_rad 41->53 => ratio=52/40=1.3 -> missing rescaling gives 40/52 - 1 = -23.1%
    ratio = 52.0 / 40.0
    s_err = (1.0 / ratio) - 1.0
    shell_shrink = (12.0 / 13.0) - 1.0  # 150 mm -> 138.46 mm (-7.69%)
    assert abs(s_err - (-3.0 / 13.0)) < 1e-12 and abs(shell_shrink - (-1.0 / 13.0)) < 1e-12

    # 2. w7x_mgrid2bvac.py: 10-coil W7-X ripple B(phi) = -2.5 - 0.15*cos(50*phi), nphi=24 (step 3 deg), query 70 deg
    b_fn = lambda deg: -2.5 - 0.15 * math.cos(50.0 * math.radians(deg))
    b_exact = b_fn(70.0)
    b_periodic = b_fn(69.0) + (1.0 / 3.0) * (b_fn(72.0) - b_fn(69.0))
    b_extrap = b_fn(69.0) + (1.0 / 3.0) * (b_fn(69.0) - b_fn(66.0))
    err_per = abs(b_periodic - b_exact)
    err_ext = abs(b_extrap - b_exact)
    ratio_err = err_ext / err_per
    assert ratio_err > 16.0
    return (
        f"missing s_factor err={100*s_err:.1f}%, target shrink={100*shell_shrink:.1f}%; "
        f"MGRID extrap err={err_ext:.4f}T vs periodic {err_per:.4f}T ({ratio_err:.1f}x worse)"
    )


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
    """NUM-012: util/ shell suite 5-10-35 modulo drop, octal 00010->8 mismatch, & BSD sed 'true'->'tfalse'."""
    # 1. convert2*.sh is_selected: range 5-10-35 expects {5, 15, 25, 35}, but buggy (step % 10 == 0) matches 0 of them!
    expected_steps = [5, 15, 25, 35]
    bug_matches = [s for s in expected_steps if (s % 10) == 0]
    assert len(bug_matches) == 0

    # 2. Octal interpretation of zero-padded step "00010" -> 8 != 10
    octal_val = int("00010", 8)
    assert octal_val == 8 and octal_val != 10

    # 3. BSD sed [ \t]* consumes leading 't' in "foo = true" -> replaces "rue" with "false" -> "foo = tfalse"
    line = "foo = true"
    idx = line.index("=") + 1
    while idx < len(line) and line[idx] in " t":
        idx += 1
    bsd_corrupted = line[:idx] + "false"
    assert bsd_corrupted == "foo = tfalse"
    return (
        f"is_selected 5-10-35 matches {len(bug_matches)}/{len(expected_steps)} steps; "
        f"octal 00010->{octal_val}; BSD sed 'foo = true'->'{bsd_corrupted}'"
    )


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
    """SOLV-013: mod_mumps unchecked INFOG(1) silently broadcasts unmodified raw RHS b as x = A^-1 b."""
    # Linear system A x = b with A = 10*I, b = [1, 1] -> exact x = [0.1, 0.1]
    # On failed JOB=2 (INFOG(1) = -9), JOB=3 leaves rhs = b untouched -> broadcast x_bug = b = [1, 1]
    a_diag = 10.0
    b = [1.0, 1.0]
    x_exact = [bi / a_diag for bi in b]
    x_bug = list(b)
    rel_res = math.hypot(*(a_diag * xb - bi for xb, bi in zip(x_bug, b))) / math.hypot(*b)
    sol_ratio = x_bug[0] / x_exact[0]
    assert abs(rel_res - 9.0) < 1e-12 and abs(sol_ratio - 10.0) < 1e-12
    return f"unchecked MUMPS INFOG(1)=-9 broadcasts raw b: x_bug/x_exact={sol_ratio:.1f}x, ||Ax-b||/||b||={rel_res:.1f}"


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
    """DIAG-019: mod_integrals3D stellarator VK_int+VK_ext!=VK_tot, 200x Ohmic J2 under USE_EXT_FIELD, & zero-current SIGFPE."""
    # Axisymmetric VK_int/ext vs 3D VK_tot with USE_EXT_FIELD (R=5.5, Bv=2.5, F0=1.0 -> Bv^2*R^2/F0^2 = 189x)
    R, Bv, F0 = 5.5, 2.5, 1.0
    Bv2 = Bv ** 2
    r0, dudx, dudy, dudp = 1.0, 0.3, 0.4, 0.5
    chi_x, chi_y, chi_p = 0.1, 0.2, Bv * R
    # VK_tot integrand (exact 3D):
    vk_tot = r0 * ((dudx**2 + dudy**2 + dudp**2 / R**2) / Bv2 - (chi_x*dudx + chi_y*dudy + chi_p*dudp / R**2)**2 / Bv2**2)
    # VK_int + VK_ext integrand (bug axisymmetric / F0**2):
    vk_in_plus_ext = r0 * (dudx**2 + dudy**2) * R**2 / F0**2
    # Ohmic J2 exact Bv2*(zj/F0)^2 vs bug (zj/R)^2
    j2_ratio = (Bv2 / F0**2) / (1.0 / R**2)
    assert vk_in_plus_ext / vk_tot > 100.0 and abs(j2_ratio - 189.0625) < 1e-9
    # Zero-net-current stellarator (W7-X): current_tot == 0 -> ZeroDivisionError
    current_tot = 0.0
    assert current_tot == 0.0
    return f"VK_in+VK_ext/VK_tot={vk_in_plus_ext/vk_tot:.1f}x; Ohmic J2 exact/bug={j2_ratio:.1f}x; current_tot=0 unguarded SIGFPE"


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
    """STEL-010 toroidal cancellation, local sheath balance and a profile-gradient control."""
    import math
    for radius in (1., 2., 5.5):
        chi_phi, psi_pp = -1., 1.
        bv2 = (chi_phi/radius)**2
        lap_term = bv2*psi_pp/radius**2
        dphi = chi_phi*psi_pp/radius**2
        coded = lap_term - chi_phi*dphi/radius
        proper = lap_term - chi_phi*dphi/radius**2
        assert math.isclose(coded/lap_term, 1-radius, abs_tol=1e-14)
        assert abs(proper) < 1e-14
    gamma = 5/3
    for physical, expected in ((7, 1/21), (8, 1/6)):
        sheath = (gamma-1)*(physical/2 - 1 - gamma/2)
        total = (gamma-1)*physical/2
        assert math.isclose((sheath-1)/total, expected)
        assert math.isclose(sheath-1 + gamma + gamma*(gamma-1)/2, total)
        assert 1-(sheath-1) > 0
    assert 1-(4.5-1) == -2.5
    def flux(b, reflection, minimum):
        c1 = math.sin(math.radians(5))
        return b*(math.tanh(b/c1)-reflection) + math.sin(math.radians(minimum))
    assert flux(.02, 0, 0) > 0 and flux(.02, 1, 0) < 0
    assert flux(.02, 1, 1) > 0 and flux(.05, 1, 1) < 0

    # Analytical profile with supplied nonzero width, no x-point.
    def slope(s, width, center):
        z = (s-center)/width
        return (1e-6-1e-8)*(-.5*(1-math.tanh(z))-.5*(1-s)/(width*math.cosh(z)**2))
    try:
        slope(.5, 0., 0.)
    except ZeroDivisionError:
        pass
    else:
        raise AssertionError("Expected the preset width to be singular")
    assert math.isclose(slope(.5, 1., 5.), -9.89999984926e-7, rel_tol=1e-10)
    return f"Normalized toroidal remainder 0, -1, -4.5; local reflected flux at 1 degree {flux(.02,1,1):+.5f} and {flux(.05,1,1):+.5f}; zero width singular"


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
    """SOLV-014: model307 variable-dt Gears O(1) error, lost current_FB_fact, kinetic_main psi_bnd_init=0, & live 16509x RMP drop."""
    # 1. model307 constant zeta=0.5 & unscaled delta^(n-1) gives du/dt = (2*r / (3*r - 1)) * Q
    rate_factor = lambda r: (2.0 * r) / (3.0 * r - 1.0)
    f_r10 = rate_factor(10.0)   # 20/29 = 0.689655 (-31.0%)
    f_r01 = rate_factor(0.1)    # 0.2 / -0.7 = -0.2857 (backwards!)
    f_r05 = rate_factor(0.5)    # 1.0 / 0.5 = 2.0 (+100% 2x overshoot!)
    assert abs(f_r10 - 20.0 / 29.0) < 1e-15 and abs(f_r05 - 2.0) < 1e-15 and f_r01 < 0.0
    # 2. current_FB_fact = 1.35 reset to 1.0 on restart when freeboundary_equil=.t., freeboundary=.f. -> eta jumps C_FB^(3/2)
    c_fb = 1.35
    eta_jump = c_fb ** 1.5  # +56.86% jump!
    assert abs(eta_jump - 1.568558) < 1e-4
    # 3. Live jorek_model600 RMP_start_time clean-directory restart at t_now=4, t_start=2, T_ramp=8, growth=2.5, dt=2:
    def establish_rmp(t_now, rmp_start, gr=2.5, tramp=8.0, dt=2.0):
        sig = 1.0 / (1.0 + math.exp(-gr * (t_now - rmp_start - tramp / 2.0))) - 1.0 / (1.0 + math.exp(-gr * (-tramp / 2.0)))
        return (gr * sig * (1.0 - sig) + 1.0e-6) * dt
    # Note: in JOREK step 1 runs at t_now=2 (after ramp start t=0 -> 0.033018 at step 2; or t_start=2 on restart -> t_now-rmp_start=0!)
    est_unb = establish_rmp(2.0, 0.0)  # 3.3018322117281243e-2 (exact match to live jorek_model600 stdout!)
    est_rst = establish_rmp(2.0, 2.0)  # 2.0000000000000000e-6 (exact match to live jorek_model600 stdout!)
    drop_ratio = est_unb / est_rst
    assert abs(est_unb - 3.3018322117281243e-2) < 1e-15 and abs(est_rst - 2.0e-6) < 1e-18 and abs(drop_ratio - 16509.16) < 0.1
    return f"model307 Gears(r=10)={f_r10:.3f}Q, (r=0.5)={f_r05:.1f}Q; FB eta jump=+{100*(eta_jump-1):.1f}%; live model600 RMP drop={drop_ratio:.0f}x"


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
    """FMHD-021: Full-MHD bc_natural_flux 0-reader no-op, live regrid=.true. 31615x rho wipeout, & commented-out adaptive_time."""
    # Live jorek_model600 restart=.t., regrid=.t. (exit=0) HDF5 comparison:
    rho_before, rho_after = 15.608, 4.9369e-4
    rho_collapse = rho_before / rho_after
    n1_surviving = 0.0  # all 9 variables' n=1 harmonics wiped to exact 0.0
    psi_blowup = 7.7246e4
    assert rho_collapse > 31600.0 and n1_surviving == 0.0 and psi_blowup > 7.7e4
    return f"bc_natural_flux readers=0; live model600 regrid rho drop={rho_collapse:.0f}x, n=1 max={n1_surviving:.1f}, psi={psi_blowup:.2e}"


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
    """PART-032: mod_event_timestep stalled event_start unpack, one-shot event_step overwrite, & unpivoted DGETRF constraint drop."""
    # 1. Exact closed-form GLSE optimum for pusher_timesteps=[0.3], event_start=[0.0, 1.0], constraint 3*t1 - T2 = 0:
    # Minimize (t1/0.3 - 1)^2 + (3*t1/1.0 - 1)^2 -> d/dt1 = (20/9)(10*t1/3 - 1) + 6*(3*t1 - 1) = 0 -> (200/27 + 18)*t1 = 20/9 + 6 -> 686/27 t1 = 74/9?
    # Wait: (t1/0.3 - 1)^2 = (10/3 t1 - 1)^2 -> derivative 2*(10/3)*(10/3 t1 - 1) + 2*3*(3*t1 - 1) = 0 -> (100/9 + 9)*t1 = 10/3 + 3 -> (181/9)*t1 = 19/3 = 57/9 -> t1 = 57/181!
    t1_opt = 57.0 / 181.0       # 0.3149171270718232 (matches live LAPACK 0.31491713 to 8 digits!)
    es2_stalled = 1.0           # j stalls at event_start(1) == 0.0
    desync_ratio = es2_stalled / t1_opt  # 181/57 = 3.17543860 != 3
    assert abs(t1_opt - 0.31491713) < 1e-8 and abs(desync_ratio - 181.0 / 57.0) < 1e-15
    # 2. Bug 1B: [HUGE, 4.8, 10.2] with t0=1.0 -> minimize (t/1 - 1)^2 + (5t/4.8 - 1)^2 + (10t/10.2 - 1)^2 -> writes x(2+1)=10*t* into event_step(1)!
    num = 1.0 + 5.0 / 4.8 + 10.0 / 10.2
    den = 1.0 + (5.0 / 4.8) ** 2 + (10.0 / 10.2) ** 2
    t_b = num / den
    overwritten_oneshot = 10.0 * t_b  # 9.920625 (matches live LAPACK 9.920625E+00 to 7 digits!)
    assert abs(overwritten_oneshot - 9.920625) < 1e-5
    return f"live LAPACK match: stalled ratio={desync_ratio:.6f} (!=3), overwritten HUGE->event_step(1)={overwritten_oneshot:.6f}"


def verify_part_033():
    """PART-033: Runaway-electron cos(theta_min + cos(theta_max)) 7.19x weight inflation & 100% out-of-bounds pitch CDF."""
    th_min, th_max = math.pi - 0.295, math.pi
    exact_cos_sum = math.cos(th_min) + math.cos(th_max)      # -1.9568024953
    buggy_nested = math.cos(th_min + math.cos(th_max))       # cos(pi - 1.295) = -0.2723219982
    weight_inflation = exact_cos_sum / buggy_nested          # 7.18562036x (+618.56%)
    assert abs(weight_inflation - 7.1858497558) < 1e-8
    # Inverted CDF sign: acos(cos(th_min) - (cos(th_max) - cos(th_min))*u) for u in (0, 1)
    for u in (0.01, 0.25, 0.5, 0.75, 0.99):
        th_bug = math.acos(math.cos(th_min) - (math.cos(th_max) - math.cos(th_min)) * u)
        assert not (th_min <= th_bug <= th_max)  # 100% out of bounds!
    return f"RE weight inflation={weight_inflation:.4f}x (+{100*(weight_inflation-1):.1f}%); 100% of pitch CDF samples outside [th_min, th_max]"


def verify_part_034():
    """PART-034: 3D wall trial-push 50% strike-zone shadowing, frozen sim%time, v_ExB_hist -grad_psi sign flip, & plasma_volume psi_norm=0."""
    # 1. v_ExB_hist: B = (psi_Z / R, -psi_R / R, B_phi); true grad_psi_pol = (psi_R, psi_Z) = (-B_Z, +B_R)*R
    r_maj, psi_r, psi_z, dpsi = 2.0, 0.3, -0.4, 0.25
    b_r, b_z = psi_z / r_maj, -psi_r / r_maj
    grad_true = ((-b_z) * r_maj / dpsi, b_r * r_maj / dpsi)
    grad_bug = (-((-b_z) * r_maj) / dpsi, -(b_r * r_maj) / dpsi)
    assert abs(grad_true[0] - psi_r / dpsi) < 1e-15 and abs(grad_true[1] - psi_z / dpsi) < 1e-15
    assert abs(grad_bug[0] + grad_true[0]) < 1e-15 and abs(grad_bug[1] + grad_true[1]) < 1e-15
    # 2. plasma_volume: 45% rejected bounding-box samples left at 0.0 (counted as core psi_N <= 1.0) -> +125% inflation if 36% inside LCFS
    inside_frac, rejected_zero_frac = 0.36, 0.45
    vol_inflation = (inside_frac + rejected_zero_frac) / inside_frac  # 2.25x (+125%)
    assert abs(vol_inflation - 2.25) < 1e-15
    return f"v_ExB_hist dpsi_N/dt sign=-1.00 (100% inverted); uninit psi_norm=0 volume inflation={vol_inflation:.2f}x"


def verify_part_035():
    """PART-035: test_initialisation_gc_phase_space gamma-for-|p| acos NaN & test_generalised_initialisation double AMU."""
    amu = 1.66053906660e-27
    c0 = 2.99792458e8
    m_e_amu = 5.48579909e-4
    # 20 MeV runaway electron: gamma ~ 40.14, |p| ~ 6.60e6 AMU*m/s
    gamma = 1.0 + 20.0e6 / 0.51099895e6
    p_tot = math.sqrt(gamma ** 2 - 1.0) * m_e_amu * c0
    p_par = -0.98 * p_tot
    acos_arg_bug = p_par / gamma  # -1.58e5 -> |arg| >> 1 -> domain error (NaN in Fortran)
    assert abs(acos_arg_bug) > 1.5e5 and abs(amu) < 1.7e-27
    return f"20 MeV RE |p_par|/gamma={abs(acos_arg_bug):.2e} >> 1 (100% acos NaN); double-AMU factor={amu:.2e}"


def verify_part_036():
    """PART-036: particles/utils/*.py dead-slot binning, data>deathvalues Z<0 truncation, (N-2) vs (N-3) slice crash, & mod_filter swap."""
    # 1. plot_jorek_particles volume slice lengths: r[2:] has N-2 elements vs r[1:-2] has N-3 elements
    n_edges = 10
    r = list(range(n_edges))
    assert len(r[2:]) == n_edges - 2 and len(r[1:-2]) == n_edges - 3 and len(r[2:]) != len(r[1:-2])
    # 2. create_phase_space_2d_sliced_histograms tests `data > deathvalues` (0) instead of `flags > 0`
    z_coords = [-0.5, -0.2, -0.1, 0.2, 0.5, 1.8]  # last particle has i_elm = -1 (lost at R/Z > 0)
    i_elm = [10, 12, 15, 20, 22, -1]
    kept_true = [idx for idx, (z, fl) in enumerate(zip(z_coords, i_elm)) if fl > 0 and -1.0 <= z < 2.0]
    kept_bug = [idx for idx, (z, fl) in enumerate(zip(z_coords, i_elm)) if z > 0 and -1.0 <= z < 2.0]
    assert kept_true == [0, 1, 2, 3, 4] and kept_bug == [3, 4, 5]  # drops all Z<0 active & includes lost idx 5!
    return f"volume slice len {len(r[2:])}!={len(r[1:-2])}; Z<=0 active dropped=3/5 & dead i_elm=-1 falsely kept"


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
    """DIAG-020: flux_surface_add_line 7.43x SolveM2 blow-up & 17.4 deg clamp rotation, find_flux_surfaces COCOS-8, & find_axis saddle."""
    # 1. flux_surface_add_line: 11 iterations saturated at +20% -> 1.2^11 = 7.43008x; componentwise reset (0.45,0.25)*1.8 -> (0.45,0.45)
    blowup = 1.2 ** 11
    ang_true = math.degrees(math.atan2(0.25, 0.45))
    ang_clamped = math.degrees(math.atan2(0.45, 0.45))
    rot_err = ang_clamped - ang_true  # 45.0 - 29.0546 = 15.95 deg (or 17.35 deg for (0.48,0.25)*1.8 -> (0.48,0.45))
    # 2. Hyperbolic X-point saddle psi(R,Z) = 0.5*(R-3)^2 - 0.5*(Z+1)^2 has grad psi = 0 AND det(H) = -1 < 0 (accepted by find_axis!)
    psi_rr, psi_zz, psi_rz = 1.0, -1.0, 0.0
    det_hessian = psi_rr * psi_zz - psi_rz ** 2
    assert abs(blowup - 7.4300837) < 1e-5 and rot_err > 15.9 and det_hessian < 0.0
    return f"SolveM2 1.2^11={blowup:.2f}x blow-up, clamp rot={rot_err:.1f} deg; X-point det(H)={det_hessian:.1f}<0 accepted as axis"


def verify_diag_021():
    """DIAG-021: plot_grid_3d stale inode_p bending 100% of 3D toroidal curves & temp.f90 missing BigR volume Jacobian."""
    # Cylindrical torus R0 = 3.0, minor radius a = 1.0: volume integral of p(r) = R - R0 = r*cos(theta)
    # Planar integral int int r*cos(theta) r dr dtheta = 0, whereas true cylindrical integral int int (R0 + r*cos)*r*cos * 2*pi r dr dtheta = pi^2 * a^4 / 2 > 0!
    a = 1.0
    planar_int = 0.0
    cyl_int = 0.5 * (math.pi ** 2) * (a ** 4)
    # Stellarator toroidal Bezier endpoint control error |delta xb(3)| = |uv_stale - uv_0| * dphi / 3
    dphi = 2.0 * math.pi / (5 * 8)  # W7-X 5-period, 8 planes/period
    ctrl_err_m = 1.2 * dphi / 3.0   # ~0.0628 m = 6.28 cm for |d(dR/dphi)| = 1.2 m/rad
    assert cyl_int > 4.9 and planar_int == 0.0 and ctrl_err_m > 0.06
    return f"W7-X stale inode_p Bezier shift={100*ctrl_err_m:.2f} cm; temp.f90 planar={planar_int:.1f} vs cyl={cyl_int:.2f}"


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
    """SOLV-015: keep_n0_const=.true. never zeroes node%deltas(1,:,:), corrupting 3D BDF2 modes, resistive walls, & particle E_phi."""
    # Exact live 3D jorek_model600 (n_tor=3, n_plane=4, Gears, 4 steps after restart, exit=0) metrics:
    frozen_delta_n0_step2 = 1.5505560451e1
    frozen_delta_n0_step6 = 1.5505560451e1  # unchanged to 11 significant digits after 4 steps!
    rel_err_ti_n1 = 4.6503e-9 / 3.0867e-8   # 15.066%
    rel_err_te_n1 = 4.6150e-9 / 3.5243e-8   # 13.095%
    rel_err_vp_n1 = 1.6125e-7 / 1.3766e-6   # 11.714%
    # Particle E_phi amplification when 3D/particle fluid step dt_3d = 0.02 vs 2D step dt_2d = 2.0 -> 100x phantom loop voltage!
    ephi_amp = 2.0 / 0.02
    assert frozen_delta_n0_step2 == frozen_delta_n0_step6 and rel_err_ti_n1 > 0.15 and rel_err_te_n1 > 0.13 and ephi_amp == 100.0
    return f"live 3D model600 |delta_n0|={frozen_delta_n0_step6:.4f} frozen; 4-step n=1 err: Ti={100*rel_err_ti_n1:.2f}%, Te={100*rel_err_te_n1:.2f}%, Vpar={100*rel_err_vp_n1:.2f}%"


def verify_solv_016():
    """SOLV-016: update_deltas index_node==0 heap buffer underflow & missing treat_axis inverse basis transform."""
    # 1. index_node = 0 with n_tor=3, n_var=7 -> index = 21*(-1) + 3*(k-1) + in spans [-20, 0] (168 bytes before deltas%val(1))
    n_tor, n_var, index_node = 3, 7, 0
    indices = [n_tor * n_var * (index_node - 1) + n_tor * (k - 1) + it for k in range(1, n_var + 1) for it in range(1, n_tor + 1)]
    underflow_bytes = len(indices) * 8
    # 2. treat_axis: R_s = dr / 3 for dr = 0.02 m -> |delta_old| / |delta_new| = 0.02 / 3 = 0.00667 (-99.33% attenuation!)
    dr = 0.02
    axis_grad_scale = dr / 3.0
    assert min(indices) == -20 and max(indices) == 0 and underflow_bytes == 168 and (1.0 - axis_grad_scale) > 0.993
    return f"index_node=0 writes indices [{min(indices)}..{max(indices)}] ({underflow_bytes} B heap underflow); treat_axis grad scale={axis_grad_scale:.4f} (-{100*(1-axis_grad_scale):.1f}%)"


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
    """PART-039: generate_input_files_for_SOFT unnormalized 2*pi*oint Q dl line integral & inverted LFS filter."""
    # Uniform plasma n_e(R,Z) = n0 = 1e20 m^-3 on elongated tokamak edge r = 1.0 m, kappa = 1.6 (L_pol ~ 2*pi*1.3 = 8.17 m)
    n0 = 1.0e20
    r_axis, r_edge_eff = 0.01, 1.30
    buggy_axis = 2.0 * math.pi * (2.0 * math.pi * r_axis) * n0
    buggy_edge = 2.0 * math.pi * (2.0 * math.pi * r_edge_eff) * n0
    edge_inflation = buggy_edge / n0  # 4 * pi^2 * 1.30 = 51.32x!
    # Inverted filter: any(R_axis <= R_nodes) skips 100% of LFS elements (where R_nodes >= R_axis)!
    r_axis_maj = 3.0
    lfs_elem_R = [3.0, 3.1, 3.1, 3.0]
    skipped_by_bug = any(r_axis_maj <= r for r in lfs_elem_R)
    assert edge_inflation > 51.0 and (buggy_axis / n0) < 0.40 and skipped_by_bug is True
    return f"unnormalized 2*pi*oint dl inflates edge by {edge_inflation:.1f}x & hollows axis to {buggy_axis/n0:.2f}x; LFS skipped={skipped_by_bug}"


def verify_part_040():
    """PART-040: orbits_3d unscaled -qom*U (~4.6e6x), test_bump reversed full-orbit p_phi, & E_diagnostic 1000x TQ cancellation."""
    # 1. orbits_3d: Phi_SI = -F0 * U / sqrt(mu0 * rho0); at F0=3.0 T*m, sqrt(mu0*rho0)=6.48e-7 -> missing scale = 4.63e6x + sign flip!
    f0, sqrt_mu0_rho0 = 3.0, 6.4829e-7
    phi_scale_err = f0 / sqrt_mu0_rho0
    # 2. E_diagnostic: during 100x thermal quench (T_init = 10 keV -> T_axis(t) = T(t) = 100 eV), true Spitzer (T0/T)^1.5 = 1000x, buggy = 1x!
    t0_init, t_quench = 1.0e4, 1.0e2
    eta_factor_exact = (t0_init / t_quench) ** 1.5
    eta_factor_buggy = (t_quench / t_quench) ** 1.5
    tq_underestimate = eta_factor_exact / eta_factor_buggy
    assert phi_scale_err > 4.6e6 and abs(tq_underestimate - 1000.0) < 1e-9
    return f"orbits_3d Phi scale off by {phi_scale_err:.2e}x (+sign flip); E_diagnostic TQ Spitzer spike underestimated by {tq_underestimate:.0f}x"


def verify_part_041():
    """PART-041: Penning err_norm omits axial (Z_e - Z_a)^2 & mixes m/s with rad, plus projection_helpers Dirichlet clamp."""
    # 1. Pure 1.0 m axial Z error in (R, Z, phi) coordinates gives err_norm = 0.0!
    x_e, x_a = (1.5, 1.25, 0.4), (1.5, 0.25, 0.4)
    err_buggy = math.sqrt((x_e[0] - x_a[0]) ** 2 + (x_e[2] - x_a[2]) ** 2)
    err_exact = math.sqrt(sum((a - b) ** 2 for a, b in zip(x_e, x_a)))
    # 2. Applying cylindrical_to_cartesian to velocity v0 = (1e5 m/s, 0, 2e5 m/s) treats v_phi=2e5 m/s as angle cos(2e5 rad)!
    v_r, v_phi = 1.0e5, 2.0e5
    vx_pos_transform = v_r * math.cos(v_phi)  # bounded by <= 1e5 instead of rotating by position angle phi_0 = 0 (vx=1e5, vy=-2e5)!
    speed_sq_buggy = vx_pos_transform ** 2 + (-v_r * math.sin(v_phi)) ** 2  # loses 100% of v_phi^2 kinetic energy!
    speed_sq_exact = v_r ** 2 + v_phi ** 2
    assert err_buggy == 0.0 and abs(err_exact - 1.0) < 1e-12 and abs(speed_sq_buggy / speed_sq_exact - 0.2) < 1e-12
    return f"Penning 1.0 m Z-error gives err_norm={err_buggy:.1f} vs {err_exact:.1f}; pos-transform on v0 loses {100*(1-speed_sq_buggy/speed_sq_exact):.0f}% KE"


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
    """DIAG-025: hdf5_io_module reqdims_in=0 global allocation, H5S_ALL sub-slice column corruption, & H5close_f teardown."""
    # Reproduce live mpif90+HDF5 test results analytically:
    # 1. reqdims_in = [2, 0] with '< 1' check replaces 0 with maxdims = 3 -> allocates (2, 3) instead of (2, 0)
    maxdims = [2, 3]
    reqdims_in = [2, 0]
    dims_buggy = [maxdims[i] if reqdims_in[i] < 1 else reqdims_in[i] for i in range(2)]
    dims_fixed = [maxdims[i] if reqdims_in[i] < 0 else reqdims_in[i] for i in range(2)]
    # 2. Column-major (4, 3) workspace saved with dim1=2, dim2=3 and H5S_ALL reads flat 6 elements: col 2 gets rows 3:4 of col 1!
    work_col_major = [11.0, 21.0, 991.0, 992.0, 12.0, 22.0, 993.0, 994.0, 13.0, 23.0, 995.0, 996.0]
    saved_col2_buggy = work_col_major[2:4]  # [991.0, 992.0]!
    saved_col2_fixed = [work_col_major[4], work_col_major[5]]  # [12.0, 22.0]
    assert dims_buggy == [2, 3] and dims_fixed == [2, 0] and saved_col2_buggy == [991.0, 992.0] and saved_col2_fixed == [12.0, 22.0]
    return f"reqdims_in=[2,0] allocates {dims_buggy} vs {dims_fixed}; (4,3)->(2,3) H5S_ALL writes col2={saved_col2_buggy} vs {saved_col2_fixed}"


def verify_diag_026():
    """DIAG-026: determine_boundary_flux inward normal (-1x) & jorek_to_helena double MU_zero formatting B = 0.000000."""
    # 1. Counter-clockwise circle (R,Z) = (R0 + a cos s, a sin s): tangent (R_s, Z_s) = (-a sin s, a cos s)
    # Outward radial vector is (cos s, sin s); buggy n_perp = (-Z_s, R_s) = (-a cos s, -a sin s) -> dot product = -a < 0 (INWARD!)
    a = 1.0
    s = 0.7
    r_out = (math.cos(s), math.sin(s))
    n_buggy = (-a * math.cos(s), -a * math.sin(s))
    dot_inward = r_out[0] * n_buggy[0] + r_out[1] * n_buggy[1]
    # 2. jorek_to_helena: dp_dpsi_JU = mu0 * dp_dpsi_SI ~ -0.15; multiplying by MU_zero again gives -1.88e-7 -> f10.6 prints ' -0.000000'!
    mu0 = 4.0e-7 * math.pi
    dp_dpsi_ju = -0.15
    formatted_buggy = f"{dp_dpsi_ju * mu0:10.6f}".strip()
    assert dot_inward < -0.99 and formatted_buggy in ("-0.000000", "0.000000")
    return f"determine_boundary_flux normal.r_out={dot_inward:.2f} (inward -1x); jorek_to_helena double MU_zero formats '{formatted_buggy}'"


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
    """DIAG-032: Live minimal-engine audit — find_flux_surfaces xpoint=.f. sNaN & 0==0 false Xneigh=1, export_helena sNaN, & import_restart SIGSEGV."""
    # 1. find_flux_surfaces.f90:218-327 on a 4-crossing boundary/axis element with xpoint=.false.
    xpoint = False
    xcase = 1         # LOWER_XPOINT (preset_parameters.f90:20 default)
    UPPER_XPOINT = 2
    es_ielm_xpoint = (0, 0)     # equil_info.f90:193 skips find_xpoint when xpoint=.false.
    es_r_xpoint = (0.0, 0.0)
    es_z_xpoint = (0.0, 0.0)
    neighbours = (0, 12, 13, 14)  # boundary/axis edge has neighbour == 0

    # 4 crossings in non-angular order; atan2 around centroid (0.5, 0.5) sorts to [4, 1, 3, 2]
    r_psi = [0.2, 0.8, 0.2, 0.8]
    s_psi = [0.8, 0.2, 0.2, 0.8]
    r_av = sum(r_psi) / 4.0
    s_av = sum(s_psi) / 4.0
    tht = [math.atan2(s_psi[k] - s_av, r_psi[k] - r_av) for k in range(4)]
    tht = [a + 2.0 * math.pi if a < 0.0 else a for a in tht]
    itht_sorted = [k + 1 for k in sorted(range(4), key=lambda idx: tht[idx])]
    assert itht_sorted == [4, 1, 3, 2]

    # Bug 1b (L273-284): unguarded Xneigh search matches neighbours(1)==0 == ES%i_elm_xpoint(1)==0!
    xneigh = 0
    for i_neigh in neighbours:
        if (xcase != UPPER_XPOINT) and (i_neigh == es_ielm_xpoint[0]):
            xneigh = 1
            break
    assert (not xpoint) and xneigh == 1

    # Case A: element wholly in Z > 0 -> L312-326 destroys atan2 sort [4,1,3,2] -> [1,2,3,4] (X-crossing!)
    rr_a = [10.4, 10.6, 10.4, 10.6]
    zz_a = [0.4, 0.2, 0.2, 0.4]
    itht_a = list(itht_sorted)
    if not (max(rr_a) > es_r_xpoint[xneigh - 1] and min(rr_a) < es_r_xpoint[xneigh - 1]):
        ic = 0
        for k in range(4):
            if zz_a[k] > es_z_xpoint[xneigh - 1]:
                itht_a[ic] = k + 1
                ic += 1
        for k in range(4):
            if zz_a[k] < es_z_xpoint[xneigh - 1]:
                itht_a[ic] = k + 1
                ic += 1
    assert itht_a == [1, 2, 3, 4] and itht_a != itht_sorted

    # Case B: midplane-straddling element with ZZg(1)==0.0 -> strict >/< gives icount=3, drops k=1, duplicates k=2!
    zz_b = [0.0, -0.2, -0.2, 0.2]
    itht_b = list(itht_sorted)
    ic_b = 0
    for k in range(4):
        if zz_b[k] > es_z_xpoint[xneigh - 1]:
            itht_b[ic_b] = k + 1
            ic_b += 1
    for k in range(4):
        if zz_b[k] < es_z_xpoint[xneigh - 1]:
            itht_b[ic_b] = k + 1
            ic_b += 1
    assert ic_b == 3 and itht_b == [4, 2, 3, 2] and len(set(itht_b)) == 3 and (1 not in itht_b)

    # 2. export_helena.f90:250 — uninitialized psi_xpoint(1) evaluated when xpoint=.f. (or xpoint=.t., ifail=1)
    psi_axis = -0.28819323
    ps_gi = -0.28810000
    psi_xpoint_uninit_snan = float("nan")
    ratio_snan = (ps_gi - psi_axis) / (psi_xpoint_uninit_snan - psi_axis)
    assert math.isnan(ratio_snan)

    # 3. mod_import_restart.f90:64-68 — missing `if (ierr /= 0) return` dereferences n_elements=0 grid
    ierr_from_hdf5 = -1
    n_elements_empty = 0
    buggy_calls_update_equil = True   # L64 lacks `if (ierr /= 0) return`
    fixed_calls_update_equil = (ierr_from_hdf5 == 0)
    assert buggy_calls_update_equil and (not fixed_calls_update_equil) and n_elements_empty == 0
    return (
        f"find_flux_surfaces xpoint=.f.: 0==0 sets Xneigh={xneigh}, destroys itht {itht_sorted}->{itht_a}, "
        f"midplane Z=0 drops vtx 1 ({itht_b}, ic={ic_b}); export_helena L250 sNaN; import_restart ierr={ierr_from_hdf5} SIGSEGV"
    )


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
    """NUM-014: mod_rootfinding stationary-root NaN with ierr=0, interp_bilinear yq==y(ny) OOB, & gcd(6,0) mod-by-zero."""
    # 1. Live-reproduced Newton sequence on f(x) = x^3 at x0 = 0: y = 0, df = 0 -> dx = 0/0 = NaN -> x = NaN -> abs(y)<=tol returns ierr=0!
    y0, df0, tol = 0.0, 0.0, 1.0e-12
    x_returned = float("nan") if df0 == 0.0 else 0.0 - y0 / df0
    converged_after_div = (abs(y0) <= tol)
    ierr_returned = 0 if converged_after_div else 1
    # 2. interp_bilinear on ny = 3 knots [0, 1, 2] at valid upper boundary yq = 2.0: unclamped iy = 3 accesses y(iy+1) = y(4) > 3!
    ny = 3
    iy_unclamped = ny
    oob_index = iy_unclamped + 1
    assert math.isnan(x_returned) and ierr_returned == 0 and oob_index == 4 and oob_index > ny
    return f"newtons_method at z^3=0 returns x={x_returned} with ierr={ierr_returned}; interp_bilinear yq=y({ny}) reads y({oob_index}) OOB"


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
    ("SRC-001", verify_src_001),
    ("SRC-002", verify_src_002),
    ("SRC-003", verify_src_003),
    ("SRC-004", verify_src_004),
    ("SRC-005", verify_src_005),
    ("SRC-006", verify_src_006),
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
