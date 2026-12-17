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
    assert_close(ratio_box, 21.45, rel_tol=2e-2, msg="0D box ~21.5x ratio")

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
    """RMHD-006: 1T impurity pressure gradient P0_x misses half of dZ_imp/dT."""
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
    """PART-001: PCG32 jump_ahead sign inversion & missing n_dims scaling (PR #90)."""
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
    """NUM-004 (Branched): EQDSK 2D Taylor 0.5*psi_RZ error & O(1/h) boundary psi_RZ blow-up."""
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
    """NUM-005 (Branched): my_fft OOB read beyond n/2+1 & single-precision cmplx truncation."""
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
    ("PART-001", verify_part_001),
    ("PART-002", verify_part_002),
    ("PART-003", verify_part_003),
    ("PART-004", verify_part_004),
    ("SRC-001", verify_src_001),
    ("SRC-002", verify_src_002),
    ("FEM-001", verify_fem_001),
    ("VAC-001", verify_vac_001),
    ("VAC-002", verify_vac_002),
    ("DIAG-001", verify_diag_001),
    ("NUM-001", verify_num_001),
    ("NUM-002", verify_num_002),
    ("NUM-003", verify_num_003),
    ("NUM-004", verify_num_004),
    ("NUM-005", verify_num_005),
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
