! Uniform 1 m^3 quadrature cell, one free marker per receiving group.
! The named includes are extracted from the pinned JOREK revision by run.py.
program balance
  use constants, only: ATOMIC_MASS_UNIT, MU_ZERO, EL_CHG, K_BOLTZ, TWOPI
  use mod_atomic_coeff_deuterium, only: ad_deuterium, rec_rate_to_kinetic
  use mod_openadas, only: read_adf11
  use phys_module
  implicit none
  type marker
    real*8 :: weight=0.d0
    integer :: q=0, i_elm=0
  end type
  type group
    logical :: use_kin_recombination=.false.
    type(marker) :: particles(1)
  end type
  type simulation
    type(group) :: groups(2)
    real*8 :: tstep_fluid_si
  end type
  type(simulation) :: sim
  integer, parameter :: var_rho=5, var_T=6, var_vpar=7, var_Te=8
  integer, parameter :: n_period=1, n_plane=1
  real*8, parameter :: delta_phi=TWOPI, BigR=1.d0, xjac=1.d0/TWOPI, wst=1.d0
  real*8, parameter :: dt=5.d-7
  real*8 :: N0, tn, tstep, eq_g(1,8,1,1), emitted(2)
  integer :: element_list=0, node_list=0, jorek_stepper=0, rng=0

  N0 = central_density*1.d20
  tn = sqrt(MU_ZERO*central_mass*ATOMIC_MASS_UNIT*N0)
  ad_deuterium = read_adf11(0,'96_h','./')
  ! Flags are the two receipt bits. A prescribed impurity density, where
  ! present, is a separate stationary input to the local electron closure.
  call test('off',         0, 5.d19, 0.d0,  2.d0, dt)
  call test('one',         1, 5.d19, 0.d0,  2.d0, dt)
  call test('only_second', 2, 5.d19, 0.d0,  2.d0, dt)
  call test('two',         3, 5.d19, 0.d0,  2.d0, dt)
  call test('two_half_dt', 3, 5.d19, 0.d0,  2.d0, dt/2)
  call test('cold',        3, 5.d19, 0.d0,  0.8d0,dt)
  call test('cutoff',      1, 5.d13, 0.d0,  2.d0, dt)
  call test('floor',       1, 1.d16, 0.d0,  2.d0, dt)
  call test('floor_edge',  1, 1.5d16, 0.d0, 1.00001d0, dt)
  call test('floor_half_dt',1,1.d16, 0.d0,  2.d0, dt/2)
  call test('combined',    3, 1.d16, 0.d0,  2.d0, dt)
  call test('threshold',   1, 1.d17, 0.d0,  2.d0, dt)
  call test('above',       1, 2.d17, 0.d0,  2.d0, dt)
  ! Fixed deuterium density. Ratios in these cases are q/n_D, not q/n_e.
  call test('mixed_05pct', 1, 5.d19, 2.5d18, 2.d0, dt)
  call test('mixed_10pct', 1, 5.d19, 5.d18,  2.d0, dt)
  call test('mixed_20pct', 1, 5.d19, 1.d19,  2.d0, dt)
  call test('mixed_30pct', 1, 5.d19, 1.5d19, 2.d0, dt)
  call test('mixed',       1, 5.d19, 5.d19,  2.d0, dt)
  call test('pure_cool',   1, 5.d19, 0.d0,   1.7d0,dt)
  call test('cool_05pct',  1, 5.d19, 2.5d18, 1.7d0,dt)
  call test('cool_10pct',  1, 5.d19, 5.d18,  1.7d0,dt)
  call test('cool_20pct',  1, 5.d19, 1.d19,  1.7d0,dt)
  call test('cool_299',    1, 5.d19, 1.495d19,1.7d0,dt)
  call test('cool_30pct',  1, 5.d19, 1.5d19, 1.7d0,dt)
  call test('mixed_cool',  1, 5.d19, 5.d19,  1.7d0,dt)
  ! Pure-D controls at the same electron densities as the two cases
  ! bracketing the continuum zero and the equal-charge case.
  call test('dense_299',   1, 6.495d19, 0.d0,1.7d0,dt)
  call test('dense_300',   1, 6.5d19, 0.d0,  1.7d0,dt)
  call test('pure_dense',  1, 1.d20, 0.d0,  1.7d0,dt)
  call test('mixed_hot',   1, 5.d19, 5.d19, 10.d0,dt)
  ! Local sensitivity at fixed total electron density, 3e20 m^-3, and 1.7 eV.
  ! Labels give q/ne in percent. No discharge charge states are inferred.
  call test('xpr_q00',     1, 3.00d20, 0.d0,  1.7d0,dt)
  call test('xpr_q10',     1, 2.70d20, 3.d19, 1.7d0,dt)
  call test('xpr_q15',     1, 2.55d20, 4.5d19,1.7d0,dt)
  call test('xpr_q20',     1, 2.40d20, 6.d19, 1.7d0,dt)
  call test('xpr_q30',     1, 2.10d20, 9.d19, 1.7d0,dt)
contains
#include "smooth.inc"

  subroutine test(label, mask, n_i, imp_charge_density, eV, dt_si)
    character(*), intent(in) :: label
    integer, intent(in) :: mask
    real*8, intent(in) :: n_i, imp_charge_density, eV, dt_si
    type(group) :: part_group_configs(2)
    integer :: group_num, recomb_counter, recomb_groups(2), i
    logical :: use_kin_recomb_global
    logical, parameter :: use_ncs=.true., with_neutrals=.false.
#ifdef WITH_TiTe
    logical, parameter :: with_TiTe=.true.
#else
    logical, parameter :: with_TiTe=.false.
#endif
    real*8 :: Sion_T,dSion_dT,Srec_T,dSrec_dT,LradDcont_T,dLradDcont_dT
    real*8 :: LradDcont_corr,dLradDcont_dT_corr,LradDrays_T,dLradDrays_dT
    real*8 :: n_e, Te0, r0, r0_corr, rimp0, rimp0_corr, alpha_e, v, factor(8,14)
    real*8 :: sink, heat, loss, power, acd, prb, ref_loss, ref_power, logT, chi, births

    use_kin_recomb_global=.false.
    recomb_counter=0
    emitted=0.d0
    sim%tstep_fluid_si=dt_si
    tstep=dt_si/tn
    do group_num=1,2
      part_group_configs(group_num)%use_kin_recombination=btest(mask, group_num-1)
      sim%groups(group_num)=part_group_configs(group_num)
#include "global.inc"
#include "register.inc"
    enddo
    r0=n_i/N0
    Te0=eV*MU_ZERO*EL_CHG*N0
    eq_g=0.d0
    eq_g(1,var_rho,1,1)=r0
    eq_g(1,var_T,1,1)=2*Te0
    eq_g(1,var_Te,1,1)=Te0
#include "dispatch.inc"
    births=sum(sim%groups(1)%particles%weight)+sum(sim%groups(2)%particles%weight)

    ! Assemble the two isolated fluid terms with a constant test function.
    v=1.d0
    factor=1.d0
    r0_corr=corr_neg_dens1(r0)
    rimp0=0.d0
    rimp0_corr=0.d0
    alpha_e=0.d0
    if (with_neutrals) then
      error stop "fluid neutrals excluded"
#include "rates.inc"
    sink=0.d0 &
#include "sink.inc"
    heat=0.d0 &
#ifdef WITH_TiTe
#include "power2.inc"
#else
#include "power1.inc"
#endif
    loss=-sink*delta_phi*N0
    power=-heat*delta_phi/(MU_ZERO*(gamma-1.d0)*dt_si)
    do i=1,2
      if (btest(mask,i-1).and.abs(heat*delta_phi+emitted(i))>1.d-12*abs(heat*delta_phi)) &
        error stop "integrated continuum differs from pressure row"
    enddo

    ! Independent SI balance with the kinetic electron density and the same
    ! ionisation-energy subtraction as the model600 continuum coefficient.
#include "charge.inc"
    ref_loss=0.d0
    ref_power=0.d0
    if (mask/=0.and.n_e>=1.d14.and.eV>=1.d0.and.eV<=1.d4) then
      logT=log10(eV/K_BOLTZ*EL_CHG)
      call ad_deuterium%acd%interp(1,log10(n_e),logT,acd)
      call ad_deuterium%prb%interp(1,log10(n_e),logT,prb)
      chi=ksi_ion/(MU_ZERO*(gamma-1.d0))
      ref_loss=n_i*n_e*acd*dt_si
      ref_power=n_i*n_e*(prb-chi*acd)
    endif
    print '(A,5(1X,ES24.16))', 'CASE '//label,loss,births,ref_loss,power,ref_power
  end subroutine

  ! Substitute just the one-cell geometry, slot selection and marker storage
  ! for the mesh, MPI sums and position sampling in the full driver.
  subroutine do_1particle_recombination(elements,nodes,target_group,stepper,random_state,seconds)
    integer, intent(in) :: elements,nodes,target_group,stepper,random_state
    real*8, intent(in) :: seconds
    integer :: particles_per_element,k,i,mp,ife,ms,mt,ielm,i_free(1)
    real*8 :: rec_rate_local(1,1),energy_radiation(1,1),r0,r0_corr,T0,T0_corr,vpar0
    real*8 :: Sion_T,dSion_dT,Srec_T,dSrec_dT,LradDcont_T,dLradDcont_dT
    real*8 :: LradDcont_corr,dLradDcont_dT_corr
    if (seconds/=sim%tstep_fluid_si) error stop "time mismatch"
    i_free=1
    ife=1
    ielm=1
    ms=1
    mt=1
    mp=1
    rec_rate_local=0.d0
    energy_radiation=0.d0
#include "birth.inc"
#include "periods.inc"
    emitted(target_group)=energy_radiation(1,1)
    associate(particles=>sim%groups(target_group)%particles)
#include "weight.inc"
    end associate
  end subroutine
end program
