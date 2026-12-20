! Minimal parameter module for the local reaction and smoothing routines.
module phys_module
  implicit none
  real*8 :: central_density=1.d0, central_mass=2.01410177811d0, gamma=5.d0/3.d0, ksi_ion=1.84d-24
  real*8 :: rho_min=1.d-20, rn0_min=1.d-8
  real*8 :: rho_min_neg=1.d-3, rho_1=1.d-2, corr_neg_dens_coef(2)=0.5d0
  real*8 :: T_min_neg=1.d-8, T_1=1.d-8, corr_neg_temp_coef(2)=0.5d0
  logical :: deuterium_adas=.true., deuterium_adas_1e20=.false., old_deuterium_atomic=.false.
end module
