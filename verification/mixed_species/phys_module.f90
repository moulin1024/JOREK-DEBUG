module phys_module
implicit none
real*8 :: central_density=1.d0,central_mass=2.01455279245d0,gamma=5.d0/3.d0,ksi_ion=1.8d-24
real*8 :: rho_min=1.d-20, rn0_min=1.d-8
logical :: deuterium_adas=.true., deuterium_adas_1e20=.false., old_deuterium_atomic=.false.
end module
