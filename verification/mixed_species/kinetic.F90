program cx
use constants, only: ATOMIC_MASS_UNIT, EL_CHG, K_BOLTZ
use mod_interp_splinear
use mod_openadas
implicit none
type :: group
 logical :: use_kin_cx=.true.
 real(8) :: mass=2.01410174369812d0
 type(ADF11_all) :: ad
end type
type :: sim_t
 type(group) :: groups(1)
end type
type :: neutral
 integer(1) :: q=0
 real(8) :: weight=1d0
end type
type(sim_t),target :: sim
type(neutral) :: particle_tmp
integer :: group_num=1,k
real(8) :: imp_charge_density, n_e,n_i,T_e, T_i, tstep_part_adj, CX_prob, cx_rate,cx_source,cx_ran(8),ran_norm(4),v_new(3),v_old(3),vvector(3),B(3)
real(8) :: cx_energy,delta_E_kin,mom_par_source,ionize_source,density_source,kinetic_energy,ionize_energy,energy_source,energy_source_Ti,energy_source_Te,line_rad_energy
real(8) :: ref,radiation_energy
logical :: limits
real(8),parameter :: H_binding_energy=2.18d-18
sim%groups(1)%ad=read_adf11(0,'96_h','./')
T_e=10d0*EL_CHG/K_BOLTZ
T_i=T_e
tstep_part_adj=5d-7
B=[0d0,0d0,2d0]
cx_ran=[.5d0,exp(-.5d0),.5d0,exp(-.5d0),.25d0,.25d0,.25d0,.25d0]
vvector=0d0
limits=.false.
v_old=0d0
kinetic_energy=0d0
! Use the same draw with both densities, chosen between the two theoretical probabilities.
call sim%groups(1)%ad%CCD%interp(1,20.d0,log10(T_e),cx_rate)
cx_ran(1)=1.d0-0.5d0*(exp(-cx_rate*5.d19*tstep_part_adj)+exp(-cx_rate*1.d20*tstep_part_adj))
print *, 'draw',cx_ran(1)
do k=0,2
 n_i=5d19
 if(k==2) n_i=1d20
 imp_charge_density=0d0
 if(k==1) imp_charge_density=5d19
#include "initial.inc"
#ifdef HYDROGEN_PARTNERS
#include "hydrogen.inc"
#else
#include "pinned.inc"
#endif
#include "feedback.inc"
#ifdef WITH_TiTe
 energy_source=energy_source_Ti + energy_source_Te
#endif
 ref=1d0-exp(-cx_rate*n_i*tstep_part_adj)
 write(*,'(i2,8es18.9)')k, n_i,n_e,cx_rate,cx_prob,ref,v_new(3),mom_par_source,energy_source/EL_CHG
enddo
contains
#include "sampling.inc"
end program cx
