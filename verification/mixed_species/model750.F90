program comparison
use constants
use mod_openadas
use mod_coronal
implicit none
type(ADF11_all) :: ar
type(coronal) :: c
real(8) :: pop(0:18)
real*8 :: ti0_corr,te0_corr,rho0_corr,rhoimp0_corr,central_density,central_mass
real*8 :: Te_corr_eV,dTe_corr_eV_dT,dTe0_corr_dT,ne_SI,lambda_e_bg,lambda_e_imp
real*8 :: nu_e_bg,nu_e_imp,dTe_i,dTi_e,t_norm,alpha_e,Z_imp,Z_eff_imp,m_i_over_m_imp,m_imp,ne_JOREK
real*8 :: r0_corr,rimp0_corr,raw,matched,log0,arr(4),v,qion,qelec
integer i
central_density=1.d0
central_mass=2.d0
dTe0_corr_dT=0.d0
m_imp=40.d0
m_i_over_m_imp=central_mass/m_imp
ar=read_adf11(0,'89_ar','./')
c=coronal(ar)
call c%interp_linear(density=20.d0,temperature=log10(1000.d0*EL_CHG/K_BOLTZ),p_out=pop,z_avg=Z_imp)
if (abs(sum(pop)-1.d0)>1.d-10) error stop 3
Z_eff_imp=sum([(pop(i)*dble(i)**2,i=1,18)])
print *, "charge moments",Z_imp,Z_eff_imp
arr=(/0.d0, 0.1d0, 0.5d0, 0.9d0/)
do i=1,5
  rho0_corr=1.d0
  rhoimp0_corr=arr(min(i,4))
  r0_corr=rho0_corr
  rimp0_corr=rhoimp0_corr
  Ti0_corr=1500.d0*EL_CHG*MU_ZERO*central_density*1.d20
  Te0_corr=1000.d0*EL_CHG*MU_ZERO*central_density*1.d20
  if (i==5) Ti0_corr=Te0_corr
#include "exchange.inc"
  log0=lambda_e_bg
  raw=dTe_i
  v=1.d0
  qion=0.d0 &
#include "ion.inc"
  qelec=0.d0 &
#include "electron.inc"
  if (qion+qelec /= 0.d0.or.qelec/=raw) error stop 1
#include "composition.inc"
  ! Hold both Coulomb logarithms at the value used by model750.
  lambda_e_imp=log0
  lambda_e_bg=log0
#include "mixture.inc"
  matched=dTe_i
  if (i==5) then
   if(raw/=0.d0.or.matched/=0.d0) error stop 4
  else
   if (i==1.and.raw/=matched) error stop "pure D"
   if (i==3.and.abs(raw/matched-1.3570091d0)>1.d-6) error stop "D-Ar benchmark"
   print '(f5.2, f12.7, 2es17.9, f12.7)', rhoimp0_corr, ne_JOREK,raw,matched,raw/matched
  endif
enddo
end program
