program model600
use mod_coronal
use mod_openadas
use constants
use mod_atomic_coeff_deuterium
use phys_module
implicit none
type(coronal) :: c
type(ADF11_all) :: a
integer :: j,m,mode
integer, parameter :: var_rho=1, var_rhon=2
real*8 :: Sion_T,dSion_dT,Srec_T,dSrec_dT,LradDcont_T,dLradDcont_dT
real*8 :: LradDcont_corr,dLradDcont_dT_corr,LradDrays_T,dLradDrays_dT
real*8 :: v=1.d0, BigR=1.d0, xjac=1.d0, tstep=1.d0, factor(2,9)=1.d0, plasma,neutral,rows(2)
real*8 :: Te0,Tc,Z,alpha_e,r0,rimp0,rn0,ne,src(1:10,1:2),tn,scd(2),acd(2),net(2),N0
ad_deuterium=read_adf11(0,'96_h','./')
a=read_adf11(0,'96_ne','./')
c=coronal(a)
N0=central_density*1.d20
tn=sqrt(MU_ZERO*central_mass*ATOMIC_MASS_UNIT*N0)
r0=1.d0
rn0=.028d0
Te0=1.5d0*MU_ZERO*EL_CHG*N0
do m=1,3
  rimp0=merge(.8d0,0.d0,m/=3)
  ! First use the identity branch of corr_neg_temp, then the SPI_600_rhon_TiTe smoothing.
  Tc=Te0
  if (m==2) Tc=.5d0*(3.d-4+3.d-4*exp((2.d0*Te0-6.d-4)/3.d-4))
  Tc=Tc/(MU_ZERO*EL_CHG*N0)
  call c%interp_linear(density=20.d0,temperature=log10(Tc*EL_CHG/K_BOLTZ),z_avg=Z)
  alpha_e=central_mass/20.d0*(2.d0/2.01455279245d0)*Z-1.d0
  ne=r0+alpha_e*rimp0
  print '(A,F5.2,A,F12.8,A,F12.8,A,F12.8)', 'rimp0 ',rimp0,' Te_corr(eV) ',Tc,' Z ',Z,' ne ',ne
  do mode=1,3
    deuterium_adas=mode/=3
    deuterium_adas_1e20=mode==2
    do j=1,2
      if(j==1) then
        include 'call_original.inc'
      else
        include 'call_reference.inc'
      endif
      src(:,j)=[Sion_T,dSion_dT,Srec_T,dSrec_dT,LradDcont_T,dLradDcont_dT, &
          LradDcont_corr,dLradDcont_dT_corr,LradDrays_T,dLradDrays_dT]
      plasma=0.d0 &
#include "plasma.inc"
      neutral=0.d0 &
#include "neutral.inc"
      if (abs(plasma+neutral)>1.d-12*max(1.d-30,abs(plasma))) error stop "exchange imbalance"
      rows(j)=plasma*N0/tn
    enddo
    scd=src(1,:)/(tn*N0)
    acd=src(3,:)/(tn*N0)
    net=N0**2*ne*(rn0*scd-(r0-rimp0)*acd)
    if (any(abs(rows-net)>1.d-11*max(1.d0,abs(net)))) error stop "PDE row mismatch"
    if (mode/=1 .or. rimp0==0.d0) then
      if (any(src(:,1)/=src(:,2))) error stop "unexpected difference in control"
    else
      if (.not.(net(1)>0.d0 .and. net(2)<0.d0)) error stop "expected local source sign reversal"
      print '(A,2ES17.8)', '  SCD at r0 and ne (m^3/s) ', scd
      print '(A,2ES17.8)', '  ACD at r0 and ne (m^3/s) ', acd
      print '(A,2ES17.8)', '  net at r0 and ne (m^-3 s^-1) ', net
      print '(A,4ES17.8)', '  ratios SCD ACD PRB PLT ',src([1,3,5,9],1)/src([1,3,5,9],2)
    endif
  enddo
enddo
print *, 'PASS, extracted plasma and neutral rows agree with local balance and cancel'
print *, "PASS, sign reversal in mixed plasma and identical no-impurity, fixed-density and fitted controls"
end program
