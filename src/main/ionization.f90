module ionization_mod
 implicit none

 real(8),parameter,private:: logd0 = -10d0
 real(8),parameter,private:: ln10 = log(10d0)

 real(8),parameter,private:: Yref = 0.28d0 ! X=0.7 at Z=0.02
 real(8),private:: Rgas_ion = 8.31446d7 ! hardwired here to avoid dependencies

 real(8),allocatable,public,dimension(:):: eion
 real(8),allocatable,private,dimension(:):: Tref,width,theta,eta_ref0,eta_slope
 real(8),private:: Trot, Tvib, sigrot, sigvib

 public ::ionization_setup,get_xion,get_erec,get_imurec,get_erec_cveff,&
          eval_maxwell_relation
 private::rapid_tanh,rapid_dtanh,rapid_sigm,rapid_dsigm,&
          cvmol,dcvmoldlnT,get_cveff,get_dcveffdlnT,get_dcveffdlnd,imurec1,&
          rapid_isigm, icvmol

contains
! **************************************************************************
 pure elemental function rapid_tanh(x)
! Rapid hyperbolic tangent function
  real(8),intent(in):: x
  real(8):: u,u2,t,rapid_tanh

  u = abs(x)*(72d0/55d0)

  if(u<=1d0)then
   u2 = u*u
   rapid_tanh = x*(1d0-u2*(2d0/11d0-7d0/275d0*u2))
  else if(u<5d0)then
   t = 5d0-u
   rapid_tanh = sign(1d0-t**5/2880d0,x)
  else
   rapid_tanh = sign(1d0,x)
  end if

 end function rapid_tanh

! **************************************************************************
 pure elemental function rapid_dtanh(x)
! Rapid hyperbolic tangent derivative (1/cosh^2)
  real(8),intent(in):: x
  real(8):: u,u2,rapid_dtanh

  u = abs(x)*(72d0/55d0)

  if(u<=1d0)then
   u2 = u*u
   rapid_dtanh = 1d0-u2*(6d0/11d0-7d0/55d0*u2)
  else if(u<5d0)then
   rapid_dtanh = (5d0-u)**4/440d0
  else
   rapid_dtanh = 0d0
  end if

 end function rapid_dtanh

! **************************************************************************
 pure elemental function rapid_sigm(x)
! Rapid sigmoidal function x/(1+|x|^n)^(1/n)
  real(8),intent(in):: x
  real(8):: ax,t,rapid_sigm

  ax = abs(x)

  if(ax<=.5d0)then
   rapid_sigm = x
  else if(ax<1.5d0)then
   t = 1.5d0-ax
   rapid_sigm = sign(1d0-t**3*(1d0-0.5d0*t),x)
  else
   rapid_sigm = sign(1d0,x)
  end if

 end function rapid_sigm

! **************************************************************************
 pure elemental function rapid_dsigm(x)
! Rapid sigmoidal derivative
  real(8),intent(in):: x
  real(8):: ax,t,rapid_dsigm

  ax = abs(x)

  if(ax<=0.5d0)then
   rapid_dsigm = 1d0
  else if(ax<1.5d0)then
   t = 1.5d0-ax
   rapid_dsigm = t*t*(3d0-2d0*t)
  else
   rapid_dsigm = 0d0
  end if

 end function rapid_dsigm

! ***************************************************************************
 pure elemental function rapid_isigm(x)
! Integral of rapid_sigm, normalised to zero at x=0
  real(8),intent(in):: x
  real(8):: ax,t,rapid_isigm

  ax = abs(x)

  if(ax<=0.5d0)then
   rapid_isigm = 0.5d0*x*x
  else if(ax<1.5d0)then
   t = 1.5d0-ax
   rapid_isigm = ax-0.525d0+t**4*(0.25d0-0.1d0*t)
  else
   rapid_isigm = ax-0.525d0
  end if

 end function rapid_isigm

! **************************************************************************
 subroutine ionization_setup(Rgas)
! PURPOSE: Set up all fitting coefficients
!          Option to supply the gas constant by the user for consistency
  real(8),intent(in),optional:: Rgas

  if(allocated(eion))return ! skip if already called

  if(present(Rgas)) Rgas_ion = Rgas
  allocate(eion(1:4))
  allocate(Tref,width,theta,eta_ref0,eta_slope,mold=eion)

  eion(1) = 4.36d12   ! H2   [erg/mol]
  eion(2) = 1.312d13  ! HI   [erg/mol]
  eion(3) = 2.3723d13 ! HeI  [erg/mol]
  eion(4) = 5.2505d13 ! HeII [erg/mol]

  theta(1:4) = eion(1:4)/Rgas_ion

! Parameters for molecular hydrogen specific heat capacity
  Trot = log(130d0) ! Rotation temperature
  Tvib = log(2000d0)! Vibration temperature
  sigrot = 0.7d0
  sigvib = 0.7d0

! Fitting parameters for ionization temperatures and width at logrho=-10
  Tref  = [2100d0,8587d0,14861d0,32638d0]
  width = [2.8d0,2.84d0,2.4d0,2.2d0]
  eta_slope = [2.69072060d0,2.80966006d0,3.17886603d0,1.33287527d0]

! Constants in the activation arguments at Y=Yref, logrho=logd0.
  eta_ref0(2:4) = -1.5d0*log(Tref(2:4))+theta(2:4)/Tref(2:4)
  eta_ref0(1) = -3d0*log(Tref(1))+theta(1)/Tref(1)+icvmol(log(Tref(1)))

  return
 end subroutine ionization_setup

! ***************************************************************************
 pure function cvmol(lnT)
! molecular hydrogen specific heat capacity u/(Rgas*T)
  real(8),intent(in):: lnT
  real(8):: cvmol
  cvmol = 0.5d0 * ( rapid_sigm((lnT-Trot)/sigrot) &
                  + rapid_sigm((lnT-Tvib)/sigvib) &
                  + 5d0 )
 end function cvmol

! ***************************************************************************
 pure function dcvmoldlnT(lnT)
  real(8),intent(in):: lnT
  real(8):: dcvmoldlnT

  dcvmoldlnT = 0.5d0*( rapid_dsigm((lnT-Trot)/sigrot)/sigrot &
                     + rapid_dsigm((lnT-Tvib)/sigvib)/sigvib )

 end function dcvmoldlnT

! ***************************************************************************
 pure function icvmol(lnT)
! Integral of cvmol with respect to ln(T)
  real(8),intent(in):: lnT
  real(8):: icvmol

  icvmol = 0.5d0*( sigrot*rapid_isigm((lnT-Trot)/sigrot) &
                 + sigvib*rapid_isigm((lnT-Tvib)/sigvib) &
                 + 5d0*lnT )

 end function icvmol

! ***************************************************************************
 pure function get_cveff(lnT,xion,X,Y) result(cveff)
! Compute Cv/(mu*Rgas). Becomes complicated when H2 is present.
  real(8),intent(in):: lnT,xion(1:4),X,Y
  real(8):: cveff,Xmol

  Xmol = (1d0-xion(1))*X
  cveff = 1.5d0*imurec1(xion,X,Y)

  if(Xmol>0d0)then
   cveff = cveff+0.5d0*Xmol*(cvmol(lnT)-1.5d0)
  end if

 end function get_cveff

! ***************************************************************************
 pure subroutine get_xion(logd,T,Y,xion,dxiondlnT,dxiondlnd)
! PURPOSE: Get ionisation fractions and their derivatives given rho and T
!          Maxwell-consistent at fixed composition.
!          Composition fit assumes Z=0.02 (X=0.98-Y).
  real(8),intent(in):: logd,T,Y
  real(8),intent(out):: xion(1:4)
  real(8),intent(out),optional:: dxiondlnT(1:4),dxiondlnd(1:4)
  real(8):: lnT,ilnT,lrho
  real(8),dimension(1:4):: arg,dxdarg,dargdlnT,eta_ref

! Linear extrapolation made in the range 0.08 <= Y <= 0.88
  eta_ref = eta_ref0+eta_slope*(Y-Yref)

  lnT = log(T)
  ilnT = 1d0/T
  lrho = ln10*(logd-logd0)

! Molecular hydrogen dissociation
  arg(1)   = (3d0*lnT-lrho-theta(1)*ilnT-icvmol(lnT)+eta_ref(1)) / width(1)

! Atomic ionisation
  arg(2:4) = (1.5d0*lnT-lrho-theta(2:4)*ilnT+eta_ref(2:4)) / width(2:4)

  xion(1:4) = 0.5d0*(rapid_tanh(arg(1:4))+1d0)

  if(present(dxiondlnT).or.present(dxiondlnd))then

   dxdarg(1:4) = 0.5d0*rapid_dtanh(arg(1:4))/width(1:4)

   if(present(dxiondlnT))then
    dargdlnT(1) = 3d0-cvmol(lnT)+theta(1)*ilnT
    dargdlnT(2:4) = 1.5d0+theta(2:4)*ilnT

    dxiondlnT(1:4) = dxdarg(1:4)*dargdlnT(1:4)
   end if

   if(present(dxiondlnd))then
    dxiondlnd(1:4) = -dxdarg(1:4)
   end if

  end if

 end subroutine get_xion

! ***************************************************************************
 pure function get_dcveffdlnT(lnT,xion,q,X,Y) result(dcveff)
  real(8),intent(in):: lnT,xion(1:4),q(1:4),X,Y
  real(8):: dcveff,Xmol

  dcveff = 1.5d0*( (0.5d0*q(1)+q(2))*X + 0.25d0*(q(3)+q(4))*Y )

  Xmol = (1d0-xion(1))*X

  if(Xmol>0d0.or.abs(q(1))>tiny(1d0))then

   dcveff = dcveff &
          - 0.5d0*X*q(1)*(cvmol(lnT)-1.5d0) &
          + 0.5d0*Xmol*dcvmoldlnT(lnT)

  end if

 end function get_dcveffdlnT

! ***************************************************************************
 pure function get_dcveffdlnd(lnT,q,X,Y) result(dcveff)
  real(8),intent(in):: lnT,q(1:4),X,Y
  real(8):: dcveff

  dcveff = 1.5d0*( (0.5d0*q(1)+q(2))*X + 0.25d0*(q(3)+q(4))*Y )

  if(abs(q(1))>tiny(1d0))then
   dcveff = dcveff - 0.5d0*X*q(1)*(cvmol(lnT)-1.5d0)
  end if

 end function get_dcveffdlnd

! ***************************************************************************
 pure subroutine get_erec_cveff(logd,T,X,Y,erec,cveff,derecdT,dcveffdlnT)
! PURPOSE: Get recombination energy and cveff=Cv/mu/Rgas given rho and T
  real(8),intent(in):: logd,T,X,Y
  real(8),intent(out):: erec, cveff
  real(8),intent(out),optional:: derecdT, dcveffdlnT
  real(8),dimension(1:4):: e, xi, zi
  real(8):: lnT

  e(1) = eion(1)*X*0.5d0
  e(2) = eion(2)*X
  e(3) = eion(3)*Y*0.25d0
  e(4) = eion(4)*Y*0.25d0

  if(present(derecdT).or.present(dcveffdlnT))then
   call get_xion(logd,T,Y,xi,zi)
  else
   call get_xion(logd,T,Y,xi)
  end if

  erec = sum(e(1:4)*xi(1:4))
  if(present(derecdT))then
   derecdT = sum(e(1:4)*zi(1:4))/T
  end if

  lnT = log(T)
  cveff = get_cveff(lnT,xi,X,Y)
  if(present(dcveffdlnT))then
   dcveffdlnT = get_dcveffdlnT(lnT,xi,zi,X,Y)
  end if

  return
 end subroutine get_erec_cveff

! ***************************************************************************
 pure function imurec1(xi,X,Y)
! Compute inverse mean molecular weight given ionisation fractions
  real(8),intent(in):: xi(1:4),X,Y
  real(8):: imurec1

  imurec1 = (0.5d0*xi(1)+xi(2))*X+0.25d0*(xi(3)+xi(4)-1d0)*Y+0.5d0

 end function imurec1

! ***************************************************************************
 pure subroutine get_imurec(logd,T,X,Y,imurec,dimurecdlnT,dimurecdlnd)
! PURPOSE: Get inverse mean molecular weight for partially ionised plasma
  real(8),intent(in):: logd,T,X,Y
  real(8),intent(out):: imurec
  real(8),intent(out),optional:: dimurecdlnT,dimurecdlnd
  real(8),dimension(1:4):: xi,zi,zid

  if(present(dimurecdlnT).and.present(dimurecdlnd))then
   call get_xion(logd,T,Y,xi,dxiondlnT=zi,dxiondlnd=zid)
  else if(present(dimurecdlnT))then
   call get_xion(logd,T,Y,xi,dxiondlnT=zi)
  else if(present(dimurecdlnd))then
   call get_xion(logd,T,Y,xi,dxiondlnd=zid)
  else
   call get_xion(logd,T,Y,xi)
  end if

  imurec = imurec1(xi,X,Y)
  if(present(dimurecdlnT))then
   dimurecdlnT = ((0.5d0*zi(1)+zi(2))*X+0.25d0*(zi(3)+zi(4))*Y)
  end if

  if(present(dimurecdlnd))then
   dimurecdlnd = (0.5d0*zid(1)+zid(2))*X+0.25d0*(zid(3)+zid(4))*Y
  end if

 end subroutine get_imurec

! ***************************************************************************
 pure function get_erec(logd,T,X,Y)
! PURPOSE: Get recombination energy given rho and T
  real(8),intent(in):: logd,T,X,Y
  real(8),dimension(1:4):: e, xi
  real(8):: get_erec

  e(1) = eion(1)*X*0.5d0
  e(2) = eion(2)*X
  e(3) = eion(3)*Y*0.25d0
  e(4) = eion(4)*Y*0.25d0

  call get_xion(logd,T,Y,xi)

  get_erec = sum(e(1:4)*xi(1:4))

  return
 end function get_erec

! ***************************************************************************
 pure subroutine eval_maxwell_relation(logd,T,X,Y,lhs,rhs,err,relerr)
! PURPOSE: Evaluate the Maxwell relation
!          du/dlnrho = (P-dP/dlnT)/rho
  real(8),intent(in):: logd,T,X,Y
  real(8),intent(out):: lhs,rhs,err,relerr
  real(8),dimension(1:4):: xi,zi,zid,e
  real(8):: derecdlnd,dcveffdlnd,dimurecdlnT

  call get_xion(logd,T,Y,xi,dxiondlnT=zi,dxiondlnd=zid)

! Recombination energy coefficients
  e(1) = eion(1)*X*0.5d0
  e(2) = eion(2)*X
  e(3) = eion(3)*Y*0.25d0
  e(4) = eion(4)*Y*0.25d0

! Density derivative of recombination energy
  derecdlnd = sum(e(1:4)*zid(1:4))

! Density derivative of thermal energy coefficient
  dcveffdlnd = get_dcveffdlnd(log(T),zid,X,Y)

! Temperature derivative of inverse molecular weight
  dimurecdlnT = ( (0.5d0*zi(1)+zi(2))*X &
                + 0.25d0*(zi(3)+zi(4))*Y )

! Evaluate the two sides of the Maxwell relation
! Both sides are normalized by Rgas*T
  lhs = dcveffdlnd+derecdlnd/(Rgas_ion*T)
  rhs = -dimurecdlnT

! Dimensionless signed residual
  err = lhs - rhs

! Relative discrepancy between the two sides
  relerr = abs(lhs-rhs)/max(abs(lhs),abs(rhs),tiny(1d0))

 end subroutine eval_maxwell_relation

end module ionization_mod
