module ionization_mod
 implicit none

 real(8),allocatable,public,dimension(:):: eion
 real(8),allocatable,private,dimension(:):: logeion, arec, brec, crec, drec
 real(8),private:: frec, Trot, Tvib, sigrot, sigvib

 public::ionization_setup,get_xion,get_erec,get_imurec,get_erec_cveff
 private::rapid_tanh,rapid_dtanh,rapid_sigm,rapid_dsigm,&
          cvmol,dcvmoldlnT,get_cveff,get_dcveffdlnT,imurec1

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

! **************************************************************************
 subroutine ionization_setup
! PURPOSE: Set up all fitting coefficients

  if(allocated(eion))return ! skip if already called

  allocate( eion(1:4), arec(1:4), brec(1:4), crec(1:4), drec(1:4),&
            logeion(1:4) )

  eion(1) = 4.36d12   ! H2   [erg/mol]
  eion(2) = 1.312d13  ! HI   [erg/mol]
  eion(3) = 2.3723d13 ! HeI  [erg/mol]
  eion(4) = 5.2505d13 ! HeII [erg/mol]
  logeion(1:4) = log10(eion(1:4)/8.31446d7)

! These fitting parameters are tuned for eosDT in the range X=0.6-0.8
  frec = 0.005d0
  arec(1:4) = [ 0.753d0, 0.821d0, 0.829d0, 0.846d0 ]
  brec(1:4) = [ 0.055d0, 0.055d0, 0.055d0, 0.055d0 ]
  crec(1:4) = [ 0.02d0, 0.025d0, 0.015d0, 0.015d0 ]
  drec(1:4) = [ 0.05d0, 0.05d0, 0.05d0, 0.05d0 ]

! Parameters for molecular hydrogen specific heat capacity
  Trot = log(130d0) ! Rotation temperature
  Tvib = log(2000d0)! Vibration temperature
  sigrot = 0.7d0
  sigvib = 0.7d0

  return
 end subroutine ionization_setup

! ***************************************************************************
 pure function cvmol(lnT)
! molecular hydrogen specific heat capacity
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
 pure function get_cveff(lnT,xion,X,Y) result(cveff)
! Compute Cv/(mu*Rgas). Becomes complicated when H2 is present.
  real(8),intent(in):: lnT,xion(1:4),X,Y
  real(8):: cveff,Xmol

  Xmol = (1d0-xion(1))*X

  cveff = 1.5d0*( 0.5d0 *(1d0+2d0*xion(2))*xion(1)*X &
                + 0.25d0*(xion(3)+xion(4)-1d0)*Y &
                + 0.5d0 *(1d0-Xmol) )

  if(Xmol>0d0)then
   cveff = cveff+0.5d0*cvmol(lnT)*Xmol
  end if

 end function get_cveff

! *************************************************************************** 
 pure subroutine get_xion(logd,T,Y,xion,dxiondlnT,dxiondlnd)
! PURPOSE: Get ionisation fractions and their derivatives given rho and T
  real(8),intent(in):: logd,T,Y
  real(8),intent(out):: xion(1:4)
  real(8),intent(out),optional:: dxiondlnT(1:4),dxiondlnd(1:4)
  real(8):: logQ,logT,Yfac
  real(8),dimension(1:4):: Ttra,width,arg,dwidthdQ,dargdQ,dxdarg
  real(8),parameter:: iln10 = 1d0/log(10d0)

  logT = log10(T)
  logQ = max(-14d0,logd)-2d0*logT+12d0

  Yfac = 1d0-frec*Y

  Ttra (1:4) = Yfac*arec(1:4)*logeion(1:4)+brec(1:4)*logQ
  width(1:4) = Ttra(1:4)*crec(1:4)*(1d0+drec(1:4)*logQ)
  arg  (1:4) = (logT-Ttra(1:4))/width(1:4)

  xion(1:4) = 0.5d0*(rapid_tanh(arg(1:4))+1d0)

  if(present(dxiondlnT).or.present(dxiondlnd))then
   dwidthdQ(1:4) = crec(1:4)*( brec(1:4)*(1d0+drec(1:4)*logQ) &
                             + drec(1:4)*Ttra(1:4) )
   dargdQ(1:4) = -(brec(1:4)+arg(1:4)*dwidthdQ(1:4)) / width(1:4)
   dxdarg(1:4) = rapid_dtanh(arg(1:4))*0.5d0

   if(present(dxiondlnT))then
    dxiondlnT(1:4) = dxdarg(1:4) &
               * (1d0/width(1:4)-2d0*dargdQ(1:4)) &
               * (iln10/T)
   end if

   if(present(dxiondlnd))then
    if(logd>-14d0)then
     dxiondlnd(1:4) = dxdarg(1:4)*dargdQ(1:4)*iln10
    else
     dxiondlnd(1:4) = 0d0
    end if
   end if

  end if

 end subroutine get_xion

! ***************************************************************************
 pure function get_dcveffdlnT(lnT,xion,q,X,Y) result(dcveff)
  real(8),intent(in):: lnT,xion(1:4),q(1:4),X,Y
  real(8):: dcveff,Xmol

  dcveff = 1.5d0*( X*xion(1)*q(2) + 0.25d0*Y*(q(3)+q(4)) )

  if(xion(1)<1d0)then
   Xmol = (1d0-xion(1))*X

   dcveff = dcveff &
          + X*q(1)*(1.5d0*(1d0+xion(2))-0.5d0*cvmol(lnT)) &
          + 0.5d0*Xmol*dcvmoldlnT(lnT)
  end if

 end function get_dcveffdlnT

! ***************************************************************************
 pure subroutine get_erec_cveff(logd,T,X,Y,erec,cveff,derecdT,dcveffdlnT)
! PURPOSE: Get recombination energy and cveff=Cv/mu/Rgas given rho and T
  real(8),intent(in):: logd,T,X,Y
  real(8),intent(out):: erec, cveff
  real(8),intent(out),optional:: derecdT, dcveffdlnT
  real(8),dimension(1:4):: e, xi, zi
  real(8):: lnT

! CAUTION: This is only a poor man's way of implementing recombination energy.
!          It only should be used for -8<logQ<-3.5 where logQ=logrho-2logT+12.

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
   derecdT = sum(e(1:4)*zi(1:4))
  end if

  lnT = log(T)
  cveff = get_cveff(lnT,xi,X,Y)
  if(present(dcveffdlnT))then
   dcveffdlnT = get_dcveffdlnT(lnT,xi,T*zi,X,Y)
  end if

  return
 end subroutine get_erec_cveff

! ***************************************************************************
 pure function imurec1(xi,X,Y)
! Compute mean molecular weight given ionisation fractions
  real(8),intent(in):: xi(1:4),X,Y
  real(8):: imurec1

  imurec1 = (0.5d0*xi(1)+xi(2))*X+0.25d0*(xi(3)+xi(4)-1d0)*Y+0.5d0

 end function imurec1

! ***************************************************************************
 pure subroutine get_imurec(logd,T,X,Y,imurec,dimurecdlnT,dimurecdlnd)
! PURPOSE: Get the mean molecular weight for partially ionised plasma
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
   dimurecdlnT = T*((0.5d0*zi(1)+zi(2))*X+0.25d0*(zi(3)+zi(4))*Y)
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

! CAUTION: This is only a poor man's way of implementing recombination energy.
!          It only should be used for -3.5<logQ<-6 where logQ=logrho-2logT+12.

  e(1) = eion(1)*X*0.5d0
  e(2) = eion(2)*X
  e(3) = eion(3)*Y*0.25d0
  e(4) = eion(4)*Y*0.25d0

  call get_xion(logd,T,Y,xi)

  get_erec = sum(e(1:4)*xi(1:4))

  return
 end function get_erec

end module ionization_mod
