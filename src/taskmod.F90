! TASK (exchange) + PW92 (correlation) functional
!
!   Exchange:    Aschebrock & Kummel, Phys. Rev. Research 1, 033082 (2019)
!                (converted from libxc maple/mgga_exc/mgga_x_task.mpl)
!   Correlation: Perdew & Wang, Phys. Rev. B 45, 13244 (1992)
!                (LDA_C_PW; unpolarized branch)
!
! Style mirrors r2scanmod.F90:
!   length units == Bohr, energy units == Hartree
!   spin-unpolarized; rho, grad, tau are TOTAL densities
!
! Subroutine: taskfun(rho, grad, tau, exc, vtau, vxn, vxs)
!   inputs:
!     rho  = total electron density
!     grad = |grad rho|              (NOT sigma; sigma = grad*grad)
!     tau  = total kinetic energy density
!   outputs (TOTAL XC = exchange + correlation, per unit volume):
!     exc  = rho * eps_xc            (energy density per volume)
!     vtau = d(exc) / d(tau)         (exchange only; PW92 is LDA)
!     vxn  = d(exc) / d(rho)         at fixed sigma, tau
!     vxs  = (d(exc) / d(sigma)) * |grad rho|   (sigma derivative * grad,
!                                                exchange only; PW92 is LDA)
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
Module taskmod
  Use globalmath_loc
  IMPLICIT NONE

  ! ---- TASK exchange parameters (Aschebrock & Kummel, Table 1) ----
  REAL(8), PRIVATE, PARAMETER :: TASK_c   = 4.9479d0
  REAL(8), PRIVATE, PARAMETER :: TASK_d   = 10.0d0
  REAL(8), PRIVATE, PARAMETER :: TASK_h0x = 1.174d0
  REAL(8), PRIVATE, PARAMETER :: TASK_a0  =  0.938719d0
  REAL(8), PRIVATE, PARAMETER :: TASK_a1  = -0.076371d0
  REAL(8), PRIVATE, PARAMETER :: TASK_a2  = -0.0150899d0
  REAL(8), PRIVATE, PARAMETER :: TASK_b0  = -0.628591d0
  REAL(8), PRIVATE, PARAMETER :: TASK_b1  = -2.10315d0
  REAL(8), PRIVATE, PARAMETER :: TASK_b2  = -0.5d0
  REAL(8), PRIVATE, PARAMETER :: TASK_b3  =  0.103153d0
  REAL(8), PRIVATE, PARAMETER :: TASK_b4  =  0.128591d0

  ! ---- Universal prefactors (TOTAL-density / unpolarized) ----
  REAL(8), PRIVATE, PARAMETER :: K_FACTOR_C = 2.87123400018819181590d0  ! (3/10)*(3*pi^2)^(2/3)
  REAL(8), PRIVATE, PARAMETER :: X2S        = 0.16162045967399548133d0  ! 1/(2*(3*pi^2)^(1/3))
  REAL(8), PRIVATE, PARAMETER :: X2S2       = 0.02612117298523359957d0  ! X2S**2
  REAL(8), PRIVATE, PARAMETER :: Ax         = -0.73855876638202240587d0 ! -(3/4)*(3/pi)^(1/3)
  REAL(8), PRIVATE, PARAMETER :: Ax43       = -0.98474502184269654116d0 ! (4/3)*Ax
  REAL(8), PRIVATE, PARAMETER :: RS_PREF    =  0.62035049089940001665d0 ! (3/(4*pi))^(1/3)

  ! libxc's m_max(., 1e-10) floor on alpha
  REAL(8), PRIVATE, PARAMETER :: ALPHA_FLOOR = 1.0d-10

  ! ---- PW92 unpolarized correlation parameters (same values as r2scanmod) ----
  REAL(8), PRIVATE, PARAMETER :: PW_A  = 0.03109070d0
  REAL(8), PRIVATE, PARAMETER :: PW_a1 = 0.21370d0
  REAL(8), PRIVATE, PARAMETER :: PW_b1 = 7.59570d0
  REAL(8), PRIVATE, PARAMETER :: PW_b2 = 3.58760d0
  REAL(8), PRIVATE, PARAMETER :: PW_b3 = 1.63820d0
  REAL(8), PRIVATE, PARAMETER :: PW_b4 = 0.49294d0

Contains

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! TASK exchange + PW92 correlation
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE taskfun(rho, grad, tau, exc, vtau, vxn, vxs)
  IMPLICIT NONE
  REAL(8), INTENT(IN)    :: rho, grad, tau
  REAL(8), INTENT(INOUT) :: exc, vtau, vxn, vxs

  REAL(8) :: rr, ss, tt, sigma
  REAL(8) :: rho13, rho43, rho53, rho83
  REAL(8) :: U, W
  REAL(8) :: p, s_red, p14, cpinv14, expterm
  REAL(8) :: dpdn, dpds
  REAL(8) :: alpha, dalphadn, dalphads, dalphadt
  REAL(8) :: ex, vx_lda
  REAL(8) :: g_p, dg_dp, gd, gdm1
  REAL(8) :: y, dy_dp, h1x, dh1xdy, dh1x_dp
  REAL(8) :: z, dz_dalpha, fa, dfa_dz, dfa_dalpha
  REAL(8) :: Fx, dFx_dp, dFx_dalpha
  REAL(8) :: exc_x, vxn_x, vxs_x, vtau_x

  REAL(8) :: rs, srs, drsdn
  REAL(8) :: bigdenom, log_arg
  REAL(8) :: ec_pw, dec_pw_dn
  REAL(8) :: exc_c, vxn_c

  exc  = 0.0d0
  vtau = 0.0d0
  vxn  = 0.0d0
  vxs  = 0.0d0

  if (rho < (machine_zero**0.333333333333333333333333333d0)) return

  sigma = grad*grad

  rr = rho;   ss = sigma;   tt = tau
  rr = max(machine_zero, rr); rr = min(machine_infinity, rr)
  ss = max(machine_zero, ss); ss = min(machine_infinity, ss)
  tt = max(machine_zero, tt); tt = min(machine_infinity, tt)

  rho13 = rr**0.33333333333333333333333333333d0
  rho43 = rr * rho13
  rho53 = rr * rho13 * rho13
  rho83 = rho43 * rho43

  !=================================================================
  ! EXCHANGE: TASK
  !=================================================================
  U = K_FACTOR_C * rho53
  W = 0.125d0 * ss / rr

  s_red = sqrt(ss) * X2S / rho43
  p     = s_red * s_red
  dpdn  = -2.6666666666666666666666666667d0 * p / rr     ! -(8/3)*p/rho
  dpds  = X2S2 * grad / rho83                            ! (dp/dsigma)*grad

  ! alpha = (tau - W)/U  with libxc m_max(., 1e-10) floor
  if ((tt - W) <= ALPHA_FLOOR * tt) then
     alpha    = ALPHA_FLOOR * tt / U
     dalphadt = ALPHA_FLOOR / U
     dalphads = 0.0d0
     dalphadn = -(5.0d0/3.0d0) * alpha / rr
  else
     alpha    = (tt - W) / U
     dalphadt = 1.0d0 / U
     dalphads = -(0.125d0 * grad / rr) / U               ! -(dW/dsigma)*grad / U
     dalphadn = (W / rr) / U - (5.0d0/3.0d0) * alpha / rr
  end if

  ex     = Ax   * rho43
  vx_lda = Ax43 * rho13

  ! g(p) = 1 - exp(-c/p^(1/4))
  if (p < 1.0d-50) then
     g_p   = 1.0d0
     dg_dp = 0.0d0
  else
     p14     = p**0.25d0
     cpinv14 = TASK_c / p14
     expterm = ddexp(-cpinv14)
     g_p     = 1.0d0 - expterm
     if (expterm == 0.0d0) then
        dg_dp = 0.0d0
     else
        dg_dp = -(TASK_c * 0.25d0) * expterm / (p * p14)
     end if
  end if

  gd   = g_p**TASK_d
  if (g_p > 0.0d0) then
     gdm1 = g_p**(TASK_d - 1.0d0)
  else
     gdm1 = 0.0d0
  end if

  ! h_x^1(p) Chebyshev expansion in y=(p-1)/(p+1), T_0..T_2
  y       = (p - 1.0d0) / (p + 1.0d0)
  h1x     = TASK_a0 + TASK_a1*y + TASK_a2*(2.0d0*y*y - 1.0d0)
  dh1xdy  = TASK_a1 + 4.0d0*TASK_a2*y
  dy_dp   = 2.0d0 / ((p + 1.0d0)**2)
  dh1x_dp = dh1xdy * dy_dp

  ! f_x(alpha) Chebyshev expansion in z=(alpha-1)/(alpha+1), T_0..T_4
  z         = (alpha - 1.0d0) / (alpha + 1.0d0)
  fa        =   TASK_b0                                          &
&             + TASK_b1*z                                        &
&             + TASK_b2*(2.0d0*z*z - 1.0d0)                      &
&             + TASK_b3*(4.0d0*z*z*z - 3.0d0*z)                  &
&             + TASK_b4*(8.0d0*z*z*z*z - 8.0d0*z*z + 1.0d0)
  dfa_dz    =   TASK_b1                                          &
&             + 4.0d0*TASK_b2*z                                  &
&             + TASK_b3*(12.0d0*z*z - 3.0d0)                     &
&             + TASK_b4*(32.0d0*z*z*z - 16.0d0*z)
  dz_dalpha = 2.0d0 / ((alpha + 1.0d0)**2)
  dfa_dalpha = dfa_dz * dz_dalpha

  ! Enhancement factor and its (p, alpha) derivatives
  Fx         = TASK_h0x * g_p                                                  &
&            + (1.0d0 - fa) * (h1x - TASK_h0x) * gd

  dFx_dp     = TASK_h0x * dg_dp                                                &
&            + (1.0d0 - fa) * ( dh1x_dp * gd                                   &
&                             + (h1x - TASK_h0x) * TASK_d * gdm1 * dg_dp )

  dFx_dalpha = -dfa_dalpha * (h1x - TASK_h0x) * gd

  exc_x  = ex * Fx
  vxn_x  = vx_lda * Fx + ex * ( dFx_dp * dpdn + dFx_dalpha * dalphadn )
  vxs_x  = ex * ( dFx_dp * dpds + dFx_dalpha * dalphads )
  vtau_x = ex * dFx_dalpha * dalphadt

  !=================================================================
  ! CORRELATION: PW92 (LDA; same parameterization as in r2scanmod)
  !   eps_c(rs) = -2 A (1 + a1 rs) * log( 1 + 1/(2 A G(rs)) )
  !   G(rs)     = b1 sqrt(rs) + b2 rs + b3 rs^(3/2) + b4 rs^2
  !=================================================================
  rs    = RS_PREF / rho13                                ! (3/(4 pi rho))^(1/3)
  drsdn = -rs / (3.0d0 * rr)
  srs   = sqrt(rs)

  bigdenom = srs*(PW_b3*rs + PW_b1) + rs*(PW_b4*rs + PW_b2)
  log_arg  = 1.0d0 + 0.5d0 / (PW_A * bigdenom)

  ec_pw = -2.0d0*PW_A*(1.0d0 + PW_a1*rs) * ddlog(log_arg)

  ! d(eps_c)/d(rho) = (d eps_c / d rs) * (d rs / d rho)
  dec_pw_dn = (                                                                                      &
&     -2.0d0*PW_A*PW_a1*ddlog(log_arg)                                                               &
&    + (PW_a1*rs + 1.0d0)*((PW_b3*rs + PW_b1)/(2.0d0*srs) + srs*PW_b3 + 2.0d0*PW_b4*rs + PW_b2)      &
&        / (bigdenom**2 + bigdenom/(2.0d0*PW_A))                                                     &
&  ) * drsdn

  exc_c = rr * ec_pw
  vxn_c = ec_pw + rr * dec_pw_dn

  !=================================================================
  ! Sum exchange + correlation
  !=================================================================
  exc  = exc_x + exc_c
  vxn  = vxn_x + vxn_c
  vxs  = vxs_x
  vtau = vtau_x

END SUBROUTINE taskfun

End Module
