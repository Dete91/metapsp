! Stdin/stdout driver for taskfun, used by compare.py.
!
! Reads (rho, grad, tau) tuples (one per line) from stdin until EOF;
! for each, calls taskfun and writes "exc vtau vxn vxs" to stdout.
!
! Conventions (from taskmod.F90 / r2scanmod.F90):
!   inputs  : rho, grad=|grad rho|, tau (total densities; Hartree, Bohr)
!   outputs : exc  = rho * eps_xc      (energy density per volume)
!             vtau = d(exc)/d(tau)
!             vxn  = d(exc)/d(rho)
!             vxs  = (d(exc)/d(sigma)) * |grad rho|

program test_taskfun
  use taskmod
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  real(dp) :: rho, grad, tau, exc, vtau, vxn, vxs
  integer  :: ios

  ! Initializes pi, machine_zero, machine_infinity (used by ddexp/ddlog inside taskfun)
  call Init_GlobalConstants()

  do
    read(*,*,iostat=ios) rho, grad, tau
    if (ios /= 0) exit
    exc = 0.0_dp; vtau = 0.0_dp; vxn = 0.0_dp; vxs = 0.0_dp
    call taskfun(rho, grad, tau, exc, vtau, vxn, vxs)
    write(*,'(4(1x,es24.16))') exc, vtau, vxn, vxs
  end do
end program test_taskfun
