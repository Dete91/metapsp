! Copyright (c) 1989-2024 by D. R. Hamann, Mat-Sim Research LLC and Rutgers
! University
!
! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.
!
! Grid wrapper for the TASK exchange + PW92 correlation meta-GGA.
! Modeled on excr2scan01_m.f90 (Don Hamann), substituting taskfun for r2scanfun.
!
! Conventions (matching excr2scan01_m):
!   rho(:) carries a factor of 4*pi*r^2 relative to "Natalie's" rho
!   tau(:) carries a factor of 0.5*4*pi*r^2 (Hartrees, not Rydbergs)

  subroutine exctask_m(al,rho,tau,vxc,vtau,exc,rr,mmax)

 use taskmod
 implicit none

 integer, parameter :: dp=kind(1.0d0)

 real(dp), intent(in)  :: al
 real(dp), intent(in)  :: rho(mmax),tau(mmax),rr(mmax)
 real(dp), intent(out) :: vxc(mmax),vtau(mmax),exc(mmax)
 integer, intent(in)   :: mmax

 ! pi is provided by globalmath_loc (re-exported via taskmod)

 real(dp), allocatable :: dpr(:), dppr(:), dlap(:)
 real(dp), allocatable :: rho_loc(:),tau_loc(:)
 real(dp), allocatable :: dexcdn(:),dexcds(:)
 real(dp), allocatable :: tmp1(:)
 integer :: ii

 allocate(dpr(mmax), dppr(mmax), dlap(mmax))
 allocate(rho_loc(mmax),tau_loc(mmax))
 allocate(dexcdn(mmax),dexcds(mmax))
 allocate(tmp1(mmax))

 dpr(:)=0.0d0 ;  dppr(:)=0.0d0 ;  dlap(:)=0.0d0
 rho_loc(:)=0.0d0 ; tau_loc(:)=0.0d0
 dexcdn(:)=0.0d0 ; dexcds(:)=0.0d0
 tmp1(:)=0.0d0

! strip the 4*pi*r^2 normalization factor used elsewhere in the code
 rho_loc(:) = rho(:) /(4.0d0*pi)
 tau_loc(:) = tau(:) /(4.0d0*pi)

 call derivs(mmax, rho_loc, al, rr, dpr, dppr, dlap)

 do ii=1,mmax
   call taskfun(rho_loc(ii),dpr(ii),tau_loc(ii), &
&               exc(ii),vtau(ii),dexcdn(ii),dexcds(ii))
 end do

! Hamann's reduction of Natalie's formula:
!   rvxc = (dexc/drho - d/dr(dexc/dsigma * |grad rho|))*r - 2 dexc/dsigma * |grad rho|
! Below: tmp1 = d(dexcds)/dr; dexcds is (dexc/dsigma)*|grad rho|.
 call derivs(mmax, dexcds, al, rr, tmp1, dppr, dlap)

 vxc(:) = dexcdn(:) - 2.0d0*tmp1(:) - 4.0d0*dexcds(:)/rr(:)

! convert energy-per-volume back to energy-per-particle for downstream code
 do ii=1,mmax
   exc(ii) = exc(ii) / max(rho_loc(ii),1.d-20)
 end do

 deallocate(dpr, dppr, dlap)
 deallocate(rho_loc,tau_loc)
 deallocate(dexcdn,dexcds)
 deallocate(tmp1)

 end subroutine exctask_m
