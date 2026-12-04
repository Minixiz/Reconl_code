!------------------------------------------------------------------------
! Finite-volume (mass-conserving) Monge-Ampere scheme, 2026-11-16.
! Reference: the MNRAS paper "A finite-volume adaptation of a nonlinear relaxation solver for the Monge-Ampere
! equation" (B. Li), Section 3.4, Eqs. (57-59).
!
! ECOSMOG's extra-dof field sf is theta, with Theta = |x|^2/2 + theta; the note uses phi = -theta. For one cell, given
! the 27 values of sf in the 3x3x3 block from get3cubefather (index j = 14 + dx + 3 dy + 9 dz, dx,dy,dz in -1..1),
! fv_ma_cell returns
!   op0  = dx2 * (div_h grad_h sf)_c              27-point operator, central weight -3/2 (in units of 1/dx2)
!   eta1, eta3 such that, with ECOSMOG's cubic coefficients (gamma_4 = -4.5, gamma_5 = 9, gamma_8 = -27, g_2 = 0,
!   b_1 = 1, b_2 = 0), pp = gamma_4*eta1 = P_c and qq = gamma_5*eta3 - 27 rho = Q_c of the note:
!     P_c = -9/2 tr(Hbar^2) + 3h^2/4 (X_1 + X_2 + X_3 - 3U^2)
!     Q_c = -27 det Hbar - 27(1+delta) + 9h^2/4 (-sum_a Hbar_aa X_a + sum_{a<b} H_ab Y_ab)
!   with H, T, U the 27-point second- and third-order differences of phi = -sf (Eq. 59 of the note).
! These replace Shi et al.'s 7-point/4-point eta_1, eta_3 and the 7-point Laplacian (central weight -6).
!------------------------------------------------------------------------
module fv_ma_extradof
   use amr_parameters, only: dp
   implicit none
   private
   public :: fv_ma_cell
contains

   subroutine fv_ma_cell(v, dx, op0, eta1, eta3)
      real(dp), intent(in)  :: v(27), dx
      real(dp), intent(out) :: op0, eta1, eta3
      real(dp) :: p(-1:1,-1:1,-1:1)
      real(dp) :: wA(-1:1), wD(-1:1), wD2(-1:1)
      real(dp) :: H(3,3), Hb(3,3), T(3,3), U, X(3), trH, trHb2, detHb, sumHY, sumHX, h2
      integer  :: ix, iy, iz, a, b, c

      h2  = dx*dx

      do iz = -1, 1
         do iy = -1, 1
            do ix = -1, 1
               p(ix,iy,iz) = -v(14 + ix + 3*iy + 9*iz)     ! phi = -theta
            end do
         end do
      end do
      wA  = (/ 0.25d0, 0.5d0, 0.25d0 /)                    ! weights for [1,2,1]/4 average
      wD  = (/ -0.5d0, 0.0d0, 0.5d0  /) / dx               ! weights for centred first-order difference
      wD2 = (/ 1.0d0, -2.0d0, 1.0d0  /) / h2               ! weights for second difference

      ! H_aa = D2_a A_b A_c, H_ab = D_a D_b A_c, T_ab = D2_a D_b A_c (a /= b), U = D_1 D_2 D_3
      H(1,1) = st(wD2, wA , wA )
      H(2,2) = st(wA , wD2, wA )
      H(3,3) = st(wA , wA , wD2)
      H(1,2) = st(wD , wD , wA )
      H(1,3) = st(wD , wA , wD )  
      H(2,3) = st(wA , wD , wD )
      H(2,1) = H(1,2)
      H(3,1) = H(1,3)
      H(3,2) = H(2,3)
      
      T = 0.0d0
      T(1,2) = st(wD2, wD , wA )
      T(1,3) = st(wD2, wA , wD )
      T(2,1) = st(wD , wD2, wA )
      T(2,3) = st(wA , wD2, wD )
      T(3,1) = st(wD , wA , wD2)
      T(3,2) = st(wA , wD , wD2)
      U      = st(wD , wD , wD )

      trH = H(1,1) + H(2,2) + H(3,3)
      Hb  = H
      do a = 1, 3
         Hb(a,a) = Hb(a,a) - trH/3.0d0
      end do
      trHb2 = sum(Hb*Hb)                                   ! Hb symmetric: tr(Hb^2) = sum_ab Hb_ab^2
      detHb = Hb(1,1)*(Hb(2,2)*Hb(3,3) - Hb(2,3)*Hb(3,2)) - Hb(1,2)*(Hb(2,1)*Hb(3,3) - Hb(2,3)*Hb(3,1)) &
            & + Hb(1,3)*(Hb(2,1)*Hb(3,2) - Hb(2,2)*Hb(3,1))

      ! X_a = T_ba T_ca (b, c the other two axes)
      X(1) = T(2,1)*T(3,1)
      X(2) = T(1,2)*T(3,2)
      X(3) = T(1,3)*T(2,3)
      sumHX = Hb(1,1)*X(1) + Hb(2,2)*X(2) + Hb(3,3)*X(3)
      ! Y_ab = T_ab T_ca + T_ba T_cb - U (T_ac + T_bc), a < b, c the third axis
      sumHY = 0.0d0
      do a = 1, 2
         do b = a+1, 3
            c = 6 - a - b
            sumHY = sumHY + H(a,b)*( T(a,b)*T(c,a) + T(b,a)*T(c,b) - U*(T(a,c) + T(b,c)) )
         end do
      end do

      op0  = -h2*trH                                                       ! dx2 * div_h grad_h theta
      eta1 = trHb2 - h2/6.0d0*(X(1) + X(2) + X(3) - 3.0d0*U*U)             ! P_c = -4.5 eta1
      eta3 = -3.0d0*detHb + h2/4.0d0*(-sumHX + sumHY)                      ! Q_c = 9 eta3 - 27 rho

   contains

      real(dp) function st(w1, w2, w3)
         real(dp), intent(in) :: w1(-1:1), w2(-1:1), w3(-1:1)
         integer :: i, j, k
         st = 0.0d0
         do k = -1, 1
            do j = -1, 1
               do i = -1, 1
                  st = st + w1(i)*w2(j)*w3(k)*p(i,j,k)
               end do
            end do
         end do
      end function st

   end subroutine fv_ma_cell

end module fv_ma_extradof
