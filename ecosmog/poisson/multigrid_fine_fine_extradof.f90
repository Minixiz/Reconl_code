!------------------------------------------------------------------------
! Multigrid extradof solver for refined AMR levels
! ------------------------------------------------------------------------
! This file contains all MG-fine-level related routines
!
! Used variables:
!                       finest(AMR)level     coarse(MG)levels
!     -----------------------------------------------------------------
!     potential             sf            active_mg(myid,ilevel)%u(:,1)
!     truncation error      N/A           active_mg(myid,ilevel)%u(:,2)
!     residual             f(:,1)         active_mg(myid,ilevel)%u(:,3)
!     BC-modified RHS      f(:,2)                      N/A
!     mask                 f(:,3)         active_mg(myid,ilevel)%u(:,4)
!     restricted sf         N/A           active_mg(myid,ilevel)%u(:,5)
!     restricted dens       N/A           active_mg(myid,ilevel)%u(:,6)
!     restricted phi        N/A           active_mg(myid,ilevel)%u(:,8)
! ------------------------------------------------------------------------

! ------------------------------------------------------------------------
! Computate residual of the fine (AMR level) and store into f(:,1)
! ------------------------------------------------------------------------

subroutine cmp_residual_mg_fine_extradof(ilevel)

   use amr_commons
   use poisson_commons
   use extradof_commons
   use extradof_parameters
   use fv_ma_extradof

   implicit none

   integer, intent(in) :: ilevel

   real(dp) :: dx,dx2
   integer  :: ngrid
   integer  :: ind,igrid_mg,idim,inbor
   integer  :: iskip_amr
   integer  :: igshift,igrid_nbor_amr,icell_nbor_amr
   real(dp) :: dtwondim = (twondim)

   real(dp) :: eta_1,eta_2,eta_3,Sigma_1,Sigma_2,Delta_1,Delta_2,Theta,sfc,op,op0,Twopi,temp
   real(dp), dimension(1:3) :: nb_sum_sfi
   real(dp), dimension(1:3) :: nb_sum_sfij
   integer,  dimension(1:nvector), save               :: igrid_amr,icell_amr
   integer,  dimension(1:nvector,1:threetondim), save :: nbors_cells
   integer,  dimension(1:nvector,1:twotondim), save   :: nbors_grids
   real(dp) :: vfv(27)
   integer  :: nbatch,i,jnbor
   logical  :: bdy,no_update
   integer  :: ix,iy,iz,igrid_amr2,icell_amr2,igrid_mg2
   real(dp) :: xx,yy,zz,dx_levelmin



   dx  = 0.5d0**ilevel
   dx2 = dx*dx
   Twopi = 8.0D0*datan(1.0D0)                           ! 2017-09-08

   ngrid=active(ilevel)%ngrid

   do ind=1,twotondim
      iskip_amr = ncoarse+(ind-1)*ngridmax
      do igrid_mg=1,ngrid,nvector
         nbatch=MIN(nvector,ngrid-igrid_mg+1)
         do i=1,nbatch
            igrid_amr(i) = active(ilevel)%igrid(i+igrid_mg-1)
            icell_amr(i) = iskip_amr+igrid_amr(i)
         end do
         call get3cubefather(icell_amr,nbors_cells,nbors_grids,nbatch,ilevel)
         do i=1,nbatch
            sfc = sf(icell_amr(i))
            if(flag2(icell_amr(i))/ngridmax==0) then
               bdy = .false.
               do jnbor=1,27
                  if(flag2(nbors_cells(i,jnbor))/ngridmax.ne.0) then
                     bdy = .true.
                  end if
               end do
               if(bdy==.true.) cycle
               if(fv_ma) then                      ! FV: fv_ma_cell supplies op0, eta_1, eta_3
                  do jnbor=1,27
                     vfv(jnbor) = sf(nbors_cells(i,jnbor))
                  end do
                  call fv_ma_cell(vfv,dx,op0,eta_1,eta_3)   ! sets eta_1, eta_3 and op0
               else                                ! FD terms
                  nb_sum_sfi(1)  = sf(nbors_cells(i,13))+sf(nbors_cells(i,15))
                  nb_sum_sfi(2)  = sf(nbors_cells(i,11))+sf(nbors_cells(i,17))
                  nb_sum_sfi(3)  = sf(nbors_cells(i, 5))+sf(nbors_cells(i,23))

                  nb_sum_sfij(1) = sf(nbors_cells(i,18))+sf(nbors_cells(i,10)) - &
                                 & sf(nbors_cells(i,12))-sf(nbors_cells(i,16)) ! sf_{,xy}
                  nb_sum_sfij(2) = sf(nbors_cells(i,24))+sf(nbors_cells(i, 4)) - &
                                 & sf(nbors_cells(i, 6))-sf(nbors_cells(i,22)) ! sf_{,xz}
                  nb_sum_sfij(3) = sf(nbors_cells(i,26))+sf(nbors_cells(i, 2)) - &
                                 & sf(nbors_cells(i, 8))-sf(nbors_cells(i,20)) ! sf_{,yz}

                  eta_1 = 1.0d0/3.0d0/dx2**2*nb_sum_sfi(1) *(2.0d0*nb_sum_sfi(1)-nb_sum_sfi(2)-nb_sum_sfi(3))    + &
                        & 1.0d0/3.0d0/dx2**2*nb_sum_sfi(2) *(2.0d0*nb_sum_sfi(2)-nb_sum_sfi(1)-nb_sum_sfi(3))    + &
                        & 1.0d0/3.0d0/dx2**2*nb_sum_sfi(3) *(2.0d0*nb_sum_sfi(3)-nb_sum_sfi(1)-nb_sum_sfi(2))    + &
                        &     0.125d0/dx2**2*nb_sum_sfij(1)*       nb_sum_sfij(1)                                + &
                        &     0.125d0/dx2**2*nb_sum_sfij(2)*       nb_sum_sfij(2)                                + &
                        &     0.125d0/dx2**2*nb_sum_sfij(3)*       nb_sum_sfij(3)

                  eta_3 = 2.0d0/9.0d0/dx2**3*nb_sum_sfi(1)**2 *(nb_sum_sfi(1)-nb_sum_sfi(2)-nb_sum_sfi(3))       + &
                        & 2.0d0/9.0d0/dx2**3*nb_sum_sfi(2)**2 *(nb_sum_sfi(2)-nb_sum_sfi(1)-nb_sum_sfi(3))       + &
                        & 2.0d0/9.0d0/dx2**3*nb_sum_sfi(3)**2 *(nb_sum_sfi(3)-nb_sum_sfi(1)-nb_sum_sfi(2))       + &
                        & 1.0d0/9.0d0/dx2**3*nb_sum_sfi(1)    *(nb_sum_sfi(2)**2           +nb_sum_sfi(3)**2)    + &
                        & 1.0d0/9.0d0/dx2**3*nb_sum_sfi(2)    *(nb_sum_sfi(1)**2           +nb_sum_sfi(3)**2)    + &
                        & 1.0d0/9.0d0/dx2**3*nb_sum_sfi(3)    *(nb_sum_sfi(1)**2           +nb_sum_sfi(2)**2)    - &
                        & 2.0d0/9.0d0/dx2**3*nb_sum_sfi(1)    *(nb_sum_sfi(2)-nb_sum_sfi(3))**2                  - &
                        & 2.0d0/9.0d0/dx2**3*nb_sum_sfi(2)    *(nb_sum_sfi(1)-nb_sum_sfi(3))**2                  - &
                        & 2.0d0/9.0d0/dx2**3*nb_sum_sfi(3)    *(nb_sum_sfi(1)-nb_sum_sfi(2))**2                  + &
                        &    0.0625d0/dx2**3*nb_sum_sfij(1)**2*(nb_sum_sfi(1)+nb_sum_sfi(2)-2.0d0*nb_sum_sfi(3)) + &
                        &    0.0625d0/dx2**3*nb_sum_sfij(2)**2*(nb_sum_sfi(1)+nb_sum_sfi(3)-2.0d0*nb_sum_sfi(2)) + &
                        &    0.0625d0/dx2**3*nb_sum_sfij(3)**2*(nb_sum_sfi(2)+nb_sum_sfi(3)-2.0d0*nb_sum_sfi(1)) + &
                        &   0.09375d0/dx2**3*nb_sum_sfij(1)*nb_sum_sfij(2)*nb_sum_sfij(3)

                  ! 2017-08-03
                  op0 = nb_sum_sfi(1)+nb_sum_sfi(2)+nb_sum_sfi(3)-6.0d0*sfc
               end if
               
               ! 2018-06-27
               a_1 = 1.0d0
               a_2 = -18.0d0*g_2/b_1
               a_3 = 108.0d0*g_2/b_1 + gamma_4*eta_1
               a_4 = gamma_5*eta_3 + gamma_8/b_1*(b_1 + rho(icell_amr(i)) - 1.0d0 - b_2/2.0d0/b_1**2*((rho(icell_amr(i))-1.0d0)**2-src_mean2) - g_2*eta_1 + 6.0d0*g_2)

               pp = (3.0d0*a_1*a_3 - a_2**2)/(3.0d0*a_1**2)
               qq = (2.0d0*a_2**3 - 9.0d0*a_1*a_2*a_3 + 27.0d0*a_1**2*a_4)/(27.0d0*a_1**3)

               desc=pp**3/27.0d0+qq**2/4.0d0

               if(fv_ma .and. desc.gt.0.0d0 .and. qq.ge.0.0d0) then
                  if(pp.lt.0.0d0) then
                     op=op0-(-src_mean+dsqrt(-pp/3.0d0))*dx2   ! ad hoc fix
                  else
                     op=0.0d0                                  ! no update
                  end if
               else if(desc.ge.0.0d0) then
                  op=op0+&
                         &-(-src_mean+ &
                         &  dsign(dabs(-qq/2.0d0+dsqrt(qq**2/4.0d0+pp**3/27.0d0))**(1.0d0/3.0d0),(-qq/2.0d0+dsqrt(qq**2/4.0d0+pp**3/27.0d0))) + &
                         &  dsign(dabs(-qq/2.0d0-dsqrt(qq**2/4.0d0+pp**3/27.0d0))**(1.0d0/3.0d0),(-qq/2.0d0-dsqrt(qq**2/4.0d0+pp**3/27.0d0))) )*dx2
               else if(desc.lt.0.0d0) then
                  temp=3.0d0*qq/2.0d0/pp*dsqrt(-3.0d0/pp)
                  if(dabs(temp).gt.1.0d0) then
                     Theta=0.25d0*Twopi+sign(0.25d0*Twopi,temp)
                  else 
                     Theta=dacos(-temp)
                  endif
                  op=op0-(-src_mean-2.0d0*dsqrt(-pp/3.0d0)*dcos((Theta+Twopi)/3.0d0))*dx2
               endif

               f(icell_amr(i),1) = -op/dx2
            else
               f(icell_amr(i),1) = 0.0d0
            end if
         end do
      end do
   end do

end subroutine cmp_residual_mg_fine_extradof

! ##################################################################
! ##################################################################

subroutine cmp_residual_norm2_fine_extradof(ilevel,norm2,n_cell_f)
   use amr_commons
   use poisson_commons
   implicit none

   integer,  intent(in)  :: ilevel
   real(dp), intent(out) :: norm2,n_cell_f

   real(dp) :: dx2
   integer  :: ngrid
   integer  :: ind,igrid_mg
   integer  :: igrid_amr,icell_amr,iskip_amr

   ! Set constants
   dx2  = (0.5d0**ilevel)**2
   ngrid=active(ilevel)%ngrid

   norm2    = 0.0d0
   n_cell_f = 0.0d0
   ! Loop over cells
   do ind=1,twotondim
      iskip_amr = ncoarse+(ind-1)*ngridmax
      ! Loop over active grids
      do igrid_mg=1,ngrid
         igrid_amr = active(ilevel)%igrid(igrid_mg)
         icell_amr = iskip_amr + igrid_amr
         if(f(icell_amr,3)<=0.0) then      ! Do not count masked cells
            cycle
         end if
         norm2    = norm2+abs(f(icell_amr,1))**2
         n_cell_f = n_cell_f+1.0d0
      end do
   end do
!  norm2 = dx2*norm2

end subroutine cmp_residual_norm2_fine_extradof

! ------------------------------------------------------------------------
! Gauss-Seidel source calcualtion
! ------------------------------------------------------------------------

subroutine gauss_seidel_sr_fine_extradof(ilevel)
   use amr_commons
   use pm_commons
   use poisson_commons
   use extradof_commons
   use extradof_parameters
   use fv_ma_extradof
   implicit none
   integer, intent(in) :: ilevel

   integer, dimension(1:3,1:2,1:8) :: iii,jjj

   real(dp) :: dx2,dx
   integer  :: ngrid
   integer  :: ind,ind0,igrid_mg,idim,inbor
   integer  :: iskip_amr
   integer  :: igshift,igrid_nbor_amr,icell_nbor_amr

   real(dp) :: dtwondim = (twondim)

   real(dp) :: eta_1,eta_2,eta_3,Sigma_1,Sigma_2,Delta_1,Delta_2,Theta,sfc,op,dop,op0,Twopi,temp
   real(dp), dimension(1:3) :: nb_sum_sfi
   real(dp), dimension(1:3) :: nb_sum_sfij
   integer,  dimension(1:nvector), save               :: igrid_amr,icell_amr
   integer,  dimension(1:nvector,1:threetondim), save :: nbors_cells
   integer,  dimension(1:nvector,1:twotondim), save   :: nbors_grids
   real(dp) :: vfv(27)
   integer  :: nbatch,i,j,jnbor
   logical  :: bdy
   real(dp) :: sf0,sor
   integer  :: ix,iy,iz,igrid_amr2,icell_amr2,igrid_mg2
   real(dp) :: xx,yy,zz

   ! Set constants
   dx2  = (0.5d0**ilevel)**2
   Twopi = 8.0D0*datan(1.0D0)                           ! 2017-09-08

   ngrid=active(ilevel)%ngrid ! How many active grid at level #ilevel on myid

   ! Loop over cells, with red/black ordering
   do ind=1,twotondim 

      iskip_amr = ncoarse+(ind-1)*ngridmax

      ! Loop over active grids
      do igrid_mg=1,ngrid,nvector
         nbatch=MIN(nvector,ngrid-igrid_mg+1)
         do i=1,nbatch
            igrid_amr(i) = active(ilevel)%igrid(i+igrid_mg-1)
            icell_amr(i) = iskip_amr+igrid_amr(i)
         end do
         call get3cubefather(icell_amr,nbors_cells,nbors_grids,nbatch,ilevel)
         do i=1,nbatch
            sfc = sf(icell_amr(i))

            if(flag2(icell_amr(i))/ngridmax==0) then
               bdy = .false.
               do jnbor=1,27
                  if(flag2(nbors_cells(i,jnbor))/ngridmax.ne.0) then
                     bdy = .true.
                  end if
               end do
               if(bdy==.true.) cycle
               if(fv_ma) then                      ! FV: fv_ma_cell supplies op0, eta_1, eta_3
                  do jnbor=1,27
                     vfv(jnbor) = sf(nbors_cells(i,jnbor))
                  end do
                  call fv_ma_cell(vfv,dsqrt(dx2),op0,eta_1,eta_3)   ! sets eta_1, eta_3 and op0
               else                                ! FD terms
                  nb_sum_sfi(1)  = sf(nbors_cells(i,13))+sf(nbors_cells(i,15))
                  nb_sum_sfi(2)  = sf(nbors_cells(i,11))+sf(nbors_cells(i,17))
                  nb_sum_sfi(3)  = sf(nbors_cells(i, 5))+sf(nbors_cells(i,23))

                  nb_sum_sfij(1) = sf(nbors_cells(i,18))+sf(nbors_cells(i,10)) - &
                                 & sf(nbors_cells(i,12))-sf(nbors_cells(i,16)) ! sf_{,xy}
                  nb_sum_sfij(2) = sf(nbors_cells(i,24))+sf(nbors_cells(i, 4)) - &
                                 & sf(nbors_cells(i, 6))-sf(nbors_cells(i,22)) ! sf_{,xz}
                  nb_sum_sfij(3) = sf(nbors_cells(i,26))+sf(nbors_cells(i, 2)) - &
                                 & sf(nbors_cells(i, 8))-sf(nbors_cells(i,20)) ! sf_{,yz}

                  eta_1 = 1.0d0/3.0d0/dx2**2*nb_sum_sfi(1) *(2.0d0*nb_sum_sfi(1)-nb_sum_sfi(2)-nb_sum_sfi(3))    + &
                        & 1.0d0/3.0d0/dx2**2*nb_sum_sfi(2) *(2.0d0*nb_sum_sfi(2)-nb_sum_sfi(1)-nb_sum_sfi(3))    + &
                        & 1.0d0/3.0d0/dx2**2*nb_sum_sfi(3) *(2.0d0*nb_sum_sfi(3)-nb_sum_sfi(1)-nb_sum_sfi(2))    + &
                        &     0.125d0/dx2**2*nb_sum_sfij(1)*       nb_sum_sfij(1)                                + &
                        &     0.125d0/dx2**2*nb_sum_sfij(2)*       nb_sum_sfij(2)                                + &
                        &     0.125d0/dx2**2*nb_sum_sfij(3)*       nb_sum_sfij(3)

                  eta_3 = 2.0d0/9.0d0/dx2**3*nb_sum_sfi(1)**2 *(nb_sum_sfi(1)-nb_sum_sfi(2)-nb_sum_sfi(3))       + &
                        & 2.0d0/9.0d0/dx2**3*nb_sum_sfi(2)**2 *(nb_sum_sfi(2)-nb_sum_sfi(1)-nb_sum_sfi(3))       + &
                        & 2.0d0/9.0d0/dx2**3*nb_sum_sfi(3)**2 *(nb_sum_sfi(3)-nb_sum_sfi(1)-nb_sum_sfi(2))       + &
                        & 1.0d0/9.0d0/dx2**3*nb_sum_sfi(1)    *(nb_sum_sfi(2)**2           +nb_sum_sfi(3)**2)    + &
                        & 1.0d0/9.0d0/dx2**3*nb_sum_sfi(2)    *(nb_sum_sfi(1)**2           +nb_sum_sfi(3)**2)    + &
                        & 1.0d0/9.0d0/dx2**3*nb_sum_sfi(3)    *(nb_sum_sfi(1)**2           +nb_sum_sfi(2)**2)    - &
                        & 2.0d0/9.0d0/dx2**3*nb_sum_sfi(1)    *(nb_sum_sfi(2)-nb_sum_sfi(3))**2                  - &
                        & 2.0d0/9.0d0/dx2**3*nb_sum_sfi(2)    *(nb_sum_sfi(1)-nb_sum_sfi(3))**2                  - &
                        & 2.0d0/9.0d0/dx2**3*nb_sum_sfi(3)    *(nb_sum_sfi(1)-nb_sum_sfi(2))**2                  + &
                        &    0.0625d0/dx2**3*nb_sum_sfij(1)**2*(nb_sum_sfi(1)+nb_sum_sfi(2)-2.0d0*nb_sum_sfi(3)) + &
                        &    0.0625d0/dx2**3*nb_sum_sfij(2)**2*(nb_sum_sfi(1)+nb_sum_sfi(3)-2.0d0*nb_sum_sfi(2)) + &
                        &    0.0625d0/dx2**3*nb_sum_sfij(3)**2*(nb_sum_sfi(2)+nb_sum_sfi(3)-2.0d0*nb_sum_sfi(1)) + &
                        &   0.09375d0/dx2**3*nb_sum_sfij(1)*nb_sum_sfij(2)*nb_sum_sfij(3)
               end if

               ! 2018-06-27
               a_1 = 1.0d0
               a_2 = -18.0d0*g_2/b_1
               a_3 = 108.0d0*g_2/b_1 + gamma_4*eta_1
               a_4 = gamma_5*eta_3 + gamma_8/b_1*(b_1 + rho(icell_amr(i)) - 1.0d0 - b_2/2.0d0/b_1**2*((rho(icell_amr(i))-1.0d0)**2-src_mean2) - g_2*eta_1 + 6.0d0*g_2)

               pp = (3.0d0*a_1*a_3 - a_2**2)/(3.0d0*a_1**2)
               qq = (2.0d0*a_2**3 - 9.0d0*a_1*a_2*a_3 + 27.0d0*a_1**2*a_4)/(27.0d0*a_1**3)

               desc=pp**3/27.0d0+qq**2/4.0d0

               if(fv_ma .and. desc.gt.0.0d0 .and. qq.ge.0.0d0) then
                  if(pp.lt.0.0d0) then
                     op=dsqrt(-pp/3.0d0)                ! ad hoc fix
                  else
                     op=op0/dx2+src_mean                 ! no update: current value
                  end if
               else if(desc.ge.0.0d0) then
                  op=dsign(dabs(-qq/2.0d0+dsqrt(desc))**(1.0d0/3.0d0),(-qq/2.0d0+dsqrt(desc))) + &
                  &  dsign(dabs(-qq/2.0d0-dsqrt(desc))**(1.0d0/3.0d0),(-qq/2.0d0-dsqrt(desc)))
               else if(desc.lt.0.0d0) then
                  temp=3.0d0*qq/2.0d0/pp*dsqrt(-3.0d0/pp)
                  if(dabs(temp).gt.1.0d0) then
                     Theta=0.25d0*Twopi+sign(0.25d0*Twopi,temp)
                  else 
                     Theta=dacos(-temp)
                  endif
                  op = -2.0d0*dsqrt(-pp/3.0d0)*dcos((Theta+Twopi)/3.0d0)
               endif
               sf_sr(icell_amr(i)) = op
            end if
         end do
      end do
   end do

end subroutine gauss_seidel_sr_fine_extradof


! ------------------------------------------------------------------------
! Gauss-Seidel smoothing
! ------------------------------------------------------------------------

subroutine gauss_seidel_mg_fine_extradof(ilevel,redstep)
   use amr_commons
   use pm_commons
   use poisson_commons
   use extradof_commons
   use extradof_parameters
   use fv_ma_extradof
   implicit none
   integer, intent(in) :: ilevel
   logical, intent(in) :: redstep

   integer, dimension(1:3,1:2,1:8) :: iii,jjj
   integer, dimension(1:3,1:4)     :: ired,iblack

   real(dp) :: dx2,dx
   integer  :: ngrid
   integer  :: ind,ind0,igrid_mg,idim,inbor
   integer  :: iskip_amr
   integer  :: igshift,igrid_nbor_amr,icell_nbor_amr

   real(dp) :: dtwondim = (twondim)

   real(dp) :: eta_1,eta_2,eta_3,Sigma_1,Sigma_2,Delta_1,Delta_2,Theta,sfc,op,dop,op0,Twopi,temp
   real(dp), dimension(1:3) :: nb_sum_sfi
   real(dp), dimension(1:3) :: nb_sum_sfij
   integer,  dimension(1:nvector), save               :: igrid_amr,icell_amr
   integer,  dimension(1:nvector,1:threetondim), save :: nbors_cells
   integer,  dimension(1:nvector,1:twotondim), save   :: nbors_grids
   real(dp) :: vfv(27)
   integer  :: nbatch,i,j,jnbor
   logical  :: bdy,no_update
   real(dp) :: sf0,sor
   integer  :: ix,iy,iz,igrid_amr2,icell_amr2,igrid_mg2
   real(dp) :: xx,yy,zz,dx_levelmin
   real(dp) :: src,src_ave,source

   ! Set constants
   dx = 0.5d0**ilevel
   dx2  = (0.5d0**ilevel)**2
   Twopi = 8.0D0*datan(1.0D0)                           ! 2017-09-08

   ired  (1,1:4)=(/1,0,0,0/)
   iblack(1,1:4)=(/2,0,0,0/)
   ired  (2,1:4)=(/1,4,0,0/)
   iblack(2,1:4)=(/2,3,0,0/)
   ired  (3,1:4)=(/1,4,6,7/)
   iblack(3,1:4)=(/2,3,5,8/)

   ngrid=active(ilevel)%ngrid ! How many active grid at level #ilevel on myid

   ! Loop over cells, with red/black ordering
   do ind0=1,twotondim/2    ! Only half of the cells for a red or black sweep
      if(redstep) then
         ind = ired  (ndim,ind0)
      else
         ind = iblack(ndim,ind0)
      end if

      iskip_amr = ncoarse+(ind-1)*ngridmax

      ! Loop over active grids
      do igrid_mg=1,ngrid,nvector
         nbatch=MIN(nvector,ngrid-igrid_mg+1)
         do i=1,nbatch
            igrid_amr(i) = active(ilevel)%igrid(i+igrid_mg-1)
            icell_amr(i) = iskip_amr+igrid_amr(i)
         end do
         call get3cubefather(icell_amr,nbors_cells,nbors_grids,nbatch,ilevel)
         do i=1,nbatch
            sfc = sf(icell_amr(i))

            if(flag2(icell_amr(i))/ngridmax==0) then
               bdy = .false.
               do jnbor=1,27
                  if(flag2(nbors_cells(i,jnbor))/ngridmax.ne.0) then
                     bdy = .true.
                  end if
               end do
               if(bdy==.true.) cycle
               if(fv_ma) then                      ! FV: fv_ma_cell supplies op0, eta_1, eta_3
                  do jnbor=1,27
                     vfv(jnbor) = sf(nbors_cells(i,jnbor))
                  end do
                  call fv_ma_cell(vfv,dx,op0,eta_1,eta_3)   ! sets eta_1, eta_3 and op0
               else                                ! FD terms
                  nb_sum_sfi(1)  = sf(nbors_cells(i,13))+sf(nbors_cells(i,15))
                  nb_sum_sfi(2)  = sf(nbors_cells(i,11))+sf(nbors_cells(i,17))
                  nb_sum_sfi(3)  = sf(nbors_cells(i, 5))+sf(nbors_cells(i,23))

                  nb_sum_sfij(1) = sf(nbors_cells(i,18))+sf(nbors_cells(i,10)) - &
                                 & sf(nbors_cells(i,12))-sf(nbors_cells(i,16)) ! sf_{,xy}
                  nb_sum_sfij(2) = sf(nbors_cells(i,24))+sf(nbors_cells(i, 4)) - &
                                 & sf(nbors_cells(i, 6))-sf(nbors_cells(i,22)) ! sf_{,xz}
                  nb_sum_sfij(3) = sf(nbors_cells(i,26))+sf(nbors_cells(i, 2)) - &
                                 & sf(nbors_cells(i, 8))-sf(nbors_cells(i,20)) ! sf_{,yz}

                  eta_1 = 1.0d0/3.0d0/dx2**2*nb_sum_sfi(1) *(2.0d0*nb_sum_sfi(1)-nb_sum_sfi(2)-nb_sum_sfi(3))    + &
                        & 1.0d0/3.0d0/dx2**2*nb_sum_sfi(2) *(2.0d0*nb_sum_sfi(2)-nb_sum_sfi(1)-nb_sum_sfi(3))    + &
                        & 1.0d0/3.0d0/dx2**2*nb_sum_sfi(3) *(2.0d0*nb_sum_sfi(3)-nb_sum_sfi(1)-nb_sum_sfi(2))    + &
                        &     0.125d0/dx2**2*nb_sum_sfij(1)*       nb_sum_sfij(1)                                + &
                        &     0.125d0/dx2**2*nb_sum_sfij(2)*       nb_sum_sfij(2)                                + &
                        &     0.125d0/dx2**2*nb_sum_sfij(3)*       nb_sum_sfij(3)

                  eta_3 = 2.0d0/9.0d0/dx2**3*nb_sum_sfi(1)**2 *(nb_sum_sfi(1)-nb_sum_sfi(2)-nb_sum_sfi(3))       + &
                        & 2.0d0/9.0d0/dx2**3*nb_sum_sfi(2)**2 *(nb_sum_sfi(2)-nb_sum_sfi(1)-nb_sum_sfi(3))       + &
                        & 2.0d0/9.0d0/dx2**3*nb_sum_sfi(3)**2 *(nb_sum_sfi(3)-nb_sum_sfi(1)-nb_sum_sfi(2))       + &
                        & 1.0d0/9.0d0/dx2**3*nb_sum_sfi(1)    *(nb_sum_sfi(2)**2           +nb_sum_sfi(3)**2)    + &
                        & 1.0d0/9.0d0/dx2**3*nb_sum_sfi(2)    *(nb_sum_sfi(1)**2           +nb_sum_sfi(3)**2)    + &
                        & 1.0d0/9.0d0/dx2**3*nb_sum_sfi(3)    *(nb_sum_sfi(1)**2           +nb_sum_sfi(2)**2)    - &
                        & 2.0d0/9.0d0/dx2**3*nb_sum_sfi(1)    *(nb_sum_sfi(2)-nb_sum_sfi(3))**2                  - &
                        & 2.0d0/9.0d0/dx2**3*nb_sum_sfi(2)    *(nb_sum_sfi(1)-nb_sum_sfi(3))**2                  - &
                        & 2.0d0/9.0d0/dx2**3*nb_sum_sfi(3)    *(nb_sum_sfi(1)-nb_sum_sfi(2))**2                  + &
                        &    0.0625d0/dx2**3*nb_sum_sfij(1)**2*(nb_sum_sfi(1)+nb_sum_sfi(2)-2.0d0*nb_sum_sfi(3)) + &
                        &    0.0625d0/dx2**3*nb_sum_sfij(2)**2*(nb_sum_sfi(1)+nb_sum_sfi(3)-2.0d0*nb_sum_sfi(2)) + &
                        &    0.0625d0/dx2**3*nb_sum_sfij(3)**2*(nb_sum_sfi(2)+nb_sum_sfi(3)-2.0d0*nb_sum_sfi(1)) + &
                        &   0.09375d0/dx2**3*nb_sum_sfij(1)*nb_sum_sfij(2)*nb_sum_sfij(3)

                  ! 2017-08-03
                  op0 = nb_sum_sfi(1)+nb_sum_sfi(2)+nb_sum_sfi(3)-6.0d0*sfc
               end if

               ! 2018-06-27
               a_1 = 1.0d0
               a_2 = -18.0d0*g_2/b_1
               a_3 = 108.0d0*g_2/b_1 + gamma_4*eta_1
               a_4 = gamma_5*eta_3 + gamma_8/b_1*(b_1 + rho(icell_amr(i)) - 1.0d0 - b_2/2.0d0/b_1**2*((rho(icell_amr(i))-1.0d0)**2-src_mean2) - g_2*eta_1 + 6.0d0*g_2)

               pp = (3.0d0*a_1*a_3 - a_2**2)/(3.0d0*a_1**2)
               qq = (2.0d0*a_2**3 - 9.0d0*a_1*a_2*a_3 + 27.0d0*a_1**2*a_4)/(27.0d0*a_1**3)

               desc=pp**3/27.0d0+qq**2/4.0d0

               if(fv_ma .and. desc.gt.0.0d0 .and. qq.ge.0.0d0) then
                  if(pp.lt.0.0d0) then
                     op=op0-(-src_mean+dsqrt(-pp/3.0d0))*dx2   ! ad hoc fix
                     n_fv_guard=n_fv_guard+1
                  else
                     op=0.0d0                                  ! no update
                     n_fv_skip=n_fv_skip+1
                  end if
               else if(desc.ge.0.0d0) then
                   op=op0-(-src_mean+ &
                     &       dsign(dabs(-qq/2.0d0+dsqrt(desc))**(1.0d0/3.0d0),(-qq/2.0d0+dsqrt(desc))) + &
                     &       dsign(dabs(-qq/2.0d0-dsqrt(desc))**(1.0d0/3.0d0),(-qq/2.0d0-dsqrt(desc))) )*dx2
               else if(desc.lt.0.0d0) then
                   temp=3.0d0*qq/2.0d0/pp*dsqrt(-3.0d0/pp)
                   if(dabs(temp).gt.1.0d0) then
                       Theta=0.25d0*Twopi+sign(0.25d0*Twopi,temp)
                   else 
                       Theta=dacos(-temp)
                   endif
                   op = op0-(-src_mean-2.0d0*dsqrt(-pp/3.0d0)*dcos((Theta+Twopi)/3.0d0))*dx2
               endif

               dop = -6.0d0
               if(fv_ma) dop = -1.5d0                  ! central weight of div_h grad_h (x dx2)

               if(fv_ma) op = fv_omega*op             ! under-relaxation (fv_omega = 1: unchanged)
               sf(icell_amr(i)) = sf(icell_amr(i))-op/dop
            end if
         end do
      end do
   end do

end subroutine gauss_seidel_mg_fine_extradof

! ------------------------------------------------------------------------
! Residual restriction (bottom-up)
! ------------------------------------------------------------------------

subroutine restrict_residual_fine_reverse_extradof(ifinelevel)

   use amr_commons
   use poisson_commons
   use extradof_commons

   implicit none
   integer, intent(in) :: ifinelevel

   integer :: ind_c_cell, ind_f_cell, cpu_amr

   integer :: iskip_c_mg
   integer :: igrid_c_amr, igrid_c_mg
   integer :: icell_c_amr, icell_c_mg

   integer :: iskip_f_amr
   integer :: igrid_f_amr, igrid_f_mg
   integer :: icell_f_amr

   real(dp) :: res
   real(dp) :: dtwotondim = (twotondim)

   integer :: icoarselevel
   icoarselevel=ifinelevel-1

   ! Loop over fine cells of the myid active comm
   do ind_f_cell=1,twotondim
      iskip_f_amr=ncoarse+(ind_f_cell-1)*ngridmax

      ! Loop over fine grids of myid
      do igrid_f_mg=1,active(ifinelevel)%ngrid
         igrid_f_amr=active(ifinelevel)%igrid(igrid_f_mg) ! amr fine-grid index
         icell_f_amr=igrid_f_amr+iskip_f_amr              ! amr fine-cell index
         ! Is fine cell masked?
         if(f(icell_f_amr,3)<=0d0) cycle

         ! Get coarse grid AMR index and CPU id
         icell_c_amr=father(igrid_f_amr)                         ! amr coarse-cell index
!        ind_c_cell=(icell_c_amr-ncoarse-1)/ngridmax+1
         ind_c_cell=(icell_c_amr-ncoarse)/ngridmax+1
         igrid_c_amr=icell_c_amr-ncoarse-(ind_c_cell-1)*ngridmax ! amr coarse-grid index
         cpu_amr=cpu_map(father(igrid_c_amr))                    ! cpu for coarse cell

         ! Convert to MG index, get MG coarse cell id
         igrid_c_mg=lookup_mg(igrid_c_amr)                       ! mg coarse-grid index
         iskip_c_mg=(ind_c_cell-1)*active_mg(cpu_amr,icoarselevel)%ngrid
         icell_c_mg=iskip_c_mg+igrid_c_mg                        ! mg coarse-cell index

         ! Is coarse cell masked?
         if(active_mg(cpu_amr,icoarselevel)%u(icell_c_mg,4)<=0d0) cycle

         ! Stack fine cell residual in coarse cell rhs
         res=f(icell_f_amr,1)/dtwotondim
         active_mg(cpu_amr,icoarselevel)%u(icell_c_mg,2)=&
            active_mg(cpu_amr,icoarselevel)%u(icell_c_mg,2)+res
      end do
   end do
end subroutine restrict_residual_fine_reverse_extradof

! ------------------------------------------------------------------------
! extradof restriction (bottom-up)
! ------------------------------------------------------------------------

subroutine restrict_extradof_fine_reverse_extradof(ifinelevel)
   use amr_commons
   use poisson_commons
   use extradof_commons
   implicit none
   integer, intent(in) :: ifinelevel

   integer :: ind_c_cell, ind_f_cell, cpu_amr

   integer :: iskip_c_mg
   integer :: igrid_c_amr, igrid_c_mg
   integer :: icell_c_amr, icell_c_mg

   integer :: iskip_f_amr
   integer :: igrid_f_amr, igrid_f_mg
   integer :: icell_f_amr

   real(dp) :: sf1
   real(dp) :: dtwotondim = (twotondim)
   integer,dimension(:),allocatable::n_masked

   integer :: icoarselevel
   icoarselevel=ifinelevel-1

   allocate(n_masked(1:active(ifinelevel)%ngrid))
   n_masked(1:active(ifinelevel)%ngrid)=0
   do ind_f_cell=1,twotondim
      iskip_f_amr=ncoarse+(ind_f_cell-1)*ngridmax

      ! Loop over fine grids of myid
      do igrid_f_mg=1,active(ifinelevel)%ngrid
         igrid_f_amr=active(ifinelevel)%igrid(igrid_f_mg)               ! amr fine-grid index
         icell_f_amr=igrid_f_amr+iskip_f_amr                            ! amr fine-cell index
         if(f(icell_f_amr,3)<=0d0) n_masked(igrid_f_mg)=n_masked(igrid_f_mg)+1
      end do
   end do

   ! Loop over fine cells of the myid active comm
   do ind_f_cell=1,twotondim
      iskip_f_amr=ncoarse+(ind_f_cell-1)*ngridmax

      ! Loop over fine grids of myid
      do igrid_f_mg=1,active(ifinelevel)%ngrid
         igrid_f_amr=active(ifinelevel)%igrid(igrid_f_mg)               ! amr fine-grid index
         icell_f_amr=igrid_f_amr+iskip_f_amr                            ! amr fine-cell index
         if(f(icell_f_amr,3)<=0d0) cycle

         ! Get coarse grid AMR index and CPU id
         icell_c_amr=father(igrid_f_amr)                                ! amr coarse-cell index
!        ind_c_cell=(icell_c_amr-ncoarse-1)/ngridmax+1
         ind_c_cell=(icell_c_amr-ncoarse)/ngridmax+1
         igrid_c_amr=icell_c_amr-ncoarse-(ind_c_cell-1)*ngridmax        ! amr coarse-grid index
         cpu_amr=cpu_map(father(igrid_c_amr))                           ! cpu for coarse cell

         ! Convert to MG index, get MG coarse cell id
         igrid_c_mg=lookup_mg(igrid_c_amr)                              ! mg coarse-grid index
         iskip_c_mg=(ind_c_cell-1)*active_mg(cpu_amr,icoarselevel)%ngrid
         icell_c_mg=iskip_c_mg+igrid_c_mg                               ! mg coarse-cell index

         ! If coarse cell masked, it is boundary and R\tilde{u} is not needed
         if(active_mg(cpu_amr,icoarselevel)%u(icell_c_mg,4)<=0d0) cycle

         ! Restriction to compute the sf value in the coarse cell
         sf1=sf(icell_f_amr)/(dtwotondim-dble(n_masked(igrid_f_mg)))
         active_mg(cpu_amr,icoarselevel)%u(icell_c_mg,5)=&
            active_mg(cpu_amr,icoarselevel)%u(icell_c_mg,5)+sf1
      end do
   end do

   deallocate(n_masked)

end subroutine restrict_extradof_fine_reverse_extradof

! ------------------------------------------------------------------------
! density restriction (bottom-up)
! ------------------------------------------------------------------------

subroutine restrict_density_fine_reverse_extradof(ifinelevel)

   use amr_commons
   use poisson_commons
   use extradof_commons
   use extradof_parameters

   implicit none
   integer, intent(in) :: ifinelevel

   integer :: ind_c_cell, ind_f_cell, cpu_amr

   integer :: iskip_c_mg
   integer :: igrid_c_amr, igrid_c_mg
   integer :: icell_c_amr, icell_c_mg

   integer :: iskip_f_amr
   integer :: igrid_f_amr, igrid_f_mg
   integer :: icell_f_amr

   real(dp) :: rho1
   real(dp) :: dtwotondim = (twotondim)

   integer  :: icoarselevel
   integer  :: ix,iy,iz
   real(dp) :: ctilde,xc,dx
   integer,dimension(:),allocatable::n_masked

   icoarselevel=ifinelevel-1

   dx = (0.5d0)**ifinelevel
   ctilde = sol/boxlen_ini/100000.0d0

   allocate(n_masked(1:active(ifinelevel)%ngrid))
   n_masked(1:active(ifinelevel)%ngrid)=0
   do ind_f_cell=1,twotondim
      iskip_f_amr=ncoarse+(ind_f_cell-1)*ngridmax
      do igrid_f_mg=1,active(ifinelevel)%ngrid
         igrid_f_amr=active(ifinelevel)%igrid(igrid_f_mg)
         icell_f_amr=igrid_f_amr+iskip_f_amr
         if(f(icell_f_amr,3)<=0d0) n_masked(igrid_f_mg)=n_masked(igrid_f_mg)+1
      end do
   end do

   ! Loop over fine cells of the myid active comm
   do ind_f_cell=1,twotondim
      iskip_f_amr=ncoarse+(ind_f_cell-1)*ngridmax

      ! Loop over fine grids of myid
      do igrid_f_mg=1,active(ifinelevel)%ngrid
         igrid_f_amr=active(ifinelevel)%igrid(igrid_f_mg)               ! amr fine-grid index
         icell_f_amr=igrid_f_amr+iskip_f_amr                            ! amr fine-cell index
         if(f(icell_f_amr,3)<=0d0) cycle


         ! Get coarse grid AMR index and CPU id
         icell_c_amr=father(igrid_f_amr)                                ! amr coarse-cell index
!        ind_c_cell=(icell_c_amr-ncoarse-1)/ngridmax+1
         ind_c_cell=(icell_c_amr-ncoarse)/ngridmax+1
         igrid_c_amr=icell_c_amr-ncoarse-(ind_c_cell-1)*ngridmax        ! amr coarse-grid index
         cpu_amr=cpu_map(father(igrid_c_amr))                           ! cpu for coarse cell

         ! Convert to MG index, get MG coarse cell id
         igrid_c_mg=lookup_mg(igrid_c_amr)                              ! mg coarse-grid index
         iskip_c_mg=(ind_c_cell-1)*active_mg(cpu_amr,icoarselevel)%ngrid
         icell_c_mg=iskip_c_mg+igrid_c_mg                               ! mg coarse-cell index

         ! If coarse cell masked, it is boundary and R rho is not needed
         if(active_mg(cpu_amr,icoarselevel)%u(icell_c_mg,4)<=0d0) cycle

         ! Restriction to compute the rho value in the coarse cell
!        rho1=(rho(icell_f_amr)-rho_tot)/(dtwotondim-dble(n_masked(igrid_f_mg)))
!        rho1= rho(icell_f_amr)**(1.0d0/3.0d0)/(dtwotondim-dble(n_masked(igrid_f_mg)))
         rho1=sf_sr(icell_f_amr)/(dtwotondim-dble(n_masked(igrid_f_mg)))
         active_mg(cpu_amr,icoarselevel)%u(icell_c_mg,6)=&
            active_mg(cpu_amr,icoarselevel)%u(icell_c_mg,6)+rho1
         if(fv_ma .and. fv_ma_coarse.eq.2) active_mg(cpu_amr,icoarselevel)%u(icell_c_mg,7)=&
            active_mg(cpu_amr,icoarselevel)%u(icell_c_mg,7)+rho(icell_f_amr)/(dtwotondim-dble(n_masked(igrid_f_mg)))
      end do
   end do

   deallocate(n_masked)

end subroutine restrict_density_fine_reverse_extradof


! ------------------------------------------------------------------------
! Interpolation (prolongation) and correction
! ------------------------------------------------------------------------

subroutine interpolate_and_correct_fine_extradof(ifinelevel)
   use amr_commons
   use poisson_commons
   use extradof_commons
   use extradof_parameters

   implicit none
   integer, intent(in) :: ifinelevel

   integer  :: i,ind_father,ind_average,ind_f,iskip_f_amr
   integer  :: ngrid_f,istart,nbatch
   integer  :: icell_c_amr,igrid_c_amr,igrid_c_mg,icell_c_mg
   integer  :: icoarselevel,ind_c,cpu_amr

   real(dp) :: a,b,c,d,coeff
   real(dp), dimension(1:8)     :: bbb
   integer,  dimension(1:8,1:8) :: cc

   integer,  dimension(1:nvector), save               :: igrid_f_amr, icell_amr
   integer,  dimension(1:nvector,1:threetondim), save :: nbors_father_cells
   integer,  dimension(1:nvector,1:twotondim), save   :: nbors_father_grids
   real(dp), dimension(1:nvector), save               :: corr

!  real(dp) :: xx,yy,zz,dx,dx_levelmin                                   ! BC-fixed
!  integer  :: ix,iy,iz                                                  ! BC-fixed
!  logical  :: no_update                                                 ! BC-fixed

!  dx = 0.5d0**ifinelevel                                                ! BC-fixed
!  dx_levelmin = 0.5D0**levelmin                                         ! BC-fixed

   ! Local constants
   a = 1.0D0/4.0D0**ndim
   b = 3.0D0*a
   c = 9.0D0*a
   d = 27.D0*a
   icoarselevel=ifinelevel-1

   bbb(:)  =(/a ,b ,b ,c ,b ,c ,c ,d/)

   cc(:,1)=(/1 ,2 ,4 ,5 ,10,11,13,14/)
   cc(:,2)=(/3 ,2 ,6 ,5 ,12,11,15,14/)
   cc(:,3)=(/7 ,8 ,4 ,5 ,16,17,13,14/)
   cc(:,4)=(/9 ,8 ,6 ,5 ,18,17,15,14/)
   cc(:,5)=(/19,20,22,23,10,11,13,14/)
   cc(:,6)=(/21,20,24,23,12,11,15,14/)
   cc(:,7)=(/25,26,22,23,16,17,13,14/)
   cc(:,8)=(/27,26,24,23,18,17,15,14/)

   ! Loop over fine grids by vector sweeps
   ngrid_f=active(ifinelevel)%ngrid
   do istart=1,ngrid_f,nvector

      ! Gather nvector grids
      nbatch=MIN(nvector,ngrid_f-istart+1)
      do i=1,nbatch
         igrid_f_amr(i)=active(ifinelevel)%igrid(istart+i-1) ! amr fine grid index
      end do

      ! Compute father (coarse) cell index
      do i=1,nbatch
         icell_amr(i)=father(igrid_f_amr(i))                 ! amr coarse cell index
      end do

      ! Gather 3x3x3 neighboring parent cells
      call get3cubefather(icell_amr,nbors_father_cells,nbors_father_grids,nbatch,ifinelevel)

      ! Update solution for fine grid cells
      do ind_f=1,twotondim
         iskip_f_amr = ncoarse+(ind_f-1)*ngridmax

         do i=1,nbatch
            ! note that the same icell_amr stores different things here and above
            icell_amr(i) = iskip_f_amr+igrid_f_amr(i)        ! amr fine cell index
         end do
         corr=0.0d0

         ! Loop over relevant parent cells
         do ind_average=1,twotondim
            ind_father = cc(ind_average,ind_f)
            coeff      = bbb(ind_average)
            do i=1,nbatch
               if(f(icell_amr(i),3)<=0.0) then
                  corr(i)=0.0d0        ! Fine cell is masked : no correction
                  cycle
               end if
               icell_c_amr = nbors_father_cells(i,ind_father)
!              ind_c       = (icell_c_amr-ncoarse-1)/ngridmax + 1
               ind_c       = (icell_c_amr-ncoarse)/ngridmax + 1
               igrid_c_amr = icell_c_amr - ncoarse - (ind_c-1)*ngridmax
               cpu_amr     = cpu_map(father(igrid_c_amr))
               igrid_c_mg  = lookup_mg(igrid_c_amr)
               if(igrid_c_mg<=0) cycle

               icell_c_mg=(ind_c-1)*active_mg(cpu_amr,icoarselevel)%ngrid+igrid_c_mg
               ! only unmasked coarse cells contribute to the fine-cell correction
               if(active_mg(cpu_amr,icoarselevel)%u(icell_c_mg,4)<=0.0) cycle
               corr(i)=corr(i)+coeff*active_mg(cpu_amr,icoarselevel)%u(icell_c_mg,1) &
                      &       -coeff*active_mg(cpu_amr,icoarselevel)%u(icell_c_mg,5)
            end do
         end do
         ! Correct the extradof on the fine cells
         do i=1,nbatch
            sf(icell_amr(i))=sf(icell_amr(i))+corr(i)
         end do
      end do
   end do
   ! End loop over grids
end subroutine interpolate_and_correct_fine_extradof
