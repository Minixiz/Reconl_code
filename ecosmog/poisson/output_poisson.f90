subroutine backup_poisson(filename)
  use amr_commons
  use poisson_commons
  use extradof_commons      ! 2017-07-17

  ! 2017-07-17
  !use extradof_commons
  !export sf (theta)
  !export sf_grad (q)
  !(x,y,z,phi,phi_grad,sf,sf_grad)
  !force_fine.f90 => (x,y,z)


  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  character(len=222)::filename

  integer::i,ivar,ncache,ind,ilevel,igrid,iskip,ilun,istart,ibound,info
  integer::ix,iy,iz                                  ! 2017-07-17: for the coordinates
  real(dp)::dx                                      ! 2017-07-17: for the coordinates
  real(dp),dimension(1:twotondim,1:3)::xc           ! 2017-07-17: cell coordinates relative to grids
  integer,allocatable,dimension(:)::ind_grid
  real(dp),allocatable,dimension(:)::xdp
  character(LEN=5)::nchar
  character(len=222)::fileloc

  if(verbose)write(*,*)'Entering backup_poisson'

  ilun=ncpu+myid+10

  call title(myid,nchar)
  fileloc=TRIM(filename)//TRIM(nchar)
  open(unit=ilun,file=fileloc,form='unformatted')
  write(ilun)ncpu
  write(ilun)ndim
  write(ilun)nlevelmax
  write(ilun)nboundary
  !do ilevel=1,nlevelmax                     ! 2017-08-11: levelmax: the finest grids
  do ilevel=nlevelmax,nlevelmax      
     do ibound=1,nboundary+ncpu
        if(ibound<=ncpu)then
           ncache=numbl(ibound,ilevel)
           istart=headl(ibound,ilevel)
        else
           ncache=numbb(ibound-ncpu,ilevel)
           istart=headb(ibound-ncpu,ilevel)
        end if
        write(ilun)ilevel
        write(ilun)ncache
        if(ncache>0)then
           allocate(ind_grid(1:ncache),xdp(1:ncache))
           ! Loop over level grids
           igrid=istart
           do i=1,ncache
              ind_grid(i)=igrid
              igrid=next(igrid)
           end do
           ! Loop over cells
           do ind=1,twotondim
              iskip=ncoarse+(ind-1)*ngridmax
              ! Write potential

              ! 2017-07-17: export (x,y,z)
              dx=0.5D0**ilevel
              iz=(ind-1)/4
              iy=(ind-1-4*iz)/2
              ix=(ind-1-2*iy-4*iz)
              if(ndim>0)xc(ind,1)=(dble(ix)-0.5D0)*dx
              if(ndim>1)xc(ind,2)=(dble(iy)-0.5D0)*dx
              if(ndim>2)xc(ind,3)=(dble(iz)-0.5D0)*dx
              do ivar=1,ndim
                    do i=1,ncache
                        xdp(i)=xg(ind_grid(i),ivar)+xc(ind,ivar)
                    end do
                    write(ilun)xdp
              end do
              ! 2017-07-17

              !export phi
              do i=1,ncache
                 xdp(i)=phi(ind_grid(i)+iskip)      !phi(ind_cell)
              end do
              write(ilun)xdp
              ! Write force
              do ivar=1,ndim
                 do i=1,ncache
                    xdp(i)=f(ind_grid(i)+iskip,ivar)
                 end do
                 write(ilun)xdp
              end do

              ! 2017-07-17: export sf (Theta)
              do i=1,ncache
                 xdp(i)=sf(ind_grid(i)+iskip)
              end do
              write(ilun)xdp
              ! 2017-07-17

              ! 2017-07-17: export sf_grad (\vec{q})
              do ivar=1,ndim
                 do i=1,ncache
                    xdp(i)=sf_grad(ind_grid(i)+iskip,ivar)
                 end do
                 write(ilun)xdp
              end do
              ! 2017-07-17

              ! 2017-08-07: export rho
              do i=1,ncache
                 xdp(i)=rho(ind_grid(i)+iskip)
              end do
              write(ilun)xdp
              ! 2017-08-07

              ! 2017-09-08: export sf_grad2
!             do ivar=1,6
!                do i=1,ncache
!                   xdp(i)=sf_grad2(ind_grid(i)+iskip,ivar)
!                end do
!                write(ilun)xdp
!             end do
              ! 2017-09-08

           end do
           deallocate(ind_grid, xdp)
        end if
     end do
  end do
  close(ilun)

end subroutine backup_poisson
