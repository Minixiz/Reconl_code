module extradof_commons
  use amr_parameters

  real(dp),allocatable,dimension(:)   :: sf        ! the new scalar-field dof to be solved
  real(dp),allocatable,dimension(:)   :: sf_sr     ! extra source for the scalar field
  real(dp),allocatable,dimension(:,:) :: sf_grad   ! gradient of the scalar field
! real(dp),allocatable,dimension(:,:) :: sf_grad2  ! 2017-09-08

  real(dp) :: a_1,a_2,a_3,a_4 ! 2018-06-28 cubic equation coefficients
  real(dp) :: pp,qq,desc ! 2017-08-03
  real(dp) :: src_mean   ! 2017-09-10
  real(dp) :: src_mean2  ! 2018-07-07
  integer(kind=8) :: n_fv_guard=0, n_fv_skip=0  ! fv_ma: fine-level GS cell updates using the ad hoc fix / skipped

  ! These are time-dependent functions defined in arXiv:1308.3491
  real(dp) :: alpha_1,alpha_2,alpha_3,alpha_4,alpha_5                         ! alpha functions
  real(dp) :: beta_0,beta_1,beta_2,beta_3,beta_4,beta_5,beta_6,beta_7,beta_8  ! beta functions
  real(dp) :: gamma_1,gamma_2,gamma_3,gamma_4,gamma_5,gamma_6,gamma_7,gamma_8 ! gamma functions
  
end module extradof_commons
