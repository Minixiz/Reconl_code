module extradof_parameters
  use amr_parameters

  real(dp) :: b_1=1.0D0                  ! linear bias parameter b1
  real(dp) :: b_2=0.0D0                  ! nonlinear bias parameter b2
  real(dp) :: g_2=0.0D0                  ! nonlocal bias parameter b3

  ! 2026-11-16: finite-volume (mass-conserving) Monge-Ampere scheme on the fine level (fv_ma_extradof.f90):
  ! 27-point H, T, U stencils for P_c, Q_c, the 27-point div_h grad_h operator (central weight -3/2), and the
  ! ad hoc fix S* = sqrt(-P/3) for Delta > 0, Q >= 0 (no update if also P >= 0). Default: Shi et al. scheme.
  logical  :: fv_ma=.false.
  ! Coarse MG levels when fv_ma (2026-11-16): 
  ! 0 = the old 7-point Laplacian correction with nonlinear terms off; as in Shi et al. (FD)
  ! 1 = the same 27-point div_h grad_h as the fine level, nonlinear terms still off (default);
  ! 2 = full FV operator (27-point P_c, Q_c with the volume-averaged restricted density in u(:,7)) = true FAS.
  integer  :: fv_ma_coarse=1
  ! 2026-11-18: under-relaxation of the fine-level FV GS update, sf <- sf - fv_omega*op/dop. The FV central weight
  ! (-1.5) is 4x smaller than FD's (-6), so the cubic root's sensitivity to the neighbours is 4x larger and plain GS
  ! (fv_omega = 1) diverges on unsmoothed CIC fields (HEFT DM, R = 0). fv_omega = 0.5 is stable there. 
  ! Use 1.0d0 for no under relaxation.
  real(dp) :: fv_omega=0.5d0   ! default 0.5 since 2026-11-19; 1 = plain GS (faster, can diverge)

  ! speed of light in standard units
  ! 2017-07-17: set sol as 1 in order to re-scale
  real(dp) :: sol=1.0d0

  ! 2017-08-01: physical branch
  real(dp) :: delta=0.0d0*atan(1.0d0)*8.0d0/3.0d0

  integer  :: ngs_fine_extradof_pre   = 30  ! pre-smoothing factor
  integer  :: ngs_fine_extradof_pst   = 10  ! post-smoothing factor
  integer  :: ngs_coarse_extradof_pre = 20  ! pre-smoothing factor
  integer  :: ngs_coarse_extradof_pst = 5   ! post-smoothing factor

end module extradof_parameters
