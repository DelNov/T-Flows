!==============================================================================!
!   Introduce new types to be used with User_Mod                               !
!==============================================================================!

  !------------------------------------------------------------------!
  !   Passive scalar point source and its diagnostics (scalar 1)     !
  !   (Source.f90, End_Of_Time_Step.f90, Scalar_Profiles.f90)        !
  !------------------------------------------------------------------!
  logical            :: src_ready = .false.  ! set up already
  real               :: src_xyz(3)           ! source centre [m]
  real               :: src_r                ! source radius [m]
  real               :: src_q                ! total emission rate [units/s]
  real               :: src_t_rel            ! release time [s]
  real               :: src_r_gl             ! radius for ground level C [m]
  character(SL)      :: src_shape            ! TOP_HAT or GAUSSIAN
  real, allocatable  :: src_w(:)             ! weights, sum over domain is 1
  integer            :: src_n_cells          ! cells in the source region

  ! Mass budget: expected mass integrated with the time scheme of C,
  ! and cumulative advective outflow through the boundaries
  logical            :: mass_ready = .false.
  real               :: mass_exp, mass_exp_o, mass_out

  ! Time step in which the moments were written last
  integer            :: last_dt_mom = -1
