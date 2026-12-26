!==============================================================================!
  subroutine User_Mod_Source(Flow, phi, a_matrix, b_vector)
!------------------------------------------------------------------------------!
!   Volumetric point source of the passive scalar C_01 (a numerical tracer,    !
!   arbitrary units).  Source is a sphere of radius SCALAR_SOURCE_RADIUS       !
!   around SCALAR_SOURCE_POSITION, top-hat or Gaussian (SCALAR_SOURCE_SHAPE),  !
!   with the total emission rate SCALAR_SOURCE_RATE, released continuously     !
!   from SCALAR_RELEASE_TIME on.  It is distributed over the cells whose       !
!   centres lie in the sphere, with weights proportional to cell volume        !
!   (times the Gaussian for GAUSSIAN), normalized so that sum(S_c V_c) = Q     !
!   on every mesh.  Equation for scalars is multiplied by density, hence the   !
!   density in the source.                                                     !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
  type(Var_Type),   target :: phi
  type(Matrix_Type)        :: a_matrix
  real, dimension(:)       :: b_vector
!----------------------------------[Locals]------------------------------------!
  type(Grid_Type), pointer :: Grid
  integer                  :: c
!==============================================================================!


  ! Take aliases
  Grid => Flow % pnt_grid

  if(Flow % n_scalars < 1) return
  if(phi % name .ne. Flow % scalar(1) % name) return

  call User_Mod_Scalar_Source_Setup(Flow)

  if(.not. User_Mod_Scalar_Source_On(Flow)) return

  do c = Cells_In_Domain()
    b_vector(c) = b_vector(c) + Flow % density(c) * src_q * src_w(c)
  end do

  end subroutine

!==============================================================================!
  logical function User_Mod_Scalar_Source_On(Flow)
!------------------------------------------------------------------------------!
!   Source is on in the time steps which end after the release time, so that   !
!   the release starts at the time level equal to SCALAR_RELEASE_TIME.         !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type) :: Flow
!==============================================================================!

  User_Mod_Scalar_Source_On = Time % Get_Time() > src_t_rel + 0.5 * Flow % dt

  end function

!==============================================================================!
  subroutine User_Mod_Scalar_Source_Setup(Flow)
!------------------------------------------------------------------------------!
!   Reads source parameters from the control file and computes the weights.    !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
!----------------------------------[Locals]------------------------------------!
  type(Grid_Type), pointer :: Grid
  integer                  :: c, nc
  real                     :: d2, sig, sum_w, sum_sv, vol_src, sc_mol
  real                     :: def(3)
!==============================================================================!

  if(src_ready) return

  ! Take aliases
  Grid => Flow % pnt_grid
  nc   =  Grid % n_cells

  def = (/0.0, 0.0, 0.02/)
  call Control % Read_Real_Vector('SCALAR_SOURCE_POSITION', 3, def,  &
                                  src_xyz, .true.)
  call Control % Read_Real_Item('SCALAR_SOURCE_RADIUS', 0.015, src_r,  .true.)
  call Control % Read_Real_Item('SCALAR_SOURCE_RATE',   1.0,   src_q,  .true.)
  call Control % Read_Real_Item('SCALAR_RELEASE_TIME',  0.0,  src_t_rel,  &
                                .true.)
  call Control % Read_Real_Item('SCALAR_GROUND_RADIUS', 0.05, src_r_gl,   &
                                .true.)
  call Control % Read_Char_Item('SCALAR_SOURCE_SHAPE', 'top_hat', src_shape,  &
                                .true.)
  call String % To_Upper_Case(src_shape)
  if(src_shape .ne. 'TOP_HAT' .and. src_shape .ne. 'GAUSSIAN') then
    call Message % Error(60, 'Unknown SCALAR_SOURCE_SHAPE: '//  &
                         trim(src_shape)//'.  \n Exiting!')
  end if

  ! Gaussian: standard deviation half of the radius, truncated at the radius
  sig = 0.5 * src_r

  allocate(src_w(nc));  src_w(:) = 0.0
  src_n_cells = 0
  sum_w       = 0.0
  vol_src     = 0.0
  do c = Cells_In_Domain()
    d2 = (Grid % xc(c) - src_xyz(1))**2  &
       + (Grid % yc(c) - src_xyz(2))**2  &
       + (Grid % zc(c) - src_xyz(3))**2
    if(d2 <= src_r**2) then
      src_n_cells = src_n_cells + 1
      vol_src     = vol_src + Grid % vol(c)
      if(src_shape .eq. 'GAUSSIAN') then
        src_w(c) = Grid % vol(c) * exp(-d2 / (2.0 * sig**2))
      else
        src_w(c) = Grid % vol(c)
      end if
      sum_w = sum_w + src_w(c)
    end if
  end do
  call Global % Sum_Int (src_n_cells)
  call Global % Sum_Real(sum_w)
  call Global % Sum_Real(vol_src)

  if(src_n_cells < 1) then
    call Message % Error(60, 'No cell centre inside the scalar source.'//  &
                         '  \n Exiting!')
  end if

  src_w(:) = src_w(:) / sum_w

  ! Achieved emission rate, sum(S_c V_c)
  sum_sv = 0.0
  do c = Cells_In_Domain()
    sum_sv = sum_sv + src_q * src_w(c)
  end do
  call Global % Sum_Real(sum_sv)

  sc_mol = Flow % viscosity(1) / Flow % diffusivity(1)

  if(First_Proc()) then
    print '(a)',          ' #================================================'
    print '(a)',          ' # Passive scalar C_01: numerical tracer, arbitrary units'
    print '(a,es12.4)',   ' # Molecular Schmidt number (mu / diffusivity):', sc_mol
    print '(a,l2)',       ' # Turbulent Schmidt number from Prandtl:', sc_t_from_pr_t
    print '(a,3f9.4)',    ' # Source centre [m]:                     ', src_xyz
    print '(a,f9.4,2a)',  ' # Source radius [m]:                     ', src_r,  &
                          '  shape: ', trim(src_shape)
    print '(a,es12.4)',   ' # Source rate Q:                         ', src_q
    print '(a,f12.4)',    ' # Release time [s]:                      ', src_t_rel
    print '(a,i9)',       ' # Cells in the source region:            ', src_n_cells
    print '(a,es12.4,a,es12.4)',                                         &
                          ' # Volume of source cells [m^3]:          ', vol_src,  &
                          '  (sphere:', 4.0/3.0*PI*src_r**3
    print '(a,es23.15)',  ' # Achieved sum(S_c V_c):                 ', sum_sv
    print '(a,es12.4)',   ' # Relative error of sum(S_c V_c):        ',  &
                          abs(sum_sv - src_q) / max(src_q, TINY)
    if(src_n_cells < 4) then
      print '(a,i3,a)',   ' # WARNING: only ', src_n_cells,  &
                          ' cells in the scalar source region!'
    end if
    print '(a)',          ' #================================================'
  end if

  src_ready = .true.

  end subroutine

!==============================================================================!
  subroutine User_Mod_Scalar_Test_Init(Flow)
!------------------------------------------------------------------------------!
!   Initial fields for verification tests only, in the first time step of the  !
!   run (also after a restart), when given in the control file:               !
!     SCALAR_TEST_CONSTANT  c0     C = c0 everywhere (consistency test)        !
!     SCALAR_TEST_GAUSSIAN  sig0   C = exp(-d^2/(2 sig0^2)) / (2 pi sig0^2)^1.5 !
!                                  around SCALAR_SOURCE_POSITION (unit mass)   !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
!----------------------------------[Locals]------------------------------------!
  type(Grid_Type), pointer :: Grid
  type(Var_Type),  pointer :: phi
  integer                  :: c
  real                     :: c0, sig0, d2
  logical, save            :: done = .false.
!==============================================================================!

  if(done) return
  done = .true.

  Grid => Flow % pnt_grid
  phi  => Flow % scalar(1)

  call User_Mod_Scalar_Source_Setup(Flow)

  call Control % Read_Real_Item('SCALAR_TEST_CONSTANT', -1.0, c0,   .false.)
  call Control % Read_Real_Item('SCALAR_TEST_GAUSSIAN', -1.0, sig0, .false.)

  if(c0 >= 0.0) then
    if(First_Proc()) print '(a,es12.4)', ' # TEST: constant scalar', c0
    phi % n (:) = c0
    phi % o (:) = c0
    phi % oo(:) = c0
  else if(sig0 > 0.0) then
    if(First_Proc()) print '(a,es12.4)', ' # TEST: Gaussian puff, sigma_0', sig0
    do c = -Grid % n_bnd_cells, Grid % n_cells
      d2 = (Grid % xc(c) - src_xyz(1))**2  &
         + (Grid % yc(c) - src_xyz(2))**2  &
         + (Grid % zc(c) - src_xyz(3))**2
      phi % n(c) = exp(-d2 / (2.0 * sig0**2)) / (2.0 * PI * sig0**2)**1.5
    end do
    phi % o (:) = phi % n(:)
    phi % oo(:) = phi % n(:)
  end if

  call Flow % Grad_Variable(phi)

  end subroutine
