!==============================================================================!
  subroutine Pot_Temp_Background(Flow)
!------------------------------------------------------------------------------!
!>  Reads the background (reference) profile of actual temperature against
!>  height from file specified in control file, turns it into potential
!>  temperature and stores it in all cells (including boundary cells) in
!>  Flow % t_back.  Buoyancy is then computed from the deviation of potential
!>  temperature from this profile, rather than from a constant reference.
!------------------------------------------------------------------------------!
!   Note                                                                       !
!                                                                              !
!   * Since the background profile depends on height only, its contribution   !
!     to buoyancy is a pure gradient, absorbed by pressure without changing    !
!     the velocity field.  But numerically, it is much better because the      !
!     pressure does not have to carry the hydrostatic part of stratification.  !
!     If it does, cell-centered pressure gradients near boundaries can't be    !
!     balanced with buoyancy and spurious velocities appear in stratified,     !
!     quiescent atmosphere.  The same approach is used in atmospheric LES      !
!     codes such as DALES and PALM.                                            !
!   * File format: first meaningful line holds the number of points, and the   !
!     following lines height [m] and actual temperature [K].  Heights must be  !
!     ascending and are measured against gravitational vector, like the        !
!     reference height of potential temperature.  Outside the range of the     !
!     profile, values from its ends are taken.                                 !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  class(Field_Type), target :: Flow  !! parent flow object
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  integer                  :: c, m, n_points, fu
  real, allocatable        :: h_prof(:), t_prof(:)
  real                     :: g_mag, h, w
!==============================================================================!

  Flow % pot_temp_back = .false.

  if(.not. Flow % potential_temperature) return
  if(Flow % pot_temp_back_file .eq. 'none') return

  Grid => Flow % pnt_grid

  !----------------------!
  !   Read the profile   !
  !----------------------!
  call File % Open_For_Reading_Ascii(Flow % pot_temp_back_file, fu)

  call File % Read_Line(fu)
  read(Line % tokens(1), *) n_points

  if(n_points < 2) then
    call Message % Error(60,                                              &
                 'Background temperature profile must have at least ' //  &
                 'two points. \n Exiting!',                               &
                 file=__FILE__, line=__LINE__, one_proc=.true.)
  end if

  allocate(h_prof(n_points))
  allocate(t_prof(n_points))

  do m = 1, n_points
    call File % Read_Line(fu)
    read(Line % tokens(1), *) h_prof(m)
    read(Line % tokens(2), *) t_prof(m)
  end do
  close(fu)

  do m = 2, n_points
    if(h_prof(m) .le. h_prof(m-1)) then
      call Message % Error(60,                                              &
                   'Heights in background temperature profile must be ' //  &
                   'ascending. \n Exiting!',                                &
                   file=__FILE__, line=__LINE__, one_proc=.true.)
    end if
  end do

  !---------------------------------------------------!
  !   Interpolate to cells and turn into potential    !
  !---------------------------------------------------!
  allocate(Flow % t_back(-Grid % n_bnd_cells:Grid % n_cells))

  g_mag = sqrt(Flow % grav_x**2 + Flow % grav_y**2 + Flow % grav_z**2)

  do c = -Grid % n_bnd_cells, Grid % n_cells

    ! Height of the cell, measured against the gravity
    h = -(  Flow % grav_x * Grid % xc(c)    &
          + Flow % grav_y * Grid % yc(c)    &
          + Flow % grav_z * Grid % zc(c) ) / g_mag

    if(h .le. h_prof(1)) then
      Flow % t_back(c) = t_prof(1)
    else if(h .ge. h_prof(n_points)) then
      Flow % t_back(c) = t_prof(n_points)
    else
      do m = 1, n_points - 1
        if(h .lt. h_prof(m+1)) exit
      end do
      w = (h_prof(m+1) - h) / (h_prof(m+1) - h_prof(m))
      Flow % t_back(c) = w * t_prof(m) + (1.0 - w) * t_prof(m+1)
    end if

    Flow % t_back(c) = Flow % t_back(c) + Flow % Pot_Temp_Shift(c)
  end do

  Flow % pot_temp_back = .true.

  if(First_Proc()) then
    print '(a)', ' # Background temperature profile read from: ' //  &
                 trim(Flow % pot_temp_back_file)
  end if

  end subroutine
