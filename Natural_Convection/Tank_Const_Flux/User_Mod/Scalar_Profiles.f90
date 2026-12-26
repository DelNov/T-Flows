!==============================================================================!
  subroutine User_Mod_Scalar_Profiles(Flow)
!------------------------------------------------------------------------------!
!   Diagnostics of the passive scalar C_01, called from User_Mod_Profiles,     !
!   i.e. with the same cadence (every second) and the same layers (slabs       !
!   between z_coord_plane) as the temperature profiles.                        !
!                                                                              !
!   <name>-scalar-ts<step>.dat: per layer                                      !
!     1 z (volume averaged)  2 dz  3 V  4 int(C dV)  5 int(C dV)/dz (cross     !
!     section integral)  6 <C> = int(C dV)/V                                   !
!   <name>-scalar-moments.dat (appended):                                      !
!     1 t  2 M  3 z_c  4 sigma_z^2  5 sigma_r^2 (about the axis x = y = 0)     !
!     6 <C> in the first cell layer  7 <C> in it within SCALAR_GROUND_RADIUS   !
!     8 Q (t - t_rel)                                                          !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  type(Var_Type),  pointer :: phi
  integer                  :: c, i, pl, s, n_prob, fu
  real                     :: wv, m, mz, mz2, mr2, z_c, s_z2, s_r2, r2
  real                     :: v_gl, c_gl, v_gr, c_gr
  real,    allocatable     :: v_p(:), z_p(:), m_p(:)
  character(SL)            :: name_out
  logical                  :: there
!==============================================================================!

  if(Flow % n_scalars < 1) return

  ! Take aliases
  Grid => Flow % pnt_grid
  phi  => Flow % scalar(1)

  call User_Mod_Scalar_Source_Setup(Flow)

  n_prob = Grid % n_z_planes - 1
  allocate(v_p(n_prob));  v_p = 0.0
  allocate(z_p(n_prob));  z_p = 0.0
  allocate(m_p(n_prob));  m_p = 0.0

  m    = 0.0
  mz   = 0.0
  mz2  = 0.0
  mr2  = 0.0
  v_gl = 0.0
  c_gl = 0.0
  v_gr = 0.0
  c_gr = 0.0

  do c = Cells_In_Domain()
    wv = Grid % vol(c)
    r2 = Grid % xc(c)**2 + Grid % yc(c)**2

    ! Moments over the whole domain
    m   = m   + wv * phi % n(c)
    mz  = mz  + wv * phi % n(c) * Grid % zc(c)
    mz2 = mz2 + wv * phi % n(c) * Grid % zc(c)**2
    mr2 = mr2 + wv * phi % n(c) * r2

    ! Find the slab in which the cell is (as in User_Mod_Profiles)
    if(Grid % zc(c) <= Grid % z_coord_plane(1) .or.  &
       Grid % zc(c) >= Grid % z_coord_plane(n_prob+1)) cycle
    pl = 1
    s  = n_prob + 1
    do while(s - pl > 1)
      i = (pl + s) / 2
      if(Grid % zc(c) > Grid % z_coord_plane(i)) then
        pl = i
      else
        s = i
      end if
    end do
    i = pl
    if(Grid % zc(c) >= Grid % z_coord_plane(i+1)) cycle  ! on a plane

    v_p(i) = v_p(i) + wv
    z_p(i) = z_p(i) + wv * Grid % zc(c)
    m_p(i) = m_p(i) + wv * phi % n(c)

    ! Ground level: the first cell layer
    if(i .eq. 1) then
      v_gl = v_gl + wv
      c_gl = c_gl + wv * phi % n(c)
      if(r2 <= src_r_gl**2) then
        v_gr = v_gr + wv
        c_gr = c_gr + wv * phi % n(c)
      end if
    end if
  end do

  call Global % Sum_Real(m)
  call Global % Sum_Real(mz)
  call Global % Sum_Real(mz2)
  call Global % Sum_Real(mr2)
  call Global % Sum_Real(v_gl)
  call Global % Sum_Real(c_gl)
  call Global % Sum_Real(v_gr)
  call Global % Sum_Real(c_gr)
  do i = 1, n_prob
    call Global % Sum_Real(v_p(i))
    call Global % Sum_Real(z_p(i))
    call Global % Sum_Real(m_p(i))
  end do

  z_c  = 0.0
  s_z2 = 0.0
  s_r2 = 0.0
  if(abs(m) > TINY) then
    z_c  = mz / m
    s_z2 = mz2 / m - z_c**2
    s_r2 = mr2 / m
  end if

  if(First_Proc()) then

    ! Profile file
    call File % Set_Name(name_out, time_step = Time % Curr_Dt(),  &
                         appendix = '-scalar', extension = '.dat')
    open(newunit = fu, file = name_out)
    write(fu, '(a,f12.5,a,es14.6)') '# Passive scalar C_01 (numerical tracer)' //  &
                                    ', t [s] =', Time % Get_Time(), '   M =', m
    write(fu, '(a)') '#  1 z [m]  2 dz [m]  3 V [m^3]  4 int(C dV)'  //  &
                     '  5 int(C dV)/dz  6 <C>'
    do i = 1, n_prob
      if(v_p(i) > 0.0) then
        write(fu, '(6es15.6e3)')                                          &
          z_p(i) / v_p(i),                                              &
          Grid % z_coord_plane(i+1) - Grid % z_coord_plane(i),          &
          v_p(i), m_p(i),                                               &
          m_p(i) / (Grid % z_coord_plane(i+1) - Grid % z_coord_plane(i)), &
          m_p(i) / v_p(i)
      end if
    end do
    close(fu)

    ! Time series of moments and ground level concentration
    call File % Set_Name(name_out, appendix = '-scalar-moments',  &
                         extension = '.dat')
    inquire(file = name_out, exist = there)
    open(newunit = fu, file = name_out, position = 'append')
    if(.not. there) then
      write(fu, '(a)') '# Passive scalar C_01 (numerical tracer), every second'
      write(fu, '(a)') '#  1 t [s]  2 M  3 z_c [m]  4 sigma_z^2 [m^2]'  //  &
                       '  5 sigma_r^2 [m^2]  6 <C> first cell layer'    //  &
                       '  7 <C> first layer, r < SCALAR_GROUND_RADIUS'  //  &
                       '  8 Q(t-t_rel)'
    end if
    ! Profiles may be called twice in the same time step (also when
    ! results are saved), write the time series only once
    if(Time % Curr_Dt() .ne. last_dt_mom) then
      write(fu, '(f12.5, 7es15.6e3)') Time % Get_Time(), m, z_c, s_z2, s_r2, &
                              c_gl / max(v_gl, TINY),                        &
                              c_gr / max(v_gr, TINY),                        &
                              src_q * max(Time % Get_Time() - src_t_rel, 0.0)
    end if
    close(fu)
  end if

  last_dt_mom = Time % Curr_Dt()

  deallocate(v_p, z_p, m_p)

  end subroutine
