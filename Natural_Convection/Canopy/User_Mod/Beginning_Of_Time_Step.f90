!==============================================================================!
  subroutine User_Mod_Beginning_Of_Time_Step(Flow, turb, Vof, Swarm)
!------------------------------------------------------------------------------!
!   Idealised city under a winter inversion.                                   !
!                                                                              !
!   Time step 1: initial (potential) temperature T0 below URB_Z_INV, gradient  !
!                URB_GAMMA up to URB_Z_INV_TOP and URB_GAMMA_ABOVE higher up   !
!                (taken by the reference temperature profile in the first call !
!                of Buoyancy_Forces).                                          !
!   Time step 2: noise of amplitude URB_NOISE below URB_Z_NOISE, after the     !
!                reference profile was taken, so that it is buoyant.  The      !
!                noise depends on the cell centre only (not on the number of   !
!                processors).                                                  !
!   Every step:  above BUOYANCY_CUTOFF_HEIGHT the temperature is held at the   !
!                initial profile (sponge layer).                               !
!   Every step:  heat flux on BUILDING_WALLS faces: URB_Q_ROOFS on horizontal  !
!                faces (roofs), URB_Q_WALLS on the others (Convert puts walls  !
!                and roofs of inserted buildings in one region).  The ground   !
!                flux is prescribed in the control file (wall_flux).  Roofs    !
!                get roughness URB_Z0_ROOFS, vertical walls stay smooth.       !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type),    target :: Flow
  type(Turb_Type),     target :: turb
  type(Vof_Type),      target :: Vof
  type(Swarm_Type),    target :: Swarm
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  type(Var_Type),  pointer :: t
  integer                  :: c, c2, s, reg
  real                     :: r
!==============================================================================!

  ! Take aliases
  Grid => Flow % pnt_grid
  call Flow % Alias_Energy(t)

  call User_Mod_Urban_Setup(Flow)

  if(Time % Curr_Dt() == 1) then
    do c = -Grid % n_bnd_cells, Grid % n_cells
      t % n(c) = User_Mod_Urban_T_Init(Grid % zc(c))
    end do
    t % o (:) = t % n(:)
    t % oo(:) = t % n(:)
  end if

  if(Time % Curr_Dt() == 2) then
    do c = 1, Grid % n_cells
      if(Grid % zc(c) < urb_z_noise) then
        ! pseudo-random number in [-1, 1] from the cell centre
        r = sin(12.9898 * Grid % xc(c) + 78.233 * Grid % yc(c)  &
              + 37.719  * Grid % zc(c)) * 43758.5453
        r = 2.0 * (r - floor(r)) - 1.0
        t % n(c) = t % n(c) + urb_noise * r
      end if
    end do
    t % o (:) = t % n(:)
    t % oo(:) = t % n(:)
    call Grid % Exchange_Cells_Real(t % n)
  end if

  ! Heat fluxes of the roofs and walls
  do reg = Boundary_Regions()
    if(Grid % region % name(reg) .eq. 'BUILDING_WALLS') then
      do s = Faces_In_Region(reg)
        c2 = Grid % faces_c(2,s)
        if(abs(Grid % sz(s)) > 0.9 * Grid % s(s)) then
          t % q(c2) = urb_q_roofs
          turb % z_o(c2) = urb_z0_roofs
        else
          t % q(c2) = urb_q_walls
        end if
      end do
    end if
    ! Canopy model with the street heat on the ground (not as a volume
    ! source): flux of the streets per plan area.  Set here, because a
    ! backup brings back the q of the boundary from the original run
    if(urb_canopy .and. .not. urb_cn_gr_vol .and.  &
       Grid % region % name(reg) .eq. 'GROUND') then
      do s = Faces_In_Region(reg)
        c2 = Grid % faces_c(2,s)
        t % q(c2) = urb_q_ground * (1.0 - urb_cn_lp)
      end do
    end if
  end do

  ! Sponge layer: temperature held at the initial profile
  do c = 1, Grid % n_cells
    if(Grid % zc(c) > Flow % buoy_cutoff_z) then
      t % n (c) = User_Mod_Urban_T_Init(Grid % zc(c))
      t % o (c) = t % n(c)
      t % oo(c) = t % n(c)
    end if
  end do

  end subroutine

!==============================================================================!
  real function User_Mod_Urban_T_Init(z)
!------------------------------------------------------------------------------!
!   Initial temperature profile                                                !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  real :: z
!==============================================================================!

  User_Mod_Urban_T_Init = urb_t0                                              &
      + urb_gamma       * max(0.0, min(z, urb_z_inv_top) - urb_z_inv)        &
      + urb_gamma_above * max(0.0, z - urb_z_inv_top)

  end function
