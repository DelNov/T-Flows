!==============================================================================!
  subroutine Update_Boundary_Values(Process, Flow, Turb, Vof, update)
!------------------------------------------------------------------------------!
!>  This subroutine is designed to update variables on the boundaries (boundary
!>  cells) where needed.  It does not update volume fluxes at boundaries -
!>  which is good and you should keep it like that. Keep in minda that fluxes
!>  inside are calculated inside Compute_Pressure, and fluxes at boundaries
!>  are updated in Balance_Volume.
!------------------------------------------------------------------------------!
!   Functionality                                                              !
!                                                                              !
!   * Initialization: Sets up pointers and variables, including grid, flow     !
!     field, and turbulence models. Establishes aliases for various variables  !
!     such as momentum, energy, and turbulence quantities.                     !
!   * Update control: Depending on the 'update' parameter, selectively updates !
!     boundary values for momentum, turbulence, multiphase variables, energy,  !
!     or scalars.                                                              !
!   * Momentum update: For momentum updates, extrapolates boundary values for  !
!     velocity components (u, v, w) at outflow, pressure, or symmetry regions. !
!   * Multiphase update: If involved, updates the boundary values for the VOF  !
!     function at relevant boundaries.                                         !
!   * Turbulence update: Updates turbulence quantities like kinetic energy,    !
!     dissipation, and stress tensors at boundary faces, depending on the      !
!     turbulence model used (k-epsilon, Spalart-Allmaras, RSM, etc.).          !
!   * Energy update: For heat transfer simulations, updates temperature or     !
!     heat flux at boundaries based on wall conditions and specified           !
!     turbulence models. It includes both the 'old' and 'new' ways of handling !
!     wall temperature/flux calculations.                                      !
!   * Scalars update: For simulations with scalar transport, updates scalar    !
!     variables at boundaries considering wall conditions and diffusivity.     !
!   * Error checking: Ensures the 'update' parameter is valid and throws an    !
!     error if an invalid parameter is passed.                                 !
!   * Performance monitoring: Monitors the execution of the subroutine for     !
!     optimization and efficiency.                                             !
!------------------------------------------------------------------------------!
!   Note                                                                       !
!                                                                              !
!   * Ideally, this function should be called before each calculation of       !
!     gradients, but it is hardly so.  Maybe one could even think of calling   !
!     it from calculation of variables and updating those which match name     !
!     of the variable.                                                         !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  class(Process_Type)         :: Process  !! parent class
  type(Field_Type),    target :: Flow     !! flow object
  type(Turb_Type),     target :: Turb     !! turbulence object
  type(Vof_Type),      target :: Vof      !! VOF object
  character(*)                :: update   !! character switch to control
                                          !! which variables to update
!------------------------------[Local parameters]------------------------------!
  integer, parameter :: BEGIN = 64
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  type(Var_Type),  pointer :: u, v, w, t, phi, fun
  type(Var_Type),  pointer :: kin, eps, zeta, f22, vis, t2, omega
  type(Var_Type),  pointer :: uu, vv, ww, uv, uw, vw
  integer                  :: c0, c1, c2, i_fac, s, s1, sc, reg, c_cand
  real                     :: dt_dn, d_f
  real                     :: con_t_star  ! conductivity for T*
  real                     :: nx, ny, nz, un, un_c1
  logical                  :: fit_ok
!------------------------[Avoid unused parent warning]-------------------------!
  Unused(Process)
!==============================================================================!

  call Profiler % Start('Update_Boundary_Values')

  ! Take aliases
  Grid  => Flow % pnt_grid
  vis   => Turb % vis
  fun   => Vof % fun
  omega => Turb % omega
  call Flow % Alias_Momentum    (u, v, w)
  call Flow % Alias_Energy      (t)
  call Turb % Alias_K_Eps_Zeta_F(kin, eps, zeta, f22)
  call Turb % Alias_Stresses    (uu, vv, ww, uv, uw, vw)
  call Turb % Alias_T2          (t2)

  call String % To_Upper_Case(update)

  if(update .ne. 'MOMENTUM'   .and.  &
     update .ne. 'TURBULENCE' .and.  &
     update .ne. 'VOF'        .and.  &
     update .ne. 'ENERGY'     .and.  &
     update .ne. 'SCALARS'    .and.  &
     update .ne. 'ALL') then
    call Message % Error(72,                                              &
                         'Invalid parameter in function call. Exiting!',  &
                         file=__FILE__, line=__LINE__, one_proc=.true.)
  end if

  !--------------!
  !              !
  !   Momentum   !
  !              !
  !--------------!
  if( (update .eq. 'MOMENTUM' .or. update .eq. 'ALL') ) then

    ! On the boundary perform the extrapolation
    do reg = Boundary_Regions()
      if(Grid % region % type(reg) .eq. OUTFLOW  .or.  &
         Grid % region % type(reg) .eq. AMBIENT) then
        do s = Faces_In_Region(reg)
          c1 = Grid % faces_c(1,s)
          c2 = Grid % faces_c(2,s)

          u % n(c2) = u % n(c1)
          v % n(c2) = v % n(c1)
          w % n(c2) = w % n(c1)

          ! Outflow: on backflow, the extrapolated normal velocity would ...
          ! ... bring in fluid with the momentum of the cell itself, so ...
          ! ... nothing upstream would restrain the cell from accelerating ...
          ! ... inwards.  Keep only the tangential part.
          if(Grid % region % type(reg) .eq. OUTFLOW) then
            call Grid % Face_Normal(s, nx, ny, nz)
            un_c1 = u % n(c1) * nx + v % n(c1) * ny + w % n(c1) * nz
            if(un_c1 .lt. 0.0) then
              u % n(c2) = u % n(c1) - un_c1 * nx
              v % n(c2) = v % n(c1) - un_c1 * ny
              w % n(c2) = w % n(c1) - un_c1 * nz
            end if
          end if
        end do  ! faces

      ! Pressure: on outflow, extrapolate as usual.  On backflow, correct ...
      ! ... only the normal component of the extrapolated velocity to match ...
      ! ... the actual volume flux, instead of whatever normal component the ...
      ! ... interior cell happens to extrapolate, since that can be off on ...
      ! ... skewed cells near domain corners/edges.  Keep the tangential ...
      ! ... part from the extrapolation, though - forcing it fully to zero ...
      ! ... (as before) also kills legitimate tangential/rotational motion, ...
      ! ... e.g.  of an eddy passing the boundary, making an open PRESSURE ...
      ! ... boundary behave like a wall for it.
      else if(Grid % region % type(reg) .eq. PRESSURE) then
        do s = Faces_In_Region(reg)
          c1 = Grid % faces_c(1,s)
          c2 = Grid % faces_c(2,s)

          if(Flow % v_flux % n(s) .lt. 0.0) then
            call Grid % Face_Normal(s, nx, ny, nz)
            un    = Flow % v_flux % n(s) / Grid % s(s)
            un_c1 = u % n(c1) * nx + v % n(c1) * ny + w % n(c1) * nz

            u % n(c2) = u % n(c1) + (un - un_c1) * nx
            v % n(c2) = v % n(c1) + (un - un_c1) * ny
            w % n(c2) = w % n(c1) + (un - un_c1) * nz
          else
            u % n(c2) = u % n(c1)
            v % n(c2) = v % n(c1)
            w % n(c2) = w % n(c1)
          end if
        end do  ! faces

      ! Symmetry: extrapolate the tangential part, zero out the normal ...
      ! ... part, so no velocity crosses the symmetry plane
      else if(Grid % region % type(reg) .eq. SYMMETRY) then
        do s = Faces_In_Region(reg)
          c1 = Grid % faces_c(1,s)
          c2 = Grid % faces_c(2,s)
          call Grid % Face_Normal(s, nx, ny, nz)

          un = u % n(c1) * nx + v % n(c1) * ny + w % n(c1) * nz

          u % n(c2) = u % n(c1) - un * nx
          v % n(c2) = v % n(c1) - un * ny
          w % n(c2) = w % n(c1) - un * nz
        end do  ! faces
      end if    ! boundary condition
    end do      ! region

  end if  ! update momentum

  !----------------!
  !                !
  !   Multiphase   !
  !                !
  !----------------!
  if( (update .eq. 'VOF' .or. update .eq. 'ALL') .and.  &
      Flow % with_interface ) then

    do s = 1, Grid % n_faces
      c1 = Grid % faces_c(1,s)
      c2 = Grid % faces_c(2,s)

      ! On the boundary perform the extrapolation
      if(c2 < 0) then

        if( Grid % Bnd_Cond_Type(c2) .eq. OUTFLOW  .or.    &
            Grid % Bnd_Cond_Type(c2) .eq. SYMMETRY .or.    &
            Grid % Bnd_Cond_Type(c2) .eq. CONVECT  .or.    &
            Grid % Bnd_Cond_Type(c2) .eq. PRESSURE ) then
          fun % n(c2) = fun % n(c1)
        end if
      end if ! c2 < 0
    end do

  end if  ! update multiphase

  !----------------!
  !                !
  !   Turbulence   !
  !                !
  !----------------!
  if(update .eq. 'TURBULENCE' .or. update .eq. 'ALL') then

    !----------------------!
    !   K-epsilon-zeta-f   !
    !----------------------!
    if(Turb % model .eq. K_EPS_ZETA_F .or.  &
       Turb % model .eq. HYBRID_LES_RANS) then

      do reg = Boundary_Regions()

        ! Regions outflow or symmetry: always extrapolate
        if(Grid % region % type(reg) .eq. OUTFLOW  .or.  &
           Grid % region % type(reg) .eq. SYMMETRY) then
          do s = Faces_In_Region(reg)
            c1 = Grid % faces_c(1,s)
            c2 = Grid % faces_c(2,s)

            kin  % n(c2) = kin  % n(c1)
            eps  % n(c2) = eps  % n(c1)
            zeta % n(c2) = zeta % n(c1)
            f22  % n(c2) = f22  % n(c1)
            if(Flow % heat_transfer) then
              t2  % n(c2) = t2  % n(c1)
            end if
          end do  ! faces

        ! Bidirectional boundaries: only overwrite the prescribed value ...
        ! ... when actually flowing out; on backflow keep the control-file ...
        ! ... value so Compute_Variable/Compute_F22 can use it as a ...
        ! ... Dirichlet condition for the incoming fluid
        else if(Grid % region % type(reg) .eq. PRESSURE .or.  &
                Grid % region % type(reg) .eq. INFLOW) then
          do s = Faces_In_Region(reg)
            if(Flow % v_flux % n(s) .gt. 0.0) then
              c1 = Grid % faces_c(1,s)
              c2 = Grid % faces_c(2,s)

              kin  % n(c2) = kin  % n(c1)
              eps  % n(c2) = eps  % n(c1)
              zeta % n(c2) = zeta % n(c1)
              f22  % n(c2) = f22  % n(c1)
              if(Flow % heat_transfer) then
                t2  % n(c2) = t2  % n(c1)
              end if
            end if
          end do  ! faces
        end if    ! boundary condition
      end do      ! regions
    end if        ! turbulence model

    !---------------!
    !   K-epsilon   !
    !---------------!
    if(Turb % model .eq. K_EPS) then

      do reg = Boundary_Regions()

        ! Regions outflow or symmetry: always extrapolate
        if(Grid % region % type(reg) .eq. OUTFLOW  .or.  &
           Grid % region % type(reg) .eq. SYMMETRY) then
          do s = Faces_In_Region(reg)
            c1 = Grid % faces_c(1,s)
            c2 = Grid % faces_c(2,s)

            kin % n(c2) = kin % n(c1)
            eps % n(c2) = eps % n(c1)
            if(Flow % heat_transfer) then
              t2  % n(c2) = t2  % n(c1)
            end if
          end do  ! faces

        ! Bidirectional boundaries: only overwrite the prescribed value ...
        ! ... when actually flowing out; on backflow keep the control-file ...
        ! ... value so Compute_Variable can use it as a Dirichlet condition ...
        ! ... for the incoming fluid
        else if(Grid % region % type(reg) .eq. PRESSURE .or.  &
                Grid % region % type(reg) .eq. INFLOW) then
          do s = Faces_In_Region(reg)
            if(Flow % v_flux % n(s) .gt. 0.0) then
              c1 = Grid % faces_c(1,s)
              c2 = Grid % faces_c(2,s)

              kin % n(c2) = kin % n(c1)
              eps % n(c2) = eps % n(c1)
              if(Flow % heat_transfer) then
                t2  % n(c2) = t2  % n(c1)
              end if
            end if
          end do  ! faces
        end if    ! boundary condition
      end do      ! regions
    end if        ! turbulence model

    !-----------------!
    !   K-omega-sst   !
    !-----------------!
    if(Turb % model .eq. K_OMEGA_SST) then

      do reg = Boundary_Regions()

        ! Regions outflow or symmetry: always extrapolate
        if(Grid % region % type(reg) .eq. OUTFLOW  .or.  &
           Grid % region % type(reg) .eq. SYMMETRY) then
          do s = Faces_In_Region(reg)
            c1 = Grid % faces_c(1,s)
            c2 = Grid % faces_c(2,s)

            kin % n(c2)   = kin % n(c1)
            omega % n(c2) = omega % n(c1)
            if(Flow % heat_transfer) then
              t2  % n(c2) = t2  % n(c1)
            end if
          end do  ! faces

        ! Bidirectional boundaries: only overwrite the prescribed value ...
        ! ... when actually flowing out; on backflow keep the control-file ...
        ! ... value so Compute_Variable can use it as a Dirichlet condition ...
        ! ... for the incoming fluid
        else if(Grid % region % type(reg) .eq. PRESSURE .or.  &
                Grid % region % type(reg) .eq. INFLOW) then
          do s = Faces_In_Region(reg)
            if(Flow % v_flux % n(s) .gt. 0.0) then
              c1 = Grid % faces_c(1,s)
              c2 = Grid % faces_c(2,s)

              kin % n(c2)   = kin % n(c1)
              omega % n(c2) = omega % n(c1)
              if(Flow % heat_transfer) then
                t2  % n(c2) = t2  % n(c1)
              end if
            end if
          end do  ! faces
        end if    ! boundary condition
      end do      ! regions
    end if        ! turbulence model

    !----------------------!
    !   Spalart-Allmaras   !
    !----------------------!
    if(Turb % model .eq. SPALART_ALLMARAS .or.  &
       Turb % model .eq. DES_SPALART) then

      do reg = Boundary_Regions()

        ! Regions outflow or symmetry: always extrapolate
        if(Grid % region % type(reg) .eq. OUTFLOW  .or.  &
           Grid % region % type(reg) .eq. SYMMETRY) then
          do s = Faces_In_Region(reg)
            c1 = Grid % faces_c(1,s)
            c2 = Grid % faces_c(2,s)

            vis % n(c2) = vis % n(c1)
          end do  ! faces

        ! Bidirectional boundaries: only overwrite the prescribed value ...
        ! ... when actually flowing out; on backflow keep the control-file ...
        ! ... value so Compute_Variable can use it as a Dirichlet condition ...
        ! ... for the incoming fluid
        else if(Grid % region % type(reg) .eq. PRESSURE .or.  &
                Grid % region % type(reg) .eq. INFLOW) then
          do s = Faces_In_Region(reg)
            if(Flow % v_flux % n(s) .gt. 0.0) then
              c1 = Grid % faces_c(1,s)
              c2 = Grid % faces_c(2,s)

              vis % n(c2) = vis % n(c1)
            end if
          end do  ! faces
        end if    ! boundary condition
      end do      ! regions
    end if        ! turbulence model

  end if  ! update turbulence

  !-------------------!
  !                   !
  !   Heat transfer   !  =--> the old way
  !                   !
  !-------------------!
  if( (update .eq. 'ENERGY' .or. update .eq. 'ALL') .and.  &
      Flow % heat_transfer                          .and.  &
      .not. Flow % exp_temp_wall) then

    ! Initialize variables for global heat transfer
    Flow % heat        = 0.0     ! [W]
    Flow % heat_flux   = 0.0     ! [W/m^2]
    Flow % heated_area = 0.0     ! [m^2]

    do s = 1, Grid % n_faces
      c1 = Grid % faces_c(1,s)
      c2 = Grid % faces_c(2,s)

      ! On the boundary perform the extrapolation
      if(Cell_In_This_Proc(c1) .and. c2 < 0) then

        ! Wall temperature or heat fluxes for k-eps-zeta-f
        ! and high-re k-eps models.
        if(Turb % model .eq. K_EPS_ZETA_F     .or.  &
           Turb % model .eq. HYBRID_LES_RANS  .or.  &
           Turb % model .eq. LES_DYNAMIC      .or.  &
           Turb % model .eq. LES_WALE         .or.  &
           Turb % model .eq. LES_SMAGORINSKY  .or.  &
           Turb % model .eq. SPALART_ALLMARAS .or.  &
           Turb % model .eq. DES_SPALART      .or.  &
           Turb % model .eq. K_OMEGA_SST      .or.  &
           Turb % model .eq. K_EPS) then
          ! In the first BEGIN time steps the wall temperature from the wall ...
          ! ... function can be wild (and through buoyancy in the first cell ...
          ! ... spoil the start), hence the larger of the wall-function and ...
          ! ... the molecular conductivity is used there, which gives the ...
          ! ... smaller, tamer wall temperature: molecular on fine meshes, ...
          ! ... where the two are close, and the wall function on coarse ...
          ! ... (atmospheric) meshes, where molecular conductivity in a cell ...
          ! ... of metres gives wall temperatures 1.0e4 K above the cell

          ! Distance of the cell centre from this face, the same one with ...
          ! ... which Wall_Function evaluates con_w of the face
          d_f = abs(  (Grid % xc(c2) - Grid % xc(c1)) * Grid % sx(s)  &
                    + (Grid % yc(c2) - Grid % yc(c1)) * Grid % sy(s)  &
                    + (Grid % zc(c2) - Grid % zc(c1)) * Grid % sz(s)) &
              / Grid % s(s)
          d_f = max(d_f, TINY)

          if(Var_Mod_Bnd_Cond_Type(t,c2) .eq. WALLFL) then
            t % n(c2) = t % n(c1) + t % q(c2) * d_f  &
                      / (Turb % con_w(c2) + TINY)
            if(Time % Curr_Dt() < BEGIN) then
              t % n(c2) = t % n(c1) + t % q(c2) * d_f  &
                        / max(Turb % con_w(c2), Flow % conductivity(c1))
            end if
          else if(Var_Mod_Bnd_Cond_Type(t,c2) .eq. WALL) then
            t % q(c2) = ( t % n(c2) - t % n(c1) ) * Turb % con_w(c2)  &
                      / d_f
          end if

        ! Wall temperature or heat fluxes for other trubulence models
        else
          if(Var_Mod_Bnd_Cond_Type(t,c2) .eq. WALLFL) then
            t % n(c2) = t % n(c1) + t % q(c2) * Grid % wall_dist(c1)  &
                      / Flow % conductivity(c1)
          else if(Var_Mod_Bnd_Cond_Type(t,c2) .eq. WALL) then
            t % q(c2) = ( t % n(c2) - t % n(c1) ) * Flow % conductivity(c1)  &
                      / Grid % wall_dist(c1)
          end if

        end if

        ! Integrate heat and heated area
        Flow % heat = Flow % heat + t % q(c2) * Grid % s(s)
        if(abs(t % q(c2)) > TINY) then
          Flow % heated_area = Flow % heated_area + Grid % s(s)
        end if

        if( Var_Mod_Bnd_Cond_Type(t,c2) .eq. OUTFLOW .or.     &
            Var_Mod_Bnd_Cond_Type(t,c2) .eq. SYMMETRY ) then
          t % n(c2) = t % n(c1)

        ! For bidirectional boundaries, only overwrite the prescribed ...
        ! ... value when actually flowing out; on backflow keep the ...
        ! ... control-file value so Compute_Energy can use it as a ...
        ! ... Dirichlet condition for the incoming fluid.
        else if( (Var_Mod_Bnd_Cond_Type(t,c2) .eq. PRESSURE .or.  &
                  Var_Mod_Bnd_Cond_Type(t,c2) .eq. INFLOW) .and.  &
                 Flow % v_flux % n(s) .gt. 0.0 ) then
          t % n(c2) = t % n(c1)
        end if

      end if ! c2 < 0
    end do ! s = 1, Grid % n_faces

    !--------------------------------------------------------------------!
    !   Wall values of T for the gradient and the advection limiter      !
    !                                                                    !
    !   Problem: on wall_flux faces with wall functions, T_w from the    !
    !   wall function (above) holds the thermal resistance of the        !
    !   conductive and buffer layers, which lie inside the first cell.   !
    !   Taken by the least-squares gradient as a value at the face, as   !
    !   for a linear profile, it gives the first cell a gradient several !
    !   times too large:                                                 !
    !   - the modelled heat flux -con_eff dT/dn in the first cell was up !
    !     to seven times the prescribed q (spikes in the profiles of the !
    !     heat flux at the ground and above the roofs; also Turb % wt);  !
    !   - the far-upwind value of the TVD/NVD advection schemes          !
    !     (Numerics_Mod_Advection_Scheme) is extrapolated with this      !
    !     gradient and bounded by Numerics_Mod_Min_Max, which took T_w   !
    !     too, so the limiter in the first cell went to downwind values. !
    !                                                                    !
    !   Remedy: T* = T_c + q d / con_eff, the wall value of a linear     !
    !   profile with the conductivity of the cell, so that in the cell   !
    !   -con_eff dT/dn = q.  It is kept in t % bnd_grad and used only by !
    !   Grad_Least_Variable and Numerics_Mod_Min_Max.  T_w stays in      !
    !   t % n(c2) for the wall function and the output.  On faces with   !
    !   other conditions t % bnd_grad is HUGE, meaning "use t % n".      !
    !   (Gauss gradients do not use it.)                                 !
    !   Test (idealised city, coarse LES, 60-75 min, Dec 2026): spikes   !
    !   gone, mean temperatures change by less than 0.005 K.             !
    !--------------------------------------------------------------------!
    if(Turb % model .eq. K_EPS_ZETA_F     .or.  &
       Turb % model .eq. HYBRID_LES_RANS  .or.  &
       Turb % model .eq. LES_DYNAMIC      .or.  &
       Turb % model .eq. LES_WALE         .or.  &
       Turb % model .eq. LES_SMAGORINSKY  .or.  &
       Turb % model .eq. SPALART_ALLMARAS .or.  &
       Turb % model .eq. DES_SPALART      .or.  &
       Turb % model .eq. K_OMEGA_SST      .or.  &
       Turb % model .eq. K_EPS) then
      if(.not. allocated(t % bnd_grad)) then
        allocate(t % bnd_grad(-Grid % n_bnd_cells:Grid % n_cells))
      end if
      t % bnd_grad(:) = HUGE
      do s = 1, Grid % n_faces
        c1 = Grid % faces_c(1,s)
        c2 = Grid % faces_c(2,s)
        if(Cell_In_This_Proc(c1) .and. c2 < 0) then
          if(Var_Mod_Bnd_Cond_Type(t,c2) .eq. WALLFL) then
            d_f = abs(  (Grid % xc(c2) - Grid % xc(c1)) * Grid % sx(s)  &
                      + (Grid % yc(c2) - Grid % yc(c1)) * Grid % sy(s)  &
                      + (Grid % zc(c2) - Grid % zc(c1)) * Grid % sz(s)) &
                / Grid % s(s)
            d_f = max(d_f, TINY)
            con_t_star = Flow % conductivity(c1)                        &
                       + Flow % capacity(c1) * Turb % vis_t(c1)         &
                       / max(Turb % Prandtl_Turb(c1), TINY)
            t % bnd_grad(c2) = t % n(c1) + t % q(c2) * d_f / con_t_star
          end if
        end if
      end do
    end if

    !-----------------------------------------------!
    !   Integrate (summ) heated area, and heat up   !
    !-----------------------------------------------!
    call Global % Sum_Real(Flow % heat)
    call Global % Sum_Real(Flow % heated_area)
    Flow % heat_flux = Flow % heat / max(Flow % heated_area, TINY)

  end if  ! update energy and heat transfer

  !-------------------!
  !                   !
  !   Heat transfer   !  =--> the new way
  !                   !
  !-------------------!
  if( (update .eq. 'ENERGY' .or. update .eq. 'ALL') .and.  &
      Flow % heat_transfer                          .and.  &
      Flow % exp_temp_wall) then

    ! Initialize variables for global heat transfer
    Flow % heat        = 0.0     ! [W]
    Flow % heat_flux   = 0.0     ! [W/m^2]
    Flow % heated_area = 0.0     ! [m^2]

    ! Find "off the wall" cell c0
    do s = 1, Grid % n_faces
      c1 = Grid % faces_c(1,s)
      c2 = Grid % faces_c(2,s)

      if(Cell_In_This_Proc(c1) .and. c2 < 0) then
        if(Var_Mod_Bnd_Cond_Type(t,c2) .eq. WALL .or.  &
           Var_Mod_Bnd_Cond_Type(t,c2) .eq. WALLFL) then

          ! No candidate found yet for this face; the loop below always ...
          ! ... keeps the farthest candidate seen, so c0 is never left over ...
          ! ... (stale) from a previous, unrelated wall face.
          c0 = 0

          do i_fac = 1, Grid % cells_n_faces(c1)
            s1 = Grid % cells_f(i_fac, c1)  ! side around c1
            if(s1 .ne. s) then

              ! Find the cell on the side opposite of wall cell c2
              c_cand = Grid % faces_c(1,s1) + Grid % faces_c(2,s1) - c1

              ! Only accept genuine interior/buffer cells as the third ...
              ! ... fit point.  On a corner cell (one that touches the wall ...
              ! ... and another boundary, e.g. inflow or a second wall), ...
              ! ... c_cand can otherwise land on that other boundary's ghost ...
              ! ... cell, whose wall_dist can be ~0 too, collapsing the fit ...
              ! ... to near-degenerate points and producing a garbage (even ...
              ! ... wrong-signed) dt_dn.
              if(c_cand > 0) then

                ! Keep the farthest candidate found so far, as a fallback in ...
                ! ... case none satisfies the criterion below.  (Fortran's ...
                ! ... .or. is not guaranteed to short-circuit, so c0 .eq. 0 ...
                ! ... is checked in its own "if" to avoid an out-of-bounds ...
                ! ... Grid % wall_dist(c0) when no candidate is set yet.)
                if(c0 .eq. 0) then
                  c0 = c_cand
                else if(Grid % wall_dist(c_cand) > Grid % wall_dist(c0)) then
                  c0 = c_cand
                end if

                ! Use wall distace criterion to tell if this is proper cell
                if(Grid % wall_dist(c_cand) > 1.25 * Grid % wall_dist(c1)) then
                  c0 = c_cand
                  goto 1
                end if
              end if  ! c_cand > 0
            end if
          end do
        end if
      end if

      ! At this point, c0 is known
1     continue

      ! On the boundary perform the extrapolation
      if(Cell_In_This_Proc(c1) .and. c2 < 0) then

        ! In the "new way" the extrapolation is
        ! independent from turbulence model
        if(Var_Mod_Bnd_Cond_Type(t,c2) .eq. WALLFL) then

          dt_dn = -t % q(c2) / Flow % conductivity(c1)

          ! Compute t % n(c2) by exponential fit
          call Math % Fit_Exp_Derivative_And_Two_Points(  &
                      dt_dn,                              &
                      Grid % wall_dist(c2), t % n(c2),    &
                      Grid % wall_dist(c1), t % n(c1),    &
                      Grid % wall_dist(c0), t % n(c0))

        else if(Var_Mod_Bnd_Cond_Type(t,c2) .eq. WALL) then

          ! Compute dt/dn at the wall by exponential fit
          call Math % Fit_Exp_Three_Points(               &
                      dt_dn,                              &
                      Grid % wall_dist(c2), t % n(c2),    &
                      Grid % wall_dist(c1), t % n(c1),    &
                      Grid % wall_dist(c0), t % n(c0),    &
                      fit_ok)

          if(fit_ok) then
            t % q(c2) = -dt_dn * Flow % conductivity(c1)

          ! The fit could not resolve a meaningful near-wall gradient ...
          ! ... (typically when t % n(c1) and t % n(c0) are too close to ...
          ! ... each other for the exponential form to bracket).  Molecular ...
          ! ... conductivity times a crude two-point slope would badly ...
          ! ... under-predict the flux in that case, since it ignores ...
          ! ... turbulent transport entirely - fall back to the log-law ...
          ! ... (con_w based) estimate instead, same as the old way.
          else if(Turb % model .eq. K_EPS_ZETA_F     .or.  &
                  Turb % model .eq. HYBRID_LES_RANS  .or.  &
                  Turb % model .eq. LES_DYNAMIC      .or.  &
                  Turb % model .eq. LES_WALE         .or.  &
                  Turb % model .eq. LES_SMAGORINSKY  .or.  &
                  Turb % model .eq. SPALART_ALLMARAS .or.  &
                  Turb % model .eq. DES_SPALART      .or.  &
                  Turb % model .eq. K_OMEGA_SST      .or.  &
                  Turb % model .eq. K_EPS) then
            t % q(c2) = ( t % n(c2) - t % n(c1) ) * Turb % con_w(c2)  &
                      / Grid % wall_dist(c1)

          else
            t % q(c2) = -dt_dn * Flow % conductivity(c1)
          end if

        end if

        ! Integrate heat and heated area
        Flow % heat = Flow % heat + t % q(c2) * Grid % s(s)
        if(abs(t % q(c2)) > TINY) then
          Flow % heated_area = Flow % heated_area + Grid % s(s)
        end if

        if( Var_Mod_Bnd_Cond_Type(t,c2) .eq. OUTFLOW .or.     &
            Var_Mod_Bnd_Cond_Type(t,c2) .eq. SYMMETRY ) then
          t % n(c2) = t % n(c1)

        ! For bidirectional boundaries, only overwrite the prescribed ...
        ! ... value when actually flowing out; on backflow keep the ...
        ! ... control-file value so Compute_Energy can use it as a ...
        ! ... Dirichlet condition for the incoming fluid.
        else if( (Var_Mod_Bnd_Cond_Type(t,c2) .eq. PRESSURE .or.  &
                  Var_Mod_Bnd_Cond_Type(t,c2) .eq. INFLOW) .and.  &
                 Flow % v_flux % n(s) .gt. 0.0 ) then
          t % n(c2) = t % n(c1)
        end if

      end if ! c2 < 0
    end do ! s = 1, Grid % n_faces

    !-----------------------------------------------!
    !   Integrate (summ) heated area, and heat up   !
    !-----------------------------------------------!
    call Global % Sum_Real(Flow % heat)
    call Global % Sum_Real(Flow % heated_area)
    Flow % heat_flux = Flow % heat / max(Flow % heated_area, TINY)

  end if  ! update energy and heat transfer

  !-------------!
  !             !
  !   Scalars   !
  !             !
  !-------------!
  if( (update .eq. 'SCALARS' .or. update .eq. 'ALL') ) then

    do sc = 1, Flow % n_scalars
      phi => Flow % scalar(sc)

      do s = 1, Grid % n_faces
        c1 = Grid % faces_c(1,s)
        c2 = Grid % faces_c(2,s)

        ! On the boundary perform the extrapolation
        if (c2 < 0) then

          ! Wall temperature or heat fluxes for k-eps-zeta-f
          ! and high-re k-eps models.
          if(Turb % model .eq. K_EPS_ZETA_F     .or.  &
             Turb % model .eq. HYBRID_LES_RANS  .or.  &
             Turb % model .eq. SPALART_ALLMARAS .or.  &
             Turb % model .eq. DES_SPALART      .or.  &
             Turb % model .eq. K_OMEGA_SST      .or.  &
             Turb % model .eq. K_EPS) then

            if(Var_Mod_Bnd_Cond_Type(phi,c2) .eq. WALLFL) then
              phi % n(c2) = phi % n(c1) + phi % q(c2) * Grid % wall_dist(c1)  &
                        / (Turb % diff_w(c1) + TINY)
            else if(Var_Mod_Bnd_Cond_Type(phi,c2) .eq. WALL) then
              phi % q(c2) = ( phi % n(c2) - phi % n(c1) ) * Turb % diff_w(c1)  &
                        / Grid % wall_dist(c1)
            end if

          ! Scalar boundary for other turbulence models
          else
            if(Var_Mod_Bnd_Cond_Type(phi,c2) .eq. WALLFL) then
              phi % n(c2) = phi % n(c1) + phi % q(c2) * Grid % wall_dist(c1)  &
                          / Flow % diffusivity(c1)
            else if(Var_Mod_Bnd_Cond_Type(phi,c2) .eq. WALL) then
              phi % q(c2) = (phi % n(c2) - phi % n(c1))  &
                          * Flow % diffusivity(c1) / Grid % wall_dist(c1)
            end if ! WALL or WALLFL
          end if ! Turb. models

          if( Var_Mod_Bnd_Cond_Type(phi,c2) .eq. OUTFLOW .or.     &
              Var_Mod_Bnd_Cond_Type(phi,c2) .eq. SYMMETRY ) then
            phi % n(c2) = phi % n(c1)

          ! For bidirectional boundaries, only overwrite the prescribed ...
          ! ... value when actually flowing out; on backflow keep the ...
          ! ... control-file value so Compute_Scalar can use it as a ...
          ! ... Dirichlet condition for the incoming fluid.
          else if( (Var_Mod_Bnd_Cond_Type(phi,c2) .eq. PRESSURE .or.  &
                    Var_Mod_Bnd_Cond_Type(phi,c2) .eq. INFLOW) .and.  &
                   Flow % v_flux % n(s) .gt. 0.0 ) then
            phi % n(c2) = phi % n(c1)
          end if

        end if ! c2 < 0
      end do ! s = 1, Grid % n_faces
    end do ! sc = 1, Flow % n_scalars

  end if  ! update_scalars

  call Profiler % Stop('Update_Boundary_Values')

  end subroutine
