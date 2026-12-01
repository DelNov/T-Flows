!==============================================================================!
  subroutine Src_Kin_K_Eps_Zeta_F(Turb, Sol)
!------------------------------------------------------------------------------!
!   Computes the source terms in kin transport equation.                       !
!------------------------------------------------------------------------------!
!   In kinetic energy equation there are two source terms:                     !
!                                                                              !
!     /
!    |                                                                         !
!    | (density (p_kin - eps)) dV                                              !
!    |                                                                         !
!   /                                                                          !
!                                                                              !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  class(Turb_Type),  target :: Turb
  type(Solver_Type), target :: Sol
!-----------------------------------[Locals]-----------------------------------!
  type(Field_Type),  pointer :: Flow
  type(Grid_Type),   pointer :: Grid
  type(Var_Type),    pointer :: u, v, w, t
  type(Var_Type),    pointer :: kin, eps, zeta, f, ut, vt, wt, t2
  type(Matrix_Type), pointer :: A
  real,              pointer :: b(:)
  integer                    :: c, c1, c2, s, reg
  real                       :: u_tan, u_tau
  real                       :: lf, ebf, p_kin_int, p_kin_wf, l_rans_d
  real                       :: kin_vis
  real                       :: z_o, alpha_d, l_sgs_d
  real                       :: ut_log_law, vt_log_law, wt_log_law
  real                       :: nx, ny, nz, g_dot_n, q_theta_wall, g_buoy_wall
  real                       :: q_wall
!------------------------------------------------------------------------------!
!   Dimensions:                                                                !
!                                                                              !
!   production    p_kin    [m^2/s^3]   | rate-of-strain  shear     [1/s]       !
!   dissipation   eps % n  [m^2/s^3]   | turb. visc.     vis_t     [kg/(m*s)]  !
!   wall shear s. tau_wall [kg/(m*s^2)]| dyn visc.       viscosity [kg/(m*s)]  !
!   density       density  [kg/m^3]    | turb. kin en.   kin % n   [m^2/s^2]   !
!   cell volume   vol      [m^3]       | length          lf        [m]         !
!   left hand s.  A        [kg/s]      | right hand s.   b         [kg*m^2/s^3]!
!------------------------------------------------------------------------------!
!   p_kin = 2*vis_t / density S_ij S_ij                                        !
!   shear = sqrt(2 S_ij S_ij)                                                  !
!==============================================================================!

  ! Take aliases
  Flow => Turb % pnt_flow
  Grid => Flow % pnt_grid
  call Flow % Alias_Momentum(u, v, w)
  call Flow % Alias_Energy  (t)
  call Turb % Alias_K_Eps_Zeta_F(kin, eps, zeta, f)
  call Turb % Alias_Heat_Fluxes (ut, vt, wt)
  call Turb % Alias_T2          (t2)
  call Sol % Alias_Native       (A, b)

  ! Production source:
  do c = Cells_In_Domain()
    Turb % p_kin(c) = max(Turb % vis_t(c) * Flow % shear(c)**2, TINY)
    b(c) = b(c) + Turb % p_kin(c) * Grid % vol(c)
  end do

  if(Flow % buoyancy .eq. THERMALLY_DRIVEN) then
    do c = Cells_In_Domain()
      Turb % g_buoy(c) = -Flow % beta                    &
                        * ( Flow % grav_x * ut % n(c)    &
                          + Flow % grav_y * vt % n(c)    &
                          + Flow % grav_z * wt % n(c) )  &
                        * Flow % density(c)

      ! Heat fluxes hold max(RANS, SGS) viscosity (energy equation); ...
      ! ... k equation in RANS zone takes the RANS part only
      if(Turb % model .eq. HYBRID_LES_RANS .and.  &
         Turb % heat_flux_model .eq. SGDH) then
        Turb % g_buoy(c) = Turb % g_buoy(c)  &
                         * Turb % vis_t(c) / (Turb % vis_t_eff(c) + TINY)
      end if

       ! In general, this clipping should be avoided.
       ! if(Turb % g_buoy(c) + Turb % p_kin(c) < 0.0) then
       !   Turb % g_buoy(c) = 0.0
       ! end if

      b(c) = b(c) + max(0.0, Turb % g_buoy(c) * Grid % vol(c))
      A % val(A % dia(c)) = A % val(A % dia(c))         &
                          + max(0.0,-Turb % g_buoy(c)   &
                          * Grid % vol(c)               &
                          / (kin % n(c) + TINY))
    end do
  end if

  if(Turb % model .eq. HYBRID_LES_RANS) then
    do c = Cells_In_Domain()

      lf = Grid % vol(c)**ONE_THIRD

      kin_vis =  Flow % viscosity(c) / Flow % density(c)

      ! Distance switch
      l_sgs_d  = lf
      l_rans_d = Turb % kappa * Grid % wall_dist(c)
      alpha_d  = l_rans_d/l_sgs_d

      if( alpha_d < Turb % c_hyb ) then
        A % val(A % dia(c)) = A % val(A % dia(c))             &
                            + Flow % density(c) * eps % n(c)  &
                            / (kin % n(c) + TINY) * Grid % vol(c)
      else
        A % val(A % dia(c)) = A % val(A % dia(c))                        &
          + Flow % density(c)                                            &
          * (Turb % c_eps_sgs * kin % n(c)**1.5 / lf)                    &
          / (kin % n(c) + TINY) * Grid % vol(c)
      end if
    end do
  else  ! turbuence model will be K_EPS_ZETA_F
    do c = Cells_In_Domain()
      A % val(A % dia(c)) = A % val(A % dia(c))             &
                          + Flow % density(c) * eps % n(c)  &
                          / (kin % n(c) + TINY) * Grid % vol(c)
    end do
  end if

  !-----------------------------------------------!
  !  Compute the sources in the near wall cells   !
  !-----------------------------------------------!
  do reg = Boundary_Regions()
    if(Grid % region % type(reg) .eq. WALL .or.  &
       Grid % region % type(reg) .eq. WALLFL) then
      do s = Faces_In_Region(reg)
        c1 = Grid % faces_c(1,s)
        c2 = Grid % faces_c(2,s)

        Assert(c2 < 0)

        ! Kinematic viscosity
        kin_vis = Flow % viscosity(c1) / Flow % density(c1)

        ! Set up roughness coefficient
        z_o = Turb % Roughness_Coeff(c1, c2)

        ! Compute tangential velocity component
        u_tan = Flow % U_Tan(s)

        u_tau = Turb % c_mu25 * sqrt(kin % n(c1))

        Turb % y_plus(c1) = Turb % Y_Plus_Rough_Walls(    &
                                   u_tau,                 &
                                   Grid % wall_dist(c1),  &
                                   kin_vis,               &
                                   z_o)

        Turb % tau_wall(c1) = Turb % Tau_Wall_Log_Law(              &
                                              Flow % density(c1),   &
                                              u_tau,                &
                                              u_tan,                &
                                              Grid % wall_dist(c1), &
                                              Turb % y_plus(c1),    &
                                              z_o)

        ebf = Turb % Ebf_Momentum(c1)

        p_kin_wf  = Turb % tau_wall(c1) * Turb % c_mu25 * sqrt(kin % n(c1))  &
                  / ((Grid % wall_dist(c1) + z_o) * Turb % kappa)

        p_kin_int = Turb % vis_t(c1) * Flow % shear(c1)**2

        Turb % p_kin(c1) = exp(-1.0 * ebf) * p_kin_int   &
                         + exp(-1.0 / ebf) * p_kin_wf

        b(c1) = b(c1)                                                        &
              + (Turb % p_kin(c1) - Turb % vis_t(c1) * Flow % shear(c1)**2)  &
              * Grid % vol(c1)

        ! Implementation of wall function for buoyancy-driven flows
        if(Flow % buoyancy .eq. THERMALLY_DRIVEN) then

          nx = Grid % sx(s) / Grid % s(s)
          ny = Grid % sy(s) / Grid % s(s)
          nz = Grid % sz(s) / Grid % s(s)

          ut_log_law = - Turb % con_w(c1)                                 &
                     / (Flow % density(c1) * Flow % capacity(c1))         &
                     * (t % n(c2) - t % n(c1))/Grid % wall_dist(c1) * nx
          vt_log_law = - Turb % con_w(c1)                                 &
                     / (Flow % density(c1) * Flow % capacity(c1))         &
                     * (t % n(c2) - t % n(c1))/Grid % wall_dist(c1) * ny
          wt_log_law = - Turb % con_w(c1)                                 &
                     / (Flow % density(c1) * Flow % capacity(c1))         &
                     * (t % n(c2) - t % n(c1))/Grid % wall_dist(c1) * nz

          ut % n(c1) = ut % n(c1) * exp(-1.0 * ebf)  &
                     + ut_log_law * exp(-1.0 / ebf)
          vt % n(c1) = vt % n(c1) * exp(-1.0 * ebf)  &
                     + vt_log_law * exp(-1.0 / ebf)
          wt % n(c1) = wt % n(c1) * exp(-1.0 * ebf)  &
                     + wt_log_law * exp(-1.0 / ebf)

          ! Local wall heat-flux estimate used only for the buoyancy ...
          ! ... production terms below.  This must NOT be written into t % ...
          ! ... q(c2): that array is the actual wall heat flux used later by ...
          ! ... Compute_Energy (and, with the exponential near-wall fit, ...
          ! ... already holds a more accurate value computed in ...
          ! ... Update_Boundary_Values) - overwriting it here would silently ...
          ! ... clobber it with this cruder estimate.  Default to the ...
          ! ... existing t % q(c2): for WALLFL that IS the (correct, ...
          ! ... user-prescribed) flux, unchanged here.  For WALL it is ...
          ! ... overridden below with a log-law based estimate.  Sign ...
          ! ... follows the same convention as elsewhere (positive: heat ...
          ! ... flowing into the fluid).
          q_wall = t % q(c2)
          if(Grid % Bnd_Cond_Type(c2) .eq. WALL)                    &
            q_wall = Turb % con_w(c1) * (t % n(c2) - t % n(c1))  &
                      / Grid % wall_dist(c1)

          ! General wall-buoyancy formulation valid for arbitrary wall ...
          ! ... orientation.  The Hanjalic-Hrebtov wall heat-flux magnitude ...
          ! ... is projected on gravity through g.n, while sign(q_w) ...
          ! ... distinguishes stable from unstable thermal stratification.
          g_dot_n =   Flow % grav_x * nx  &
                    + Flow % grav_y * ny  &
                    + Flow % grav_z * nz

          q_theta_wall = sqrt(abs(  q_wall                             &
                         / (Flow % density(c1)*Flow % capacity(c1)))  &
                         * Turb % c_mu_theta5                         &
                         * sqrt(abs(t2 % n(c1) * kin % n(c1))))

          ! The face normal points out of the domain (from c1 to c2), so the ...
          ! ... wall heat flux into the fluid is along -n: + sign, as in the ...
          ! ... interior g_buoy = -rho beta g . u'theta'
          g_buoy_wall =   Flow % density(c1) * Flow % beta  &
                      * sign(1.0, q_wall)                   &
                      * g_dot_n                             &
                      * q_theta_wall

          ! Remove the old interior buoyancy contribution using the same ...
          ! ... explicit/implicit split with which it was originally assembled.
          b(c1) = b(c1) - max(0.0, Turb % g_buoy(c1)) * Grid % vol(c1)
          A % val(A % dia(c1)) = A % val(A % dia(c1))            &
                               - max(0.0, -Turb % g_buoy(c1)     &
                               * Grid % vol(c1)                  &
                               / (kin % n(c1) + TINY))

          Turb % g_buoy(c1) = Turb % g_buoy(c1) * exp(-1.0 * ebf) &
                            + g_buoy_wall * exp(-1.0 / ebf)

          ! Add the blended buoyancy contribution with the same ...
          ! ... explicit/implicit linearization as in the interior cells.
          b(c1) = b(c1) + max(0.0, Turb % g_buoy(c1)) * Grid % vol(c1)
          A % val(A % dia(c1)) = A % val(A % dia(c1))            &
                               + max(0.0, -Turb % g_buoy(c1)     &
                               * Grid % vol(c1)                  &
                               / (kin % n(c1) + TINY))

        end if  ! Flow % buoyancy .eq. THERMALLY_DRIVEN
      end do    ! faces in regions
    end if      ! region is WALL or WALLFL
  end do        ! through regions

  end subroutine
