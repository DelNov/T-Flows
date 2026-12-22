!==============================================================================!
  subroutine Wall_Function(Turb)
!------------------------------------------------------------------------------!
!   Computes turbulent viscosity for near-wall regions with wall functions     !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  class(Turb_Type), target :: Turb
!-----------------------------------[Locals]-----------------------------------!
  type(Field_Type), pointer :: Flow
  type(Grid_Type),  pointer :: Grid
  type(Var_Type),   pointer :: u, v, w, t, kin
  type(Var_Type),   pointer :: vis
  integer                   :: s, c1, c2, reg
  real                      :: u_tau, u_tan, nu
  real                      :: beta, pr, ebf, u_plus, sc, z_o, kin_vis
  real                      :: pr_tf, sc_tf
  integer                   :: it
  real                      :: a_mol, g_beta, d_t, t_c, y_x, th_x, th_log
  real                      :: g_nor, g_tan, con_nat, xi, w_nat
  real                      :: w_hor, con_hor, t_h, y_h, th_h, th_hl, d_f
!------------------------------[Local parameters]------------------------------!
  real, parameter           :: A_POW = 8.3
  real, parameter           :: B_POW = 1.0/7.0
  real, parameter           :: C_NAT = 0.427  ! Hoelling and Herwig, J. Fluid
  real, parameter           :: D_NAT = 1.93   ! Mech., 541, pp. 383-397, 2005
  real, parameter           :: PR_NAT = 0.71  ! Prandtl number of C_NAT, D_NAT
  real, parameter           :: C_HOR = 0.1    ! Hoelling and Herwig, Int. J.
  real, parameter           :: D_HOR = 3.43   ! Heat Mass Transfer, 2006 (R-B)
  real, parameter           :: XI_LO = 0.1    ! below it, log-law only
  real, parameter           :: XI_HI = 0.2    ! above it, buoyant law only
!==============================================================================!

  ! Take aliases
  Flow => Turb % pnt_flow
  Grid => Flow % pnt_grid
  vis  => Turb % vis
  kin  => Turb % kin
  call Flow % Alias_Momentum(u, v, w)
  call Flow % Alias_Energy  (t)

  !-------------------!
  !   Wall function   !
  !-------------------+--------------!
  !   Law of the wall:               !
  !                                  !
  !   u+ = yz+  for z+ < 11.81       !
  !                                  !
  !   and                            !
  !                                  !
  !   u+ = A(y+)^B   for y+ > 11.81  !
  !                                  !
  !   with: A = 8.3 and B = 1/7      !
  !                                  !
  !----------------------------------+----------!
  !   The procedure below should be activated   !
  !   only if wall function approach is used.   !
  !---------------------------------------------!
  do reg = Boundary_Regions()

    if(Grid % region % type(reg) .eq. WALL .or.  &
       Grid % region % type(reg) .eq. WALLFL) then

      do s = Faces_In_Region(reg)
        c1 = Grid % faces_c(1,s)
        c2 = Grid % faces_c(2,s)

        kin_vis =  Flow % viscosity(c1) / Flow % density(c1)

        ! Set up roughness coefficient
        z_o = Turb % Roughness_Coeff(c1, c2)

        u_tan = Flow % U_Tan(s)

        nu = Flow % viscosity(c1) / Flow % density(c1)

        ! Calculate u_tau for smooth wall
        if(Turb % model == K_EPS .or. Turb % model == K_EPS_ZETA_F .or. &
           Turb % model == HYBRID_LES_RANS .or. Turb % model == K_OMEGA_SST) then
          u_tau = Turb % c_mu25 * sqrt(kin % n(c1))
        else
          u_tau = Turb % U_Tau_Log_Law(u_tan,                &
                                       Grid % wall_dist(c1), &
                                       kin_vis,              &
                                       z_o)
        end if

        ! Calculate u_tau according to Monin-Obukov Similarity Theory
        if(Flow % heat_transfer .and. Turb % monin_obukov) then
          u_tau = u_tau * Turb % Monin_Obukov_Momentum(abs(u_tan),  &
                  Grid % wall_dist(c1), z_o, t % n(c1),             &
                  t % n(c2), abs(Flow % grav_z))
        end if

        ! Calculate y+
        Turb % y_plus(c1) = Turb % Y_Plus_Rough_Walls(    &
                                   u_tau,                 &
                                   Grid % wall_dist(c1),  &
                                   kin_vis,               &
                                   z_o)

        u_plus = Turb % U_Plus_Log_Law(               &
                               Grid % wall_dist(c1),  &
                               Turb % y_plus(c1),     &
                               z_o)


        ebf = Turb % Ebf_Momentum(c1)

        if(Turb % y_plus(c1) < 3.0) then
          Turb % vis_w(c1) = Flow % viscosity(c1)
        else
          Turb % vis_w(c1) =    Turb % y_plus(c1) * Flow % viscosity(c1)  &
                           / (  Turb % y_plus(c1) * exp(-1.0 * ebf)       &
                              + u_plus * exp(-1.0/ebf) + TINY)
        end if

        if(Flow % heat_transfer) then
          ! Turbulent Prandtl number.  For LES models Prandtl_Turb gives ...
          ! ... the one for sub-grid scale fluxes, but the wall function ...
          ! ... bridges the layer below the first cell centre, where the ...
          ! ... log law holds, so pr_t from the control file is used for them
          pr_tf = Turb % Prandtl_Turb(c1)
          if(Turb % Les()) pr_tf = pr_t
          pr   = Flow % Prandtl_Numb(c1)          ! laminar Prandtl number
          beta = Turb % Beta_Scalar(pr, pr_tf)
          ! According to Toparlar et al. 2019 paper
          ! "CFD simulation of the near-neutral atmospheric boundary layer:
          ! New temperature inlet profile consistent with wall functions"
          if(z_o .gt. TINY) then
            beta = 0.0
          end if

          ! For y+ tending to zero, the expression below tends to molecular ...
          ! ... conductivity, but gives zero for y+ exactly zero.  With ...
          ! ... fluid at rest (y+ is zero at all walls) no heat could then ...
          ! ... enter through a wall with prescribed temperature, and a flow ...
          ! ... driven by buoyancy alone would never start.  Hence, the ...
          ! ... limit is set explicitly.
          if(Turb % y_plus(c1) < NANO) then
            Turb % con_w(c1) = Flow % conductivity(c1)
          else
            ebf = Turb % Ebf_Scalar(c1, pr)
            Turb % con_w(c1) =    Turb % y_plus(c1)                         &
                                * Flow % viscosity(c1)                      &
                                * Flow % capacity(c1)                       &
                        / (  Turb % y_plus(c1) * pr * exp(-1.0 * ebf)       &
                           + (u_plus + beta) * pr_tf * exp(-1.0 / ebf) + TINY)
          end if

          !--------------------------------------------------------------!
          !   Temperature wall function for natural convection, scaled   !
          !   with buoyancy instead of friction velocity, according to:  !
          !                                                              !
          !     Hoelling, M. and Herwig, H., "Asymptotic analysis of     !
          !     the near-wall region of turbulent natural convection     !
          !     flows", J. Fluid Mech., vol. 541, pp. 383-397, 2005.     !
          !                                                              !
          !     theta_x = y_x                    in viscous sublayer     !
          !     theta_x = C ln(y_x) + D          in overlap layer        !
          !                                                              !
          !   with: theta_x = (t_w - t) / t_c                            !
          !         y_x     = y * (g * beta * t_c / a^2)^(1/3)           !
          !                                                              !
          !   The two are blended with exponent 3, and t_c follows       !
          !   from temperature difference between wall and cell centre   !
          !                                                              !
          !   It is used only where buoyancy dominates over shear.  The  !
          !   criterion is the ratio of the two wall length scales:      !
          !                                                              !
          !     xi = y_x / y+ = (nu / u_tau) / (a^2/(g beta t_c))^(1/3)  !
          !                                                              !
          !   whose cube is Richardson number based on wall quantities.  !
          !   Below XI_LO standard wall function is kept, above XI_HI    !
          !   the buoyant one is used, with linear blend in between.     !
          !                                                              !
          !   At the walls with stable stratification, only the          !
          !   component of gravity tangential to the wall is used.       !
          !                                                              !
          !   It is used with LES models as well: there u_tau comes      !
          !   from the velocity alone, so in a fluid at rest y+ is zero  !
          !   and the standard law gives molecular conductivity, which   !
          !   in cells of metres (atmospheric cases) puts the wall       !
          !   temperature 1.0e4 K above the first cell                   !
          !--------------------------------------------------------------!
          if((Turb % model .eq. HYBRID_LES_RANS .or.   &
              Turb % model .eq. K_EPS_ZETA_F    .or.   &
              Turb % model .eq. LES_DYNAMIC     .or.   &
              Turb % model .eq. LES_SMAGORINSKY .or.   &
              Turb % model .eq. LES_WALE)       .and.  &
             Flow % buoyancy .eq. THERMALLY_DRIVEN) then
            a_mol  = Flow % conductivity(c1)  &
                   / (Flow % density(c1) * Flow % capacity(c1))
            d_t    = abs(t % n(c2) - t % n(c1))

            ! Distance of the cell centre from this face; wall_dist is the ...
            ! ... distance to the nearest wall, which in cells touching two ...
            ! ... walls (corners) differs from it for one of them
            d_f = abs(  (Grid % xc(c2) - Grid % xc(c1)) * Grid % sx(s)  &
                      + (Grid % yc(c2) - Grid % yc(c1)) * Grid % sy(s)  &
                      + (Grid % zc(c2) - Grid % zc(c1)) * Grid % sz(s)) &
                / Grid % s(s)
            d_f = max(d_f, TINY)

            ! Gravity; normal (positive out of the domain) and tangential
            g_beta = sqrt(  Flow % grav_x**2  &
                          + Flow % grav_y**2  &
                          + Flow % grav_z**2)
            g_nor  = (  Flow % grav_x * Grid % sx(s)  &
                      + Flow % grav_y * Grid % sy(s)  &
                      + Flow % grav_z * Grid % sz(s)) / Grid % s(s)
            g_tan  = sqrt(max(g_beta**2 - g_nor**2, 0.0))

            ! Share of horizontal orientation, for the law of horizontal ...
            ! ... (Rayleigh-Benard) surfaces below; it is kept zero for ...
            ! ... stable stratification, where no convection starts from ...
            ! ... the surface
            w_hor = (g_nor / max(g_beta, TINY))**2

            ! Stable stratification: warm wall above or cold wall below fluid
            if(g_nor * (t % n(c2) - t % n(c1)) * Flow % beta < 0.0) then
              g_beta = g_tan
              w_hor  = 0.0
            end if
            g_beta = abs(Flow % beta) * g_beta

            !----------------------------------------------!
            !   Natural convection part (buoyant scaling)  !
            !----------------------------------------------!
            con_nat = Flow % conductivity(c1)

            if(d_t > TINY .and. g_beta > TINY) then

              ! Initial guess from the linear profile
              t_c = (a_mol**2 * (d_t / d_f)**3 / g_beta)**0.25

              do it = 1, 10
                y_x    = d_f  &
                       * (g_beta * t_c / a_mol**2)**ONE_THIRD
                th_x   = y_x
                ! The constants are for air; scaled with a alone, the law ...
                ! ... gives Nu ~ (Ra Pr)^(1/3), whereas measured heat ...
                ! ... transfer of vertical walls hardly depends on Pr, ...
                ! ... hence (Pr/0.71)^(1/4)
                th_log = (pr / PR_NAT)**0.25 * (C_NAT * log(y_x) + D_NAT)
                if(th_log > 0.0) then
                  th_x = (1.0 / y_x**3 + 1.0 / th_log**3)**(-ONE_THIRD)
                end if
                t_c = d_t / th_x
              end do

              con_nat = Flow % conductivity(c1) * y_x / th_x

              !------------------------------------------------------------!
              !   Horizontal surfaces with unstable stratification, from:  !
              !                                                            !
              !     Hoelling, M. and Herwig, H., "Asymptotic analysis of   !
              !     heat transfer in turbulent Rayleigh-Benard             !
              !     convection", Int. J. Heat Mass Transfer, 2006.         !
              !                                                            !
              !     theta_x = C ln(y_x) + D,  C = 0.1, D = 3.43            !
              !                                                            !
              !   with t_c scaled with a nu instead of a^2, which gives    !
              !   Nu ~ Ra^(1/3) without Pr dependence (0.71 <= Pr <= 7)    !
              !   whereas the law for vertical walls above, scaled with    !
              !   a alone, gives Nu ~ (Ra Pr)^(1/3).  Viscous sublayer     !
              !   extends to y_x ~ 1.5; the two parts are blended as above !
              !------------------------------------------------------------!
              if(w_hor > 0.0) then
                t_h = (a_mol * kin_vis * (d_t / d_f)**3  &
                    / g_beta)**0.25
                do it = 1, 10
                  y_h   = d_f  &
                        * (g_beta * t_h / (a_mol * kin_vis))**ONE_THIRD
                  th_h  = y_h
                  th_hl = C_HOR * log(y_h) + D_HOR
                  if(th_hl > 0.0) then
                    th_h = (1.0 / y_h**3 + 1.0 / th_hl**3)**(-ONE_THIRD)
                  end if
                  t_h = d_t / th_h
                end do
                con_hor = Flow % conductivity(c1) * y_h / th_h
                con_nat = (1.0 - w_hor) * con_nat + w_hor * con_hor
              end if
            end if

            !-----------------------------------------------------!
            !   Blend with the standard wall function (in con_w)  !
            !-----------------------------------------------------!
            xi = 0.0
            if(d_t > TINY .and. g_beta > TINY) then
              xi = y_x / max(Turb % y_plus(c1), TINY)
            end if
            w_nat = (xi - XI_LO) / (XI_HI - XI_LO)
            w_nat = max(0.0, min(1.0, w_nat))

            Turb % con_w(c1) = (1.0 - w_nat) * Turb % con_w(c1)  &
                             +        w_nat  * con_nat
            Turb % w_nat(c1) = w_nat
          end if

          if(Turb % monin_obukov) then
            Turb % con_w(c1) = pr_tf * Turb % con_w(c1)                 &
                             * Turb % Monin_Obukov_Thermal(abs(u_tan),  &
                               Grid % wall_dist(c1), z_o, t % n(c1),    &
                               t % n(c2),                               &
                               abs(Flow % grav_z))
          end if

          ! Store it for this face as well: a cell touching more than one ...
          ! ... wall (corner) has a different value at each of its wall ...
          ! ... faces, and the one in c1 is from the last of them
          Turb % con_w(c2) = Turb % con_w(c1)
        end if  ! heat transfer

        if(Flow % n_scalars > 0) then
          sc   = Flow % Schmidt_Numb(c1)          ! laminar Schmidt number

          ! Turbulent Schmidt number from the control file, also for LES ...
          ! ... models, for the same reason as pr_tf above
          sc_tf = sc_t

          beta = Turb % Beta_Scalar(sc, sc_tf)
          ! According to Toparlar et al. 2019 paper
          ! "CFD simulation of the near-neutral atmospheric boundary layer:
          ! New temperature inlet profile consistent with wall functions"
          if(z_o .gt. TINY) then
            beta = 0.0
          end if

          ! The same limit as for con_w above: molecular diffusivity
          if(Turb % y_plus(c1) < NANO) then
            Turb % diff_w(c1) = (Flow % viscosity(c1)/Flow % density(c1)) / sc
          else
            ebf = Turb % Ebf_Scalar(c1, sc)
            Turb % diff_w(c1) =  Turb % y_plus(c1)                  &
                * (Flow % viscosity(c1)/Flow % density(c1))         &
                / (Turb % y_plus(c1) * sc * exp(-1.0 * ebf)         &
                 + (u_plus + beta) * sc_tf * exp(-1.0 / ebf) + TINY)
          end if

          if(Turb % monin_obukov) then
            Turb % diff_w(c1) = sc_tf * Turb % diff_w(c1)                     &
                           * Turb % Monin_Obukov_Thermal(abs(u_tan),          &
                             Grid % wall_dist(c1), z_o, t % n(c1), t % n(c2), &
                             abs(Flow % grav_z))
          end if
        end if  ! n_scalars > 0

      end do
    end if      ! Grid % region % type(reg) .eq. WALL
  end do

  call Grid % Exchange_Cells_Real(Turb % y_plus)
  call Grid % Exchange_Cells_Real(Turb % w_nat)
  call Grid % Exchange_Cells_Real(Turb % vis_w)
  if(Flow % n_scalars > 0) then
    call Grid % Exchange_Cells_Real(Turb % diff_w)
  end if
  if(Flow % heat_transfer) then
    call Grid % Exchange_Cells_Real(Turb % con_w)
  end if

  end subroutine
