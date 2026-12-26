!==============================================================================!
  subroutine User_Mod_Beginning_Of_Time_Step(Flow, turb, Vof, Swarm)
!------------------------------------------------------------------------------!
!   This function is called at the beginning of time step.                     !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type),    target :: Flow
  type(Turb_Type),     target :: turb
  type(Vof_Type),      target :: Vof
  type(Swarm_Type),    target :: Swarm
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  type(Var_Type),  pointer :: u, v, w, t, phi
  type(Var_Type),  pointer :: kin, eps, zeta, f22
  integer                  :: c, sc, c1, c2, s, reg
  real                     :: kin_vis, day_time, t_ref, t_now, n_ref, tau, dq
!==============================================================================!

  ! Take aliases
  Grid => Flow % pnt_grid
  call Flow % Alias_Energy  (t)
  call Flow % Alias_Momentum(u, v, w)

  ! Initial scalar fields of verification tests (if requested)
  if(Flow % n_scalars > 0) call User_Mod_Scalar_Test_Init(Flow)

  if(Time % Curr_Dt() == 1) then
    do c = 1, Grid % n_cells
      t % n(c)  = 21.5 + 45.0 * Grid % zc(c)
      t % o(c)  = t % n(c)
      t % oo(c) = t % n(c)
    end do
  end if

  do c = 1, Grid % n_cells
    if(Grid % zc(c) > Flow % buoy_cutoff_z) then
      t % n(c)  = 21.5 + 45.0 * Grid % zc(c)
      t % o(c)  = t % n(c)
      t % oo(c) = t % n(c)
    end if
  end do

  t_now = Time % Get_Time()

  do reg = Boundary_Regions()
    if(Grid % region % name(reg) .eq. 'BOTTOM') then

      do s = Faces_In_Region(reg)
        c1 = Grid % faces_c(1,s)
        c2 = Grid % faces_c(2,s)

        ! Variable bottom heat flux [W/m^2]:
        !
        !   t [s]  :   55.2     113.4     173.4     232.8     291.0     351.0     408.6
        !   q''    : 13257.8   14958.5   13729.2   13062.5   11810.9   13705.4   10513.3
        !
        ! Linear interpolation is used between the tabulated points;
        ! flux is held constant (clamped) before the first and after
        ! the last tabulated instant.

        if(t_now <= 0.0) then

          t % q(c2) = 0.0

        else if(t_now <= 55.2) then

          tau = t_now
          t % q(c2) = 342.865058*tau              &
                    - 0.319995902*tau**2          &
                    - 0.0279037190*tau**3

        else if(t_now <= 113.4) then

          tau = t_now - 55.2
          t % q(c2) = 13257.8                     &
                    + 52.466267*tau                &
                    - 0.296693904*tau**2           &
                    - 0.00176457296*tau**3

        else if(t_now <= 173.4) then

          tau = t_now - 113.4
          t % q(c2) = 14958.5                     &
                    - 0.782820516*tau**2           &
                    + 0.00735580489*tau**3

        else if(t_now <= 232.8) then

          tau = t_now - 173.4
          t % q(c2) = 13729.2                     &
                    - 14.495769*tau                &
                    + 0.169786*tau**2              &
                    - 0.001931047*tau**3

        else if(t_now <= 291.0) then

          tau = t_now - 232.8
          t % q(c2) = 13062.5                     &
                    - 14.765472*tau                &
                    - 0.243338*tau**2              &
                    + 0.002191*tau**3

        else if(t_now <= 351.0) then

          tau = t_now - 291.0
          t % q(c2) = 11810.9                     &
                    - 20.822226*tau                &
                    - 0.268058*tau**2              &
                    + 0.004647*tau**3

        else if(t_now <= 408.6) then

          tau = t_now - 351.0
          t % q(c2) = 10600.4                     &
                    - 2.797059*tau                 &
                    + 0.018362*tau**2              &
                    + 0.000068*tau**3

        else

          t % q(c2) = 10513.3

        end if

        ! --------------------------------------------------------------
        ! Additive correction dq(t), calibrated against 6 profile-
        ! matching points (E-metric vs experiment A, Deardorff et al.
        ! 1969). For each point, t_exp is the real elapsed experimental
        ! time and t_CFD is the simulated time at which this run's
        ! temperature profile best matched the experimental one:
        !
        !   t_exp [s]   t_CFD [s]   lag [s]   deficit [J/m^2]
        !     83.4        98.0      +14.60      214019.8
        !    144.0       156.0      +12.00      171249.6
        !    202.8       214.0      +11.24      150014.7
        !    262.8       269.0       +6.24       77289.0
        !    321.6       325.0       +3.40       37452.5
        !    383.4       381.0       -2.40      -25279.4
        !
        ! deficit_i = integral of the ORIGINAL q(t) above, from t_exp_i
        ! to t_CFD_i: the extra cumulative energy [J/m^2] this run
        ! needed by t_CFD_i that the real experiment already had by
        ! t_exp_i. dq(t) is the derivative of a clamped cubic spline
        ! through (0,0) and the 6 (t_exp_i, deficit_i) points above,
        ! with zero slope enforced at t=0 and t=383.4 s, so the
        ! correction fades to exactly zero at both ends: for
        ! t_now >= 383.4 s the flux reverts to the uncorrected curve
        ! above (that region was NOT calibrated -- the would-be 7th
        ! point at 7.34 min / 440.4 s was excluded: its match quality
        ! (E an order of magnitude worse, dt_CFD collapsing to 3 s)
        ! indicated the run had simply run out of later snapshots to
        ! compare against, not a real mismatch).
        ! --------------------------------------------------------------

!        if(t_now <= 0.0 .or. t_now >= 383.4) then
!
!          dq = 0.0
!
!        else if(t_now <= 83.4) then
!
!          tau = t_now
!          dq = 153.982214*tau                     &
!             -   1.662644*tau**2
!
!        else if(t_now <= 144.0) then
!
!          tau = t_now - 83.4
!          dq = 1277.495650                        &
!             -  123.346826*tau                    &
!             +    1.432976*tau**2
!
!        else if(t_now <= 202.8) then
!
!          tau = t_now - 144.0
!          dq = -934.919097                        &
!             +   50.329838*tau                    &
!             -    0.786058*tau**2
!
!        else if(t_now <= 262.8) then
!
!          tau = t_now - 202.8
!          dq = -693.272305                        &
!             -   42.110559*tau                    &
!             +    0.620412*tau**2
!
!        else if(t_now <= 321.6) then
!
!          tau = t_now - 262.8
!          dq = -986.423611                        &
!             +   32.338849*tau                    &
!             -    0.556912*tau**2
!
!        else
!
!          tau = t_now - 321.6
!          dq = -1010.389431                       &
!             -    33.154013*tau                   &
!             +     0.801025*tau**2
!
!        end if
!
!        t % q(c2) = t % q(c2) + dq

      end do
    end if
  end do

  end subroutine
