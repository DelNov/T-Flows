!==============================================================================!
  subroutine Most_Surface_Layer(Turb, u_p, d_t, z, z_o, z_oh, g_beta,  &
                                u_star, t_star, r_h)
!------------------------------------------------------------------------------!
!>  Solves Monin-Obukhov similarity relations for the surface layer, giving
!>  friction velocity and temperature scale from velocity and potential
!>  temperature difference (cell minus surface) at height z.
!------------------------------------------------------------------------------!
!   Relations                                                                  !
!                                                                              !
!     u_star = kappa u_p / (ln(z/z_o)  - psi_m(z/L) + psi_m(z_o /L))           !
!     t_star = kappa d_t / (ln(z/z_oh) - psi_h(z/L) + psi_h(z_oh/L))           !
!     L      = u_star^2 / (kappa g beta t_star)                                !
!                                                                              !
!   with surface fluxes: u'w' = -u_star^2 and w't' = -u_star t_star.  The      !
!   stability functions are those of Businger-Dyer, as specified for GABLS1    !
!   intercomparison (Beare et al., Bound.-Layer Meteor. 118, 2006):            !
!                                                                              !
!     stable:   phi_m = 1 + 4.8 zeta,  phi_h = 1 + 7.8 zeta                    !
!     unstable: phi_m = (1 - 16 zeta)^(-1/4),  phi_h = (1 - 16 zeta)^(-1/2)    !
!                                                                              !
!   Stability parameter zeta = z/L is limited to [-5, 5] for robustness of     !
!   the fixed point iterations.  On exit, r_h holds the denominator for the    !
!   temperature, so that heat transfer coefficient is kappa u_star / r_h.      !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  class(Turb_Type), intent(in)  :: Turb
  real,             intent(in)  :: u_p     !! wind speed at height z [m/s]
  real,             intent(in)  :: d_t     !! theta(z) - theta(surface) [K]
  real,             intent(in)  :: z       !! height above the surface [m]
  real,             intent(in)  :: z_o     !! roughness length, momentum [m]
  real,             intent(in)  :: z_oh    !! roughness length, heat [m]
  real,             intent(in)  :: g_beta  !! g times expansion coeff. [m/s^2/K]
  real,             intent(out) :: u_star  !! friction velocity [m/s]
  real,             intent(out) :: t_star  !! temperature scale [K]
  real,             intent(out) :: r_h     !! denominator for temperature [1]
!------------------------------[Local parameters]------------------------------!
  real,    parameter :: B_M = 4.8, B_H = 7.8, G_UNST = 16.0
  real,    parameter :: ZETA_MAX = 5.0
  integer, parameter :: N_ITER   = 30
!-----------------------------------[Locals]-----------------------------------!
  real    :: kappa, zeta, zeta_new, r_m, u_s
  integer :: it
!==============================================================================!

  kappa = Turb % kappa
  u_s   = max(u_p, 1.0e-3)

  ! Start from neutral conditions
  zeta = 0.0

  do it = 1, N_ITER
    r_m = log(z / z_o)  - Psi_M(zeta) + Psi_M(zeta * z_o  / z)
    r_h = log(z / z_oh) - Psi_H(zeta) + Psi_H(zeta * z_oh / z)

    u_star = kappa * u_s / r_m
    t_star = kappa * d_t / r_h

    ! New stability parameter z/L = z kappa g beta t_star / u_star^2
    zeta_new = z * kappa * g_beta * t_star / (u_star**2)
    zeta_new = max(-ZETA_MAX, min(ZETA_MAX, zeta_new))

    if(abs(zeta_new - zeta) < 1.0e-6) exit

    ! Under-relax for robustness in strongly stable conditions
    zeta = 0.5 * (zeta + zeta_new)
  end do

  contains

  !============================================================================!
    real function Psi_M(zt)
  !----------------------------------------------------------------------------!
    implicit none
    real, intent(in) :: zt
    real             :: x
  !============================================================================!
    if(zt >= 0.0) then
      Psi_M = -B_M * zt
    else
      x = (1.0 - G_UNST * zt)**0.25
      Psi_M = 2.0 * log(0.5 * (1.0 + x)) + log(0.5 * (1.0 + x*x))  &
            - 2.0 * atan(x) + 0.5 * PI
    end if
    end function

  !============================================================================!
    real function Psi_H(zt)
  !----------------------------------------------------------------------------!
    implicit none
    real, intent(in) :: zt
    real             :: x
  !============================================================================!
    if(zt >= 0.0) then
      Psi_H = -B_H * zt
    else
      x = (1.0 - G_UNST * zt)**0.25
      Psi_H = 2.0 * log(0.5 * (1.0 + x*x))
    end if
    end function

  end subroutine
