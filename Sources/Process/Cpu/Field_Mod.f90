#include "../../Shared/Assert.h90"
#include "../../Shared/Browse.h90"
#include "../../Shared/Macros.h90"
#include "../../Shared/Unused.h90"

!==============================================================================!
  module Field_Mod
!------------------------------------------------------------------------------!
!>  The Field_Mod module is designed to manage various aspects of flow fields.
!>  It can handle both flow fields (like velocity and pressure) and scalar
!>  fields (such as temperature and scalars), making it applicable to a wide
!>  range of fluid flow problems.  The Field_Mod doesn't hold any variables
!>  describing turbulence characteristics (such as k, epsilon, zeta, f,
!>  statistical averages, ...) as these are stored in module Turb_Mod.
!>  Limited aspects of multiphase sitation are present in this module.
!------------------------------------------------------------------------------!
!   Features                                                                   !
!                                                                              !
!   * Physical properties: It stores essential fluid properties like density,  !
!     viscosity, heat capacity, and thermal conductivity.                      !
!   * Flow variables: It encompasses velocity components (u, v, w), pressure,  !
!     and pressure correction variables, fundamental to flow simulations.      !
!   * Thermodynamics and scalars: The module manages temperature-related       !
!     properties and scalar quantities, indicating its applicability in        !
!     thermal problems and scalar transport processes.                         !
!   * Numerical aspects: It includes some aspects related to numerical         !
!     methods, such as pressure-velocity coupling algorithms, gradient         !
!     computation methods, and interpolation procedures.                       !
!   * Utilities: The module contains utility procedures for gradient           !
!     calculation, buoyancy forces computation, Courant number calculation,    !
!     and more, which are essential for the accurate and efficient simulation  !
!     of fluid flows.                                                          !
!------------------------------------------------------------------------------!
!----------------------------------[Modules]-----------------------------------!
  use Face_Mod
  use Bulk_Mod
  use Solver_Mod
  use Time_Mod
  use Numerics_Mod
!------------------------------------------------------------------------------!
  implicit none
!==============================================================================!

  !----------------!
  !   Field type   !
  !----------------!
  !> Encapsulates necessary variables, physical properties and some numerical
  !> procedures to describe a fluid flow with heat transfer and scalar
  !> transport.  The variables it holds include velocity components, temparture
  !> and scalars, as well as fields to describe their physical properties.
  !> Methods for calculating gradients are an additional and important feature
  !> also entailed in this type.
  type Field_Type

    type(Matrix_Type), pointer :: pnt_matrix  !! pointer to the matrix
    type(Grid_Type),   pointer :: pnt_grid    !! grid for which it is defined

    !-------------------------!
    !   Physical properties   !
    !-------------------------!

    ! Defined in cell centers
    real, allocatable :: capacity(:)      !! [J/kg/K]
    real, allocatable :: conductivity(:)  !! [W/(m K)]
    real, allocatable :: density(:)       !! [kg/m^3]
    real, allocatable :: viscosity(:)     !! [kg/m/s]
    real, allocatable :: diffusivity(:)   !! [m^2/s]

    !---------------------------------------------------!
    !   Associated with momentum conservation eqution   !
    !---------------------------------------------------!

    ! Velocity components
    type(Var_Type) :: u    !! velocity component [m/s]
    type(Var_Type) :: v    !! velocity component [m/s]
    type(Var_Type) :: w    !! velocity component [m/s]

    ! Shear and wall stress are used in a number of turbulence models
    real, allocatable :: shear(:)  !! shear [1/s]
    real, allocatable :: vort(:)   !! vorticity [1/s]

    ! Pressure-like potential for initial velocity field
    real, allocatable :: potential(:)

    ! Volume flow rate through cell faces
    type(Face_Type) :: v_flux  !! volume flow rate [m^3/s]
    logical :: v_flux_restored = .false.  !! v_flux (n, o, oo) read from backup

    ! Pressure and pressure correction
    type(Var_Type) :: p    !! pressure            [N/m^2] = [kg/m/s^2]
    type(Var_Type) :: pp   !! pressure correction [N/m^2] = [kg/m/s^2]
    type(Var_Type) :: pot  !! pressure-like potential used
                           !! to initialize velocity field

    ! Wall distance used for computation from partial differential equation
    type(Var_Type) :: wall_dist  !! wall disetance [m]

    ! Internal forces on the fluid.
    ! These includes forces due to discretization (cross diffusion terms),
    ! boundary conditions (diffusive or advective), under-relaxation
    real, allocatable :: fx(:)  !! force component [N]
    real, allocatable :: fy(:)  !! force component [N]
    real, allocatable :: fz(:)  !! force component [N]

    ! External "body" forces densities (per unit volume) on the fluid.
    ! These includes body forces such as: buoyancy, gravity, surface tension
    ! These need special treatment according to Mencinger and Zun (2007) for
    ! proper linking with Rhie and Chow algorithm.  Therefore, two variants
    ! are included: face based forces and cell based forces.  The cell based
    ! forces must be derived from face based forces and properly linked.
    real, allocatable :: cell_fx(:)  !! force density component at cells [N/m^3]
    real, allocatable :: cell_fy(:)  !! force density component at cells [N/m^3]
    real, allocatable :: cell_fz(:)  !! force density component at cells [N/m^3]
    real, allocatable :: face_fx(:)  !! force density component at faces [N/m^3]
    real, allocatable :: face_fy(:)  !! force density component at faces [N/m^3]
    real, allocatable :: face_fz(:)  !! force density component at faces [N/m^3]

    ! Reference density (for buoyancy)
    real :: dens_ref  !! reference density, used to compute buoyancy terms

    ! True if it has pressure outlets
    logical :: has_pressure  !! true if field has pressure outlet

    ! True if it has ambient boundary condition
    logical :: has_ambient   !! true if field has ambient boundary condition

    ! Connected with ambient boundary conditions
    logical :: reached_ambient_pressure

    !-------------------------------------------------!
    !   Associated with energy conservation eqution   !
    !-------------------------------------------------!

    ! Variables determining if we are dealing with heat transfer and buoyancy
    logical :: heat_transfer  !! true if heat transfer is invloved

    ! Phase change (called mass_transfer to be consistent with heat_transfer)
    ! It can assume the value of one of the parameters defined a bit further
    ! below in this file: NO_MASS_TRANSFER, TEMPERATURE_GRADIENTS or LEE
    integer :: mass_transfer_model

    ! Temperature
    type(Var_Type) :: t  !! temperature [K]

    ! Heat flux to the domain (important for periodic case with heat transfer)
    real :: heat_flux, heated_area, heat  ! [W/m^2], [m^2], [W]

    ! Reference temperature and volume expansion coefficient (for buoyancy)
    real :: t_ref  !! reference temperature used for buoyancy terms [K]
    real :: beta   !! volume expansion coefficient [1/K]

    ! Potential temperature for atmospheric flows.  If engaged, variable
    ! "t" holds potential temperature theta = T + (g/cp) * (h - h_ref),
    ! while values in control file (initial and boundary) are actual T
    logical :: potential_temperature  !! true if t is potential temperature
    real    :: pot_temp_h_ref         !! height where theta equals T [m]

    ! Background profile of potential temperature, function of height only.
    ! If given, buoyancy is computed from the deviation from it, so that
    ! pressure does not have to carry the hydrostatic part of stratification
    logical           :: pot_temp_back       !! true if background is used
    character(SL)     :: pot_temp_back_file  !! file with background profile
    real, allocatable :: t_back(:)           !! background potential temp. [K]

    ! Exponential extrapolation of temperature to the walls
    logical :: exp_temp_wall

    ! Conjugate heat transfer; defined in boundary cells which are ...
    ! ... in contact with another domain, see User_Mod_Interface_Exchange
    real, allocatable :: cht_coef(:)     !! coefficient between cell and
                                         !! the boundary on this side [W/K]
    real, allocatable :: cht_coef_nb(:)  !! the same in the other domain [W/K]
    real, allocatable :: cht_t_nb(:)     !! temperature in the cell on
                                         !! the other side of contact [K]

    ! Scalars (like chemical species for example)
    integer                     :: n_scalars  !! number of (passive) scalars
    !> If false, residuals of passive scalars are not considered in the
    !> convergence of SIMPLE iterations, so that they don't affect the flow
    !> (control file: SCALARS_IN_SIMPLE_RESIDUAL no)
    logical                     :: scalars_in_residual = .true.
    type(Var_Type), allocatable :: scalar(:)  !! storage for scalars

    ! Bulk velocities, pressure drops, etc.
    type(Bulk_Type) :: bulk  !! holder of volume flow rates through domain and,
                             !! associated with that, bulk velocities
    !------------------------------------------!
    !   Associated with multiphase situation   !
    !------------------------------------------!
    logical :: with_particles  !! flow is laden with particles
    logical :: with_interface  !! flow has interfaces (described with VOF)

    !--------------------------!
    !   Numerical parameters   !
    !--------------------------!

    ! Pressure velocity coupling algorithm
    integer :: p_m_coupling, i_corr, n_piso_corrections
    real    :: piso_tol    !! adaptive PISO tolerance (0 = off)
    logical :: inside_piso_loop
    logical :: choi_correction
    logical :: gu_correction

    ! Compute cell-centered pressure gradients in balance with body forces
    logical :: balanced_p_grad
    logical :: rep_vol_balance

    ! Maximum CFL and Pe numbers
    real :: cfl_max, pe_max

    ! Time step used in this field
    real :: dt  !! time step in this field [s]

    ! Volume error after pressure correction
    ! (It used to be called mass_err and was a local variable)
    real :: vol_res

    ! Gradient matrices for cells to cells (c2c)
    real, allocatable :: grad_c2c(:,:)  !! gradient matrices [1/m^2]

    ! Tolerance and maximum iterations for Gauss gradients
    real    :: gauss_tol
    integer :: gauss_miter
    integer :: least_miter
    logical :: least_weighted  !! least squares weights 1/|d|^2
    real    :: gauss_iters
    integer :: gauss_calls

    ! Is buoyancy thermally- or density-driven?
    integer :: buoyancy  !! indicates if buoyancy is modeled by Boussinesq
                         !! approach (thermally-driven) or by variations in
                         !! density (density-driven)

    ! Gravity must be part of field for conjugate heat transfer models
    real :: grav_x, grav_y, grav_z

    ! Angular velocity
    real :: omega_x, omega_y, omega_z

    ! Coriolis force for atmospheric flows (f-plane): -rho f k x (u - u_g),
    ! with k the vertical unit vector (opposite to gravity), f Coriolis
    ! parameter and u_g geostrophic wind, which defines large-scale
    ! pressure gradient in balance with Coriolis force
    real :: f_cor          !! Coriolis parameter [1/s]
    real :: ug, vg, wg     !! geostrophic wind [m/s]

    ! For volume balance reporting
    integer :: fuvbr

    contains

      !------------------------!
      !   Core functionality   !
      !------------------------!
      procedure :: Create_Field

      !-----------------------------------------!
      !   Procedures for gradient computation   !
      !-----------------------------------------!
      procedure          :: Calculate_Grad_Matrix
      procedure          :: Grad
      procedure          :: Grad_Component
      procedure, private :: Grad_Component_No_Refresh
      procedure, private :: Grad_Three_Components_No_Refresh
      procedure          :: Grad_Gauss
      procedure, private :: Grad_Gauss_Pressure
      procedure, private :: Grad_Gauss_Variable
      procedure, private :: Grad_Least_Pressure
      procedure, private :: Grad_Least_Variable
      procedure          :: Grad_Pressure
      procedure          :: Grad_Variable

      !----------------------------------!
      !   Procedures for interpolation   !
      !----------------------------------!
      procedure :: Interpolate_Cells_To_Nodes
      procedure :: Interpolate_To_Faces_Harmonic
      procedure :: Interpolate_To_Faces_Linear

      !---------------!
      !   Utilities   !
      !---------------!
      procedure :: Adjust_P_Drops
      procedure :: Alias_Energy
      procedure :: Alias_Momentum
      procedure :: Buoyancy_Forces
      procedure :: Calculate_Courant_In_Cells  ! for post-processing
      procedure :: Calculate_Bulk_Fluxes
      procedure :: Compute_Wall_Distance       ! see: Potential_Initialization
      procedure :: Potential_Initialisation    ! see: Compute_Wall_Distance
      procedure :: Pot_Temp_Background
      procedure :: Pot_Temp_Shift
      procedure :: Prandtl_Numb
      procedure :: Schmidt_Numb
      procedure :: U_Tan
      procedure :: Report_Vol_Balance
      procedure :: Report_Vol_Balance_Start
      procedure :: Report_Vol_Balance_Stop
      procedure :: Volume_Average

  end type

  ! Parameters for type of buoyancy
  integer, parameter :: NO_BUOYANCY      = 60013
  integer, parameter :: DENSITY_DRIVEN   = 60017
  integer, parameter :: THERMALLY_DRIVEN = 60029

  ! Parameters storing the mass transfer model
  integer, parameter :: NO_MASS_TRANSFER      = 60037
  integer, parameter :: TEMPERATURE_GRADIENTS = 60041
  integer, parameter :: LEE                   = 60077

  ! Specific heat of dry air at constant pressure, used to relate potential
  ! and actual temperatures.  It is a constant, not a cell property, to have
  ! the same relation in all domains coupled by conjugate heat transfer
  real, parameter :: CP_DRY_AIR = 1004.5  ! [J/kg/K]

  contains

    !------------------------!
    !   Core functionality   !
    !------------------------!
#   include "Field_Mod/Core/Create_Field.f90"

    !-----------------------------------------!
    !   Procedures for gradient computation   !
    !-----------------------------------------!
#   include "Field_Mod/Gradients/Calculate_Grad_Matrix.f90"
#   include "Field_Mod/Gradients/Grad.f90"
#   include "Field_Mod/Gradients/Grad_Component.f90"
#   include "Field_Mod/Gradients/Grad_Component_No_Refresh.f90"
#   include "Field_Mod/Gradients/Grad_Three_Components_No_Refresh.f90"
#   include "Field_Mod/Gradients/Grad_Gauss.f90"
#   include "Field_Mod/Gradients/Grad_Gauss_Pressure.f90"
#   include "Field_Mod/Gradients/Grad_Gauss_Variable.f90"
#   include "Field_Mod/Gradients/Grad_Least_Pressure.f90"
#   include "Field_Mod/Gradients/Grad_Least_Variable.f90"
#   include "Field_Mod/Gradients/Grad_Pressure.f90"
#   include "Field_Mod/Gradients/Grad_Variable.f90"

    !----------------------------------!
    !   Procedures for interpolation   !
    !----------------------------------!
#   include "Field_Mod/Interpolations/Interpolate_Cells_To_Nodes.f90"
#   include "Field_Mod/Interpolations/Interpolate_To_Faces_Harmonic.f90"
#   include "Field_Mod/Interpolations/Interpolate_To_Faces_Linear.f90"

    !---------------!
    !   Utilities   !
    !---------------!
#   include "Field_Mod/Utilities/Adjust_P_Drops.f90"
#   include "Field_Mod/Utilities/Alias_Energy.f90"
#   include "Field_Mod/Utilities/Alias_Momentum.f90"
#   include "Field_Mod/Utilities/Buoyancy_Forces.f90"
#   include "Field_Mod/Utilities/Calculate_Courant_In_Cells.f90"
#   include "Field_Mod/Utilities/Calculate_Bulk_Fluxes.f90"
#   include "Field_Mod/Utilities/Calculate_Shear_And_Vorticity.f90"
#   include "Field_Mod/Utilities/Potential_Initialization.f90"
#   include "Field_Mod/Utilities/Pot_Temp_Background.f90"
#   include "Field_Mod/Utilities/Pot_Temp_Shift.f90"
#   include "Field_Mod/Utilities/Prandtl_Numb.f90"
#   include "Field_Mod/Utilities/Schmidt_Numb.f90"
#   include "Field_Mod/Utilities/U_Tan.f90"
#   include "Field_Mod/Utilities/Compute_Wall_Distance.f90"
#   include "Field_Mod/Utilities/Report_Vol_Balance.f90"
#   include "Field_Mod/Utilities/Report_Vol_Balance_Start.f90"
#   include "Field_Mod/Utilities/Report_Vol_Balance_Stop.f90"
#   include "Field_Mod/Utilities/Volume_Average.f90"

  end module
