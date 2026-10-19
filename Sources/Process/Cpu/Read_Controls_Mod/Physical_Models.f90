!==============================================================================!
  subroutine Physical_Models(Rc, Flow, Turb, Vof, Swarm)
!------------------------------------------------------------------------------!
!>  This subroutine is responsible for reading and setting up various physical
!>  models based on the information provided in the control file.
!------------------------------------------------------------------------------!
!   Functionality                                                              !
!                                                                              !
!   * Initialization: It starts with a message indicating the beginning of     !
!     the process of reading physical model information.                       !
!   * Time steps: Reads the number of time steps for the simulation.           !
!   * Heat transfer and buoyancy:                                              !
!     - Configures heat transfer settings.                                     !
!     - Sets up the gravitational vector.                                      !
!     - Determines the buoyancy model based on the name (e.g., DENSITY,        !
!       THERMAL, NONE).                                                        !
!     - Sets reference density, temperature, volume expansion coefficient,     !
!       turbulent Prandtl and Schmidt numbers, and temperature extrapolation   !
!       at walls.                                                              !
!   * Turbulence model:                                                        !
!     - Determines the turbulence model to use.                                !
!     - If a Reynolds stress model is used, it reads the variant of the        !
!       turbulence model (e.g., STABILIZED).                                   !
!   * Rough walls and Monin-Obukhov length:                                    !
!     - Configures if walls are rough and if the Monin-Obukhov similarity      !
!       theory is used.                                                        !
!   * Turbulence statistics: Determines if turbulence statistics should be     !
!     gathered based on the turbulence model and the number of time steps.     !
!   * Turbulent heat flux Model: Sets up the model for turbulent heat flux     !
!     (e.g., SGDH, GGDH).                                                      !
!   * Hybrid LES/RANS switching: If a hybrid LES/RANS model is used, it        !
!     configures the type of switching (e.g., SWITCH_DISTANCE).                !
!   * Model constants initialization: Initializes constants for various        !
!     turbulence models.                                                       !
!   * Pressure drops and volume flow rates: Sets up pressure drops and volume  !
!     flow rates for bulk properties.                                          !
!   * Number of scalars: Reads the number of scalar fields to be simulated.    !
!   * Interface tracking: Configures the settings for interface tracking in    !
!     multiphase flows.                                                        !
!   * Particle tracking: If particle tracking is enabled, it reads settings    !
!     for particle properties, including density, diameter, restitution        !
!     coefficient, subgrid-scale models, and the number of sub-steps for       !
!     swarm statistics.                                                        !
!   * Finalization: The subroutine ends by applying the configured settings    !
!     to the respective fields and variables in the simulation.                !
!------------------------------------------------------------------------------!
!   Note on good practice                                                      !
!                                                                              !
!   * Default values, outlined in Documents/all_control_keywords, should be    !
!     defined only in Control_Mod, not be scattered around the code.  In other !
!     words, Control_Mod changes less frequently than other parts of the code, !
!     so it is safer to place default values there.                            !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  class(Read_Controls_Type), intent(in) :: Rc     !! parent class
  type(Field_Type), target              :: Flow   !! flow object
  type(Turb_Type),  target              :: Turb   !! turbulence object
  type(Vof_Type),   target              :: Vof    !! VOF object
  type(Swarm_Type), target              :: Swarm  !! swarm object
!----------------------------------[Locals]------------------------------------!
  type(Bulk_Type), pointer :: bulk
  character(SL)            :: name
  integer                  :: n_times, n_stat, n_stat_p
  logical                  :: found
!------------------------[Avoid unused parent warning]-------------------------!
  Unused(Rc)
!==============================================================================!

  ! Give some sign
  if(First_Proc())  &
    print '(a)', ' # Reading about physical models'

  ! Take aliases
  bulk => Flow % bulk

  !--------------------------!
  !                          !
  !   Number of time steps   !
  !                          !
  !--------------------------!
  call Control % Read_Int_Item('NUMBER_OF_TIME_STEPS', 0, n_times, .false.)

  !-------------------------------------------!
  !                                           !
  !   Related to heat transfer and bouyancy   !
  !                                           !
  !-------------------------------------------!
  call Control % Heat_Transfer(Flow % heat_transfer, verbose = .true.)
  call Control % Gravitational_Vector(Flow % grav_x,  &
                                      Flow % grav_y,  &
                                      Flow % grav_z, .true.)
  call Control % Coriolis_Parameter(Flow % f_cor, .true.)
  call Control % Geostrophic_Wind  (Flow % ug, Flow % vg, Flow % wg, .true.)
  if(abs(Flow % f_cor) > TINY .and.                               &
     Math % Approx_Real(Flow % grav_x**2 + Flow % grav_y**2       &
                                         + Flow % grav_z**2, 0.0)) then
    call Message % Error(60,                                              &
                 'Coriolis parameter is specified, but gravitational '//  &
                 'vector, which defines the vertical, is zero.  Define '//&
                 'GRAVITATIONAL_VECTOR. \n Exiting!',                     &
                 file=__FILE__, line=__LINE__, one_proc=.true.)
  end if
  call Control % Buoyancy(name, .true.)
  select case(name)
    case('NONE')
      Flow % buoyancy = NO_BUOYANCY
    case('DENSITY')
      Flow % buoyancy = DENSITY_DRIVEN
    case('THERMAL')
      Flow % buoyancy = THERMALLY_DRIVEN
    case default
      call Message % Error(60,                                       &
                           'Unknown buoyancy model: '//trim(name)//  &
                           '.  \n Exiting!')
  end select

  call Control % Reference_Density           (Flow % dens_ref, .true.)
  call Control % Reference_Temperature       (Flow % t_ref,    .true.)
  call Control % Volume_Expansion_Coefficient(Flow % beta,     .true.)
  call Control % Turbulent_Prandtl_Number    (pr_t)  ! default is (0.9)
  call Control % Turbulent_Schmidt_Number    (sc_t)  ! default is (0.9)

  ! Turbulent Schmidt number equal to turbulent Prandtl number of energy
  call Control % Read_Char_Item('TURBULENT_SCHMIDT_FROM_PRANDTL', 'no',  &
                                name, .false.)
  call String % To_Upper_Case(name)
  sc_t_from_pr_t = (name .eq. 'YES')

  ! Don't let residuals of passive scalars steer the SIMPLE iterations
  call Control % Read_Char_Item('SCALARS_IN_SIMPLE_RESIDUAL', 'yes',  &
                                name, .false.)
  call String % To_Upper_Case(name)
  Flow % scalars_in_residual = (name .ne. 'NO')
  call Control % Extrapolate_Temperature_Exp (Flow % exp_temp_wall, .true.)

  !--------------------------------------------------!
  !   Potential temperature (for atmospheric flows)  !
  !--------------------------------------------------!
  call Control % Potential_Temperature(Flow % potential_temperature,  &
                                       Flow % pot_temp_h_ref,         &
                                       Flow % pot_temp_back_file, .true.)
  if(Flow % potential_temperature) then
    if(.not. Flow % heat_transfer) then
      call Message % Error(60,                                              &
                   'Potential temperature is engaged, but heat transfer ' //&
                   'is not.  Set HEAT_TRANSFER to yes. \n Exiting!',        &
                   file=__FILE__, line=__LINE__, one_proc=.true.)
    end if
    if(Math % Approx_Real(Flow % grav_x**2 + Flow % grav_y**2   &
                                           + Flow % grav_z**2, 0.0)) then
      call Message % Error(60,                                              &
                   'Potential temperature is engaged, but gravitational ' //&
                   'vector is zero.  Define GRAVITATIONAL_VECTOR. '       //&
                   '\n Exiting!',                                           &
                   file=__FILE__, line=__LINE__, one_proc=.true.)
    end if
    if(First_Proc()) then
      print '(a)',       ' # NOTE! Temperature is potential temperature;'
      print '(a)',       ' #       control file values are actual temperature'
      print '(a,es12.5)',' #       reference height [m]:', Flow % pot_temp_h_ref
    end if
  end if

  !---------------------------!
  !                           !
  !   Related to turbulence   !
  !                           !
  !---------------------------!
  call Control % Turbulence_Model(name, .true.)
  select case(name)

    case('NONE')
      Turb % model = NO_TURBULENCE_MODEL
    case('K_EPS')
      Turb % model = K_EPS
    case('K_EPS_ZETA_F')
      Turb % model = K_EPS_ZETA_F
    case('K_OMEGA_SST')
      Turb % model = K_OMEGA_SST
    case('LES_SMAGORINSKY')
      Turb % model = LES_SMAGORINSKY
    case('HYBRID_LES_PRANDTL')
      Turb % model = HYBRID_LES_PRANDTL
    case('LES_DYNAMIC')
      Turb % model = LES_DYNAMIC
    case('LES_WALE')
      Turb % model = LES_WALE
    case('DNS')
      Turb % model = DNS
    case('DES_SPALART')
      Turb % model = DES_SPALART
    case('SPALART_ALLMARAS')
      Turb % model = SPALART_ALLMARAS
    case('HYBRID_LES_RANS')
      Turb % model = HYBRID_LES_RANS
    case('LES_TVM')
      Turb % model = LES_TVM

    case default
      call Message % Error(60,                                         &
                           'Unknown turbulence model: '//trim(name)//  &
                           '.  \n Exiting!')
  end select

  !----------------------------!
  !   Rough or smooth walls?   !
  !----------------------------!
  call Control % Rough_Walls(Turb % rough_walls, .true.)

  !----------------------------!
  !   Monin-Obukov for ABL?    !
  !----------------------------!
  call Control % Monin_Obukov(Turb % monin_obukov, .true.)

  ! Does the user want to gather statistics?
  call Control % Read_Int_Item('STARTING_TIME_STEP_FOR_TURB_STATISTICS',  &
                               HUGE_INT, n_stat, .false.)

  !----------------------------------!
  !   Engage turbulence statistics   !
  !----------------------------------!
  if(n_times > n_stat) then

    if(First_Proc()) then
      print *, '# NOTE! Scale resolving simulation used; ' // &
               'turbulence statistics engaged!'
    end if

    Turb % statistics = .true.
  end if

  !-------------------------------!
  !   Turbulent heat flux model   !
  !-------------------------------!
  call Control % Turbulent_Heat_Flux_Model(name, .true.)
  select case(name)
    case('SGDH')
      Turb % heat_flux_model = SGDH
    case('GGDH')
      Turb % heat_flux_model = GGDH
    case('AFM')
      Turb % heat_flux_model = AFM
    case default
      call Message % Error(64,                                          &
                   'Unknown turbulent heat flux model: '//trim(name)//  &
                   '.  \n Exiting!')
  end select

  !-------------------------------------------!
  !   Type of switching for hybrid LES/RANS   !
  !-------------------------------------------!
  if(Turb % model .eq. HYBRID_LES_RANS) then
    call Control % Hybrid_Les_Rans_Switch(name, .true.)
    select case(name)
      case('SWITCH_DISTANCE')
        Turb % hybrid_les_rans_switch = SWITCH_DISTANCE
      case('SWITCH_VELOCITY')
        Turb % hybrid_les_rans_switch = SWITCH_VELOCITY
      case default
        call Message % Error(72,                                            &
                  'Unknown type of hybrid LES/RANS switch: '//trim(name)//  &
                  '.  \n Exiting!')
    end select
  end if

  !-------------------------------------------------------------------------!
  !   Initialization of model constants depending on the turbulence model   !
  !-------------------------------------------------------------------------!
  if(Turb % model .eq. LES_SMAGORINSKY .or.  &
     Turb % model .eq. HYBRID_LES_PRANDTL) then
    call Control % Smagorinsky_Constant(Turb % c_smag, .true.)
  end if
  call Control % Sgs_Buoyancy_Correction(Turb % sgs_buoyancy_correction,  &
                                         .true.)

  if(Turb % model .eq. K_OMEGA_SST) then
    call Turb % Const_K_Omega_Sst()
  end if

  if(Turb % model .eq. K_EPS) then
    call Turb % Const_K_Eps()
  end if

  if(Turb % model .eq. K_EPS_ZETA_F .or.  &
     Turb % model .eq. HYBRID_LES_RANS) then
    call Turb % Const_K_Eps_Zeta_F()
  end if

  if(Turb % model .eq. SPALART_ALLMARAS .or.  &
     Turb % model .eq. DES_SPALART) then
    call Turb % Const_Spalart_Allmaras()
  end if

  if(Turb % model .eq. LES_DYNAMIC     .or.  &
     Turb % model .eq. LES_SMAGORINSKY .or.  &
     Turb % model .eq. LES_WALE) then
    call Turb % Const_Les()
  end if

  if(Turb % model .eq. LES_WALE) then
    call Control % Wale_Constant(Turb % c_wale, .true.)
  end if

  !------------------------------------!
  !                                    !
  !   Pressure drops and mass fluxes   !
  !                                    !
  !------------------------------------!
  call Control % Pressure_Drops(bulk % p_drop_x,  &
                                bulk % p_drop_y,  &
                                bulk % p_drop_z)
  call Control % Volume_Flow_Rates(bulk % flux_x_o,  &
                                   bulk % flux_y_o,  &
                                   bulk % flux_z_o)
  call Control % Position_At_One_Key('BULK_VELOCITIES', found)
  if(found) then
    call Message % Error(88,                                                  &
      'You specified bulk velocities using the keyword '                   // &
      '"BULK_VELOCITIES" in the control file, which is the practice in '   // &
      'the GPU version of the code.  But, this feature has not yet been '  // &
      'implemented in this CPU version of the code and you should define ' // &
      'the volume flow rates with the keyword "VOLUME_FLOW_RATES". '       // &
      ' \n \n Please update the control file accordingly and try running ' // &
      'the simulation again.', file=__FILE__, line=__LINE__)
  end if

  !-----------------------!
  !                       !
  !   Number of scalars   !
  !                       !
  !-----------------------!
  call Control % Number_Of_Scalars(Flow % n_scalars, verbose = .true.)

  !-----------------------------------!
  !                                   !
  !   Related to interface tracking   !
  !                                   !
  !-----------------------------------!
  call Control % Interface_Tracking(Flow % with_interface, .true.)

  if(Flow % with_interface) then
    call Control % Track_Front  (Vof % track_front,   .true.)
    call Control % Track_Surface(Vof % track_surface, .true.)
    call Control % Mass_Transfer_Model(name,          .true.)
    select case(name)

      case('NONE')
        Flow % mass_transfer_model = NO_MASS_TRANSFER
      case('TEMPERATURE_GRADIENTS')
        Flow % mass_transfer_model = TEMPERATURE_GRADIENTS
      case('LEE')
        Flow % mass_transfer_model = LEE

      case default
        call Message % Error(60,                                              &
                             'Unknown mass transfer model: '//trim(name)  //  &
                             '.  Possible entries are: NONE, TEMPERATURE' //  &
                             '_GRADIENTS and LEE. \n Exiting!')
    end select

    ! For the Lee model, also read its two coefficients
    if(Flow % mass_transfer_model .eq. LEE) then
      call Control % Lee_Model_Coefficients(Vof % c_lee, .true.)

      if(Math % Approx_Real(Vof % c_lee(1), 0.0) .and.  &
         Math % Approx_Real(Vof % c_lee(2), 0.0) ) then
        call Message % Error(66,                                              &
                     'Mass transfer model is specified to Lee model but ' //  &
                     'the Lee model coefficients are not specified. The ' //  &
                     'entry LEE_MODEL_COEFFICIENTS is missing in the    ' //  &
                     'control file. \n \n Exiting!')
      end if
    end if
  else
    Flow % mass_transfer_model = NO_MASS_TRANSFER
  end if

  !-----------------------!
  !                       !
  !   Particle tracking   !
  !                       !
  !-----------------------!
  call Control % Particle_Tracking(Flow % with_particles, .true.)

  if(Flow % with_particles) then

    call Control % Max_Particles (Swarm % max_particles, verbose = .true.)
    call Control % Swarm_Density (Swarm % density,       verbose = .true.)
    call Control % Swarm_Diameter(Swarm % diameter,      verbose = .true.)

    call Control % Swarm_Coefficient_Of_Restitution(Swarm % rst,         &
                                                    verbose = .true.)
    call Control % Number_Of_Swarm_Sub_Steps       (Swarm % n_sub_steps, &
                                                    verbose = .true.)

    call Control % Read_Int_Item('STARTING_TIME_STEP_FOR_SWARM_STATISTICS',  &
                                 HUGE_INT, n_stat_p, .false.)

    ! SGS models for particle
    call Control % Swarm_Subgrid_Scale_Model(name, verbose = .true.)
    select case(name)
      case('BROWNIAN_FUKAGATA')
           Swarm % subgrid_scale_model = BROWNIAN_FUKAGATA
      case('DISCRETE_RANDOM_WALK')
           Swarm % subgrid_scale_model = DISCRETE_RANDOM_WALK
    end select

    if(n_times > n_stat_p) then  ! last line covers unsteady RANS models
      if(First_Proc()) then
        print *, '# NOTE! Lagrangian particle tracking used; ' // &
                 'swarm statistics engaged!'                   // &
                 'and particle statistics begins at:', n_stat_p
      end if
      Swarm % statistics = .true.
    end if

  end if

  end subroutine
