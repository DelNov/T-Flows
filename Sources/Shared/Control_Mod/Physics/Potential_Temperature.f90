!==============================================================================!
  subroutine Potential_Temperature(Control, pot_temp, h_ref, back_file,  &
                                   verbose)
!------------------------------------------------------------------------------!
!>  Reads from the control file if the transported temperature is to be
!>  interpreted as potential temperature (for atmospheric flows), and the
!>  reference height at which potential and actual temperatures coincide,
!>  and the name of the file with background temperature profile ('none'
!>  if it is not specified).
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  class(Control_Type)        :: Control    !! parent class
  logical,       intent(out) :: pot_temp   !! true if potential temp. is used
  real,          intent(out) :: h_ref      !! reference height [m]
  character(SL), intent(out) :: back_file  !! background profile file name
  logical,       optional    :: verbose    !! controls output verbosity
!-----------------------------------[Locals]-----------------------------------!
  character(SL) :: val
!==============================================================================!

  call Control % Read_Char_Item('POTENTIAL_TEMPERATURE', 'no', val, verbose)
  call String % To_Upper_Case(val)

  select case(val)

    case('YES')
      pot_temp = .true.

    case('NO')
      pot_temp = .false.

    case default
      call Message % Error(60,                                           &
                           'Unknown state for potential temperature: '// &
                           trim(val)//                                   &
                           '. \n This error is critical. Exiting.',      &
                           file=__FILE__, line=__LINE__, one_proc=.true.)
  end select

  call Control % Read_Real_Item('POTENTIAL_TEMPERATURE_REFERENCE_HEIGHT',  &
                                0.0, h_ref, verbose)

  call Control % Read_Char_Item('POTENTIAL_TEMPERATURE_BACKGROUND_PROFILE',  &
                                'none', back_file, verbose)

  end subroutine
