!==============================================================================!
  subroutine Gu_Correction(Control, corr, verbose, def)
!------------------------------------------------------------------------------!
!>  Reads from the control file if Gu's correction will be used.
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  class(Control_Type)  :: Control  !! parent class
  logical, intent(out) :: corr     !! output value, true or false
  logical, optional    :: verbose  !! verbosity of the output
  logical, optional    :: def      !! default value (.false. if absent)
!-----------------------------------[Locals]-----------------------------------!
  character(SL) :: val, def_val
!==============================================================================!

  def_val = 'no'
  if(present(def)) then
    if(def) def_val = 'yes'
  end if

  call Control % Read_Char_Item('GU_CORRECTION', def_val, val, verbose)
  call String % To_Upper_Case(val)

  if( val .eq. 'YES' ) then
    corr = .true.

  else if( val .eq. 'NO' ) then
    corr = .false.

  else
    call Message % Error(60,                                   &
             'Unknown state for Gu correction: '//trim(val)//  &
             '. \n This error is critical.  Exiting.',         &
             file=__FILE__, line=__LINE__, one_proc=.true.)
  end if

  end subroutine
