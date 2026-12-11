!==============================================================================!
  subroutine Bicg(Nat, A, x, b, prec, miter, niter, tol, fin_res, norm)
!------------------------------------------------------------------------------!
!>  Preconditioned BiCGSTAB (van der Vorst, 1992) for non-symmetric systems
!>  A x = b, in sequential and parallel runs.  It keeps the interface, the
!>  scaling of the system and the normalized residual of the original Bicg.
!>
!>  The original routine used A (instead of A transpose) for the shadow
!>  sequence, which is exact only for symmetric matrices.  Energy, scalar,
!>  momentum and turbulence matrices are non-symmetric (implicit upwind
!>  convection), and at Courant numbers above ~1.5 it stagnated, so the
!>  equations did not converge within a time step.  BiCGSTAB needs neither
!>  A transpose nor a transposed preconditioner.
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  class(Native_Type), target, intent(in)    :: Nat      !! parent class
  type(Matrix_Type),  target, intent(in)    :: A        !! system matrix
  real,                       intent(out)   :: x(-Nat % pnt_grid % n_bnd_cells:&
                                                  Nat % pnt_grid % n_cells)
    !! unknown vector, the solution of the linear system
  real,                       intent(inout) :: b( Nat % pnt_grid % n_cells)
    !! right-hand side vector
  character(SL),              intent(in)    :: prec     !! preconditioner
  integer,                    intent(in)    :: miter    !! maximum iterations
  integer,                    intent(out)   :: niter    !! performed iterations
  real,                       intent(in)    :: tol      !! solver tolerance
  real,                       intent(out)   :: fin_res  !! achieved residual
  real,             optional, intent(in)    :: norm     !! normalization factor
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type),     pointer :: Grid
  integer                      :: nt, ni, nb
  real                         :: alfa, beta, rho, rho_old, omega, bnrm2, res
  real                         :: tt, ts, rv
  integer                      :: i, j, iter
  real                         :: sum_a, fn
  integer                      :: sum_n
  real,    contiguous, pointer :: p(:), ph(:), r(:), v(:), sh(:), rt(:)
  real,    contiguous, pointer :: d(:), d_inv(:)
  real,    allocatable, save   :: s(:), t(:)
  real,    contiguous, pointer :: a_val(:)
  integer, contiguous, pointer :: a_col(:), a_row(:), a_dia(:)
!==============================================================================!

  call Work % Connect_Real_Cell(p, ph, r, v, sh, rt, d, d_inv)

  ! Take some aliases
  Grid  => Nat % pnt_grid
  a_val => A % val
  a_col => A % col
  a_row => A % row
  a_dia => A % dia
  nt = Grid % n_cells
  ni = Grid % n_cells - Grid % Comm % n_buff_cells
  nb = Grid % n_bnd_cells

  if(allocated(s)) then
    if(size(s) .lt. nt) deallocate(s, t)
  end if
  if(.not. allocated(s)) allocate(s(nt), t(nt))

  res   = 0.0
  alfa  = 1.0
  omega = 1.0
  rho_old = 1.0

  !---------------------------------------!
  !   Scale the system with mean diagonal  !
  !---------------------------------------!
  sum_a = 0.0
  sum_n = 0
  !$omp parallel do private(i) shared(a_val, a_dia)  &
  !$omp reduction(+ : sum_a) reduction(+ : sum_n)
  do i = 1, ni
    sum_a = sum_a + a_val(a_dia(i))
    sum_n = sum_n + 1
  end do
  !$omp end parallel do
  call Global % Sum_Real(sum_a)
  call Global % Sum_Int (sum_n)
  sum_a = sum_a / sum_n
  fn = 1.0 / sum_a
  !$omp parallel do private(i, j) shared(a_row, a_val, b, fn)
  do i = 1, nt
    do j = a_row(i), a_row(i+1)-1
      a_val(j) = a_val(j) * fn
    end do
    b(i) = b(i) * fn
  end do
  !$omp end parallel do

  call Nat % Prec_Form(ni, A, d(1:nt), d_inv(1:nt), prec)

  if(.not. present(norm)) then
    bnrm2 = Nat % Normalized_Root_Mean_Square(ni, b(1:nt), A, x(1:nt))
  else
    bnrm2 = Nat % Normalized_Root_Mean_Square(ni, b(1:nt), A, x(1:nt), norm)
  end if
  if(bnrm2 < tol) then
    iter = 0
    goto 1
  end if

  ! r = b - A x
  call Nat % Residual_Vector(ni, r(1:nt), b(1:nt), A, x(1:nt))
  if(.not. present(norm)) then
    res = Nat % Normalized_Root_Mean_Square(ni, r(1:nt), A, x(1:nt))
  else
    res = Nat % Normalized_Root_Mean_Square(ni, r(1:nt), A, x(1:nt), norm)
  end if
  if(res < tol) then
    iter = 0
    goto 1
  end if

  ! Shadow residual and initial vectors
  !$omp parallel do private(i) shared(rt, r, p, v)
  do i = 1, ni
    rt(i) = r(i)
    p (i) = 0.0
    v (i) = 0.0
  end do
  !$omp end parallel do

  do iter = 1, miter

    rho = 0.0
    !$omp parallel do private(i) shared(rt, r) reduction(+ : rho)
    do i = 1, ni
      rho = rho + rt(i) * r(i)
    end do
    !$omp end parallel do
    call Global % Sum_Real(rho)
    if(rho .eq. 0.0) exit             ! breakdown

    if(iter .eq. 1) then
      !$omp parallel do private(i) shared(p, r)
      do i = 1, ni
        p(i) = r(i)
      end do
      !$omp end parallel do
    else
      beta = (rho / rho_old) * (alfa / omega)
      !$omp parallel do private(i) shared(p, r, v, beta, omega)
      do i = 1, ni
        p(i) = r(i) + beta * (p(i) - omega * v(i))
      end do
      !$omp end parallel do
    end if

    ! ph = M^-1 p ;  v = A ph
    call Nat % Prec_Solve(ni, A, d(1:nt), d_inv(1:nt), ph(1:nt), p(1:nt), prec)
    call Grid % Exchange_Cells_Real(ph(-nb:ni))
    !$omp parallel do private(i, j) shared(v, ph, a_row, a_col, a_val)
    do i = 1, ni
      v(i) = 0.0
      do j = a_row(i), a_row(i+1)-1
        v(i) = v(i) + a_val(j) * ph(a_col(j))
      end do
    end do
    !$omp end parallel do

    rv = 0.0
    !$omp parallel do private(i) shared(rt, v) reduction(+ : rv)
    do i = 1, ni
      rv = rv + rt(i) * v(i)
    end do
    !$omp end parallel do
    call Global % Sum_Real(rv)
    if(rv .eq. 0.0) exit              ! breakdown
    alfa = rho / rv

    ! s = r - alfa v
    !$omp parallel do private(i) shared(s, r, v, alfa)
    do i = 1, ni
      s(i) = r(i) - alfa * v(i)
    end do
    !$omp end parallel do
    if(.not. present(norm)) then
      res = Nat % Normalized_Root_Mean_Square(ni, s(1:nt), A, x(1:nt))
    else
      res = Nat % Normalized_Root_Mean_Square(ni, s(1:nt), A, x(1:nt), norm)
    end if
    if(res < tol) then
      !$omp parallel do private(i) shared(x, ph, alfa)
      do i = 1, ni
        x(i) = x(i) + alfa * ph(i)
      end do
      !$omp end parallel do
      goto 1
    end if

    ! sh = M^-1 s ;  t = A sh
    call Nat % Prec_Solve(ni, A, d(1:nt), d_inv(1:nt), sh(1:nt), s(1:nt), prec)
    call Grid % Exchange_Cells_Real(sh(-nb:ni))
    !$omp parallel do private(i, j) shared(t, sh, a_row, a_col, a_val)
    do i = 1, ni
      t(i) = 0.0
      do j = a_row(i), a_row(i+1)-1
        t(i) = t(i) + a_val(j) * sh(a_col(j))
      end do
    end do
    !$omp end parallel do

    tt = 0.0
    ts = 0.0
    !$omp parallel do private(i) shared(t, s)  &
    !$omp reduction(+ : tt) reduction(+ : ts)
    do i = 1, ni
      tt = tt + t(i) * t(i)
      ts = ts + t(i) * s(i)
    end do
    !$omp end parallel do
    call Global % Sum_Real(tt)
    call Global % Sum_Real(ts)
    omega = 0.0
    if(tt .gt. 0.0) omega = ts / tt

    !$omp parallel do private(i) shared(x, r, ph, sh, s, t, alfa, omega)
    do i = 1, ni
      x(i) = x(i) + alfa * ph(i) + omega * sh(i)
      r(i) = s(i) - omega * t(i)
    end do
    !$omp end parallel do

    if(.not. present(norm)) then
      res = Nat % Normalized_Root_Mean_Square(ni, r(1:nt), A, x(1:nt))
    else
      res = Nat % Normalized_Root_Mean_Square(ni, r(1:nt), A, x(1:nt), norm)
    end if
    if(res < tol) goto 1
    if(omega .eq. 0.0) exit           ! stagnation

    rho_old = rho
  end do  ! iter
  iter = min(iter, miter)

  !----------------------------------!
  !   Exchange and restore scaling   !
  !----------------------------------!
1 continue
  call Grid % Exchange_Cells_Real(x(-nb:ni))
  !$omp parallel do private(i, j) shared(a_row, a_val, b, fn)
  do i = 1, nt
    do j = a_row(i), a_row(i+1)-1
      a_val(j) = a_val(j) / fn
    end do
    b(i) = b(i) / fn
  end do
  !$omp end parallel do

  fin_res = res
  niter   = iter

  call Work % Disconnect_Real_Cell(p, ph, r, v, sh, rt, d, d_inv)

  end subroutine
