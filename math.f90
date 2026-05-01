!==================================================================================================
! math.f90 — numerical utilities for FRED
!
! Currently contains:
!   jac_fd   Custom finite-difference Jacobian supplied to IDA via IDASetJacFn.
!
! Why a custom Jacobian?
! ----------------------
! IDA's built-in FD Jacobian calls the user's residuals() function neq times
! per Jacobian build (one call per column, perturbing y(j) and yp(j)).  Those
! neq calls are indistinguishable from genuine Newton-correction residual
! evaluations and therefore drown the diagnostic output produced by the
! verbosity>=2 monitor in residuals().
!
! By providing jac_fd here, the FD perturbation loop sets the global flag
! in_jac_eval=1 before entering the loop and clears it afterwards.  Inside
! residuals(), the monitor block is guarded by `in_jac_eval .eq. 0`, so the
! neq perturbation calls are silently skipped and only the residual evaluations
! that correspond to genuine Newton corrections
!
!   J * delta_y = -F(t, y, yp)
!
! are printed.  This makes it straightforward to follow Newton convergence
! step-by-step without wading through thousands of FD rows.
!==================================================================================================
module math

   use, intrinsic :: iso_c_binding
   use fsundials_core_mod
   use fnvector_serial_mod
   use fsunmatrix_dense_mod
   use globals
   use FRED

   implicit none

contains

!--------------------------------------------------------------------------------------------------
! jac_fd — finite-difference Jacobian callback registered with IDASetJacFn.
!
! Signature matches IDALsJacFn (ida/ida_ls.h):
!   int (*IDALsJacFn)(sunrealtype t, sunrealtype c_j,
!                     N_Vector y, N_Vector yp, N_Vector r,
!                     SUNMatrix Jac, void *user_data,
!                     N_Vector tmp1, N_Vector tmp2, N_Vector tmp3)
!
! Algorithm:
!   1. Evaluate base residual  F0 = F(t, y, yp)          [in_jac_eval=0 → printed]
!   2. For j = 1 .. neq:
!        perturb y(j) by delta, yp(j) by cj*delta
!        evaluate F_j = F(t, y+delta_j, yp+cj*delta_j)   [in_jac_eval=1 → silent]
!        J(:,j) = (F_j - F0) / delta
!        restore y(j), yp(j)
!
! The perturbation size uses the classic Jacobi step  delta = sqrt(eps) * max(|y_j|, 1e-6),
! which balances truncation error and cancellation.
!--------------------------------------------------------------------------------------------------
   integer(c_int) function jac_fd(t, cj, sunvec_y, sunvec_yp, sunvec_r, &
                                   sunmat_J, user_data, tmp1, tmp2, tmp3) &
                            result(ierr) bind(C, name='jac_fd')

   implicit none

   real(c_double), value :: t, cj
   type(N_Vector)        :: sunvec_y, sunvec_yp, sunvec_r
   type(N_Vector)        :: tmp1, tmp2, tmp3
   type(SUNMatrix)       :: sunmat_J
   type(c_ptr), value    :: user_data

!  Local variables
   real(c_double), pointer :: yv(:), ypv(:), r_base(:), r_pert(:)
   type(c_ptr)             :: jdata_cptr
   real(c_double), pointer :: jdata(:)
   integer                 :: jcol
   real(c_double)          :: ysave, ypsave, delta
   integer(c_int)          :: idum
!  Jacobian singularity metric locals (verbosity>=3)
   real(c_double)          :: colnorm, colnorm_max, colnorm_min
   real(c_double)          :: diag_max, diag_min, dabs_jii
   integer                 :: ii, jmin_col, jmax_col, jmin_diag, jmax_diag

!  Interface to the C accessor that returns a pointer to the matrix storage.
!  SUNDenseMatrix stores columns contiguously: J(i,j) = jdata((j-1)*neq + i).
   interface
      function SUNDenseMatrix_Data(A) result(ptr) bind(C, name='SUNDenseMatrix_Data')
         use, intrinsic :: iso_c_binding
         use fsundials_core_mod
         type(SUNMatrix) :: A
         type(c_ptr)     :: ptr
      end function
   end interface

   yv     => FN_VGetArrayPointer(sunvec_y)
   ypv    => FN_VGetArrayPointer(sunvec_yp)
   r_base => FN_VGetArrayPointer(sunvec_r)  ! base residual written here by step 1
   r_pert => FN_VGetArrayPointer(tmp1)      ! perturbed residual written here by step 2

!  get pointer to column-major Jacobian storage (neq x neq)
   jdata_cptr = SUNDenseMatrix_Data(sunmat_J)
   call c_f_pointer(jdata_cptr, jdata, [int(neq,c_int)*int(neq,c_int)])

!  step 1: base residual — in_jac_eval=1 suppresses Newton monitor
!  (F(y) was already computed by IDA in sunvec_r before calling jac_fd)
   in_jac_eval = 1
   idum = residuals(t, sunvec_y, sunvec_yp, sunvec_r, user_data)
   if(idum .ne. 0)then; ierr = idum; return; end if

!  step 2: FD perturbation loop — in_jac_eval=1 already set above
   do jcol = 1, neq
      ysave  = yv(jcol)
      ypsave = ypv(jcol)
      delta  = dsqrt(epsilon(1.0d0)) * max(dabs(ysave), 1.0d-6)
      yv(jcol)  = ysave  + delta
      ypv(jcol) = ypsave + cj * delta
      idum = residuals(t, sunvec_y, sunvec_yp, tmp1, user_data)
      if(idum .ne. 0)then; in_jac_eval = 0; ierr = idum; return; end if
      jdata((jcol-1)*neq+1 : jcol*neq) = (r_pert - r_base) / delta
      yv(jcol)  = ysave
      ypv(jcol) = ypsave
   end do
   in_jac_eval = 0

!  verbosity>=3: print Jacobian singularity metrics after each build
   if(verbosity .ge. 3)then
!     column 2-norms: min col norm → variable with weakest coupling to residuals
      colnorm_max = 0.0d0
      colnorm_min = huge(1.0d0)
      jmin_col = 1; jmax_col = 1
      do jcol = 1, neq
         colnorm = 0.0d0
         do ii = 1, neq
            colnorm = colnorm + jdata((jcol-1)*neq+ii)**2
         end do
         colnorm = dsqrt(colnorm)
         if(colnorm .gt. colnorm_max)then; colnorm_max = colnorm; jmax_col = jcol; end if
         if(colnorm .lt. colnorm_min)then; colnorm_min = colnorm; jmin_col = jcol; end if
      end do
!     diagonal absolute values: min |J_ii| → pivoting issue / zero diagonal
      diag_max = 0.0d0
      diag_min = huge(1.0d0)
      jmin_diag = 1; jmax_diag = 1
      do jcol = 1, neq
         dabs_jii = dabs(jdata((jcol-1)*neq+jcol))
         if(dabs_jii .gt. diag_max)then; diag_max = dabs_jii; jmax_diag = jcol; end if
         if(dabs_jii .lt. diag_min)then; diag_min = dabs_jii; jmin_diag = jcol; end if
      end do
      write(*,'(a)') '-----------------------------------------------------------------'
      write(*,'(a)') 'Jacobian setup with FD'
      write(*,'(a)') 'J statistics:'
      write(*,'(a,1pe10.3,a,i6,a,1pe10.3,a,i6,a,1pe10.3)') &
           '  Jac col||: min=', colnorm_min, ' (col ', jmin_col, &
           ')  max=', colnorm_max, ' (col ', jmax_col, &
           ')  ratio=', colnorm_min/max(colnorm_max, 1.0d-300)
      write(*,'(a,1pe10.3,a,i6,a,1pe10.3,a,i6,a,1pe10.3)') &
           '  Jac |diag|: min=', diag_min, ' (col ', jmin_diag, &
           ')  max=', diag_max, ' (col ', jmax_diag, &
           ')  ratio=', diag_min/max(diag_max, 1.0d-300)
      write(*,'(a)') '-----------------------------------------------------------------'
      flush(6)
      jac_block_open = 1   ! signal C Newton code to close this block with Status line
   end if

   ierr = 0
   return

   end function jac_fd

end module math
