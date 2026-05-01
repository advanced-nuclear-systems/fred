!==================================================================================================
! Main driver
!==================================================================================================
program main

   use, intrinsic :: iso_c_binding
   use FRED
   use globals
   use fsundials_core_mod            ! Access SUNDIALS core types, data structures, etc.
   use fida_mod                      ! Fortran interface to IDA
   use fnvector_serial_mod           ! Fortran interface to serial N_Vector
   use fsunmatrix_dense_mod          ! Fortran interface to dense SUNMatrix
   use fsunlinsol_dense_mod          ! Fortran interface to dense SUNLinearSolver
   use fsunnonlinsol_newton_mod      ! Fortran interface to Newton SUNNonlinearSolver
   use math                          ! jac_fd custom Jacobian (diagnostics)

   implicit none
   real(c_double) :: t, tout, tret(1), h(1)
   real(c_double) :: cpu_end_time
   integer(c_int) :: iout, retval, retvalr, nrtfn, i, j, rootsfound(2*maxz+maxtab), k

   integer(c_long) maxsteps
   integer(c_int) nnn,maxnef,maxcor

   type(N_Vector), pointer :: sunvec_y                ! sundials solution vector
   type(N_Vector), pointer :: sunvec_yp               ! sundials derivative vector
   type(N_Vector), pointer :: sunvec_av               ! sundials tolerance vector
   type(N_Vector), pointer :: sunvec_id               ! sundials variable-ID vector (for FIDACalcIC)
   type(N_Vector), pointer :: sunvec_ele              ! local error estimate vector  (verbosity>=2)
   type(N_Vector), pointer :: sunvec_ewt              ! error weight vector          (verbosity>=2)
   type(SUNMatrix), pointer :: sunmat_A               ! sundials matrix
   type(SUNLinearSolver), pointer :: sunlinsol_LS     ! sundials linear solver
   type(SUNNonLinearSolver), pointer :: sunnonlin_NLS ! sundials nonlinear solver
   type(c_ptr) :: ida_mem                             ! IDA memory
   type(c_ptr) :: sunctx                              ! SUNDIALS simulation context

   real(c_double) :: yval(maxeq), ypval(maxeq), avtol(maxeq), id_vals(maxeq)
   real(c_double) :: eleval(maxeq), ewtval(maxeq)     ! backing arrays for sunvec_ele / sunvec_ewt
   real(c_double) :: next_recommended_step(1)
   real(c_double) :: ele_wrms                         ! WRMS norm of local error estimate
   real(c_double) :: t_next_out                       ! next scheduled output time (IDA_ONE_STEP mode)
   integer(c_long) :: nni_total(1), netf_total(1)       ! cumulative nonlinear iters / error test fails
   integer(c_long) :: nni_prev, netf_prev, istep          ! previous values for delta output
   integer(c_int)  :: retval_solve                        ! FIDASolve return code (saved before diagnostic calls overwrite retval)
   logical          :: gap_event_fired                    ! true when at least one gstate changed in current root event
   character(len=16) :: nwt_str                           ! Newton result string for h-trial summary
   character(len=40) :: lte_str                           ! LTE result string for h-trial summary
   character*12 s_rst

   !  interface to IDASetJacFn (not wrapped by fida_mod; bind directly to the C symbol)
   interface
      integer(c_int) function IDASetJacFn(ida_mem, jac) bind(C, name='IDASetJacFn')
         use, intrinsic :: iso_c_binding
         type(c_ptr), value    :: ida_mem
         type(c_funptr), value :: jac
      end function IDASetJacFn
   end interface

   !  interface to IDAGetConsistentIC (not wrapped by fida_mod; bind directly to the C symbol)
   interface
      integer(c_int) function IDAGetConsistentIC(ida_mem, yy, yp) bind(C, name='IDAGetConsistentIC')
         use, intrinsic :: iso_c_binding
         use fsundials_core_mod
         type(c_ptr), value :: ida_mem
         type(N_Vector)     :: yy, yp
      end function IDAGetConsistentIC
   end interface

   !  interface to IDASetSuppressAlg (not wrapped by fida_mod; bind directly to the C symbol)
   interface
      integer(c_int) function IDASetSuppressAlg(ida_mem, suppressalg) bind(C, name='IDASetSuppressAlg')
         use, intrinsic :: iso_c_binding
         type(c_ptr), value :: ida_mem
         integer(c_int), value :: suppressalg
      end function IDASetSuppressAlg
   end interface

   retval = FSUNContext_Create(SUN_COMM_NULL, sunctx)

   !  read input file
   call rdinp()

   if(init_mode .eq. INIT_FRESH)then
      print *, 'Fresh start: t0 = 0.0'
   !     set initial time
      t = 0.d0
   !     initialize vector of unknowns y
      call write_to_y(yval)
   !     initialize vector of time derivatives to zero (will be corrected by FIDACalcIC)
      do i = 1,neq
         ypval(i) = 0.0d0
      end do
   !     time step number
      nnn = 0
   else if(init_mode .eq. INIT_STATE_RESTART)then
      nnn = restart_step
      write(s_rst,'(i12.12)') nnn
      print *, 'Initializing transient from restart state rstfrd' // s_rst
   !     read y/yp from restart file, then reset time and output index for a new transient
      call rstfrd('read ',t,nnn,yval,ypval)
      t = 0.d0
      nnn = 0
      do i = 1,neq
         ypval(i) = 0.0d0
      end do
   else if(init_mode .eq. INIT_CONTINUE_RESTART)then
      nnn = restart_step
      write(s_rst,'(i12.12)') nnn
      print *, 'Continuing from restart file rstfrd' // s_rst
   !     read initial time, restart time step number nnn, vector of unknowns y, and vector of time derivatives yp from rstfrd
      call rstfrd('read ',t,nnn,yval,ypval)
   else
      print *, 'ERROR: unknown INIT_MODE = ', init_mode
      stop
   end if

   !  set vector of absolute tolerances avtol
   call abs_err(avtol)

   !  create serial vectors
   sunvec_y => FN_VMake_Serial(neq, yval, sunctx)
   if (.not. associated(sunvec_y)) then
      print *, 'ERROR: sunvec = NULL'
      stop
   end if

   sunvec_yp => FN_VMake_Serial(neq, ypval, sunctx)
   if (.not. associated(sunvec_yp)) then
      print *, 'ERROR: sunvec = NULL'
      stop
   end if

   sunvec_av => FN_VMake_Serial(neq, avtol, sunctx)
   if (.not. associated(sunvec_av)) then
      print *, 'ERROR: sunvec = NULL'
      stop
   end if

   !  Call FIDACreate and FIDAInit to initialize IDA memory
   ida_mem = FIDACreate(sunctx)
   if (.not. c_associated(ida_mem)) then
      print *, 'ERROR: ida_mem = NULL'
      stop
   end if

   !  Provides required problem and solution specifications, allocates internal memory, and initializes idas
   retval = FIDAInit(ida_mem, c_funloc(residuals), t, sunvec_y, sunvec_yp)
   if (retval /= 0) then
      print *, 'Error in FIDAInit, retval = ', retval
      stop
   end if

   !  Call FIDASVtolerances to set tolerances
   retval = FIDASVtolerances(ida_mem, rtol, sunvec_av)
   if (retval /= 0) then
      print *, 'Error in FIDASVtolerances, retval = ', retval
      stop
   end if

   !  Create dense SUNMatrix for use in linear solvers
   sunmat_A => FSUNDenseMatrix(neq, neq, sunctx)
   if (.not. associated(sunmat_A)) then
      print *, 'ERROR: sunmat = NULL'
      stop
   end if

   !  Create dense SUNLinearSolver object
   sunlinsol_LS => FSUNLinSol_Dense(sunvec_y, sunmat_A, sunctx)
   if (.not. associated(sunlinsol_LS)) then
      print *, 'ERROR: sunlinsol = NULL'
      stop
   end if

   !  Attach the matrix and linear solver
   retval = FIDASetLinearSolver(ida_mem, sunlinsol_LS, sunmat_A);
   if (retval /= 0) then
      print *, 'Error in FIDASetLinearSolver, retval = ', retval
      stop
   end if

   !  Register custom FD Jacobian so in_jac_eval flag is set during perturbation calls
   retval = IDASetJacFn(ida_mem, c_funloc(jac_fd))
   if (retval /= 0) then
      print *, 'Error in IDASetJacFn, retval = ', retval
      stop
   end if

   !  Create Newton SUNNonlinearSolver object. IDA uses a Newton SUNNonlinearSolver by default, so it is not necessary
   !  to create it and attach it. It is done here solely for demonstration purposes.
   sunnonlin_NLS => FSUNNonlinSol_Newton(sunvec_y, sunctx)
   if (.not. associated(sunnonlin_NLS)) then
      print *, 'ERROR: sunnonlinsol = NULL'
      stop
   end if

   !  Attach the nonlinear solver
   retval = FIDASetNonlinearSolver(ida_mem, sunnonlin_NLS)
   if (retval /= 0) then
      print *, 'Error in FIDASetNonlinearSolver, retval = ', retval
      stop
   end if

   !  Set initial time step
   retval = FIDASetInitStep(ida_mem, 1.0d0)
   if (retval /= 0) then
      print *, 'Error in FIDASetInitStep, retval = ', retval
      stop
   end if

   !  Call FIDARootInit to specify the root function with nzz components
   retval = FIDARootInit(ida_mem, nzz + ntfix, c_funloc(root))
   if (retval /= 0) then
      print *, 'Error in FIDARootInit, retval = ', retval, '; halting'
      stop
   end if

   maxsteps = maxsteps_ida  ! User-configurable, default (500)
   retval = FIDASetMaxNumSteps(ida_mem, maxsteps)
   maxnef = maxnef_ida ! User-configurable, default (10)
   retval = FIDASetMaxErrTestFails(ida_mem, maxnef)
   maxcor = maxcor_ida ! User-configurable, default (4)
   retval = FIDASetMaxNonlinIters(ida_mem, maxcor)
   !
   !  set maximum timestep
   retval = FIDASetMaxStep(ida_mem, hmax)

   !  For fresh starts, compute a consistent initial derivative vector via FIDACalcIC.
   !  Setting ydot=0 is unphysical for ODE variables; FIDACalcIC solves the DAE for
   !  the algebraic variables and their consistent derivatives given the differential
   !  variables set by write_to_y. see FRED.90 set_id_vector(id) to set "one-hot" encoding for variable types.
   !
   !  FIDACalcIC = Fortran Interface to IDA Calculate Initial Conditions.
   !  Part of the SUNDIALS (SUite of Nonlinear and DIfferential/ALgebraic equation Solvers)
   !  library, Lawrence Livermore National Laboratory.
   !
   !  The mode IDA_YA_YDP_INIT fixes the differential components of y (those with id=1)
   !  and solves for the algebraic components y_a and the full derivative vector yd = dy/dt
   !  such that the DAE residual is satisfied at t=0:
   !
   !    F( t0, y(t0), yd(t0) ) = 0
   !
   !  where the solution vector is partitioned as:
   !
   !    y  = [ y_d  |  y_a ]^T         (variables whos derivatives are needed| variables whose derivatives are not needed)
   !    yd = [ yd_d |  0   ]^T         (yd_a = 0 by definition; no time derivative)
   !
   !  For each ODE component (id=1.0) such as temperature T_i or burnup bup_j, the
   !  consistent derivative satisfies, e.g. for the heat equation:
   !
   !    r_T : rho*c_p * dT_i/dt - q_v*A_i + sum_k ( q_flux_k * P_k ) = 0
   !       => dT_i/dt = [ q_v*A_i - sum_k(q_flux_k*P_k) ] / (rho*c_p*A_i)
   !
   !  For each AE component (id=0.0) such as gap conductance h_gap or contact
   !  pressure p_fc, the constraint is simply:
   !
   !    r_AE : h(t0, y(t0)) = 0
   !
   !  Always set the id vector and suppress algebraic vars from the LTE test.
   !  IDASetSuppressAlg masks id=0 variables (algebraic) from the BDF error norm.
   !  Without this, ee_alg = (y_alg_corr - y_alg_pred)/h is O(1) at BDF1 —
   !  h-independent and >= 1 forever — so restarts always fail the LTE test.
   ! \coderef{eq_main_state_partition}
   call set_id_vector(id_vals)
   sunvec_id => FN_VMake_Serial(neq, id_vals, sunctx)
   if (.not. associated(sunvec_id)) then
      print *, 'ERROR: sunvec_id = NULL'
      stop
   end if
   retval = FIDASetId(ida_mem, sunvec_id)
   if (retval /= 0) then
      print *, 'Error in FIDASetId, retval = ', retval
      stop
   end if
   retval = IDASetSuppressAlg(ida_mem, 1_c_int)
   if (retval /= 0) then
      print *, 'Warning: IDASetSuppressAlg returned retval = ', retval
   end if

   if(init_mode .ne. INIT_CONTINUE_RESTART)then
      print *, 'Calculating initial derivative vector via FIDACalcIC...'
      ! \coderef{eq_main_dae_consistency}
      ! \coderef{eq_main_heat_balance_ic}
      retval = FIDACalcIC(ida_mem, IDA_YA_YDP_INIT, t + dtout)
      if (retval /= 0) then
         print *, 'Warning: FIDACalcIC returned retval = ', retval, &
                  '; proceeding (ydot may be inconsistent)'
      else
         print *, 'FIDACalcIC succeeded: initial derivative vector calculated.'
         call cpu_time(cpu_end_time)
         write(*,'(a,1pe14.6,a,1pe10.3,a)') &
              '  Initial time: t = ', t, ' s  |  CPU time (init): ', cpu_end_time, ' s'
      end if
   !     Copy the corrected y and yp from IDA internal memory back into yval/ypval.
   !     FIDACalcIC computes consistent ICs into its own internal N_Vectors; without
   !     this call the user arrays (and thus print_init_table) still see ypval=0.
      retval = IDAGetConsistentIC(ida_mem, sunvec_y, sunvec_yp)
      if (retval /= 0) then
         print *, 'Warning: IDAGetConsistentIC returned retval = ', retval
      end if
   end if
   call FN_VDestroy(sunvec_id)

   !  verbosity >= 3: print initial state table (y values and time derivatives)
   if(verbosity .ge. 3)then
      call print_init_table(yval, ypval)
   end if

   !  verbosity >= 2: create N_Vectors for per-step LTE diagnostics
   if(verbosity .ge. 2)then
      eleval = 0.0d0
      ewtval = 1.0d0
      sunvec_ele => FN_VMake_Serial(neq, eleval, sunctx)
      if(.not. associated(sunvec_ele))then
         print *, 'ERROR: sunvec_ele = NULL'
         stop
      end if
      sunvec_ewt => FN_VMake_Serial(neq, ewtval, sunctx)
      if(.not. associated(sunvec_ewt))then
         print *, 'ERROR: sunvec_ewt = NULL'
         stop
      end if
   end if

   iout = 0
   if(init_mode .ne. INIT_CONTINUE_RESTART)then
   !     save initial outfrd and rstfrd
      call outfrd(t,nnn)
      call rstfrd('write',t,nnn,yval,ypval)
   end if

   call cpu_time(cpu_start_time)   ! record start for elapsed CPU display in outfrd

   !    -----------------------------------------------------------------------
   !    Time loop: IDA_ONE_STEP mode (always).
   !    FIDASolve advances one internal step at a time.
   !    When verbosity >= 2 the LTE WRMS norm and h-trial summary are printed
   !    after every step.  A WRMS norm < 1 means the step was accepted; values
   !    well above 1 over consecutive steps indicate a stiff or ill-conditioned
   !    problem preventing convergence.
   !    Columns (verbosity>=2): step | t | h | LTE_wrms | dnni | dnetf
   !    -----------------------------------------------------------------------
   nni_prev  = 0_c_long
   netf_prev = 0_c_long
   istep     = 0_c_long
   t_next_out = t + dtout
   if(verbosity .ge. 2)then
      write(*,'(/,a)') '=== IDA internal step monitor (verbosity>=2) ==='
   end if
      do while(.true.)
        retval_solve = FIDASolve(ida_mem, tend+dtout, tret, sunvec_y, sunvec_yp, IDA_ONE_STEP)
        if(verbosity .ge. 2)then
   !          retrieve diagnostics regardless of success or failure so the row is
   !          always printed — this is especially useful when IDA_ERR_FAIL (-3) is
   !          returned: FIDAGetEstLocalErrors returns the LTE of the last attempted
   !          (rejected) step, and FIDAGetCurrentStep returns the h that was tried.
           retval = FIDAGetCurrentStep(ida_mem, h)
           retval = FIDAGetEstLocalErrors(ida_mem, sunvec_ele)
           retval = FIDAGetErrWeights(ida_mem, sunvec_ewt)
           retval = FIDAGetNumNonlinSolvIters(ida_mem, nni_total)
           retval = FIDAGetNumErrTestFails(ida_mem, netf_total)
   !          WRMS norm: sqrt( 1/neq * sum( (ele_k * ewt_k)^2 ) )
           ele_wrms = 0.0d0
           do k = 1, neq
              ele_wrms = ele_wrms + (eleval(k)*ewtval(k))**2
           end do
           ! \coderef{eq_main_wrms_lte_norm}
           ele_wrms = sqrt(ele_wrms / neq)
           istep = istep + 1_c_long
   !          print header immediately above its data row
           write(*,'(a8,5(1x,a14))') 'step','t','h','LTE_wrms','dnni','dnetf'
           write(*,'(i8,3(1x,1pe14.6),2(1x,i14))') &
                istep, tret(1), h(1), ele_wrms, &
                nni_total(1) - nni_prev, netf_total(1) - netf_prev
   !          h-trial summary: one row per attempted step size for this accepted step
           if(ntrial .gt. 0)then
              write(*,'(/,2x,a)') 'Summary of inner iterations'
              write(*,'(2x,a14,2x,a14,2x,a)') 'h-trial', 'Newton', 'LTE test (tol: 1.000E+00)'
              write(*,'(2x,a)') repeat('-',72)
              do i = 1, ntrial
                 if(trial_nwt_ok(i) .eq. 1)then
                    write(nwt_str,'("OK: ",i0,"/",i0)') trial_nwt_iter(i), trial_nwt_max(i)
                 else if(trial_nwt_iter(i) .eq. 0)then
                    nwt_str = 'Fail (LSETUP)'
                 else
                    write(nwt_str,'("Fail: ",i0,"/",i0)') trial_nwt_iter(i), trial_nwt_max(i)
                 end if
                 if(trial_lte_done(i) .eq. 1)then
                    if(trial_lte_pass(i) .eq. 1)then
                       write(lte_str,'("Pass -> LTE_wrms = ",1pe10.3," [OK]")') trial_lte_wrms(i)
                    else
                       write(lte_str,'("Fail (LTE_wrms: ",1pe10.3,")")') trial_lte_wrms(i)
                    end if
                 else
                    lte_str = '---'
                 end if
                 write(*,'(2x,1pe14.6,2x,a14,2x,a)') trial_h(i), adjustl(nwt_str), trim(lte_str)
              end do
              write(*,'(a)') ''
           end if
           nni_prev  = nni_total(1)
           netf_prev = netf_total(1)
        end if
   !       now act on retval_solve
        if(retval_solve .lt. 0)then
           print *, 'Error in FIDASolve, retval = ', retval_solve
           stop
        end if
   !       handle root events (gap closure/reopening)
        if(retval_solve .eq. IDA_ROOT_RETURN)then
           retval = FIDAGetRootInfo(ida_mem, rootsfound)
           if(retval < 0)then
              print *, 'Error in FIDAGetRootInfo, retval = ', retval
              stop
           end if
           gap_event_fired = .false.
           k = 0
           do j=1,nzz
              k = k + 1
              if(rootsfound(k) .eq. -1)then
                 write(*,*) 'Gap closed at axial layer ', j
                 gstate(j) = 'clos'
                 gap_event_fired = .true.
              else if(rootsfound(k) .eq. +1)then
                 write(*,*) 'Gap reopened at axial layer ', j
                 gstate(j) = 'open'
                 gap_event_fired = .true.
              end if
           end do
           if(gap_event_fired)then
              ! \coderef{eq_main_root_event_reinit}
              retval = FIDAReInit(ida_mem, tret(1), sunvec_y, sunvec_yp)
              if(retval /= 0)then
                 print *, 'Error in FIDAReInit after gap event, retval = ', retval
                 stop
              end if
              retval = FIDACalcIC(ida_mem, IDA_YA_YDP_INIT, tret(1) + dtout)
              if(retval /= 0)then
                 print *, 'Warning: FIDACalcIC after gap event returned retval = ', retval
              end if
              retval = IDAGetConsistentIC(ida_mem, sunvec_y, sunvec_yp)
              if(retval /= 0)then
                 print *, 'Warning: IDAGetConsistentIC after gap event returned retval = ', retval
              end if
           end if
        end if
   !       write output when we reach or pass a scheduled output time
        if(tret(1) .ge. t_next_out - 1.0d-12*dtout)then
           t = t_next_out
           nnn = nnn + 1
           call cpu_time(cpu_end_time)
           write(*,'(a,1pe14.6,a,f8.2,a,1pe10.3,a)') &
                't = ', t, ' s (', t/86400.0d0, ' d)  |  CPU: ', cpu_end_time - cpu_start_time, ' s'
           call outfrd(t,nnn)
           call rstfrd('write',t,nnn,yval,ypval)
           t_next_out = t_next_out + dtout
        end if
        t = tret(1)
        if(t .ge. tend - 1.0d-12*dtout) exit
      end do

   call cpu_time(cpu_end_time)
   write(*,'(/,a,1pe14.6,a,1pe14.6,a)') 'Run stopped because t = ', t, &
        ' is more than or equal to tend = ', tend, '.'
   write(*,'(a,1pe10.3,a)') 'Total elapsed CPU time: ', cpu_end_time - cpu_start_time, ' s'

   ! free memory
  if(verbosity .ge. 2)then
     call FN_VDestroy(sunvec_ele)
     call FN_VDestroy(sunvec_ewt)
  end if
  call FIDAFree(ida_mem)
  retval = FSUNNonlinSolFree(sunnonlin_NLS)
  retval = FSUNLinSolFree(sunlinsol_LS)
  call FSUNMatDestroy(sunmat_A)
  call FN_VDestroy(sunvec_y)
  call FN_VDestroy(sunvec_av)
  call FN_VDestroy(sunvec_yp)
  retval = FSUNContext_Free(sunctx)

end program main
