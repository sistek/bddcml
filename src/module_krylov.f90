    ! BDDCML - Multilevel BDDC
    ! 
    ! This program is a free software.
    ! You can redistribute it and/or modify it under the terms of 
    ! the GNU Lesser General Public License 
    ! as published by the Free Software Foundation, 
    ! either version 3 of the license, 
    ! or (at your option) any later version.
    ! 
    ! This program is distributed in the hope that it will be useful,
    ! but WITHOUT ANY WARRANTY; without even the implied warranty of
    ! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    ! GNU Lesser General Public License for more details
    ! <http://www.gnu.org/copyleft/lesser.html>.
    !________________________________________________________________

    module module_krylov
    ! module for some Krylov subspace iterative methods suitable for DD implementation
          use, intrinsic :: iso_fortran_env
    ! module for distributed Krylov data storage
          use module_krylov_types_def

          implicit none
    ! adjustable parameters ############################
    ! type of real variables
          integer,parameter,private :: kr = REAL64
    ! debugging 
          logical,parameter,private :: debug = .false.
    ! profiling 
          logical,private :: profile = .false.
    ! tolerance on relative difference in Ritz values
          real(kr),parameter,private :: tol_ritz_values = 1.e-6_kr
    ! should all the Ritz values be converged to the same precision? If not, only relative norm of the difference
    ! should be below the tolerance
          logical,parameter,private :: all_ritz_values_must_be_converged = .false.
    ! how to normalize the relative residual
          logical,parameter,private ::  stop_by_rhs = .true.
    ! compute actual residual for the check of numerical accuracy
          logical,parameter,private ::  compute_actual_residual = .false.
    ! reorthogonalize residual
          logical,parameter,private ::  reorthogonalize_residual = .true.
          integer,parameter,private ::  num_its_before_reorthogonalization = 1
    ! should GPUs be used for the Krylov methods?
          logical,parameter,private ::  krylov_use_gpus = .false.
    ! adjustable parameters ############################

    ! data necessary for recycling of Krylov subspace
          logical,private :: is_recycling_prepared = .false.
          integer,private                                        :: nactive_cols_recycling_basis = 0
          integer,private                                        :: lrecycling_basis = 0
          type(krylov_recycling_data_type), allocatable, private, target ::  recycling_basis(:) ! one per each local subdomain
          ! the above matrix should be diagonal, so for a well-conditioned basis, only its diagonal is needed
          integer ::              recycling_lvtw
          real(kr),allocatable :: recycling_vtw(:,:) ! array of the inverse of the diagonal of p'*A*p at interface 
          logical,private :: recycling_is_inverse_prepared = .false.

          ! controls whether Ritz vectors and values still require recomputing
          logical,private :: is_recycling_ritz_converged = .false.

          ! estimate of the effective maximal eigenvalue from the Lanczos process
          real(kr), private :: previous_eigmax_from_lanczos = 1._kr

          integer ::             lrecycling_L
          real(kr),allocatable :: recycling_L(:)

          integer ::             lrecycling_Gtilde1
          integer ::             lrecycling_Gtilde2
          real(kr),allocatable :: recycling_Gtilde(:,:)

          integer ::             lrecycling_YTGY
          real(kr),allocatable :: recycling_YTGY(:,:)
          integer ::             lrecycling_YTFY
          real(kr),allocatable :: recycling_YTFY(:,:)

          integer ::             lrecycling_delta1
          integer ::             lrecycling_delta2
          real(kr),allocatable :: recycling_delta(:,:)

          integer ::             lrecycling_scaling_of_basis
          real(kr),allocatable :: recycling_scaling_of_basis(:)

          integer ::             lrecycling_previous_eigvals
          real(kr),allocatable :: recycling_previous_eigvals(:)
          integer ::              ind_previous_eigvals = 0

          contains

    !******************************************************************************************************
          subroutine krylov_bddcpcg(comm_all,tol,maxit,ndecrmax, recycling, max_number_of_stored_vectors, &
                                    num_iter, converged_reason, cond, cond_all)
    !******************************************************************************************************
    ! subroutine realizing PCG algorithm with vectors distributed by subdomains

    ! module for preconditioner
          use module_levels
    ! dense linear algebra
          use module_densela
    ! Program name
          use module_utils

          implicit none
          
          include "mpif.h"

          ! parallel variables
          integer,intent(in) :: comm_all 

          ! limit on iterations
          integer,intent(in) :: maxit

          ! limit on iterations with increasing residual
          integer,intent(in) :: ndecrmax

          ! desired accuracy of relative residual
          real(kr),intent(in) :: tol

          ! should recycling of Krylov space be used?
          logical,intent(in) :: recycling 

          ! if recycling should be used, how many vectors of the Krylov basis do you want to store?
          integer,intent(in) :: max_number_of_stored_vectors

          ! resulting number of iterations
          integer,intent(out) :: num_iter

          ! convergence reason
          !  =  0 - converged relative residual
          !  = -1 - reached limit on number of iterations
          !  = -2 - reached limit on number of iterations with nondecreasing residual
          integer,intent(out) :: converged_reason

          ! estimated condition number - worst (maximum) over all right-hand
          ! sides when NRHS>1, so existing callers keep getting one sensible number
          real(kr),intent(out) :: cond

          ! estimated condition number for each right-hand side independently
          ! (optional - present only for callers that want the full per-RHS detail)
          real(kr),intent(out),optional :: cond_all(:)

          ! local vars
          character(*),parameter:: routine_name = 'KRYLOV_BDDCPCG'
          integer,parameter :: ilevel = 1

          ! data for storing actual PCG data
          integer ::                                  lpcg_data
          type (pcg_data_type), allocatable, target :: pcg_data(:)

          ! data for auxiliary manipulation with preconditioner and system matrix 
          integer ::                                     lcommon_krylov_data
          type (common_krylov_data_type), allocatable ::  common_krylov_data(:)

          integer :: myid
          integer :: nsub, nsub_loc
          integer :: isub_loc, i, j
          integer :: iter, ndecr
          integer :: lsoli, lp
          integer :: ndofis, nnodis

          ! number of right-hand sides batched together in this solve, and the
          ! per-RHS-column index/offset used throughout (NDOFIS is the per-column
          ! interface size; a column K occupies indices (K-1)*NDOFIS+1 : K*NDOFIS)
          integer :: nrhs_use, icol, offi

          ! PCG vars - one entry per right-hand side column (batched, no cross-column
          ! coupling: the recurrences below are mathematically NRHS_USE independent CG
          ! runs, only the expensive operator/preconditioner applies are batched)
          real(kr) :: normrhs2_loc_s, normrhs2_sub
          real(kr) :: normres2_loc_s, normres2_sub
          real(kr) :: normres2_act_loc_s, normres2_act_sub
          real(kr) :: rmp_loc_s, rmp_sub
          real(kr) :: pap_loc_s, pap_sub
          real(kr),allocatable :: normrhs(:), normrhs2(:), normrhs2_loc(:)
          real(kr),allocatable :: normres(:), normres0(:), normres2(:), normres2_loc(:)
          real(kr),allocatable :: normres_act(:), normres2_act(:), normres2_act_loc(:)
          real(kr),allocatable :: rmp(:), rmp_loc(:)
          real(kr),allocatable :: pap(:), pap_loc(:)
          real(kr),allocatable :: rmpold(:)
          real(kr),allocatable :: alpha(:), beta(:)
          real(kr),allocatable :: relres(:), relres_act(:)
          real(kr) :: lastres

          ! MPI vars
          integer :: ierr

          ! Condition number estimation - the Lanczos tridiagonal matrix is
          ! built independently per right-hand side (a cheap, small-size
          ! computation, unlike the batched operator/preconditioner applies),
          ! so DIAG/SUBDIAG carry a trailing column per RHS
          real(kr),allocatable :: diag(:,:)
          real(kr),allocatable :: subdiag(:,:)
          integer :: nw, ldiag, lsubdiag
          real(kr),allocatable :: eigmin(:), eigmax(:), cond_col(:)

          ! Recycling of Krylov spaces
          integer :: ibasis, jbasis
          integer :: ldvtw
          integer :: jbuffer, lstored
          integer ::              lvtb
          real(kr), allocatable :: vtb(:)
          real(kr), allocatable :: vtb_loc(:)
          real(kr) :: vtb_sub
          !integer ::              lvtw
          real(kr), allocatable :: vtw_loc(:,:)
          real(kr) :: vtw_sub
          integer ::              lvtv
          integer ::              ldvtv
          real(kr), allocatable :: vtv(:,:)
          real(kr), allocatable :: vtv_loc(:,:)
          real(kr) :: vtv_sub
          integer ::              lnu
          real(kr), allocatable :: nu(:)
          integer ::              laux
          real(kr), allocatable :: aux(:)
          integer ::              lauxmat1, lauxmat2
          real(kr), allocatable :: auxmat(:,:)
          !integer :: recycling_info

          ! LAPACK
          integer :: lapack_info
          integer :: incx, incy
          character(1) :: trans
          real(kr) :: lapack_alpha, lapack_beta

          ! time variables
          real(kr) :: t_sm_apply, t_pc_apply
          real(kr) :: t_scalar_product
          real(kr) :: t_postproc
          real(kr) :: t_krylov_solve
          real(kr) :: t_recycling_projection

    !-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_start
          end if
    !-----profile

          ! orient in the communicator
          call MPI_COMM_RANK(comm_all,myid,ierr)

! initialize dense LA library
          if (krylov_use_gpus) then
             call densela_init(DENSELA_MAGMA, myid)
          end if

          ! prepare data and memory for PCG
          call levels_get_number_of_subdomains(ilevel,nsub,nsub_loc)
          call levels_get_nrhs(ilevel,nrhs_use)

          ! Krylov-subspace recycling is not yet generalized to independent
          ! per-RHS bases (a materially harder numerical problem than batching
          ! the operator/preconditioner applies) - refuse rather than silently
          ! compute something wrong. The Lanczos condition-number estimate,
          ! by contrast, IS computed independently per RHS below (cheap,
          ! small-size linear algebra, unlike the batched applies).
          if (recycling .and. nrhs_use.gt.1) then
             call error(routine_name,'Krylov-subspace recycling is not yet supported together with NRHS > 1.')
          end if

          if (present(cond_all)) then
             if (size(cond_all) .ne. nrhs_use) then
                call error(routine_name,'Size of COND_ALL does not match NRHS.')
             end if
          end if

          ! Prepare data for Lanczos estimation - one tridiagonal matrix per RHS
          ldiag    = maxit + 1
          lsubdiag = maxit
          allocate(diag(ldiag,nrhs_use))
          allocate(subdiag(lsubdiag,nrhs_use))
          diag(:,:) = 0._kr
          subdiag(:,:) = 0._kr
          allocate(eigmin(nrhs_use), eigmax(nrhs_use), cond_col(nrhs_use))

          allocate(normrhs(nrhs_use), normrhs2(nrhs_use), normrhs2_loc(nrhs_use))
          allocate(normres(nrhs_use), normres0(nrhs_use), normres2(nrhs_use), normres2_loc(nrhs_use))
          allocate(normres_act(nrhs_use), normres2_act(nrhs_use), normres2_act_loc(nrhs_use))
          allocate(rmp(nrhs_use), rmp_loc(nrhs_use))
          allocate(pap(nrhs_use), pap_loc(nrhs_use))
          allocate(rmpold(nrhs_use))
          allocate(alpha(nrhs_use), beta(nrhs_use))
          allocate(relres(nrhs_use), relres_act(nrhs_use))

          lcommon_krylov_data = nsub_loc
          allocate(common_krylov_data(lcommon_krylov_data))
          lpcg_data = nsub_loc
          allocate(pcg_data(lpcg_data))
          do isub_loc = 1,nsub_loc
             call levels_dd_get_interface_size(ilevel,isub_loc, ndofis, nnodis)
             pcg_data(isub_loc)%lsoli = ndofis*nrhs_use
             allocate(pcg_data(isub_loc)%soli(pcg_data(isub_loc)%lsoli))
             pcg_data(isub_loc)%lrhsi = ndofis*nrhs_use
             allocate(pcg_data(isub_loc)%rhsi(pcg_data(isub_loc)%lrhsi))
             pcg_data(isub_loc)%lresi = ndofis*nrhs_use
             allocate(pcg_data(isub_loc)%resi(pcg_data(isub_loc)%lresi))
             pcg_data(isub_loc)%lap   = ndofis*nrhs_use
             allocate(pcg_data(isub_loc)%ap(pcg_data(isub_loc)%lap))
             pcg_data(isub_loc)%lp    = ndofis*nrhs_use
             allocate(pcg_data(isub_loc)%p(pcg_data(isub_loc)%lp))
             pcg_data(isub_loc)%lz    = ndofis*nrhs_use
             allocate(pcg_data(isub_loc)%z(pcg_data(isub_loc)%lz))
          end do

          ! edits for recycling of Krylov space (NRHS_USE == 1 here, enforced above)
          if (recycling) then
             ! allocate when called first
             if (.not. is_recycling_prepared) then

                !recycling_lvtw = max_number_of_stored_vectors
                !allocate(recycling_vtw(recycling_lvtw,recycling_lvtw))

                lrecycling_basis = nsub_loc
                allocate(recycling_basis(lrecycling_basis))

                lrecycling_L = maxit
                allocate(recycling_L(lrecycling_L))

                !lrecycling_U1 = maxit + 1
                !lrecycling_U2 = maxit + 1
                !allocate(recycling_U(lrecycling_U1,lrecycling_U2))

                lrecycling_Gtilde1 = maxit + 1
                lrecycling_Gtilde2 = maxit + 1
                allocate(recycling_Gtilde(lrecycling_Gtilde1,lrecycling_Gtilde2))
                recycling_Gtilde = 0.

                lrecycling_delta1 = max_number_of_stored_vectors
                lrecycling_delta2 = maxit + 1
                allocate(recycling_delta(lrecycling_delta1,lrecycling_delta2))

                lrecycling_scaling_of_basis = maxit + 1
                allocate(recycling_scaling_of_basis(lrecycling_scaling_of_basis))

                ! prepare arrays to default value
                ! (third dimension is the RHS column - always 1 here since
                ! recycling is restricted to NRHS_USE==1, see the check above)
                do isub_loc = 1,nsub_loc
                   call levels_dd_get_interface_size(ilevel,isub_loc, ndofis, nnodis)

                   ! matrix of deflation basis V
                   recycling_basis(isub_loc)%lv1 = ndofis
                   recycling_basis(isub_loc)%lv2 = max_number_of_stored_vectors
                   recycling_basis(isub_loc)%lv3 = nrhs_use
                   allocate(recycling_basis(isub_loc)%v(recycling_basis(isub_loc)%lv1,recycling_basis(isub_loc)%lv2,&
                                                        recycling_basis(isub_loc)%lv3))
                   ! matrix of deflation basis W = A*V
                   recycling_basis(isub_loc)%lw1 = ndofis
                   recycling_basis(isub_loc)%lw2 = max_number_of_stored_vectors
                   recycling_basis(isub_loc)%lw3 = nrhs_use
                   allocate(recycling_basis(isub_loc)%w(recycling_basis(isub_loc)%lw1,recycling_basis(isub_loc)%lw2,&
                                                        recycling_basis(isub_loc)%lw3))

                   ! buffer matrix of search directions p
                   recycling_basis(isub_loc)%lp_buffer1 = ndofis
                   recycling_basis(isub_loc)%lp_buffer2 = max_number_of_stored_vectors
                   recycling_basis(isub_loc)%lp_buffer3 = nrhs_use
                   allocate(recycling_basis(isub_loc)%p_buffer(recycling_basis(isub_loc)%lp_buffer1,&
                                                               recycling_basis(isub_loc)%lp_buffer2,&
                                                               recycling_basis(isub_loc)%lp_buffer3))
                   ! buffer matrix of vectors A*p
                   recycling_basis(isub_loc)%lap_buffer1 = ndofis
                   recycling_basis(isub_loc)%lap_buffer2 = max_number_of_stored_vectors
                   recycling_basis(isub_loc)%lap_buffer3 = nrhs_use
                   allocate(recycling_basis(isub_loc)%ap_buffer(recycling_basis(isub_loc)%lap_buffer1,&
                                                                recycling_basis(isub_loc)%lap_buffer2,&
                                                                recycling_basis(isub_loc)%lap_buffer3))
                end do

                is_recycling_prepared = .true.
             else
                ! check the matching size
                if (lrecycling_basis.ne.nsub_loc) then
                   call error( routine_name, 'Size mismatch of array RECYCLING_BASIS' )
                end if
                recycling_L = 0.
                !recycling_U = 0.
                recycling_Gtilde = 0.
                recycling_delta = 0.
                recycling_scaling_of_basis = 0.
             end if
          end if

          ! prepare initial solution and right-hand side
          do isub_loc = 1,nsub_loc
             call levels_prepare_interface_initial_data(isub_loc,pcg_data(isub_loc)%soli,pcg_data(isub_loc)%lsoli,&
                                                                 pcg_data(isub_loc)%resi,pcg_data(isub_loc)%lresi)
             ! fix boundary conditions in residual to zero
             call levels_dd_fix_bc_interface_dual(ilevel,isub_loc,pcg_data(isub_loc)%resi,pcg_data(isub_loc)%lresi,nrhs_use)
          end do

          ! store the initial right-hand side in a separate array
          do isub_loc = 1,nsub_loc
             pcg_data(isub_loc)%rhsi = pcg_data(isub_loc)%resi
          end do

          ! compute norm of right-hand side
!-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_start
          end if
!-----profile
          do icol = 1,nrhs_use
             normrhs2_loc_s = 0._kr
             do isub_loc = 1,nsub_loc
                offi = (icol-1)*(pcg_data(isub_loc)%lresi/nrhs_use)
                call levels_dd_dotprod_local(ilevel,isub_loc,&
                                             pcg_data(isub_loc)%resi(offi+1:offi+pcg_data(isub_loc)%lresi/nrhs_use),&
                                             pcg_data(isub_loc)%lresi/nrhs_use, &
                                             pcg_data(isub_loc)%resi(offi+1:offi+pcg_data(isub_loc)%lresi/nrhs_use),&
                                             pcg_data(isub_loc)%lresi/nrhs_use, &
                                             normrhs2_sub)
                normrhs2_loc_s = normrhs2_loc_s + normrhs2_sub
             end do
             normrhs2_loc(icol) = normrhs2_loc_s
          end do
    !***************************************************************PARALLEL
          call MPI_ALLREDUCE(normrhs2_loc,normrhs2, nrhs_use, MPI_DOUBLE_PRECISION,&
                             MPI_SUM, comm_all, ierr) 
    !***************************************************************PARALLEL
!-----profile
          if (profile) then
             call time_end(t_scalar_product)
             if (myid.eq.0) then
                call time_print('scalar product',t_scalar_product)
             end if
          end if
!-----profile
          normrhs = sqrt(normrhs2)
          if (debug) then
             if (myid.eq.0) then
                call info(routine_name,'Max norm of the right-hand side over all RHS =',maxval(normrhs))
             end if
          end if

          ! Check of zero right-hand side => all zero solution
          if (all(normrhs.eq.0.0D0)) then
             if (myid.eq.0) then
                call warning(routine_name,'initial right-hand side zero => zero solution')
             end if
             return 
          end if


          ! get initial residual
          ! r_0 = g - A*u_0
          ! ap = A*u_0
          ! first set pointers to soli and ap
          do isub_loc = 1,nsub_loc
             common_krylov_data(isub_loc)%lvec_in  = pcg_data(isub_loc)%lsoli
             common_krylov_data(isub_loc)%vec_in  => pcg_data(isub_loc)%soli
             common_krylov_data(isub_loc)%lvec_out = pcg_data(isub_loc)%lap
             common_krylov_data(isub_loc)%vec_out => pcg_data(isub_loc)%ap
          end do
!-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_start
          end if
!-----profile
          call levels_sm_apply(common_krylov_data,lcommon_krylov_data)
!-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_end(t_sm_apply)
             if (myid.eq.0) then
                call time_print('application of system matrix',t_sm_apply)
             end if
          end if
!-----profile

!          ! step_optimal = u_0'*g / u_0' A u_0
!          ! u_0'*g
!          utg_loc = 0._kr
!          do isub_loc = 1,nsub_loc
!             call levels_dd_dotprod_local(ilevel,isub_loc,pcg_data(isub_loc)%soli,pcg_data(isub_loc)%lsoli, &
!                                          pcg_data(isub_loc)%resi,pcg_data(isub_loc)%lresi, &
!                                          utg_sub)
!             utg_loc = utg_loc + utg_sub
!          end do
!    !***************************************************************PARALLEL
!          call MPI_ALLREDUCE(utg_loc,utg, 1, MPI_DOUBLE_PRECISION,&
!                             MPI_SUM, comm_all, ierr) 
!    !***************************************************************PARALLEL
!
!          ! u_0' A u_0
!          utau_loc = 0._kr
!          do isub_loc = 1,nsub_loc
!             call levels_dd_dotprod_local(ilevel,isub_loc,pcg_data(isub_loc)%soli,pcg_data(isub_loc)%lsoli, &
!                                          pcg_data(isub_loc)%ap,pcg_data(isub_loc)%lap, &
!                                          utau_sub)
!             utau_loc = utau_loc + utau_sub
!          end do
!    !***************************************************************PARALLEL
!          call MPI_ALLREDUCE(utau_loc,utau, 1, MPI_DOUBLE_PRECISION,&
!                             MPI_SUM, comm_all, ierr) 
!    !***************************************************************PARALLEL
!          if (myid.eq.0) then
!             call info(routine_name,'Optimal size of initial solution: ',utg/utau)
!          end if

          ! multiply the initial solution by the optimal step size
          !if (abs(utau) > 0.) then
          !   do isub_loc = 1,nsub_loc
          !      pcg_data(isub_loc)%ap   = utg / utau * pcg_data(isub_loc)%ap
          !      pcg_data(isub_loc)%soli = utg / utau * pcg_data(isub_loc)%soli
          !   end do
          !end if

          do isub_loc = 1,nsub_loc
             ! fix boundary conditions in residual to zero
             call levels_dd_fix_bc_interface_dual(ilevel,isub_loc,pcg_data(isub_loc)%ap,pcg_data(isub_loc)%lap,nrhs_use)
          end do

          ! update residual
          ! r_0 = g - A*u_0
          do isub_loc = 1,nsub_loc
             ! fix boundary conditions in residual to zero
             do i = 1,pcg_data(isub_loc)%lresi
                pcg_data(isub_loc)%resi(i) = pcg_data(isub_loc)%resi(i) - pcg_data(isub_loc)%ap(i)
             end do
          end do

          ! compute norm of the initial residual
!-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_start
          end if
!-----profile
          do icol = 1,nrhs_use
             normres2_loc_s = 0._kr
             do isub_loc = 1,nsub_loc
                offi = (icol-1)*(pcg_data(isub_loc)%lresi/nrhs_use)
                call levels_dd_dotprod_local(ilevel,isub_loc,&
                                             pcg_data(isub_loc)%resi(offi+1:offi+pcg_data(isub_loc)%lresi/nrhs_use),&
                                             pcg_data(isub_loc)%lresi/nrhs_use, &
                                             pcg_data(isub_loc)%resi(offi+1:offi+pcg_data(isub_loc)%lresi/nrhs_use),&
                                             pcg_data(isub_loc)%lresi/nrhs_use, &
                                             normres2_sub)
                normres2_loc_s = normres2_loc_s + normres2_sub
             end do
             normres2_loc(icol) = normres2_loc_s
          end do
    !***************************************************************PARALLEL
          call MPI_ALLREDUCE(normres2_loc,normres2, nrhs_use, MPI_DOUBLE_PRECISION,&
                             MPI_SUM, comm_all, ierr) 
    !***************************************************************PARALLEL
!-----profile
          if (profile) then
             call time_end(t_scalar_product)
             if (myid.eq.0) then
                call time_print('scalar product',t_scalar_product)
             end if
          end if
!-----profile
          normres0 = sqrt(normres2)
          if (debug) then
             if (myid.eq.0) then
                call info(routine_name,'Max norm of the initial residual over all RHS =',maxval(normres0))
             end if
          end if

          ! Check of zero right-hand side => all zero solution
          if (all(normres0.eq.0.0D0)) then
             if (myid.eq.0) then
                call warning(routine_name,'initial residual zero => initial solution exact')
             end if
             return 
          end if

          if (recycling .and. nactive_cols_recycling_basis .gt. 0) then 

             ! TODO: for harmonic Ritz-values based basis, it can be obtained from YTFY
             ! check orthogonality of basis
             ! V'*W
             if (.not. recycling_is_inverse_prepared) then
                recycling_lvtw = nactive_cols_recycling_basis
                allocate(vtw_loc(recycling_lvtw,recycling_lvtw))
                vtw_loc = 0._kr
                if (allocated(recycling_vtw)) then
                   deallocate(recycling_vtw)
                   recycling_is_inverse_prepared = .false.
                end if
                allocate(recycling_vtw(recycling_lvtw,recycling_lvtw))

                do isub_loc = 1,nsub_loc
                   lauxmat1 = recycling_basis(isub_loc)%lw1
                   lauxmat2 = nactive_cols_recycling_basis
                   allocate(auxmat(lauxmat1,lauxmat2))
                   auxmat = recycling_basis(isub_loc)%w(:,1:nactive_cols_recycling_basis,1)
                   do j = 1,nactive_cols_recycling_basis
                      call levels_dd_weightsi_apply(1,isub_loc,auxmat(:,j),lauxmat1)
                   end do
                   vtw_loc = vtw_loc + matmul(transpose(recycling_basis(isub_loc)%v(:,1:nactive_cols_recycling_basis,1)), &
                                              auxmat(:,1:nactive_cols_recycling_basis))
                   deallocate(auxmat)
                !do ibasis = 1,nactive_cols_recycling_basis
                !   do jbasis = 1,nactive_cols_recycling_basis
                !      do isub_loc = 1,nsub_loc
                !         call levels_dd_dotprod_local(ilevel,isub_loc,&
                !                                      recycling_basis(isub_loc)%v(:,ibasis),recycling_basis(isub_loc)%lv1, &
                !                                      recycling_basis(isub_loc)%w(:,jbasis),recycling_basis(isub_loc)%lw1, &
                !                                      vtw_sub)
                !         vtw_loc(ibasis,jbasis) = vtw_loc(ibasis,jbasis) + vtw_sub
                !      end do
                !   end do
                !end do
                end do
    !***************************************************************PARALLEL
                call MPI_ALLREDUCE(vtw_loc,recycling_vtw, recycling_lvtw*recycling_lvtw, &
                                   MPI_DOUBLE_PRECISION, MPI_SUM, comm_all, ierr) 
    !***************************************************************PARALLEL
                deallocate(vtw_loc)

                if (myid.eq.0 .and. debug) then
                   write(*,*) 'V^T*W'
                   do i = 1,recycling_lvtw
                      write(*,'(1000e13.5)') (recycling_vtw(i,j), j = 1,recycling_lvtw)
                   end do
                   if (lrecycling_YTFY == recycling_lvtw) then
                     ! the YTFY matrix seems to be filled, compare it with VTW
                     write(*,*) 'V^T*W - Y^TFY'
                     do i = 1,recycling_lvtw
                        write(*,'(1000e13.5)') (recycling_vtw(i,j) - recycling_YTFY(i,j), j = 1,recycling_lvtw)
                     end do
                   end if
                end if
                call MPI_BARRIER(comm_all,ierr)

                ! Prepare Cholesky factorization of V'W to be used in deflation
                ldvtw = max(1,recycling_lvtw)
                call DPOTRF('U',recycling_lvtw,recycling_vtw,ldvtw,lapack_info)
                if (lapack_info /= 0) then 
                   call error(routine_name, 'Error in Cholesky factorization of VTW', lapack_info)
                end if
                recycling_is_inverse_prepared = .true.
             end if

             ! Initial projection of the right-hand side onto the Krylov basis
!-----profile
             if (profile) then
                call MPI_BARRIER(comm_all,ierr)
                call time_start
             end if
!-----profile
             ! project the right-hand side onto the stored Krylov space
             lvtb     = nactive_cols_recycling_basis
             allocate(vtb_loc(lvtb))
             vtb_loc = 0._kr
             allocate(vtb(lvtb))

             ! V'*b
             do isub_loc = 1,nsub_loc
                ! prepare the GPU matrices when the basis is final
                if (krylov_use_gpus .and. is_recycling_ritz_converged .and. .not. recycling_basis(isub_loc)%is_dv_prepared) then
                   call densela_copy_matrix_to_gpu(DENSELA_MAGMA, recycling_basis(isub_loc)%lv1, nactive_cols_recycling_basis, &
                                                   recycling_basis(isub_loc)%v(:,:,1), recycling_basis(isub_loc)%dv, &
                                                   recycling_basis(isub_loc)%lv1)
                   recycling_basis(isub_loc)%is_dv_prepared = .true.
                end if
                if (krylov_use_gpus .and. is_recycling_ritz_converged .and. .not. recycling_basis(isub_loc)%is_dw_prepared) then
                   call densela_copy_matrix_to_gpu(DENSELA_MAGMA, recycling_basis(isub_loc)%lw1, nactive_cols_recycling_basis, &
                                                   recycling_basis(isub_loc)%w(:,:,1), recycling_basis(isub_loc)%dw, &
                                                   recycling_basis(isub_loc)%lw1)
                   recycling_basis(isub_loc)%is_dw_prepared = .true.
                end if

                ! copy the vector to auxiliary value
                laux = pcg_data(isub_loc)%lresi
                allocate(aux(laux))
                aux = pcg_data(isub_loc)%resi
                ! apply the weight for partition of unity
                call levels_dd_weightsi_apply(1,isub_loc,aux,laux)
                
                !do ibasis = 1,nactive_cols_recycling_basis
                !   call levels_dd_dotprod_local(ilevel,isub_loc,&
                !                                recycling_basis(isub_loc)%v(:,ibasis),recycling_basis(isub_loc)%lv1, &
                !                                pcg_data(isub_loc)%resi,pcg_data(isub_loc)%lresi, &
                !                                vtb_sub)
                !   vtb_loc(ibasis) = vtb_loc(ibasis) + vtb_sub
                !end do
                !vtb_loc = vtb_loc + matmul(transpose(recycling_basis(isub_loc)%v(:,1:nactive_cols_recycling_basis)), aux)
                trans = 'T'
                lapack_alpha = 1._kr
                lapack_beta  = 1._kr
                incx  = 1
                incy  = 1
                if (recycling_basis(isub_loc)%is_dv_prepared) then
                   ! use the GPU version
                   call densela_gemv_matrix_on_gpu(DENSELA_MAGMA, trans, &
                                                   recycling_basis(isub_loc)%lv1, nactive_cols_recycling_basis, &
                                                   lapack_alpha, recycling_basis(isub_loc)%dv, recycling_basis(isub_loc)%lv1, &
                                                   aux, incx, lapack_beta, vtb_loc, incy)
                else
                   ! use the CPU version
                   call densela_gemv(DENSELA_LAPACK, trans, &
                                     recycling_basis(isub_loc)%lv1, nactive_cols_recycling_basis, &
                                     lapack_alpha, recycling_basis(isub_loc)%v(:,:,1), recycling_basis(isub_loc)%lv1, &
                                     aux, incx, lapack_beta, vtb_loc, incy)
                end if
                deallocate(aux)
             end do
    !***************************************************************PARALLEL
             call MPI_ALLREDUCE(vtb_loc,vtb, lvtb, MPI_DOUBLE_PRECISION,&
                                MPI_SUM, comm_all, ierr) 
    !***************************************************************PARALLEL
             deallocate(vtb_loc)

             ! inv(V'W)*V'*b
             !vtb(1:nactive_cols_recycling_basis) = vtb(1:nactive_cols_recycling_basis) &
             !                                    * recycling_idvtw(1:nactive_cols_recycling_basis)
             call recycling_solve_vtw(vtb,lvtb)

             ! update solution by projection
             ! u <- u + Pb = u + V*inv(D)*V'*b = u + V*IDIAG*V'
             do isub_loc = 1,nsub_loc
                ! u_P - projected part of solution
                !pcg_data(isub_loc)%z = matmul(recycling_basis(isub_loc)%v(:,1:nactive_cols_recycling_basis), &
                !                              vtb(1:nactive_cols_recycling_basis) )
                trans = 'N'
                lapack_alpha = 1._kr
                lapack_beta  = 0._kr
                incx  = 1
                incy  = 1
                if (recycling_basis(isub_loc)%is_dv_prepared) then
                   ! use the GPU version
                   call densela_gemv_matrix_on_gpu(DENSELA_MAGMA, trans, &
                                                   recycling_basis(isub_loc)%lv1, nactive_cols_recycling_basis, &
                                                   lapack_alpha, recycling_basis(isub_loc)%dv, recycling_basis(isub_loc)%lv1, &
                                                   vtb, incx, lapack_beta, pcg_data(isub_loc)%z, incy)
                else
                   ! use the CPU version
                   call densela_gemv(DENSELA_LAPACK, trans, &
                                     recycling_basis(isub_loc)%lv1, nactive_cols_recycling_basis, &
                                     lapack_alpha, recycling_basis(isub_loc)%v(:,:,1), recycling_basis(isub_loc)%lv1, &
                                     vtb, incx, lapack_beta, pcg_data(isub_loc)%z, incy)
                end if
                ! u_I <- u_I + u_P - projected part of solution
                pcg_data(isub_loc)%soli = pcg_data(isub_loc)%soli + pcg_data(isub_loc)%z
             end do

             deallocate(vtb)

             ! update residual
             ! r_0 = r_0 - A*u_P
             ! ap = A*u_0
             ! first set pointers to soli and ap
             do isub_loc = 1,nsub_loc
                common_krylov_data(isub_loc)%lvec_in  = pcg_data(isub_loc)%lz
                common_krylov_data(isub_loc)%vec_in  => pcg_data(isub_loc)%z
                common_krylov_data(isub_loc)%lvec_out = pcg_data(isub_loc)%lap
                common_krylov_data(isub_loc)%vec_out => pcg_data(isub_loc)%ap
             end do
             call levels_sm_apply(common_krylov_data,lcommon_krylov_data)

             ! update residual
             ! r_0 = g - A*u_P
             do isub_loc = 1,nsub_loc
                do i = 1,pcg_data(isub_loc)%lresi
                   pcg_data(isub_loc)%resi(i) = pcg_data(isub_loc)%resi(i) - pcg_data(isub_loc)%ap(i)
                end do
             end do
             ! fix boundary conditions in residual to zero
             do isub_loc = 1,nsub_loc
                call levels_dd_fix_bc_interface_dual(ilevel,isub_loc,pcg_data(isub_loc)%resi,pcg_data(isub_loc)%lresi)
             end do

             ! compute norm of right-hand side
             normres2_loc = 0._kr
             do isub_loc = 1,nsub_loc
                call levels_dd_dotprod_local(ilevel,isub_loc,pcg_data(isub_loc)%resi,pcg_data(isub_loc)%lresi, &
                                             pcg_data(isub_loc)%resi,pcg_data(isub_loc)%lresi, &
                                             normres2_sub)
                normres2_loc = normres2_loc + normres2_sub
             end do
    !***************************************************************PARALLEL
             call MPI_ALLREDUCE(normres2_loc,normres2, 1, MPI_DOUBLE_PRECISION,&
                                MPI_SUM, comm_all, ierr) 
    !***************************************************************PARALLEL
!-----profile
             if (profile) then
                call time_end(t_recycling_projection)
                if (myid.eq.0) then
                   call time_print('RHS projection onto existing Krylov basis',t_recycling_projection)
                end if
             end if
!-----profile
             normres = sqrt(normres2)
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,'Norm of the first residual =',normres(1))
                end if
             end if

          else 
             ! Without recycling, the residual is not updated.
             normres = normres0
          end if

          ! Evaluation of stopping criterion
          if (stop_by_rhs) then
             ! compute it as relative residual with respect to right-hand side
             relres = normres/normrhs
          else
             ! compute it as relative residual with respect to initial residual
             relres = normres/normres0
          end if
          if (all(relres.lt.tol)) then
             iter = 0
             if (myid.eq.0) then
                call info(routine_name,'Number of PCG iterations:',iter)
             end if
             num_iter = iter
             converged_reason = 0
             nw = 0
             goto 123
          end if

    ! Initial action of the preconditioner M on residual vector RESI
    ! M*resi => p
          if (debug) then
             if (myid.eq.0) then
                call info(routine_name,' Initial action of preconditioner')
             end if
          end if
          ! first set pointers to resi and p
          do isub_loc = 1,nsub_loc
             common_krylov_data(isub_loc)%lvec_in  = pcg_data(isub_loc)%lresi
             common_krylov_data(isub_loc)%vec_in  => pcg_data(isub_loc)%resi
             common_krylov_data(isub_loc)%lvec_out = pcg_data(isub_loc)%lp
             common_krylov_data(isub_loc)%vec_out => pcg_data(isub_loc)%p
          end do
!-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_start
          end if
!-----profile
          call levels_pc_apply(common_krylov_data,lcommon_krylov_data)
!-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_end(t_pc_apply)
             if (myid.eq.0) then
                call time_print('application of preconditioner',t_pc_apply)
             end if
          end if
!-----profile
          ! produced new p

          ! compute rmp = res'*M*res
          ! ||f||
!-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_start
          end if
!-----profile
          do icol = 1,nrhs_use
             rmp_loc_s = 0._kr
             do isub_loc = 1,nsub_loc
                offi = (icol-1)*(pcg_data(isub_loc)%lresi/nrhs_use)
                call levels_dd_dotprod_local(ilevel,isub_loc, &
                                             pcg_data(isub_loc)%resi(offi+1:offi+pcg_data(isub_loc)%lresi/nrhs_use), &
                                             pcg_data(isub_loc)%lresi/nrhs_use, &
                                             pcg_data(isub_loc)%p(offi+1:offi+pcg_data(isub_loc)%lp/nrhs_use), &
                                             pcg_data(isub_loc)%lp/nrhs_use, &
                                             rmp_sub)
                rmp_loc_s = rmp_loc_s + rmp_sub
             end do
             rmp_loc(icol) = rmp_loc_s
          end do
    !***************************************************************PARALLEL
          call MPI_ALLREDUCE(rmp_loc,rmp, nrhs_use, MPI_DOUBLE_PRECISION,          &
                             MPI_SUM, comm_all, ierr)
    !***************************************************************PARALLEL
!-----profile
          if (profile) then
             call time_end(t_scalar_product)
             if (myid.eq.0) then
                call time_print('scalar product',t_scalar_product)
             end if
          end if
!-----profile

    ! Control of positive definiteness of preconditioner matrix
          !if (rmp.le.0._kr) then
          !   if (myid.eq.0) then
          !      call warning(routine_name,'Preconditioner not positive definite!')
          !   end if
          !end if

          if (debug) then
             if (myid.eq.0) then
                call info(routine_name,'rmp initial =',maxval(rmp))
             end if
          end if
    
          ! prepare matrix for residual reorthogonalization
          if (recycling .and. reorthogonalize_residual) then
             ! V'*V
             lvtv     = nactive_cols_recycling_basis
             allocate(vtv_loc(lvtv,lvtv))
             vtv_loc = 0._kr
             allocate(vtv(lvtv,lvtv))

             do isub_loc = 1,nsub_loc
                lauxmat1 = recycling_basis(isub_loc)%lv1
                lauxmat2 = nactive_cols_recycling_basis
                allocate(auxmat(lauxmat1,lauxmat2))
                auxmat = recycling_basis(isub_loc)%v(:,1:nactive_cols_recycling_basis,1)
                do j = 1,nactive_cols_recycling_basis
                   call levels_dd_weightsi_apply(1,isub_loc,auxmat(:,j),lauxmat1)
                end do
                vtv_loc = vtv_loc + matmul(transpose(recycling_basis(isub_loc)%v(:,1:nactive_cols_recycling_basis,1)), &
                                           auxmat(:,1:nactive_cols_recycling_basis))
                deallocate(auxmat)
                !do ibasis = 1,nactive_cols_recycling_basis
                !   do jbasis = 1,nactive_cols_recycling_basis
                !      call levels_dd_dotprod_local(ilevel,isub_loc,&
                !                                      recycling_basis(isub_loc)%v(:,ibasis),recycling_basis(isub_loc)%lv1, &
                !                                      recycling_basis(isub_loc)%v(:,jbasis),recycling_basis(isub_loc)%lv1, &
                !                                      vtv_sub)
                !         vtv_loc(ibasis,jbasis) = vtv_loc(ibasis,jbasis) + vtv_sub
                !      end do
                !   end do
                ! end do
             end do
    !******************************************************PARALLEL
             call MPI_ALLREDUCE(vtv_loc,vtv, lvtv*lvtv, MPI_DOUBLE_PRECISION,&
                                MPI_SUM, comm_all, ierr) 
    !******************************************************PARALLEL
             deallocate(vtv_loc)

             ldvtv = max(1,lvtv)
             call DPOTRF('U',lvtv,vtv,ldvtv,lapack_info)
             if (lapack_info /= 0) then 
                call error(routine_name, 'Error in Cholesky factorization', lapack_info)
             end if

             !if (myid.eq.0) then
             !   write(*,*) 'V^T*V'
             !   do i = 1,lvtv
             !      write(*,'(1000f20.13)') (vtv(i,j), j = 1,lvtv)
             !   end do
             !end if
          end if

    ! Setting up the properties for decreasing residual
          ndecr   = 0
          lastres = 1.0D0
          relres  = 1.0D0
          jbuffer = 0

    !***********************************************************************
    !*************************MAIN LOOP OVER ITERATIONS*********************
    !***********************************************************************
          do iter = 1,maxit

             if (recycling .and. nactive_cols_recycling_basis.gt.0) then
                ! orthogonalize vector P with respect to the columns the stored Krylov space directions
                do isub_loc = 1,nsub_loc
                   common_krylov_data(isub_loc)%vec_in  => pcg_data(isub_loc)%p
                   common_krylov_data(isub_loc)%lvec_in =  pcg_data(isub_loc)%lp
                end do

                lnu = nactive_cols_recycling_basis
                allocate(nu(lnu))
                call krylov_orthogonalize_icgs( comm_all, common_krylov_data, lcommon_krylov_data, nu, lnu)
                !call krylov_orthogonalize_cgs( comm_all, common_krylov_data, lcommon_krylov_data, nu, lnu)
                !call krylov_orthogonalize_mgs( comm_all, common_krylov_data, lcommon_krylov_data)

                ! embed the nu into the delta matrix
                recycling_delta(1:nactive_cols_recycling_basis,iter) = nu
                deallocate(nu)
             end if

             ! check convergence
             if (all(relres.lt.tol)) then
                nw = iter-2
                num_iter = iter - 1
                if (myid.eq.0) then
                   call info(routine_name,'Number of PCG iterations:',num_iter)
                end if
                converged_reason = 0

                ! process the basis for recycling
                if (recycling) then
                   if (is_recycling_ritz_converged) then
                      if (myid.eq.0) then
                         call info(routine_name,'Harmonic Ritz values already converged, not recomputing the deflation basis.')
                      end if
                   else
                      if (myid.eq.0) then
                         call info(routine_name,'Harmonic Ritz values not converged, recomputing the deflation basis.')
                      end if
                      call recycling_process_basis(comm_all, jbuffer, common_krylov_data)
                   end if
                end if

                exit
             end if

             ! Check number of iterations
             if (iter.eq.maxit) then
                nw = iter-2
                if (myid.eq.0) then
                   call warning(routine_name,'Maximal number of iterations reached, precision not achieved.')
                end if
                num_iter = iter - 1 
                converged_reason = -1

                ! process the basis for recycling
                if (recycling) then
                   if (is_recycling_ritz_converged) then
                      if (myid.eq.0) then
                         call info(routine_name,'Harmonic Ritz values already converged, not recomputing the deflation basis.')
                      end if
                   else
                      if (myid.eq.0) then
                         call info(routine_name,'Harmonic Ritz values not converged, recomputing the deflation basis.')
                      end if
                      call recycling_process_basis(comm_all, jbuffer, common_krylov_data)
                   end if
                end if

                exit
             end if

             ! Check of decreasing of residual
             if (maxval(relres).lt.lastres) then
                ndecr = 0
             else
                ndecr = ndecr + 1
                if (ndecr.ge.ndecrmax) then
                   nw = iter-2
                   if (myid.eq.0) then
                      call warning(routine_name,'Residual did not decrease for maximal number of iterations:',ndecrmax)
                   end if
                   num_iter = iter - 1
                   converged_reason = -2

                   ! process the basis for recycling
                   if (recycling) then
                      if (is_recycling_ritz_converged) then
                         if (myid.eq.0) then
                            call info(routine_name,'Harmonic Ritz values already converged, not recomputing the deflation basis.')
                         end if
                      else
                         if (myid.eq.0) then
                            call info(routine_name,'Harmonic Ritz values not converged, recomputing the deflation basis.')
                         end if
                         call recycling_process_basis(comm_all, jbuffer, common_krylov_data)
                      end if
                   end if

                   exit
                end if
             end if
             lastres = maxval(relres)

             ! multiply by system matrix
             ! ap = A * p
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,' Action of system matrix')
                end if
             end if
             ! first set pointers to soli 
             do isub_loc = 1,nsub_loc
                common_krylov_data(isub_loc)%lvec_in  = pcg_data(isub_loc)%lp
                common_krylov_data(isub_loc)%vec_in  => pcg_data(isub_loc)%p
                common_krylov_data(isub_loc)%lvec_out = pcg_data(isub_loc)%lap
                common_krylov_data(isub_loc)%vec_out => pcg_data(isub_loc)%ap
             end do
!-----profile
             if (profile) then
                call MPI_BARRIER(comm_all,ierr)
                call time_start
             end if
!-----profile
             call levels_sm_apply(common_krylov_data,lcommon_krylov_data)
!-----profile
             if (profile) then
                call MPI_BARRIER(comm_all,ierr)
                call time_end(t_sm_apply)
                if (myid.eq.0) then
                   call time_print('application of system matrix',t_sm_apply)
                end if
             end if
!-----profile

             ! write ap
             !do isub_loc = 1,nsub_loc
             !   write(*,*) 'myid',myid,'ap', pcg_data(isub_loc)%ap(1:pcg_data(isub_loc)%lap) 
             !end do

             ! Scalar product of vectors of old search direction and ap - p*ap => pap
!-----profile
             if (profile) then
                call MPI_BARRIER(comm_all,ierr)
                call time_start
             end if
!-----profile
             do icol = 1,nrhs_use
                pap_loc_s = 0._kr
                do isub_loc = 1,nsub_loc
                   offi = (icol-1)*(pcg_data(isub_loc)%lp/nrhs_use)
                   call levels_dd_dotprod_local(ilevel,isub_loc, &
                                                pcg_data(isub_loc)%p(offi+1:offi+pcg_data(isub_loc)%lp/nrhs_use), &
                                                pcg_data(isub_loc)%lp/nrhs_use, &
                                                pcg_data(isub_loc)%ap(offi+1:offi+pcg_data(isub_loc)%lap/nrhs_use), &
                                                pcg_data(isub_loc)%lap/nrhs_use, &
                                                pap_sub)
                   pap_loc_s = pap_loc_s + pap_sub
                end do
                pap_loc(icol) = pap_loc_s
             end do
    !***************************************************************PARALLEL
             call MPI_ALLREDUCE(pap_loc,pap, nrhs_use, MPI_DOUBLE_PRECISION,          &
                                MPI_SUM, comm_all, ierr)
    !***************************************************************PARALLEL
!-----profile
             if (profile) then
                call time_end(t_scalar_product)
                if (myid.eq.0) then
                   call time_print('scalar product',t_scalar_product)
                end if
             end if
!-----profile

    ! Control of positive definiteness of system matrix
             if (any(pap.le.0._kr)) then
                if (myid.eq.0) then
                   call warning(routine_name,'System matrix not positive definite!')
                end if
             end if

             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,'pap =',maxval(pap))
                end if
             end if

             if (recycling) then
                if (max_number_of_stored_vectors == 0) then
                   call error(routine_name,'Having zero stored vectors with recycling is not allowed.')
                end if

                !if (nactive_cols_recycling_basis .le.  max_number_of_stored_vectors ) then

                ! if there is no room for storing a new vector, move the basis forward to fit the latest vector
                !if (nactive_cols_recycling_basis .eq. max_number_of_stored_vectors ) then
                !   lstored = max_number_of_stored_vectors - 1
                !   do isub_loc = 1,nsub_loc
                !      recycling_basis(isub_loc)%v(:,1:lstored) = recycling_basis(isub_loc)%v(:,2:lstored+1)
                !      recycling_basis(isub_loc)%w(:,1:lstored) = recycling_basis(isub_loc)%w(:,2:lstored+1)
                !   end do
                !   recycling_idvtw(1:lstored) = recycling_idvtw(2:lstored+1)
                !   
                !   nactive_cols_recycling_basis = nactive_cols_recycling_basis - 1
                !end if

                ! scaling factor - make the basis vectors normalized
                recycling_scaling_of_basis(iter) = 1._kr / sqrt(pap(1))

                ! start from 1 for the current iterations
                jbuffer = min(iter,max_number_of_stored_vectors)

                ! if there is no room for storing a new vector, move the basis forward to fit the latest vector
                if (jbuffer .eq. max_number_of_stored_vectors ) then
                   lstored = max_number_of_stored_vectors - 1
                   do isub_loc = 1,nsub_loc
                      recycling_basis(isub_loc)%p_buffer(:,1:lstored,1)  = recycling_basis(isub_loc)%p_buffer(:,2:lstored+1,1)
                      recycling_basis(isub_loc)%ap_buffer(:,1:lstored,1) = recycling_basis(isub_loc)%ap_buffer(:,2:lstored+1,1)
                   end do
                   !recycling_idvtw(1:lstored) = recycling_idvtw(2:lstored+1)
                end if
                do isub_loc = 1,nsub_loc
                   recycling_basis(isub_loc)%p_buffer(:,jbuffer,1)  = recycling_scaling_of_basis(iter) * pcg_data(isub_loc)%p(:)
                   recycling_basis(isub_loc)%ap_buffer(:,jbuffer,1) = recycling_scaling_of_basis(iter) * pcg_data(isub_loc)%ap(:)
                end do
                ! IDIAG <- [ IDIAG 1./p'Ap ]
                !recycling_idvtw(jcol) = 1._kr / pap
                !recycling_idvtw(jcol) = 1._kr 

                !nactive_cols_recycling_basis = nactive_cols_recycling_basis + 1

                ! update the V'*W matrix and its factors
                !lvtw     = nactive_cols_recycling_basis
                !allocate(vtw_loc(lvtw,lvtw))
                !vtw_loc = 0._kr
                !do ibasis = 1,nactive_cols_recycling_basis
                !   do jbasis = 1,nactive_cols_recycling_basis
                !      do isub_loc = 1,nsub_loc
                !         call levels_dd_dotprod_local(ilevel,isub_loc,&
                !                                      recycling_basis(isub_loc)%v(:,ibasis),recycling_basis(isub_loc)%lv1, &
                !                                      recycling_basis(isub_loc)%w(:,jbasis),recycling_basis(isub_loc)%lw1, &
                !                                      vtw_sub)
                !         vtw_loc(ibasis,jbasis) = vtw_loc(ibasis,jbasis) + vtw_sub
                !      end do
                !   end do
                !end do
                !if (allocated(recycling_vtw)) then
                !   deallocate(recycling_vtw)
                !end if
                !allocate(recycling_vtw(lvtw,lvtw))
    !************************************************************PARALLEL
                !call MPI_ALLREDUCE(vtw_loc,recycling_vtw, lvtw*lvtw, MPI_DOUBLE_PRECISION,&
                !                   MPI_SUM, comm_all, ierr) 
    !************************************************************PARALLEL
                !deallocate(vtw_loc)

                !if (myid.eq.0) then
                !   write(*,*) 'V^T*W'
                !   do i = 1,lvtw
                !      write(*,'(1000f20.13)') (recycling_vtw(i,j), j = 1,lvtw)
                !   end do
                !end if

                ! prepare factors
                !if (allocated(recycling_ipiv)) then
                !   deallocate(recycling_ipiv)
                !end if
                !allocate(recycling_ipiv(lvtw))
                !call DGETRF( lvtw, lvtw, recycling_vtw, lvtw, recycling_ipiv, recycling_info )
                !recycling_is_inverse_prepared = .true.

             end if

             ! Determination of step lenght ALPHA
             alpha = rmp/pap

             ! Correction of solution vector SOLI and residual vector RES
             ! u   = u   + alpha*p
             ! res = res - alpha*ap
             do isub_loc = 1,nsub_loc
                lsoli = pcg_data(isub_loc)%lsoli / nrhs_use
                do icol = 1,nrhs_use
                   offi = (icol-1)*lsoli
                   do i = 1,lsoli
                      pcg_data(isub_loc)%soli(offi+i) = pcg_data(isub_loc)%soli(offi+i) + alpha(icol) * pcg_data(isub_loc)%p(offi+i)
                      pcg_data(isub_loc)%resi(offi+i) = pcg_data(isub_loc)%resi(offi+i) - alpha(icol) * pcg_data(isub_loc)%ap(offi+i)
                   end do
                end do
             end do

             ! reorthogonalization of the residual (Saad et al. 2000 (7.1)) if relative residual increases
             ! or every selected iteration
             if (recycling .and. reorthogonalize_residual .and. &
                 (ndecr > 0 .or. mod(iter,num_its_before_reorthogonalization) == 0) ) then
                do isub_loc = 1,nsub_loc
                   common_krylov_data(isub_loc)%lvec_in =  pcg_data(isub_loc)%lresi
                   common_krylov_data(isub_loc)%vec_in  => pcg_data(isub_loc)%resi
                end do
                call krylov_reortho_residal(comm_all, vtv, lvtv, common_krylov_data,lcommon_krylov_data)
             end if 


             ! determine norm of the updated residual 
             ! normres = ||resi||
!-----profile
             if (profile) then
                call MPI_BARRIER(comm_all,ierr)
                call time_start
             end if
!-----profile
             do icol = 1,nrhs_use
                normres2_loc_s = 0._kr
                do isub_loc = 1,nsub_loc
                   offi = (icol-1)*(pcg_data(isub_loc)%lresi/nrhs_use)
                   call levels_dd_dotprod_local(ilevel,isub_loc, &
                                                pcg_data(isub_loc)%resi(offi+1:offi+pcg_data(isub_loc)%lresi/nrhs_use), &
                                                pcg_data(isub_loc)%lresi/nrhs_use, &
                                                pcg_data(isub_loc)%resi(offi+1:offi+pcg_data(isub_loc)%lresi/nrhs_use), &
                                                pcg_data(isub_loc)%lresi/nrhs_use, &
                                                normres2_sub)
                   normres2_loc_s = normres2_loc_s + normres2_sub
                end do
                normres2_loc(icol) = normres2_loc_s
             end do
    !***************************************************************PARALLEL
             call MPI_ALLREDUCE(normres2_loc,normres2, nrhs_use, MPI_DOUBLE_PRECISION, &
                                MPI_SUM, comm_all, ierr)
    !***************************************************************PARALLEL
!-----profile
             if (profile) then
                call time_end(t_scalar_product)
                if (myid.eq.0) then
                   call time_print('scalar product',t_scalar_product)
                end if
             end if
!-----profile
             normres = sqrt(normres2)
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,'max normres =',maxval(normres))
                end if
             end if

             ! Evaluation of stopping criterion
             if (stop_by_rhs) then
                ! compute it as relative residual with respect to right-hand side
                relres = normres/normrhs
             else
                ! compute it as relative residual with respect to initial residual
                relres = normres/normres0
             end if
             if (myid.eq.0) then
                call info (routine_name, 'iteration: ',iter)
                call info (routine_name, '          max relative residual: ',maxval(relres))
             end if

             ! determine norm of the actual residual
             ! r = b - A*u
             ! ap = A*u
             ! first set pointers to soli and ap
             if (compute_actual_residual) then
                do isub_loc = 1,nsub_loc
                   common_krylov_data(isub_loc)%lvec_in  = pcg_data(isub_loc)%lsoli
                   common_krylov_data(isub_loc)%vec_in  => pcg_data(isub_loc)%soli
                   common_krylov_data(isub_loc)%lvec_out = pcg_data(isub_loc)%lap
                   common_krylov_data(isub_loc)%vec_out => pcg_data(isub_loc)%ap
                end do
!-----profile
                if (profile) then
                   call MPI_BARRIER(comm_all,ierr)
                   call time_start
                end if
!-----profile
                call levels_sm_apply(common_krylov_data,lcommon_krylov_data)
!-----profile
                if (profile) then
                   call MPI_BARRIER(comm_all,ierr)
                   call time_end(t_sm_apply)
                   if (myid.eq.0) then
                      call time_print('application of system matrix',t_sm_apply)
                   end if
                end if
!-----profile

                ! fix boundary conditions in residual to zero
                do isub_loc = 1,nsub_loc
                   call levels_dd_fix_bc_interface_dual(ilevel,isub_loc,pcg_data(isub_loc)%ap,pcg_data(isub_loc)%lap,nrhs_use)
                end do

                ! compute residual
                ! r = b - A*u
                do isub_loc = 1,nsub_loc
                   do i = 1,pcg_data(isub_loc)%lz
                      pcg_data(isub_loc)%z(i) = pcg_data(isub_loc)%rhsi(i) - pcg_data(isub_loc)%ap(i)
                   end do
                end do

                ! compute norm of the actual residual
!-----profile
                if (profile) then
                   call MPI_BARRIER(comm_all,ierr)
                   call time_start
                end if
!-----profile
                do icol = 1,nrhs_use
                   normres2_act_loc_s = 0._kr
                   do isub_loc = 1,nsub_loc
                      offi = (icol-1)*(pcg_data(isub_loc)%lz/nrhs_use)
                      call levels_dd_dotprod_local(ilevel,isub_loc,&
                                                   pcg_data(isub_loc)%z(offi+1:offi+pcg_data(isub_loc)%lz/nrhs_use), &
                                                   pcg_data(isub_loc)%lz/nrhs_use, &
                                                   pcg_data(isub_loc)%z(offi+1:offi+pcg_data(isub_loc)%lz/nrhs_use), &
                                                   pcg_data(isub_loc)%lz/nrhs_use, &
                                                   normres2_act_sub)
                      normres2_act_loc_s = normres2_act_loc_s + normres2_act_sub
                   end do
                   normres2_act_loc(icol) = normres2_act_loc_s
                end do
    !***************************************************************PARALLEL
                call MPI_ALLREDUCE(normres2_act_loc,normres2_act, nrhs_use, MPI_DOUBLE_PRECISION,&
                                   MPI_SUM, comm_all, ierr)
!-----profile
                if (profile) then
                   call time_end(t_scalar_product)
                   if (myid.eq.0) then
                      call time_print('scalar product',t_scalar_product)
                   end if
                end if
!-----profile
                normres_act = sqrt(normres2_act)
                if (debug) then
                   if (myid.eq.0) then
                      call info(routine_name,'Max norm of the actual residual =',maxval(normres_act))
                   end if

                   ! Evaluation of stopping criterion
                   if (stop_by_rhs) then
                      ! compute it as relative residual with respect to right-hand side
                      relres_act = normres_act/normrhs
                   else
                      ! compute it as relative residual with respect to initial residual
                      relres_act = normres_act/normres0
                   end if
                   if (myid.eq.0) then
                      call info (routine_name, '          max relative actual residual: ',maxval(relres_act))
                   end if
                end if
             end if

    ! Action of the preconditioner M on residual vector RES 
    ! M*resi => z
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,' Action of preconditioner')
                end if
             end if
             ! first set pointers to resi and p
             do isub_loc = 1,nsub_loc
                common_krylov_data(isub_loc)%lvec_in  = pcg_data(isub_loc)%lresi
                common_krylov_data(isub_loc)%vec_in  => pcg_data(isub_loc)%resi
                common_krylov_data(isub_loc)%lvec_out = pcg_data(isub_loc)%lz
                common_krylov_data(isub_loc)%vec_out => pcg_data(isub_loc)%z
             end do
!-----profile
             if (profile) then
                call MPI_BARRIER(comm_all,ierr)
                call time_start
             end if
!-----profile
             call levels_pc_apply(common_krylov_data,lcommon_krylov_data)
!-----profile
             if (profile) then
                call MPI_BARRIER(comm_all,ierr)
                call time_end(t_pc_apply)
                if (myid.eq.0) then
                   call time_print('application of preconditioner',t_pc_apply)
                end if
             end if
!-----profile
             ! produced new z

             ! write z
             !do isub = 1,nsub
             !   if (pcg_data(isub)%is_mine) then
             !      write(*,*) 'myid',myid,'z', pcg_data(isub)%z(1:pcg_data(isub)%lz) 
             !   end if
             !end do

             ! shift generation of res'*M*res
             rmpold = rmp

             ! compute rmp = res'*M*res
             ! ||f||
!-----profile
             if (profile) then
                call MPI_BARRIER(comm_all,ierr)
                call time_start
             end if
!-----profile
             do icol = 1,nrhs_use
                rmp_loc_s = 0._kr
                do isub_loc = 1,nsub_loc
                   offi = (icol-1)*(pcg_data(isub_loc)%lresi/nrhs_use)
                   call levels_dd_dotprod_local(ilevel,isub_loc, &
                                                pcg_data(isub_loc)%resi(offi+1:offi+pcg_data(isub_loc)%lresi/nrhs_use), &
                                                pcg_data(isub_loc)%lresi/nrhs_use, &
                                                pcg_data(isub_loc)%z(offi+1:offi+pcg_data(isub_loc)%lz/nrhs_use), &
                                                pcg_data(isub_loc)%lz/nrhs_use, &
                                                rmp_sub)
                   rmp_loc_s = rmp_loc_s + rmp_sub
                end do
                rmp_loc(icol) = rmp_loc_s
             end do
    !***************************************************************PARALLEL
             call MPI_ALLREDUCE(rmp_loc,rmp, nrhs_use, MPI_DOUBLE_PRECISION,          &
                                MPI_SUM, comm_all, ierr)
    !***************************************************************PARALLEL
!-----profile
             if (profile) then
                call time_end(t_scalar_product)
                if (myid.eq.0) then
                   call time_print('scalar product',t_scalar_product)
                end if
             end if
!-----profile

             ! Check of positive definiteness of preconditioner matrix
             if (any(rmp.le.0._kr)) then
                if (myid.eq.0) then
                   call warning(routine_name,'Preconditioner not positive definite!')
                end if
             end if

             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,'rmp =',maxval(rmp))
                end if
             end if

             ! Determination of parameter BETA
             beta = rmp/rmpold

             ! Determination of new step direction P
             ! p = z + beta*p
             do isub_loc = 1,nsub_loc
                lp = pcg_data(isub_loc)%lp / nrhs_use
                do icol = 1,nrhs_use
                   offi = (icol-1)*lp
                   do i = 1,lp
                      pcg_data(isub_loc)%p(offi+i) = pcg_data(isub_loc)%z(offi+i) + beta(icol) * pcg_data(isub_loc)%p(offi+i)
                   end do
                end do
             end do

             ! Filling matrix for the Lanczos method - independently for each
             ! right-hand side (cheap, small-size linear algebra; unlike the
             ! batched operator/preconditioner applies, no batching needed here)
             do icol = 1,nrhs_use
                diag(iter,icol) = diag(iter,icol) + 1._kr/alpha(icol)
                diag(iter+1,icol) = beta(icol)/alpha(icol)
                if (beta(icol).ge.0._kr) then
                   subdiag(iter,icol) = -sqrt(beta(icol))/alpha(icol)
                else
                   subdiag(iter,icol) = 0._kr
                end if
             end do

             ! Filling matrix for the recycling - restricted to NRHS_USE==1
             ! (enforced above), use column 1 directly
             if (nrhs_use == 1) then
                ! Filling matrix for the recycling
                if (recycling) then
                   !recycling_U(iter,iter)   =  1._kr
                   !recycling_U(iter,iter+1) =  -beta
                   
                   ! Store just the diagonal of the L matrix (see Saad 2000). It has also a subdiagonal, which is 
                   ! the main diagonal with minus sign
                   recycling_L(iter)   =  1._kr/alpha(1) 

                   recycling_Gtilde(iter,iter)   =  pap(1)*(1._kr + beta(1))/alpha(1)
                   recycling_Gtilde(iter+1,iter) = -1._kr/alpha(1)
                   recycling_Gtilde(iter,iter+1) = -1._kr/alpha(1)
                   if (iter > 1) then
                      recycling_Gtilde(iter-1,iter) = recycling_Gtilde(iter-1,iter) * pap(1)
                      recycling_Gtilde(iter,iter-1) = recycling_Gtilde(iter,iter-1) * pap(1)
                   end if

                   ! correct scaling of the basis
                   recycling_Gtilde(iter,:) = recycling_Gtilde(iter,:) * recycling_scaling_of_basis(iter)
                   recycling_Gtilde(:,iter) = recycling_Gtilde(:,iter) * recycling_scaling_of_basis(iter)
                end if
             end if


          end do
    !*************************END OF MAIN LOOP OVER ITERATIONS**************
    123   continue

    ! Condition number estimation on root processor, if there are no NaNs -
    ! independently for each right-hand side (small, cheap eigenproblem of
    ! size ~NW, so looping over columns here is fine)
          if (nw.gt.0) then
             do icol = 1,nrhs_use
                call krylov_condsparse(myid,nw,diag(:,icol),nw,subdiag(:,icol),nw-1, eigmin(icol), eigmax(icol))
             end do
             cond_col = eigmax / eigmin
             ! for sequences of linear systems (used by the Chebyshev iteration only,
             ! which stays single-RHS - take the first right-hand side's estimate)
             previous_eigmax_from_lanczos = eigmax(1)
          else
             cond_col = 1._kr
             eigmin = 0._kr
             eigmax = 0._kr
          end if
          ! required scalar output: the worst (maximum) condition number over all RHS
          cond = maxval(cond_col)
          ! optional full per-RHS detail
          if (present(cond_all)) then
             cond_all = cond_col
          end if
          if (myid.eq.0) then
             call info(routine_name, '================================================')
             call info(routine_name, 'ESTIMATION OF CONDITION NUMBER BY LANCZOS METHOD')
             do icol = 1,nrhs_use
                call info(routine_name, 'RHS index: ', icol)
                call info(routine_name, '   Condition number cond = ',cond_col(icol))
                if (nw.gt.0) then
                   call info(routine_name, '   Minimal eigenvalue = ',eigmin(icol))
                   call info(routine_name, '   Maximal eigenvalue = ',eigmax(icol))
                end if
             end do
             call info(routine_name, '================================================')
          end if
          deallocate(diag)
          deallocate(subdiag)
          deallocate(eigmin, eigmax, cond_col)

          ! Postprocessing of solution - computing interior values
!-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_start
          end if
!-----profile
          ! first set pointers to soli
          do isub_loc = 1,nsub_loc
             common_krylov_data(isub_loc)%lvec_in  = pcg_data(isub_loc)%lsoli
             common_krylov_data(isub_loc)%vec_in  => pcg_data(isub_loc)%soli
          end do
          call levels_postprocess_solution(common_krylov_data,lcommon_krylov_data)
!-----profile
          if (profile) then
             call time_end(t_postproc)
             if (myid.eq.0) then
                call time_print('postprocessing of solution',t_postproc)
             end if
          end if
!-----profile

          ! Clear memory of PCG
          do isub_loc = 1,nsub_loc
             nullify(common_krylov_data(isub_loc)%vec_in)
             nullify(common_krylov_data(isub_loc)%vec_out)
          end do
          deallocate(common_krylov_data)
          do isub_loc = 1,nsub_loc
             deallocate(pcg_data(isub_loc)%soli)
             deallocate(pcg_data(isub_loc)%rhsi)
             deallocate(pcg_data(isub_loc)%resi)
             deallocate(pcg_data(isub_loc)%ap)
             deallocate(pcg_data(isub_loc)%p)
             deallocate(pcg_data(isub_loc)%z)
          end do
          deallocate(pcg_data)

    !-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_end(t_krylov_solve)
             if (myid.eq.0) then
                call time_print('solution by Krylov method',t_krylov_solve)
             end if
          end if
    !-----profile

          end subroutine

    !******************************************************************************************************
          subroutine krylov_bddcchebyshev(comm_all,tol,maxit,ndecrmax, recycling, max_number_of_stored_vectors, &
                                          eigmin_bound, eigmax_bound, &
                                          num_iter, converged_reason)
    !******************************************************************************************************
    ! subroutine realizing Chebyshev iteration with vectors distributed by subdomains

    ! module for preconditioner
          use module_levels
    ! dense linear algebra
          use module_densela
    ! Program name
          use module_utils

          implicit none
          
          include "mpif.h"

          ! parallel variables
          integer,intent(in) :: comm_all 

          ! limit on iterations
          integer,intent(in) :: maxit

          ! limit on iterations with increasing residual
          integer,intent(in) :: ndecrmax

          ! desired accuracy of relative residual
          real(kr),intent(in) :: tol

          ! should recycling of Krylov space be used?
          logical,intent(in) :: recycling 

          ! if recycling should be used, how many vectors of the Krylov basis do you want to store?
          integer,intent(in) :: max_number_of_stored_vectors

          ! bound of the smallest eigenvalue
          real(kr),intent(in) :: eigmin_bound

          ! bound of the largest eigenvalue
          real(kr),intent(in) :: eigmax_bound

          ! resulting number of iterations
          integer,intent(out) :: num_iter

          ! convergence reason
          !  =  0 - converged relative residual
          !  = -1 - reached limit on number of iterations
          !  = -2 - reached limit on number of iterations with nondecreasing residual
          integer,intent(out) :: converged_reason

          ! local vars
          character(*),parameter:: routine_name = 'KRYLOV_BDDCCHEBYSHEV'
          integer,parameter :: ilevel = 1

          ! data for storing actual data
          integer ::                                  lpcg_data
          type (pcg_data_type), allocatable, target :: pcg_data(:)

          ! data for auxiliary manipulation with preconditioner and system matrix 
          integer ::                                     lcommon_krylov_data
          type (common_krylov_data_type), allocatable ::  common_krylov_data(:)

          integer :: myid
          integer :: nsub, nsub_loc
          integer :: isub_loc, i, j
          integer :: iter, ndecr
          integer :: lsoli, lp
          integer :: ndofis, nnodis

          ! number of right-hand sides batched together in this solve (the
          ! Chebyshev recurrence coefficients ALPHA/DIAMETER/OMEGA/PSI below are
          ! purely a function of the (shared) spectral bounds and iteration
          ! number, so they stay scalar/shared; only the stopping criterion is
          ! evaluated independently per right-hand side)
          integer :: nrhs_use, icol, offi

          ! Chebyshev vars
          real(kr) :: normrhs2_loc_s, normrhs2_sub
          real(kr) :: normres2_loc_s, normres2_sub
          real(kr),allocatable :: normrhs(:), normrhs2(:), normrhs2_loc(:)
          real(kr),allocatable :: normres(:), normres0(:), normres2(:), normres2_loc(:)
          real(kr) :: alpha, diameter, omega, psi
          real(kr),allocatable :: relres(:)
          real(kr) :: lastres

          ! MPI vars
          integer :: ierr

          ! Recycling of Krylov spaces
          integer :: ibasis, jbasis
          integer :: ldvtw
          integer :: jbuffer
          integer ::              lvtb
          real(kr), allocatable :: vtb(:)
          real(kr), allocatable :: vtb_loc(:)
          real(kr) :: vtb_sub
          !integer ::              lvtw
          real(kr), allocatable :: vtw_loc(:,:)
          real(kr) :: vtw_sub
          integer ::              lvtv
          integer ::              ldvtv
          real(kr), allocatable :: vtv(:,:)
          real(kr), allocatable :: vtv_loc(:,:)
          real(kr) :: vtv_sub
          integer ::              lnu
          real(kr), allocatable :: nu(:)
          integer ::              laux
          real(kr), allocatable :: aux(:)
          !integer :: recycling_info

          ! LAPACK
          integer :: lapack_info
          integer :: incx, incy
          character(1) :: trans
          real(kr) :: lapack_alpha, lapack_beta

          ! time variables
          real(kr) :: t_sm_apply, t_pc_apply
          real(kr) :: t_postproc
          real(kr) :: t_scalar_product
          real(kr) :: t_krylov_solve
          real(kr) :: t_recycling_projection

    !-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_start
          end if
    !-----profile

          ! orient in the communicator
          call MPI_COMM_RANK(comm_all,myid,ierr)

! initialize dense LA library
          if (krylov_use_gpus) then
             call densela_init(DENSELA_MAGMA, myid)
          end if

          ! prepare data and memory for the Chebyshev iteration
          call levels_get_number_of_subdomains(ilevel,nsub,nsub_loc)
          call levels_get_nrhs(ilevel,nrhs_use)

          ! Krylov-subspace recycling is not generalized to independent
          ! per-RHS bases here either (see KRYLOV_BDDCPCG) - refuse rather
          ! than silently compute something wrong.
          if (recycling .and. nrhs_use.gt.1) then
             call error(routine_name,'Krylov-subspace recycling is not yet supported together with NRHS > 1.')
          end if

          allocate(normrhs(nrhs_use), normrhs2(nrhs_use), normrhs2_loc(nrhs_use))
          allocate(normres(nrhs_use), normres0(nrhs_use), normres2(nrhs_use), normres2_loc(nrhs_use))
          allocate(relres(nrhs_use))

          lcommon_krylov_data = nsub_loc
          allocate(common_krylov_data(lcommon_krylov_data))
          lpcg_data = nsub_loc
          allocate(pcg_data(lpcg_data))
          do isub_loc = 1,nsub_loc
             call levels_dd_get_interface_size(ilevel,isub_loc, ndofis, nnodis)
             pcg_data(isub_loc)%lsoli = ndofis*nrhs_use
             allocate(pcg_data(isub_loc)%soli(pcg_data(isub_loc)%lsoli))
             pcg_data(isub_loc)%lrhsi = ndofis*nrhs_use
             allocate(pcg_data(isub_loc)%rhsi(pcg_data(isub_loc)%lrhsi))
             pcg_data(isub_loc)%lresi = ndofis*nrhs_use
             allocate(pcg_data(isub_loc)%resi(pcg_data(isub_loc)%lresi))
             pcg_data(isub_loc)%lap   = ndofis*nrhs_use
             allocate(pcg_data(isub_loc)%ap(pcg_data(isub_loc)%lap))
             pcg_data(isub_loc)%lp    = ndofis*nrhs_use
             allocate(pcg_data(isub_loc)%p(pcg_data(isub_loc)%lp))
             pcg_data(isub_loc)%lz    = ndofis*nrhs_use
             allocate(pcg_data(isub_loc)%z(pcg_data(isub_loc)%lz))
          end do

          ! edits for recycling of Krylov space
          if (recycling) then
             ! allocate when called first
             if (.not. is_recycling_prepared) then

                !recycling_lvtw = max_number_of_stored_vectors
                !allocate(recycling_vtw(recycling_lvtw,recycling_lvtw))

                lrecycling_basis = nsub_loc
                allocate(recycling_basis(lrecycling_basis))

                lrecycling_L = maxit
                allocate(recycling_L(lrecycling_L))

                !lrecycling_U1 = maxit + 1
                !lrecycling_U2 = maxit + 1
                !allocate(recycling_U(lrecycling_U1,lrecycling_U2))

                lrecycling_Gtilde1 = maxit + 1
                lrecycling_Gtilde2 = maxit + 1
                allocate(recycling_Gtilde(lrecycling_Gtilde1,lrecycling_Gtilde2))
                recycling_Gtilde = 0.

                lrecycling_delta1 = max_number_of_stored_vectors
                lrecycling_delta2 = maxit + 1
                allocate(recycling_delta(lrecycling_delta1,lrecycling_delta2))

                lrecycling_scaling_of_basis = maxit + 1
                allocate(recycling_scaling_of_basis(lrecycling_scaling_of_basis))

                ! prepare arrays to default value
                ! (third dimension is the RHS column; this method does not
                ! support batched multi-RHS yet, so it is always 1)
                do isub_loc = 1,nsub_loc
                   call levels_dd_get_interface_size(ilevel,isub_loc, ndofis, nnodis)

                   ! matrix of deflation basis V
                   recycling_basis(isub_loc)%lv1 = ndofis
                   recycling_basis(isub_loc)%lv2 = max_number_of_stored_vectors
                   recycling_basis(isub_loc)%lv3 = nrhs_use
                   allocate(recycling_basis(isub_loc)%v(recycling_basis(isub_loc)%lv1,recycling_basis(isub_loc)%lv2,&
                                                        recycling_basis(isub_loc)%lv3))
                   ! matrix of deflation basis W = A*V
                   recycling_basis(isub_loc)%lw1 = ndofis
                   recycling_basis(isub_loc)%lw2 = max_number_of_stored_vectors
                   recycling_basis(isub_loc)%lw3 = nrhs_use
                   allocate(recycling_basis(isub_loc)%w(recycling_basis(isub_loc)%lw1,recycling_basis(isub_loc)%lw2,&
                                                        recycling_basis(isub_loc)%lw3))

                   ! buffer matrix of search directions p
                   recycling_basis(isub_loc)%lp_buffer1 = ndofis
                   recycling_basis(isub_loc)%lp_buffer2 = max_number_of_stored_vectors
                   recycling_basis(isub_loc)%lp_buffer3 = nrhs_use
                   allocate(recycling_basis(isub_loc)%p_buffer(recycling_basis(isub_loc)%lp_buffer1,&
                                                               recycling_basis(isub_loc)%lp_buffer2,&
                                                               recycling_basis(isub_loc)%lp_buffer3))
                   ! buffer matrix of vectors A*p
                   recycling_basis(isub_loc)%lap_buffer1 = ndofis
                   recycling_basis(isub_loc)%lap_buffer2 = max_number_of_stored_vectors
                   recycling_basis(isub_loc)%lap_buffer3 = nrhs_use
                   allocate(recycling_basis(isub_loc)%ap_buffer(recycling_basis(isub_loc)%lap_buffer1,&
                                                                recycling_basis(isub_loc)%lap_buffer2,&
                                                                recycling_basis(isub_loc)%lap_buffer3))
                end do

                is_recycling_prepared = .true.
             else
                ! check the matching size
                if (lrecycling_basis.ne.nsub_loc) then
                   call error( routine_name, 'Size mismatch of array RECYCLING_BASIS' )
                end if
                recycling_L = 0.
                !recycling_U = 0.
                recycling_Gtilde = 0.
                recycling_delta = 0.
                recycling_scaling_of_basis = 0.
             end if
          end if

          ! prepare initial solution and right-hand side
          do isub_loc = 1,nsub_loc
             call levels_prepare_interface_initial_data(isub_loc,pcg_data(isub_loc)%soli,pcg_data(isub_loc)%lsoli,&
                                                                 pcg_data(isub_loc)%resi,pcg_data(isub_loc)%lresi)
             ! fix boundary conditions in residual to zero
             call levels_dd_fix_bc_interface_dual(ilevel,isub_loc,pcg_data(isub_loc)%resi,pcg_data(isub_loc)%lresi,nrhs_use)
          end do

          ! store the initial right-hand side in a separate array
          do isub_loc = 1,nsub_loc
             pcg_data(isub_loc)%rhsi = pcg_data(isub_loc)%resi
          end do

          ! compute norm of right-hand side
!-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_start
          end if
!-----profile
          do icol = 1,nrhs_use
             normrhs2_loc_s = 0._kr
             do isub_loc = 1,nsub_loc
                offi = (icol-1)*(pcg_data(isub_loc)%lresi/nrhs_use)
                call levels_dd_dotprod_local(ilevel,isub_loc,&
                                             pcg_data(isub_loc)%resi(offi+1:offi+pcg_data(isub_loc)%lresi/nrhs_use),&
                                             pcg_data(isub_loc)%lresi/nrhs_use, &
                                             pcg_data(isub_loc)%resi(offi+1:offi+pcg_data(isub_loc)%lresi/nrhs_use),&
                                             pcg_data(isub_loc)%lresi/nrhs_use, &
                                             normrhs2_sub)
                normrhs2_loc_s = normrhs2_loc_s + normrhs2_sub
             end do
             normrhs2_loc(icol) = normrhs2_loc_s
          end do
    !***************************************************************PARALLEL
          call MPI_ALLREDUCE(normrhs2_loc,normrhs2, nrhs_use, MPI_DOUBLE_PRECISION,&
                             MPI_SUM, comm_all, ierr) 
    !***************************************************************PARALLEL
!-----profile
          if (profile) then
             call time_end(t_scalar_product)
             if (myid.eq.0) then
                call time_print('scalar product',t_scalar_product)
             end if
          end if
!-----profile
          normrhs = sqrt(normrhs2)
          if (debug) then
             if (myid.eq.0) then
                call info(routine_name,'Max norm of the right-hand side over all RHS =',maxval(normrhs))
             end if
          end if

          ! Check of zero right-hand side => all zero solution
          if (all(normrhs.eq.0.0D0)) then
             if (myid.eq.0) then
                call warning(routine_name,'initial right-hand side zero => zero solution')
             end if
             return 
          end if

          ! get initial residual
          ! r_0 = g - A*u_0
          ! ap = A*u_0
          ! first set pointers to soli and ap
          do isub_loc = 1,nsub_loc
             common_krylov_data(isub_loc)%lvec_in  = pcg_data(isub_loc)%lsoli
             common_krylov_data(isub_loc)%vec_in  => pcg_data(isub_loc)%soli
             common_krylov_data(isub_loc)%lvec_out = pcg_data(isub_loc)%lap
             common_krylov_data(isub_loc)%vec_out => pcg_data(isub_loc)%ap
          end do
!-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_start
          end if
!-----profile
          call levels_sm_apply(common_krylov_data,lcommon_krylov_data)
!-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_end(t_sm_apply)
             if (myid.eq.0) then
                call time_print('application of system matrix',t_sm_apply)
             end if
          end if
!-----profile

          do isub_loc = 1,nsub_loc
             ! fix boundary conditions in residual to zero
             call levels_dd_fix_bc_interface_dual(ilevel,isub_loc,pcg_data(isub_loc)%ap,pcg_data(isub_loc)%lap,nrhs_use)
          end do

          ! update residual
          ! r_0 = g - A*u_0
          do isub_loc = 1,nsub_loc
             ! fix boundary conditions in residual to zero
             do i = 1,pcg_data(isub_loc)%lresi
                pcg_data(isub_loc)%resi(i) = pcg_data(isub_loc)%resi(i) - pcg_data(isub_loc)%ap(i)
             end do
          end do

          ! compute norm of the initial residual
    !-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_start
          end if
    !-----profile
          do icol = 1,nrhs_use
             normres2_loc_s = 0._kr
             do isub_loc = 1,nsub_loc
                offi = (icol-1)*(pcg_data(isub_loc)%lresi/nrhs_use)
                call levels_dd_dotprod_local(ilevel,isub_loc,&
                                             pcg_data(isub_loc)%resi(offi+1:offi+pcg_data(isub_loc)%lresi/nrhs_use),&
                                             pcg_data(isub_loc)%lresi/nrhs_use, &
                                             pcg_data(isub_loc)%resi(offi+1:offi+pcg_data(isub_loc)%lresi/nrhs_use),&
                                             pcg_data(isub_loc)%lresi/nrhs_use, &
                                             normres2_sub)
                normres2_loc_s = normres2_loc_s + normres2_sub
             end do
             normres2_loc(icol) = normres2_loc_s
          end do
    !***************************************************************PARALLEL
          call MPI_ALLREDUCE(normres2_loc,normres2, nrhs_use, MPI_DOUBLE_PRECISION,&
                             MPI_SUM, comm_all, ierr) 
    !***************************************************************PARALLEL
    !-----profile
          if (profile) then
             call time_end(t_scalar_product)
             if (myid.eq.0) then
                call time_print('scalar product',t_scalar_product)
             end if
          end if
    !-----profile
          normres0 = sqrt(normres2)
          if (debug) then
             if (myid.eq.0) then
                call info(routine_name,'Max norm of the initial residual over all RHS =',maxval(normres0))
             end if
          end if

          ! Check of zero right-hand side => all zero solution
          if (all(normres0.eq.0.0D0)) then
             if (myid.eq.0) then
                call warning(routine_name,'initial residual zero => initial solution exact')
             end if
             return 
          end if

          if (recycling .and. nactive_cols_recycling_basis .gt. 0) then 

             ! TODO: for harmonic Ritz-values based basis, it can be obtained from YTFY
             ! check orthogonality of basis
             ! V'*W
             if (.not. recycling_is_inverse_prepared) then
                recycling_lvtw = nactive_cols_recycling_basis
                allocate(vtw_loc(recycling_lvtw,recycling_lvtw))
                vtw_loc = 0._kr
                if (allocated(recycling_vtw)) then
                   deallocate(recycling_vtw)
                   recycling_is_inverse_prepared = .false.
                end if
                allocate(recycling_vtw(recycling_lvtw,recycling_lvtw))
                do ibasis = 1,nactive_cols_recycling_basis
                   do jbasis = 1,nactive_cols_recycling_basis
                      do isub_loc = 1,nsub_loc
                         call levels_dd_dotprod_local(ilevel,isub_loc,&
                                                      recycling_basis(isub_loc)%v(:,ibasis,1),recycling_basis(isub_loc)%lv1, &
                                                      recycling_basis(isub_loc)%w(:,jbasis,1),recycling_basis(isub_loc)%lw1, &
                                                      vtw_sub)
                         vtw_loc(ibasis,jbasis) = vtw_loc(ibasis,jbasis) + vtw_sub
                      end do
                   end do
                end do
    !***************************************************************PARALLEL
                call MPI_ALLREDUCE(vtw_loc,recycling_vtw, recycling_lvtw*recycling_lvtw, &
                                   MPI_DOUBLE_PRECISION, MPI_SUM, comm_all, ierr) 
    !***************************************************************PARALLEL
                deallocate(vtw_loc)

                if (myid.eq.0 .and. debug) then
                   write(*,*) 'V^T*W'
                   do i = 1,recycling_lvtw
                      write(*,'(1000e13.5)') (recycling_vtw(i,j), j = 1,recycling_lvtw)
                   end do
                   if (lrecycling_YTFY == recycling_lvtw) then
                     ! the YTFY matrix seems to be filled, compare it with VTW
                     write(*,*) 'V^T*W - Y^TFY'
                     do i = 1,recycling_lvtw
                        write(*,'(1000e13.5)') (recycling_vtw(i,j) - recycling_YTFY(i,j), j = 1,recycling_lvtw)
                     end do
                   end if
                end if
                call MPI_BARRIER(comm_all,ierr)

                ! Prepare Cholesky factorization of V'W to be used in deflation
                ldvtw = max(1,recycling_lvtw)
                call DPOTRF('U',recycling_lvtw,recycling_vtw,ldvtw,lapack_info)
                if (lapack_info /= 0) then 
                   call error(routine_name, 'Error in Cholesky factorization of VTW', lapack_info)
                end if
                recycling_is_inverse_prepared = .true.
             end if

             ! Initial projection of the right-hand side onto the Krylov basis
!-----profile
             if (profile) then
                call MPI_BARRIER(comm_all,ierr)
                call time_start
             end if
!-----profile

             ! project the right-hand side onto the stored Krylov space
             lvtb     = nactive_cols_recycling_basis
             allocate(vtb_loc(lvtb))
             vtb_loc = 0._kr
             allocate(vtb(lvtb))

             ! V'*b
             do isub_loc = 1,nsub_loc
                ! prepare the GPU matrices when the basis is final
                if (krylov_use_gpus .and. is_recycling_ritz_converged .and. .not. recycling_basis(isub_loc)%is_dv_prepared) then
                   call densela_copy_matrix_to_gpu(DENSELA_MAGMA, recycling_basis(isub_loc)%lv1, nactive_cols_recycling_basis, &
                                                   recycling_basis(isub_loc)%v, recycling_basis(isub_loc)%dv, &
                                                   recycling_basis(isub_loc)%lv1)
                   recycling_basis(isub_loc)%is_dv_prepared = .true.
                end if
                if (krylov_use_gpus .and. is_recycling_ritz_converged .and. .not. recycling_basis(isub_loc)%is_dw_prepared) then
                   call densela_copy_matrix_to_gpu(DENSELA_MAGMA, recycling_basis(isub_loc)%lw1, nactive_cols_recycling_basis, &
                                                   recycling_basis(isub_loc)%w, recycling_basis(isub_loc)%dw, &
                                                   recycling_basis(isub_loc)%lw1)
                   recycling_basis(isub_loc)%is_dw_prepared = .true.
                end if

                ! copy the vector to auxiliary value
                laux = pcg_data(isub_loc)%lresi
                allocate(aux(laux))
                aux = pcg_data(isub_loc)%resi
                ! apply the weight for partition of unity
                call levels_dd_weightsi_apply(1,isub_loc,aux,laux)
                
                !do ibasis = 1,nactive_cols_recycling_basis
                !   call levels_dd_dotprod_local(ilevel,isub_loc,&
                !                                recycling_basis(isub_loc)%v(:,ibasis),recycling_basis(isub_loc)%lv1, &
                !                                pcg_data(isub_loc)%resi,pcg_data(isub_loc)%lresi, &
                !                                vtb_sub)
                !   vtb_loc(ibasis) = vtb_loc(ibasis) + vtb_sub
                !end do

                !vtb_loc = vtb_loc + matmul(transpose(recycling_basis(isub_loc)%v(:,1:nactive_cols_recycling_basis)), aux)
                trans = 'T'
                lapack_alpha = 1._kr
                lapack_beta  = 1._kr
                incx  = 1
                incy  = 1
                if (recycling_basis(isub_loc)%is_dv_prepared) then
                   ! use the GPU version
                   call densela_gemv_matrix_on_gpu(DENSELA_MAGMA, trans, &
                                                   recycling_basis(isub_loc)%lv1, nactive_cols_recycling_basis, &
                                                   lapack_alpha, recycling_basis(isub_loc)%dv, recycling_basis(isub_loc)%lv1, &
                                                   aux, incx, lapack_beta, vtb_loc, incy)
                else
                   ! use the CPU version
                   call densela_gemv(DENSELA_LAPACK, trans, &
                                     recycling_basis(isub_loc)%lv1, nactive_cols_recycling_basis, &
                                     lapack_alpha, recycling_basis(isub_loc)%v, recycling_basis(isub_loc)%lv1, &
                                     aux, incx, lapack_beta, vtb_loc, incy)
                end if
                !vtb_loc(ibasis) = vtb_loc(ibasis) + vtb_sub
                deallocate(aux)
             end do
    !***************************************************************PARALLEL
             call MPI_ALLREDUCE(vtb_loc,vtb, lvtb, MPI_DOUBLE_PRECISION,&
                                MPI_SUM, comm_all, ierr) 
    !***************************************************************PARALLEL
             deallocate(vtb_loc)

             ! inv(V'W)*V'*b
             !vtb(1:nactive_cols_recycling_basis) = vtb(1:nactive_cols_recycling_basis) &
             !                                    * recycling_idvtw(1:nactive_cols_recycling_basis)
             call recycling_solve_vtw(vtb,lvtb)

             ! update solution by projection
             ! u <- u + Pb = u + V*inv(D)*V'*b = u + V*IDIAG*V'
             do isub_loc = 1,nsub_loc
                ! u_P - projected part of solution
                !pcg_data(isub_loc)%z = matmul(recycling_basis(isub_loc)%v(:,1:nactive_cols_recycling_basis), &
                !                              vtb(1:nactive_cols_recycling_basis) )
                trans = 'N'
                lapack_alpha = 1._kr
                lapack_beta  = 0._kr
                incx  = 1
                incy  = 1
                if (recycling_basis(isub_loc)%is_dv_prepared) then
                   ! use the GPU version
                   call densela_gemv_matrix_on_gpu(DENSELA_MAGMA, trans, &
                                                   recycling_basis(isub_loc)%lv1, nactive_cols_recycling_basis, &
                                                   lapack_alpha, recycling_basis(isub_loc)%dv, recycling_basis(isub_loc)%lv1, &
                                                   vtb, incx, lapack_beta, pcg_data(isub_loc)%z, incy)
                else
                   ! use the CPU version
                   call densela_gemv(DENSELA_LAPACK, trans, &
                                     recycling_basis(isub_loc)%lv1, nactive_cols_recycling_basis, &
                                     lapack_alpha, recycling_basis(isub_loc)%v, recycling_basis(isub_loc)%lv1, &
                                     vtb, incx, lapack_beta, pcg_data(isub_loc)%z, incy)
                end if
                ! u_I <- u_I + u_P - projected part of solution
                pcg_data(isub_loc)%soli = pcg_data(isub_loc)%soli + pcg_data(isub_loc)%z
             end do

             deallocate(vtb)

             ! update residual
             ! r_0 = r_0 - A*u_P
             ! ap = A*u_0
             ! first set pointers to soli and ap
             do isub_loc = 1,nsub_loc
                common_krylov_data(isub_loc)%lvec_in  = pcg_data(isub_loc)%lz
                common_krylov_data(isub_loc)%vec_in  => pcg_data(isub_loc)%z
                common_krylov_data(isub_loc)%lvec_out = pcg_data(isub_loc)%lap
                common_krylov_data(isub_loc)%vec_out => pcg_data(isub_loc)%ap
             end do
    !-----profile
             if (profile) then
                call MPI_BARRIER(comm_all,ierr)
                call time_start
             end if
    !-----profile
             call levels_sm_apply(common_krylov_data,lcommon_krylov_data)
    !-----profile
             if (profile) then
                call MPI_BARRIER(comm_all,ierr)
                call time_end(t_sm_apply)
                if (myid.eq.0) then
                   call time_print('application of system matrix',t_sm_apply)
                end if
             end if
    !-----profile

             ! update residual
             ! r_0 = g - A*u_P
             do isub_loc = 1,nsub_loc
                do i = 1,pcg_data(isub_loc)%lresi
                   pcg_data(isub_loc)%resi(i) = pcg_data(isub_loc)%resi(i) - pcg_data(isub_loc)%ap(i)
                end do
             end do
             ! fix boundary conditions in residual to zero
             do isub_loc = 1,nsub_loc
                call levels_dd_fix_bc_interface_dual(ilevel,isub_loc,pcg_data(isub_loc)%resi,pcg_data(isub_loc)%lresi)
             end do

             ! compute norm of right-hand side
             normres2_loc = 0._kr
             do isub_loc = 1,nsub_loc
                call levels_dd_dotprod_local(ilevel,isub_loc,pcg_data(isub_loc)%resi,pcg_data(isub_loc)%lresi, &
                                             pcg_data(isub_loc)%resi,pcg_data(isub_loc)%lresi, &
                                             normres2_sub)
                normres2_loc = normres2_loc + normres2_sub
             end do
    !***************************************************************PARALLEL
             call MPI_ALLREDUCE(normres2_loc,normres2, 1, MPI_DOUBLE_PRECISION,&
                                MPI_SUM, comm_all, ierr) 
    !***************************************************************PARALLEL
!-----profile
             if (profile) then
                call time_end(t_recycling_projection)
                if (myid.eq.0) then
                   call time_print('RHS projection onto existing Krylov basis',t_recycling_projection)
                end if
             end if
!-----profile
             normres = sqrt(normres2)
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,'Norm of the first residual =',normres(1))
                end if
             end if

          else 
             ! Without recycling, the residual is not updated.
             normres = normres0
          end if

          ! Evaluation of stopping criterion
          if (stop_by_rhs) then
             ! compute it as relative residual with respect to right-hand side
             relres = normres/normrhs
          else
             ! compute it as relative residual with respect to initial residual
             relres = normres/normres0
          end if
          if (all(relres.lt.tol)) then
             iter = 0
             if (myid.eq.0) then
                call info(routine_name,'Number of PCG iterations:',iter)
             end if
             num_iter = iter
             converged_reason = 0
             goto 123
          end if

    ! Initial action of the preconditioner M on residual vector RESI
    ! M*resi => p
          if (debug) then
             if (myid.eq.0) then
                call info(routine_name,' Initial action of preconditioner')
             end if
          end if
          ! first set pointers to resi and p
          do isub_loc = 1,nsub_loc
             common_krylov_data(isub_loc)%lvec_in  = pcg_data(isub_loc)%lresi
             common_krylov_data(isub_loc)%vec_in  => pcg_data(isub_loc)%resi
             common_krylov_data(isub_loc)%lvec_out = pcg_data(isub_loc)%lp
             common_krylov_data(isub_loc)%vec_out => pcg_data(isub_loc)%p
          end do
!-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_start
          end if
!-----profile
          call levels_pc_apply(common_krylov_data,lcommon_krylov_data)
!-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_end(t_pc_apply)
             if (myid.eq.0) then
                call time_print('application of preconditioner',t_pc_apply)
             end if
          end if
!-----profile

    ! Control of positive definiteness of preconditioner matrix
          !if (rmp.le.0._kr) then
          !   if (myid.eq.0) then
          !      call warning(routine_name,'Preconditioner not positive definite!')
          !   end if
          !end if

          ! prepare matrix for residual reorthogonalization
          if (recycling .and. reorthogonalize_residual) then
             ! V'*V
             lvtv     = nactive_cols_recycling_basis
             allocate(vtv_loc(lvtv,lvtv))
             vtv_loc = 0._kr
             allocate(vtv(lvtv,lvtv))
             do ibasis = 1,nactive_cols_recycling_basis
                do jbasis = 1,nactive_cols_recycling_basis
                   do isub_loc = 1,nsub_loc
                      call levels_dd_dotprod_local(ilevel,isub_loc,&
                                                   recycling_basis(isub_loc)%v(:,ibasis,1),recycling_basis(isub_loc)%lv1, &
                                                   recycling_basis(isub_loc)%v(:,jbasis,1),recycling_basis(isub_loc)%lv1, &
                                                   vtv_sub)
                      vtv_loc(ibasis,jbasis) = vtv_loc(ibasis,jbasis) + vtv_sub
                   end do
                end do
             end do
    !******************************************************PARALLEL
             call MPI_ALLREDUCE(vtv_loc,vtv, lvtv*lvtv, MPI_DOUBLE_PRECISION,&
                                MPI_SUM, comm_all, ierr) 
    !******************************************************PARALLEL
             deallocate(vtv_loc)

             ldvtv = max(1,lvtv)
             call DPOTRF('U',lvtv,vtv,ldvtv,lapack_info)
             if (lapack_info /= 0) then 
                call error(routine_name, 'Error in Cholesky factorization', lapack_info)
             end if

             !if (myid.eq.0) then
             !   write(*,*) 'V^T*V'
             !   do i = 1,lvtv
             !      write(*,'(1000f20.13)') (vtv(i,j), j = 1,lvtv)
             !   end do
             !end if
          end if

    ! set parameters for the Chebyshev iteration
          ! alpha = (m+M)/2
          alpha    = (eigmin_bound + eigmax_bound) / 2._kr
          ! diameter = (M-m)/2
          diameter = (eigmax_bound - eigmin_bound) / 2._kr
    ! set initial omega
          omega = 1./alpha

    ! Setting up the properties for decreasing residual
          ndecr   = 0
          lastres = 1.0D0
          relres  = 1.0D0
          jbuffer = 0

    !***********************************************************************
    !*************************MAIN LOOP OVER ITERATIONS*********************
    !***********************************************************************
          do iter = 1,maxit

             if (recycling .and. nactive_cols_recycling_basis.gt.0) then
                ! orthogonalize vector P with respect to the columns the stored Krylov space directions
                do isub_loc = 1,nsub_loc
                   common_krylov_data(isub_loc)%vec_in  => pcg_data(isub_loc)%p
                   common_krylov_data(isub_loc)%lvec_in =  pcg_data(isub_loc)%lp
                end do

                lnu = nactive_cols_recycling_basis
                allocate(nu(lnu))
                call krylov_orthogonalize_icgs( comm_all, common_krylov_data, lcommon_krylov_data, nu, lnu)
                !call krylov_orthogonalize_cgs( comm_all, common_krylov_data, lcommon_krylov_data, nu, lnu)
                !call krylov_orthogonalize_mgs( comm_all, common_krylov_data, lcommon_krylov_data)

                ! embed the nu into the delta matrix
                !recycling_delta(1:nactive_cols_recycling_basis,iter) = nu
                deallocate(nu)
             end if

             ! check convergence
             if (all(relres.lt.tol)) then
                num_iter = iter - 1
                if (myid.eq.0) then
                   call info(routine_name,'Number of Chebyshev iterations:',num_iter)
                end if
                converged_reason = 0

                exit
             end if

             ! Check number of iterations
             if (iter.eq.maxit) then
                if (myid.eq.0) then
                   call warning(routine_name,'Maximal number of iterations reached, precision not achieved.')
                end if
                num_iter = iter - 1 
                converged_reason = -1

                exit
             end if

             ! Check of decreasing of residual
             if (maxval(relres).lt.lastres) then
                ndecr = 0
             else
                ndecr = ndecr + 1
                if (ndecr.ge.ndecrmax) then
                   if (myid.eq.0) then
                      call warning(routine_name,'Residual did not decrease for maximal number of iterations:',ndecrmax)
                   end if
                   num_iter = iter - 1
                   converged_reason = -2

                   exit
                end if
             end if
             lastres = maxval(relres)

             ! Correction of solution vector SOLI
             ! u   = u   + alpha*p
             do isub_loc = 1,nsub_loc
                lsoli = pcg_data(isub_loc)%lsoli
                do i = 1,lsoli
                   pcg_data(isub_loc)%soli(i) = pcg_data(isub_loc)%soli(i) + omega * pcg_data(isub_loc)%p(i)
                end do
             end do

             ! multiply by system matrix
             ! ap = A * p
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,' Action of system matrix')
                end if
             end if
             ! first set pointers to soli 
             do isub_loc = 1,nsub_loc
                common_krylov_data(isub_loc)%lvec_in  = pcg_data(isub_loc)%lsoli
                common_krylov_data(isub_loc)%vec_in  => pcg_data(isub_loc)%soli
                common_krylov_data(isub_loc)%lvec_out = pcg_data(isub_loc)%lap
                common_krylov_data(isub_loc)%vec_out => pcg_data(isub_loc)%ap
             end do
!-----profile
             if (profile) then
                call MPI_BARRIER(comm_all,ierr)
                call time_start
             end if
!-----profile
             call levels_sm_apply(common_krylov_data,lcommon_krylov_data)
!-----profile
             if (profile) then
                call MPI_BARRIER(comm_all,ierr)
                call time_end(t_sm_apply)
                if (myid.eq.0) then
                   call time_print('application of system matrix',t_sm_apply)
                end if
             end if
!-----profile

             ! fix boundary conditions in residual to zero
             do isub_loc = 1,nsub_loc
                call levels_dd_fix_bc_interface_dual(ilevel,isub_loc,pcg_data(isub_loc)%ap,pcg_data(isub_loc)%lap,nrhs_use)
             end do

             ! Computing the new residual vector RES
             ! res   = b - A*x
             do isub_loc = 1,nsub_loc
                lsoli = pcg_data(isub_loc)%lsoli
                do i = 1,lsoli
                   pcg_data(isub_loc)%resi(i) = pcg_data(isub_loc)%rhsi(i) - pcg_data(isub_loc)%ap(i)
                end do
             end do

             ! reorthogonalization of the residual (Saad et al. 2000 (7.1)) if relative residual increases
             ! or every selected iteration
             if (recycling .and. reorthogonalize_residual .and. &
                 (ndecr > 0 .or. mod(iter,num_its_before_reorthogonalization) == 0) ) then
                do isub_loc = 1,nsub_loc
                   common_krylov_data(isub_loc)%lvec_in =  pcg_data(isub_loc)%lresi
                   common_krylov_data(isub_loc)%vec_in  => pcg_data(isub_loc)%resi
                end do
                call krylov_reortho_residal(comm_all, vtv, lvtv, common_krylov_data,lcommon_krylov_data)
             end if 

             ! determine norm of the updated residual 
             ! normres = ||resi||
    !-----profile
             if (profile) then
                call MPI_BARRIER(comm_all,ierr)
                call time_start
             end if
    !-----profile
             do icol = 1,nrhs_use
                normres2_loc_s = 0._kr
                do isub_loc = 1,nsub_loc
                   offi = (icol-1)*(pcg_data(isub_loc)%lresi/nrhs_use)
                   call levels_dd_dotprod_local(ilevel,isub_loc, &
                                                pcg_data(isub_loc)%resi(offi+1:offi+pcg_data(isub_loc)%lresi/nrhs_use), &
                                                pcg_data(isub_loc)%lresi/nrhs_use, &
                                                pcg_data(isub_loc)%resi(offi+1:offi+pcg_data(isub_loc)%lresi/nrhs_use), &
                                                pcg_data(isub_loc)%lresi/nrhs_use, &
                                                normres2_sub)
                   normres2_loc_s = normres2_loc_s + normres2_sub
                end do
                normres2_loc(icol) = normres2_loc_s
             end do
    !***************************************************************PARALLEL
             call MPI_ALLREDUCE(normres2_loc,normres2, nrhs_use, MPI_DOUBLE_PRECISION, &
                                MPI_SUM, comm_all, ierr)
    !***************************************************************PARALLEL
    !-----profile
             if (profile) then
                call time_end(t_scalar_product)
                if (myid.eq.0) then
                   call time_print('scalar product',t_scalar_product)
                end if
             end if
    !-----profile
             normres = sqrt(normres2)
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,'normres =',maxval(normres))
                end if
             end if

             ! Evaluation of stopping criterion
             if (stop_by_rhs) then
                ! compute it as relative residual with respect to right-hand side
                relres = normres/normrhs
             else
                ! compute it as relative residual with respect to initial residual
                relres = normres/normres0
             end if
             if (myid.eq.0) then
                call info (routine_name, 'iteration: ',iter)
                call info (routine_name, '          max relative residual: ',maxval(relres))
             end if

    ! Action of the preconditioner M on residual vector RES 
    ! M*resi => z
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,' Action of preconditioner')
                end if
             end if
             ! first set pointers to resi and p
             do isub_loc = 1,nsub_loc
                common_krylov_data(isub_loc)%lvec_in  = pcg_data(isub_loc)%lresi
                common_krylov_data(isub_loc)%vec_in  => pcg_data(isub_loc)%resi
                common_krylov_data(isub_loc)%lvec_out = pcg_data(isub_loc)%lz
                common_krylov_data(isub_loc)%vec_out => pcg_data(isub_loc)%z
             end do
    !-----profile
             if (profile) then
                call MPI_BARRIER(comm_all,ierr)
                call time_start
             end if
    !-----profile
             call levels_pc_apply(common_krylov_data,lcommon_krylov_data)
    !-----profile
             if (profile) then
                call MPI_BARRIER(comm_all,ierr)
                call time_end(t_pc_apply)
                if (myid.eq.0) then
                   call time_print('application of preconditioner',t_pc_apply)
                end if
             end if
    !-----profile
             ! produced new z

             ! Compute the scalar coefficients for the Chebyshev iteration
             if (iter == 1) then 
                psi = -2. * (diameter / 2.)**2 * omega**2
             else
                psi = -1. * (diameter / 2.)**2 * omega**2
             end if
             omega = 1./(alpha + psi/omega)

             ! Determination of new step direction P
             ! p = z - psi*p
             do isub_loc = 1,nsub_loc
                lp = pcg_data(isub_loc)%lp
                do i = 1,lp
                   pcg_data(isub_loc)%p(i) = pcg_data(isub_loc)%z(i) - psi * pcg_data(isub_loc)%p(i)
                end do
             end do

          end do
    !*************************END OF MAIN LOOP OVER ITERATIONS**************
    123   continue

    ! Condition number estimation on root processor, if there are no NaNs
          if (myid.eq.0) then
             call info(routine_name, '================================================')
             call info(routine_name, 'ESTIMATION OF CONDITION NUMBER FROM THE BOUNDS  ')
             call info(routine_name, 'Chebyshev iteration run on interval: 1-',eigmax_bound)
             call info(routine_name, '================================================')
          end if

          ! Postprocessing of solution - computing interior values
    !-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_start
          end if
    !-----profile
          ! first set pointers to soli
          do isub_loc = 1,nsub_loc
             common_krylov_data(isub_loc)%lvec_in  = pcg_data(isub_loc)%lsoli
             common_krylov_data(isub_loc)%vec_in  => pcg_data(isub_loc)%soli
          end do
          call levels_postprocess_solution(common_krylov_data,lcommon_krylov_data)
    !-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_end(t_postproc)
             if (myid.eq.0) then
                call time_print('postprocessing of solution',t_postproc)
             end if
          end if
    !-----profile

          ! Clear memory of PCG
          do isub_loc = 1,nsub_loc
             nullify(common_krylov_data(isub_loc)%vec_in)
             nullify(common_krylov_data(isub_loc)%vec_out)
          end do
          deallocate(common_krylov_data)
          do isub_loc = 1,nsub_loc
             deallocate(pcg_data(isub_loc)%soli)
             deallocate(pcg_data(isub_loc)%rhsi)
             deallocate(pcg_data(isub_loc)%resi)
             deallocate(pcg_data(isub_loc)%ap)
             deallocate(pcg_data(isub_loc)%p)
             deallocate(pcg_data(isub_loc)%z)
          end do
          deallocate(pcg_data)

    !-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_end(t_krylov_solve)
             if (myid.eq.0) then
                call time_print('solution by Krylov method',t_krylov_solve)
             end if
          end if
    !-----profile

          end subroutine

    !*******************************************************************************************
          subroutine krylov_bddcbicgstab(comm_all,tol,maxit,ndecrmax, num_iter,converged_reason)
    !*******************************************************************************************
    ! subroutine realizing BICGSTAB algorithm with vectors distributed by subdomains

    ! module for preconditioner
          use module_levels
    ! Program name
          use module_utils

          implicit none
          
          include "mpif.h"

          ! parallel variables
          integer,intent(in) :: comm_all 

          ! limit on iterations
          integer,intent(in) :: maxit

          ! limit on iterations with increasing residual
          integer,intent(in) :: ndecrmax

          ! desired accuracy of relative residual
          real(kr),intent(in) :: tol

          ! resulting number of iterations
          integer,intent(out) :: num_iter

          ! convergence reason
          !  =  0 - converged relative residual
          !  = -1 - reached limit on number of iterations
          !  = -2 - reached limit on number of iterations with nondecreasing residual
          integer,intent(out) :: converged_reason

          ! local vars
          character(*),parameter:: routine_name = 'KRYLOV_BDDCBICGSTAB'
          integer,parameter :: ilevel = 1

          ! data for storing actual BICGSTAB data
          integer ::                                       lbicgstab_data
          type (bicgstab_data_type), allocatable, target :: bicgstab_data(:)

          ! data for auxiliary manipulation with preconditioner and system matrix 
          integer ::                                     lcommon_krylov_data
          type (common_krylov_data_type), allocatable ::  common_krylov_data(:)

          integer :: myid
          integer :: nsub, nsub_loc
          integer :: isub_loc, i
          integer :: iter, ndecr
          integer :: ndofis, nnodis
          integer :: lsoli, lp

          ! number of right-hand sides batched together in this solve, and the
          ! per-RHS-column index/offset used throughout (see KRYLOV_BDDCPCG)
          integer :: nrhs_use, icol, offi

          ! BICGSTAB vars - one entry per right-hand side column (batched, no
          ! cross-column coupling: independent BiCGSTAB recurrences, only the
          ! expensive operator/preconditioner applies are batched)
          real(kr) :: normres2_sub
          real(kr) :: tt_sub
          real(kr) :: ts_sub
          real(kr) :: vrstab_sub
          real(kr) :: rho_sub
          real(kr),allocatable :: normrhs(:), normres2(:), normres(:), normres2_loc(:)
          real(kr),allocatable :: tt(:), tt_loc(:)
          real(kr),allocatable :: ts(:), ts_loc(:)
          real(kr),allocatable :: vrstab(:), vrstab_loc(:)
          real(kr),allocatable :: rho(:), rhoold(:), rho_loc(:)
          real(kr),allocatable :: alpha(:), beta(:)
          real(kr),allocatable :: omega(:)
          real(kr),allocatable :: relres(:)
          real(kr) :: lastres

          ! MPI vars
          integer :: ierr

          ! time variables
          real(kr) :: t_postproc, t_krylov_solve

    !-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_start
          end if
    !-----profile

          ! orient in the communicator
          call MPI_COMM_RANK(comm_all,myid,ierr)

          ! find number of subdomains
          call levels_get_number_of_subdomains(ilevel,nsub,nsub_loc)

          ! find number of right-hand sides batched together in this solve
          call levels_get_nrhs(ilevel,nrhs_use)

          allocate(normrhs(nrhs_use), normres2(nrhs_use), normres(nrhs_use), normres2_loc(nrhs_use))
          allocate(tt(nrhs_use), tt_loc(nrhs_use))
          allocate(ts(nrhs_use), ts_loc(nrhs_use))
          allocate(vrstab(nrhs_use), vrstab_loc(nrhs_use))
          allocate(rho(nrhs_use), rhoold(nrhs_use), rho_loc(nrhs_use))
          allocate(alpha(nrhs_use), beta(nrhs_use))
          allocate(omega(nrhs_use))
          allocate(relres(nrhs_use))

          ! prepare data and memory for BICGSTAB
          lcommon_krylov_data = nsub_loc
          allocate(common_krylov_data(lcommon_krylov_data))
          lbicgstab_data = nsub_loc
          allocate(bicgstab_data(lbicgstab_data))
          do isub_loc = 1,nsub_loc
             call levels_dd_get_interface_size(ilevel,isub_loc, ndofis, nnodis)
             bicgstab_data(isub_loc)%lsoli = ndofis*nrhs_use
             allocate(bicgstab_data(isub_loc)%soli(bicgstab_data(isub_loc)%lsoli))
             bicgstab_data(isub_loc)%lresi = ndofis*nrhs_use
             allocate(bicgstab_data(isub_loc)%resi(bicgstab_data(isub_loc)%lresi))
             bicgstab_data(isub_loc)%lresistab = ndofis*nrhs_use
             allocate(bicgstab_data(isub_loc)%resistab(bicgstab_data(isub_loc)%lresistab))
             bicgstab_data(isub_loc)%lv = ndofis*nrhs_use
             allocate(bicgstab_data(isub_loc)%v(bicgstab_data(isub_loc)%lv))
             bicgstab_data(isub_loc)%lp    = ndofis*nrhs_use
             allocate(bicgstab_data(isub_loc)%p(bicgstab_data(isub_loc)%lp))
             bicgstab_data(isub_loc)%ly    = ndofis*nrhs_use
             allocate(bicgstab_data(isub_loc)%y(bicgstab_data(isub_loc)%ly))
             bicgstab_data(isub_loc)%lz    = ndofis*nrhs_use
             allocate(bicgstab_data(isub_loc)%z(bicgstab_data(isub_loc)%lz))
             bicgstab_data(isub_loc)%ls    = ndofis*nrhs_use
             allocate(bicgstab_data(isub_loc)%s(bicgstab_data(isub_loc)%ls))
             bicgstab_data(isub_loc)%lt    = ndofis*nrhs_use
             allocate(bicgstab_data(isub_loc)%t(bicgstab_data(isub_loc)%lt))
          end do

          do isub_loc = 1,nsub_loc
             ! prepare initial solution and right-hand side
             call levels_prepare_interface_initial_data(isub_loc,bicgstab_data(isub_loc)%soli,bicgstab_data(isub_loc)%lsoli,&
                                                                 bicgstab_data(isub_loc)%resi,bicgstab_data(isub_loc)%lresi)
             ! fix boundary conditions in residual to zero
             call levels_dd_fix_bc_interface_dual(ilevel,isub_loc,bicgstab_data(isub_loc)%resi,bicgstab_data(isub_loc)%lresi,&
                                                   nrhs_use)
          end do

          ! get initial residual
          ! r_0 = g - A*u_0
          ! ap = A*u_0
          ! first set pointers to soli and ap
          do isub_loc = 1,nsub_loc
             common_krylov_data(isub_loc)%lvec_in  = bicgstab_data(isub_loc)%lsoli
             common_krylov_data(isub_loc)%vec_in  => bicgstab_data(isub_loc)%soli
             common_krylov_data(isub_loc)%lvec_out = bicgstab_data(isub_loc)%lv
             common_krylov_data(isub_loc)%vec_out => bicgstab_data(isub_loc)%v
          end do
          call levels_sm_apply(common_krylov_data,lcommon_krylov_data)

          ! update residual
          ! r_0 = g - A*u_0
          do isub_loc = 1,nsub_loc
             do i = 1,bicgstab_data(isub_loc)%lresi
                bicgstab_data(isub_loc)%resi(i) = bicgstab_data(isub_loc)%resi(i) - bicgstab_data(isub_loc)%v(i)
             end do
          end do
          ! fix boundary conditions in residual to zero
          do isub_loc = 1,nsub_loc
             call levels_dd_fix_bc_interface_dual(ilevel,isub_loc,bicgstab_data(isub_loc)%resi,bicgstab_data(isub_loc)%lresi,&
                                                   nrhs_use)
          end do

          ! compute norm of right-hand side
          normres2_loc = 0._kr
          do icol = 1,nrhs_use
             normres2_loc(icol) = 0._kr
             do isub_loc = 1,nsub_loc
                offi = (icol-1)*(bicgstab_data(isub_loc)%lresi/nrhs_use)
                call levels_dd_dotprod_local(ilevel,isub_loc,&
                                             bicgstab_data(isub_loc)%resi(offi+1:offi+bicgstab_data(isub_loc)%lresi/nrhs_use),&
                                             bicgstab_data(isub_loc)%lresi/nrhs_use, &
                                             bicgstab_data(isub_loc)%resi(offi+1:offi+bicgstab_data(isub_loc)%lresi/nrhs_use),&
                                             bicgstab_data(isub_loc)%lresi/nrhs_use, &
                                             normres2_sub)
                normres2_loc(icol) = normres2_loc(icol) + normres2_sub
             end do
          end do
    !***************************************************************PARALLEL
          call MPI_ALLREDUCE(normres2_loc,normres2, nrhs_use, MPI_DOUBLE_PRECISION,&
                             MPI_SUM, comm_all, ierr)
    !***************************************************************PARALLEL
          normrhs = sqrt(normres2)
          if (debug) then
             if (myid.eq.0) then
                call info(routine_name,'Norm of the right-hand side =',maxval(normrhs))
             end if
          end if

          ! Check of zero right-hand side => all zero solution
          if (all(normrhs.eq.0.0D0)) then
             if (myid.eq.0) then
                call warning(routine_name,'initial residual zero => initial solution exact')
             end if
             return
          end if

          ! BICGSTAB initialization
          rhoold = 1._kr
          alpha  = 1._kr
          omega  = 1._kr
          ! v = 0
          do isub_loc = 1,nsub_loc
             bicgstab_data(isub_loc)%v(:) = 0._kr
          end do
          ! p = 0
          do isub_loc = 1,nsub_loc
             bicgstab_data(isub_loc)%p(:) = 0._kr
          end do
          ! shadow residual
          do isub_loc = 1,nsub_loc
             do i = 1,bicgstab_data(isub_loc)%lresi
                bicgstab_data(isub_loc)%resistab(i) = bicgstab_data(isub_loc)%resi(i)
             end do
          end do

    ! Setting up the properties for decreasing residual
          ndecr   = 0
          lastres = 1.0D0 - 1
     
    !***********************************************************************
    !*************************MAIN LOOP OVER ITERATIONS*********************
    !***********************************************************************
          do iter = 1,maxit

             ! Scalar product of vectors of res and resstab
             ! rho = res*resstab
             do icol = 1,nrhs_use
                rho_loc(icol) = 0._kr
                do isub_loc = 1,nsub_loc
                   offi = (icol-1)*(bicgstab_data(isub_loc)%lresi/nrhs_use)
                   call levels_dd_dotprod_local(ilevel,isub_loc,&
                                   bicgstab_data(isub_loc)%resi(offi+1:offi+bicgstab_data(isub_loc)%lresi/nrhs_use), &
                                   bicgstab_data(isub_loc)%lresi/nrhs_use, &
                                   bicgstab_data(isub_loc)%resistab(offi+1:offi+bicgstab_data(isub_loc)%lresistab/nrhs_use), &
                                   bicgstab_data(isub_loc)%lresistab/nrhs_use, &
                                   rho_sub)
                   rho_loc(icol) = rho_loc(icol) + rho_sub
                end do
             end do
    !***************************************************************PARALLEL
             call MPI_ALLREDUCE(rho_loc,rho, nrhs_use, MPI_DOUBLE_PRECISION,&
                                MPI_SUM, comm_all, ierr)
    !***************************************************************PARALLEL
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,'rho =',maxval(rho))
                end if
             end if

             beta = rho*alpha/(rhoold*omega)
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,'beta =',maxval(beta))
                end if
             end if

             !p = res + beta*(p - omega*v)
             do isub_loc = 1,nsub_loc
                lp = bicgstab_data(isub_loc)%lp/nrhs_use
                do icol = 1,nrhs_use
                   offi = (icol-1)*lp
                   do i = 1,lp
                      bicgstab_data(isub_loc)%p(offi+i) = bicgstab_data(isub_loc)%resi(offi+i) &
                           + beta(icol) * (bicgstab_data(isub_loc)%p(offi+i) - omega(icol) * bicgstab_data(isub_loc)%v(offi+i))
                   end do
                end do
             end do

             ! Action of preconditioner M on vector P 
             ! y = M*p
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,' Action of preconditioner')
                end if
             end if
             ! first set properly pointers
             do isub_loc = 1,nsub_loc
                common_krylov_data(isub_loc)%lvec_in  = bicgstab_data(isub_loc)%lp
                common_krylov_data(isub_loc)%vec_in  => bicgstab_data(isub_loc)%p
                common_krylov_data(isub_loc)%lvec_out = bicgstab_data(isub_loc)%ly
                common_krylov_data(isub_loc)%vec_out => bicgstab_data(isub_loc)%y
             end do
             call levels_pc_apply(common_krylov_data,lcommon_krylov_data)

             ! Multiplication of Y by local system matrix 
             ! v = A*y
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,' Action of system matrix')
                end if
             end if
             ! first set properly pointers
             do isub_loc = 1,nsub_loc
                common_krylov_data(isub_loc)%lvec_in  = bicgstab_data(isub_loc)%ly
                common_krylov_data(isub_loc)%vec_in  => bicgstab_data(isub_loc)%y
                common_krylov_data(isub_loc)%lvec_out = bicgstab_data(isub_loc)%lv
                common_krylov_data(isub_loc)%vec_out => bicgstab_data(isub_loc)%v
             end do
             call levels_sm_apply(common_krylov_data,lcommon_krylov_data)

             ! Scalar product of vectors of v and resstab
             ! vrstab = v*resstab
             do icol = 1,nrhs_use
                vrstab_loc(icol) = 0._kr
                do isub_loc = 1,nsub_loc
                   offi = (icol-1)*(bicgstab_data(isub_loc)%lv/nrhs_use)
                   call levels_dd_dotprod_local(ilevel,isub_loc,&
                                   bicgstab_data(isub_loc)%v(offi+1:offi+bicgstab_data(isub_loc)%lv/nrhs_use), &
                                   bicgstab_data(isub_loc)%lv/nrhs_use, &
                                   bicgstab_data(isub_loc)%resistab(offi+1:offi+bicgstab_data(isub_loc)%lresistab/nrhs_use), &
                                   bicgstab_data(isub_loc)%lresistab/nrhs_use, &
                                   vrstab_sub)
                   vrstab_loc(icol) = vrstab_loc(icol) + vrstab_sub
                end do
             end do
    !***************************************************************PARALLEL
             call MPI_ALLREDUCE(vrstab_loc,vrstab, nrhs_use, MPI_DOUBLE_PRECISION,&
                                MPI_SUM, comm_all, ierr)
    !***************************************************************PARALLEL
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,'vrstab =',maxval(vrstab))
                end if
             end if

             alpha = rho/vrstab
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,'alpha =',maxval(alpha))
                end if
             end if

             ! build half step
             ! soli = soli + alpha * y
             ! s = res - alpha*v
             do isub_loc = 1,nsub_loc
                lsoli = bicgstab_data(isub_loc)%lsoli/nrhs_use
                do icol = 1,nrhs_use
                   offi = (icol-1)*lsoli
                   do i = 1,lsoli
                      bicgstab_data(isub_loc)%soli(offi+i) = bicgstab_data(isub_loc)%soli(offi+i) &
                                                      + alpha(icol) * bicgstab_data(isub_loc)%y(offi+i)
                      bicgstab_data(isub_loc)%s(offi+i) = bicgstab_data(isub_loc)%resi(offi+i) &
                                                   - alpha(icol) * bicgstab_data(isub_loc)%v(offi+i)
                   end do
                end do
             end do
             ! determine norm of residual
             ! normres = ||resi||
             do icol = 1,nrhs_use
                normres2_loc(icol) = 0._kr
                do isub_loc = 1,nsub_loc
                   offi = (icol-1)*(bicgstab_data(isub_loc)%ls/nrhs_use)
                   call levels_dd_dotprod_local(ilevel,isub_loc, &
                                   bicgstab_data(isub_loc)%s(offi+1:offi+bicgstab_data(isub_loc)%ls/nrhs_use), &
                                   bicgstab_data(isub_loc)%ls/nrhs_use, &
                                   bicgstab_data(isub_loc)%s(offi+1:offi+bicgstab_data(isub_loc)%ls/nrhs_use), &
                                   bicgstab_data(isub_loc)%ls/nrhs_use, &
                                   normres2_sub)
                   normres2_loc(icol) = normres2_loc(icol) + normres2_sub
                end do
             end do
    !***************************************************************PARALLEL
             call MPI_ALLREDUCE(normres2_loc,normres2, nrhs_use, MPI_DOUBLE_PRECISION, &
                                MPI_SUM, comm_all, ierr)
    !***************************************************************PARALLEL
             normres = sqrt(normres2)
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,'normres half =',maxval(normres))
                end if
             end if

             ! Evaluation of stopping criterion
             relres = normres/normrhs

    ! Print residual to screen
             if (myid.eq.0) then
                call info (routine_name, 'iteration: ',dble(iter-0.5) )
                call info (routine_name, '          relative residual: ',maxval(relres))
             end if

    ! Check convergence in the half step
    !  relres < tol
             if (all(relres.lt.tol)) then
                if (myid.eq.0) then
                   call info (routine_name, 'Number of BICGSTAB iterations: ',dble(iter-0.5) )
                end if
                num_iter = iter
                converged_reason = 0
                exit
             end if

             ! Check of decreasing of residual
             if (maxval(relres).lt.lastres) then
                ndecr = 0
             else
                ndecr = ndecr + 1
                if (ndecr.ge.ndecrmax) then
                   if (myid.eq.0) then
                      call warning(routine_name,'Residual did not decrease for maximal number of iterations:',ndecrmax)
                   end if
                   num_iter = iter
                   converged_reason = -2
                   exit
                end if
             end if
             lastres = maxval(relres)

             ! Action of preconditioner M on vector S 
             ! z = M*s
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,' Action of preconditioner')
                end if
             end if
             ! first set properly pointers
             do isub_loc = 1,nsub_loc
                common_krylov_data(isub_loc)%lvec_in  = bicgstab_data(isub_loc)%ls
                common_krylov_data(isub_loc)%vec_in  => bicgstab_data(isub_loc)%s
                common_krylov_data(isub_loc)%lvec_out = bicgstab_data(isub_loc)%lz
                common_krylov_data(isub_loc)%vec_out => bicgstab_data(isub_loc)%z
             end do
             call levels_pc_apply(common_krylov_data,lcommon_krylov_data)

             ! Multiplication of Z by local system matrix 
             ! t = A*z
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,' Action of system matrix')
                end if
             end if
             ! first set properly pointers
             do isub_loc = 1,nsub_loc
                common_krylov_data(isub_loc)%lvec_in  = bicgstab_data(isub_loc)%lz
                common_krylov_data(isub_loc)%vec_in  => bicgstab_data(isub_loc)%z
                common_krylov_data(isub_loc)%lvec_out = bicgstab_data(isub_loc)%lt
                common_krylov_data(isub_loc)%vec_out => bicgstab_data(isub_loc)%t
             end do
             call levels_sm_apply(common_krylov_data,lcommon_krylov_data)

             ! Scalar product of vectors s and t
             ! ts = s * t
             do icol = 1,nrhs_use
                ts_loc(icol) = 0._kr
                do isub_loc = 1,nsub_loc
                   offi = (icol-1)*(bicgstab_data(isub_loc)%ls/nrhs_use)
                   call levels_dd_dotprod_local(ilevel,isub_loc,&
                                   bicgstab_data(isub_loc)%s(offi+1:offi+bicgstab_data(isub_loc)%ls/nrhs_use), &
                                   bicgstab_data(isub_loc)%ls/nrhs_use, &
                                   bicgstab_data(isub_loc)%t(offi+1:offi+bicgstab_data(isub_loc)%lt/nrhs_use), &
                                   bicgstab_data(isub_loc)%lt/nrhs_use, &
                                   ts_sub)
                   ts_loc(icol) = ts_loc(icol) + ts_sub
                end do
             end do
    !***************************************************************PARALLEL
             call MPI_ALLREDUCE(ts_loc,ts, nrhs_use, MPI_DOUBLE_PRECISION,&
                                MPI_SUM, comm_all, ierr)
    !***************************************************************PARALLEL

             ! Scalar product of vectors t and t
             ! tt = t * t
             do icol = 1,nrhs_use
                tt_loc(icol) = 0._kr
                do isub_loc = 1,nsub_loc
                   offi = (icol-1)*(bicgstab_data(isub_loc)%lt/nrhs_use)
                   call levels_dd_dotprod_local(ilevel,isub_loc,&
                                   bicgstab_data(isub_loc)%t(offi+1:offi+bicgstab_data(isub_loc)%lt/nrhs_use), &
                                   bicgstab_data(isub_loc)%lt/nrhs_use, &
                                   bicgstab_data(isub_loc)%t(offi+1:offi+bicgstab_data(isub_loc)%lt/nrhs_use), &
                                   bicgstab_data(isub_loc)%lt/nrhs_use, &
                                   tt_sub)
                   tt_loc(icol) = tt_loc(icol) + tt_sub
                end do
             end do
    !***************************************************************PARALLEL
             call MPI_ALLREDUCE(tt_loc,tt, nrhs_use, MPI_DOUBLE_PRECISION,&
                                MPI_SUM, comm_all, ierr)
    !***************************************************************PARALLEL
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,'tt =',maxval(tt))
                end if
             end if

             omega = ts/tt
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,'omega =',maxval(omega))
                end if
             end if

             ! Final correction of solution vector SOLI and residual vector RES
             !soli = soli + omega*z
             !res  = s - omega*t
             do isub_loc = 1,nsub_loc
                lsoli = bicgstab_data(isub_loc)%lsoli/nrhs_use
                do icol = 1,nrhs_use
                   offi = (icol-1)*lsoli
                   do i = 1,lsoli
                      bicgstab_data(isub_loc)%soli(offi+i) = bicgstab_data(isub_loc)%soli(offi+i) &
                                                      + omega(icol) * bicgstab_data(isub_loc)%z(offi+i)
                      bicgstab_data(isub_loc)%resi(offi+i) = bicgstab_data(isub_loc)%s(offi+i) &
                                                   - omega(icol) * bicgstab_data(isub_loc)%t(offi+i)
                   end do
                end do
             end do

             ! determine norm of residual
             ! normres = ||resi||
             do icol = 1,nrhs_use
                normres2_loc(icol) = 0._kr
                do isub_loc = 1,nsub_loc
                   offi = (icol-1)*(bicgstab_data(isub_loc)%lresi/nrhs_use)
                   call levels_dd_dotprod_local(ilevel,isub_loc, &
                                   bicgstab_data(isub_loc)%resi(offi+1:offi+bicgstab_data(isub_loc)%lresi/nrhs_use), &
                                   bicgstab_data(isub_loc)%lresi/nrhs_use, &
                                   bicgstab_data(isub_loc)%resi(offi+1:offi+bicgstab_data(isub_loc)%lresi/nrhs_use), &
                                   bicgstab_data(isub_loc)%lresi/nrhs_use, &
                                   normres2_sub)
                   normres2_loc(icol) = normres2_loc(icol) + normres2_sub
                end do
             end do
    !***************************************************************PARALLEL
             call MPI_ALLREDUCE(normres2_loc,normres2, nrhs_use, MPI_DOUBLE_PRECISION, &
                                MPI_SUM, comm_all, ierr)
    !***************************************************************PARALLEL
             normres = sqrt(normres2)
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,'normres =',maxval(normres))
                end if
             end if

             ! Evaluation of stopping criterion
             relres = normres/normrhs

    ! Print residual to screen
             if (myid.eq.0) then
                call info (routine_name, 'iteration: ',dble(iter))
                call info (routine_name, '          relative residual: ',maxval(relres))
             end if

    ! Check convergence
    !  relres < tol
             if (all(relres.lt.tol)) then
                if (myid.eq.0) then
                   call info (routine_name, 'Number of BICGSTAB iterations: ',dble(iter) )
                end if
                num_iter = iter
                converged_reason = 0
                exit
             end if

             ! Check number of iterations
             if (iter.eq.maxit) then
                if (myid.eq.0) then
                   call warning(routine_name,'Maximal number of iterations reached, precision not achieved.')
                end if
                num_iter = iter
                converged_reason = -1
                exit
             end if

             ! Check of decreasing of residual
             if (maxval(relres).lt.lastres) then
                ndecr = 0
             else
                ndecr = ndecr + 1
                if (ndecr.ge.ndecrmax) then
                   if (myid.eq.0) then
                      call warning(routine_name,'Residual did not decrease for maximal number of iterations:',ndecrmax)
                   end if
                   num_iter = iter
                   converged_reason = -2
                   exit
                end if
             end if
             lastres = maxval(relres)

    ! Shift rho
             rhoold = rho

          end do
    !*************************END OF MAIN LOOP OVER ITERATIONS**************

      ! Postprocessing of solution - computing interior values
!-----profile
      if (profile) then
         call MPI_BARRIER(comm_all,ierr)
         call time_start
      end if
!-----profile
      ! first set pointers to soli
      do isub_loc = 1,nsub_loc
         common_krylov_data(isub_loc)%lvec_in  = bicgstab_data(isub_loc)%lsoli
         common_krylov_data(isub_loc)%vec_in  => bicgstab_data(isub_loc)%soli
      end do

      call levels_postprocess_solution(common_krylov_data,lcommon_krylov_data)
!-----profile
      if (profile) then
         call MPI_BARRIER(comm_all,ierr)
         call time_end(t_postproc)
         if (myid.eq.0) then
            call time_print('postprocessing of solution',t_postproc)
         end if
      end if
!-----profile

      ! Clear memory of BICGSTAB
      do isub_loc = 1,nsub_loc
         nullify(common_krylov_data(isub_loc)%vec_in)
         nullify(common_krylov_data(isub_loc)%vec_out)
      end do
      deallocate(common_krylov_data)
      do isub_loc = 1,nsub_loc
         deallocate(bicgstab_data(isub_loc)%soli)
         deallocate(bicgstab_data(isub_loc)%resi)
         deallocate(bicgstab_data(isub_loc)%resistab)
         deallocate(bicgstab_data(isub_loc)%v)
         deallocate(bicgstab_data(isub_loc)%p)
         deallocate(bicgstab_data(isub_loc)%y)
         deallocate(bicgstab_data(isub_loc)%z)
         deallocate(bicgstab_data(isub_loc)%s)
         deallocate(bicgstab_data(isub_loc)%t)
      end do
      deallocate(bicgstab_data)

!-----profile
      if (profile) then
         call MPI_BARRIER(comm_all,ierr)
         call time_end(t_krylov_solve)
         if (myid.eq.0) then
            call time_print('solution by Krylov method',t_krylov_solve)
         end if
      end if
!-----profile

      end subroutine

    !**************************************************************************************************
          subroutine krylov_bddcsteepestdescent(comm_all,tol,maxit,ndecrmax, num_iter,converged_reason)
    !**************************************************************************************************
    ! subroutine realizing steepest descent iteration algorithm with vectors distributed by subdomains

    ! module for preconditioner
          use module_levels
    ! Program name
          use module_utils

          implicit none
          
          include "mpif.h"

          ! parallel variables
          integer,intent(in) :: comm_all 

          ! limit on iterations
          integer,intent(in) :: maxit

          ! limit on iterations with increasing residual
          integer,intent(in) :: ndecrmax

          ! desired accuracy of relative residual
          real(kr),intent(in) :: tol

          ! resulting number of iterations
          integer,intent(out) :: num_iter

          ! convergence reason
          !  =  0 - converged relative residual
          !  = -1 - reached limit on number of iterations
          !  = -2 - reached limit on number of iterations with nondecreasing residual
          integer,intent(out) :: converged_reason

          ! local vars
          character(*),parameter:: routine_name = 'KRYLOV_BDDCSTEEPESTDESCENT'
          integer,parameter :: ilevel = 1

          ! data for storing actual data
          integer ::                                              lsteepestdescent_data
          type (steepestdescent_data_type), allocatable, target :: steepestdescent_data(:)

          ! data for auxiliary manipulation with preconditioner and system matrix 
          integer ::                                     lcommon_krylov_data
          type (common_krylov_data_type), allocatable ::  common_krylov_data(:)

          integer :: myid
          integer :: nsub, nsub_loc
          integer :: isub_loc, i
          integer :: iter, ndecr
          integer :: ndofis, nnodis
          integer :: nrhs_use, icol, offi, lvec

          ! steepest descent vars - one entry per right-hand side column
          real(kr) :: normres2_sub, rz_sub, zaz_sub
          real(kr),allocatable :: normrhs(:), normres2(:), normres(:), normres2_loc(:)
          real(kr),allocatable :: rz(:), rz_loc(:)
          real(kr),allocatable :: zaz(:), zaz_loc(:)
          real(kr),allocatable :: alpha(:)
          real(kr),allocatable :: relres(:)
          real(kr) :: lastres

          ! MPI vars
          integer :: ierr

          ! time variables
          real(kr) :: t_postproc, t_solve

    !-----profile
          if (profile) then
             call MPI_BARRIER(comm_all,ierr)
             call time_start
          end if
    !-----profile

          ! orient in the communicator
          call MPI_COMM_RANK(comm_all,myid,ierr)

          ! find number of subdomains
          call levels_get_number_of_subdomains(ilevel,nsub,nsub_loc)

          ! find number of right-hand sides batched together in this solve
          call levels_get_nrhs(ilevel,nrhs_use)

          allocate(normrhs(nrhs_use), normres2(nrhs_use), normres(nrhs_use), normres2_loc(nrhs_use))
          allocate(rz(nrhs_use), rz_loc(nrhs_use))
          allocate(zaz(nrhs_use), zaz_loc(nrhs_use))
          allocate(alpha(nrhs_use))
          allocate(relres(nrhs_use))

          ! prepare data and memory for steepest descent
          lcommon_krylov_data = nsub_loc
          allocate(common_krylov_data(lcommon_krylov_data))
          lsteepestdescent_data = nsub_loc
          allocate(steepestdescent_data(lsteepestdescent_data))
          do isub_loc = 1,nsub_loc
             call levels_dd_get_interface_size(ilevel,isub_loc, ndofis, nnodis)
             steepestdescent_data(isub_loc)%lsoli = ndofis*nrhs_use
             allocate(steepestdescent_data(isub_loc)%soli(steepestdescent_data(isub_loc)%lsoli))
             steepestdescent_data(isub_loc)%lresi = ndofis*nrhs_use
             allocate(steepestdescent_data(isub_loc)%resi(steepestdescent_data(isub_loc)%lresi))

             steepestdescent_data(isub_loc)%lz = ndofis*nrhs_use
             allocate(steepestdescent_data(isub_loc)%z(steepestdescent_data(isub_loc)%lz))
             steepestdescent_data(isub_loc)%laz = ndofis*nrhs_use
             allocate(steepestdescent_data(isub_loc)%az(steepestdescent_data(isub_loc)%laz))
          end do

          do isub_loc = 1,nsub_loc
             ! prepare initial solution and right-hand side
             call levels_prepare_interface_initial_data(isub_loc,&
                       steepestdescent_data(isub_loc)%soli,steepestdescent_data(isub_loc)%lsoli,&
                       steepestdescent_data(isub_loc)%resi,steepestdescent_data(isub_loc)%lresi)
             ! fix boundary conditions in residual to zero
             call levels_dd_fix_bc_interface_dual(ilevel,isub_loc,&
                       steepestdescent_data(isub_loc)%resi,steepestdescent_data(isub_loc)%lresi,nrhs_use)
          end do

          ! get initial residual
          ! r_0 = g - A*u_0
          ! au = A*u_0
          ! first set pointers to soli and ap
          do isub_loc = 1,nsub_loc
             common_krylov_data(isub_loc)%lvec_in  = steepestdescent_data(isub_loc)%lsoli
             common_krylov_data(isub_loc)%vec_in  => steepestdescent_data(isub_loc)%soli
             common_krylov_data(isub_loc)%lvec_out = steepestdescent_data(isub_loc)%laz
             common_krylov_data(isub_loc)%vec_out => steepestdescent_data(isub_loc)%az
          end do
          call levels_sm_apply(common_krylov_data,lcommon_krylov_data)

          ! update residual
          ! r_0 = g - A*u_0
          do isub_loc = 1,nsub_loc
             steepestdescent_data(isub_loc)%resi = steepestdescent_data(isub_loc)%resi - steepestdescent_data(isub_loc)%az
          end do
          ! fix boundary conditions in residual to zero
          do isub_loc = 1,nsub_loc
             call levels_dd_fix_bc_interface_dual(ilevel,isub_loc,&
                     steepestdescent_data(isub_loc)%resi,steepestdescent_data(isub_loc)%lresi,nrhs_use)
          end do

          ! compute norm of right-hand side
          do icol = 1,nrhs_use
             normres2_loc(icol) = 0._kr
             do isub_loc = 1,nsub_loc
                lvec = steepestdescent_data(isub_loc)%lresi/nrhs_use
                offi = (icol-1)*lvec
                call levels_dd_dotprod_local(ilevel,isub_loc,&
                                             steepestdescent_data(isub_loc)%resi(offi+1:offi+lvec),lvec, &
                                             steepestdescent_data(isub_loc)%resi(offi+1:offi+lvec),lvec, &
                                             normres2_sub)
                normres2_loc(icol) = normres2_loc(icol) + normres2_sub
             end do
          end do
    !***************************************************************PARALLEL
          call MPI_ALLREDUCE(normres2_loc,normres2, nrhs_use, MPI_DOUBLE_PRECISION,&
                             MPI_SUM, comm_all, ierr)
    !***************************************************************PARALLEL
          normrhs = sqrt(normres2)
          if (debug) then
             if (myid.eq.0) then
                call info(routine_name,'Norm of the right-hand side =',maxval(normrhs))
             end if
          end if

          ! Check of zero right-hand side => all zero solution
          if (all(normrhs.eq.0.0D0)) then
             if (myid.eq.0) then
                call warning(routine_name,'initial residual zero => initial solution exact')
             end if
             return
          end if

    ! Setting up the properties for decreasing residual
          ndecr   = 0
          lastres = 1.0_kr


    !***********************************************************************
    !*************************MAIN LOOP OVER ITERATIONS*********************
    !***********************************************************************
          do iter = 1,maxit

             ! Action of preconditioner M on vector resi
             ! z = M*resi
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,' Action of preconditioner')
                end if
             end if
             ! first set properly pointers
             do isub_loc = 1,nsub_loc
                common_krylov_data(isub_loc)%lvec_in  = steepestdescent_data(isub_loc)%lresi
                common_krylov_data(isub_loc)%vec_in  => steepestdescent_data(isub_loc)%resi
                common_krylov_data(isub_loc)%lvec_out = steepestdescent_data(isub_loc)%lz
                common_krylov_data(isub_loc)%vec_out => steepestdescent_data(isub_loc)%z
             end do
             call levels_pc_apply(common_krylov_data,lcommon_krylov_data)

             ! find A*z
             ! az = A*z
             ! first set pointers to soli and ap
             do isub_loc = 1,nsub_loc
                common_krylov_data(isub_loc)%lvec_in  = steepestdescent_data(isub_loc)%lz
                common_krylov_data(isub_loc)%vec_in  => steepestdescent_data(isub_loc)%z
                common_krylov_data(isub_loc)%lvec_out = steepestdescent_data(isub_loc)%laz
                common_krylov_data(isub_loc)%vec_out => steepestdescent_data(isub_loc)%az
             end do
             call levels_sm_apply(common_krylov_data,lcommon_krylov_data)

             ! determine ( r' * z ) and ( z' * A * z ) per column
             do icol = 1,nrhs_use
                rz_loc(icol)  = 0._kr
                zaz_loc(icol) = 0._kr
                do isub_loc = 1,nsub_loc
                   lvec = steepestdescent_data(isub_loc)%lresi/nrhs_use
                   offi = (icol-1)*lvec
                   call levels_dd_dotprod_local(ilevel,isub_loc, &
                                                steepestdescent_data(isub_loc)%resi(offi+1:offi+lvec),lvec, &
                                                steepestdescent_data(isub_loc)%z(offi+1:offi+lvec),lvec, &
                                                rz_sub)
                   rz_loc(icol) = rz_loc(icol) + rz_sub
                   call levels_dd_dotprod_local(ilevel,isub_loc, &
                                                steepestdescent_data(isub_loc)%z(offi+1:offi+lvec),lvec, &
                                                steepestdescent_data(isub_loc)%az(offi+1:offi+lvec),lvec, &
                                                zaz_sub)
                   zaz_loc(icol) = zaz_loc(icol) + zaz_sub
                end do
             end do
    !***************************************************************PARALLEL
             call MPI_ALLREDUCE(rz_loc,rz, nrhs_use, MPI_DOUBLE_PRECISION, &
                                MPI_SUM, comm_all, ierr)
             call MPI_ALLREDUCE(zaz_loc,zaz, nrhs_use, MPI_DOUBLE_PRECISION, &
                                MPI_SUM, comm_all, ierr)
    !***************************************************************PARALLEL

             ! determine alpha
             ! alpha = ( r' * z ) / ( z' * A * z )
             alpha = rz / zaz

             ! update solution and residual
             ! soli = soli + alpha * z
             ! resi = resi - alpha * Az
             do isub_loc = 1,nsub_loc
                lvec = steepestdescent_data(isub_loc)%lsoli/nrhs_use
                do icol = 1,nrhs_use
                   offi = (icol-1)*lvec
                   do i = 1,lvec
                      steepestdescent_data(isub_loc)%soli(offi+i) = steepestdescent_data(isub_loc)%soli(offi+i) &
                                                                  + alpha(icol) * steepestdescent_data(isub_loc)%z(offi+i)
                      steepestdescent_data(isub_loc)%resi(offi+i) = steepestdescent_data(isub_loc)%resi(offi+i) &
                                                                  - alpha(icol) * steepestdescent_data(isub_loc)%az(offi+i)
                   end do
                end do
                call levels_dd_fix_bc_interface_dual(ilevel,isub_loc,&
                                           steepestdescent_data(isub_loc)%resi,steepestdescent_data(isub_loc)%lresi,&
                                           nrhs_use)
             end do

             ! determine norm of residual
             ! normres = ||resi||
             do icol = 1,nrhs_use
                normres2_loc(icol) = 0._kr
                do isub_loc = 1,nsub_loc
                   lvec = steepestdescent_data(isub_loc)%lresi/nrhs_use
                   offi = (icol-1)*lvec
                   call levels_dd_dotprod_local(ilevel,isub_loc, &
                                                steepestdescent_data(isub_loc)%resi(offi+1:offi+lvec),lvec, &
                                                steepestdescent_data(isub_loc)%resi(offi+1:offi+lvec),lvec, &
                                                normres2_sub)
                   normres2_loc(icol) = normres2_loc(icol) + normres2_sub
                end do
             end do
    !***************************************************************PARALLEL
             call MPI_ALLREDUCE(normres2_loc,normres2, nrhs_use, MPI_DOUBLE_PRECISION, &
                                MPI_SUM, comm_all, ierr)
    !***************************************************************PARALLEL
             normres = sqrt(normres2)
             if (debug) then
                if (myid.eq.0) then
                   call info(routine_name,'normres =',maxval(normres))
                end if
             end if

             ! Evaluation of stopping criterion
             relres = normres/normrhs

    ! Print residual to screen
             if (myid.eq.0) then
                call info (routine_name, 'iteration: ',iter)
                call info (routine_name, '          relative residual: ',maxval(relres))
             end if

    ! Check convergence
    !  relres < tol
             if (all(relres.lt.tol)) then
                if (myid.eq.0) then
                   call info (routine_name, ': Number of steepest descent iterations: ',iter )
                end if
                num_iter = iter
                converged_reason = 0
                exit
             end if

             ! Check number of iterations
             if (iter.eq.maxit) then
                if (myid.eq.0) then
                   call warning(routine_name,'Maximal number of iterations reached, precision not achieved.')
                end if
                num_iter = iter
                converged_reason = -1
                exit
             end if

             ! Check of decreasing of residual
             if (maxval(relres).lt.lastres) then
                ndecr = 0
             else
                ndecr = ndecr + 1
                if (ndecr.ge.ndecrmax) then
                   if (myid.eq.0) then
                      call error(routine_name,'Residual did not decrease for maximal number of iterations:',ndecrmax)
                   end if
                end if
             end if
             lastres = maxval(relres)

          end do
    !*************************END OF MAIN LOOP OVER ITERATIONS**************

      ! Postprocessing of solution - computing interior values
!-----profile
      if (profile) then
         call MPI_BARRIER(comm_all,ierr)
         call time_start
      end if
!-----profile
      ! first set pointers to soli
      do isub_loc = 1,nsub_loc
         common_krylov_data(isub_loc)%lvec_in  = steepestdescent_data(isub_loc)%lsoli
         common_krylov_data(isub_loc)%vec_in  => steepestdescent_data(isub_loc)%soli
      end do

      call levels_postprocess_solution(common_krylov_data,lcommon_krylov_data)
      if (profile) then
         call MPI_BARRIER(comm_all,ierr)
         call time_end(t_postproc)
         if (myid.eq.0) then
            call time_print('postprocessing of solution',t_postproc)
         end if
      end if

      ! Clear memory of BICGSTAB
      do isub_loc = 1,nsub_loc
         nullify(common_krylov_data(isub_loc)%vec_in)
         nullify(common_krylov_data(isub_loc)%vec_out)
      end do
      deallocate(common_krylov_data)
      do isub_loc = 1,nsub_loc
         deallocate(steepestdescent_data(isub_loc)%soli)
         deallocate(steepestdescent_data(isub_loc)%resi)

         deallocate(steepestdescent_data(isub_loc)%z)
         deallocate(steepestdescent_data(isub_loc)%az)
      end do
      deallocate(steepestdescent_data)

!-----profile
      if (profile) then
         call MPI_BARRIER(comm_all,ierr)
         call time_end(t_solve)
         if (myid.eq.0) then
            call time_print('solution by steepest descent method',t_solve)
         end if
      end if
!-----profile

      end subroutine

  !***********************************************************************************
      subroutine krylov_reortho_residal(comm_all, vtv,lvtv, krylov_data,lkrylov_data)
  !***********************************************************************************
      ! reorthogonalize residual
      use module_levels
      use module_utils

      implicit none
      
      include "mpif.h"

      ! parallel variables
      integer,intent(in) :: comm_all 

      ! factorized matrix V'*V
      integer,intent(in) ::  lvtv
      real(kr),intent(in) ::  vtv(lvtv,lvtv)

      ! data for PCG
      integer,intent(in) ::                         lkrylov_data
      type(common_krylov_data_type),intent(inout) :: krylov_data(lkrylov_data) 

      ! local vars
      character(*),parameter:: routine_name = 'KRYLOV_REORTHO_RESIDUAL'
      integer,parameter :: ilevel = 1

      integer ::              lvtr
      real(kr), allocatable :: vtr(:)
      real(kr), allocatable :: vtr_loc(:)
      real(kr) :: vtr_sub

      integer :: isub_loc, ibasis, nsub, nsub_loc 
      integer :: ldvtv, ldvtr
      integer :: ierr
      integer :: lapack_info

      ! find number of subdomains
      call levels_get_number_of_subdomains(ilevel,nsub,nsub_loc)

      lvtr     = nactive_cols_recycling_basis 
      allocate(vtr_loc(lvtr))
      vtr_loc = 0._kr
      allocate(vtr(lvtr))

      ! V'*res
      do ibasis = 1,nactive_cols_recycling_basis
         do isub_loc = 1,nsub_loc
            call levels_dd_dotprod_local(ilevel,isub_loc,&
                                         recycling_basis(isub_loc)%v(:,ibasis,1),recycling_basis(isub_loc)%lv1, &
                                         krylov_data(isub_loc)%vec_in,krylov_data(isub_loc)%lvec_in, &
                                         vtr_sub)
            vtr_loc(ibasis) = vtr_loc(ibasis) + vtr_sub
         end do
      end do
!***************************************************************PARALLEL
      call MPI_ALLREDUCE(vtr_loc,vtr, lvtr, MPI_DOUBLE_PRECISION,&
                         MPI_SUM, comm_all, ierr) 
!***************************************************************PARALLEL
      deallocate(vtr_loc)

      ! solve (V'V) x = V'*res

      ldvtv = max(1,lvtv)
      ldvtr = max(1,lvtr)
      call DPOTRS('U', lvtv, 1, vtv, ldvtv, vtr, ldvtr, lapack_info)
      if (lapack_info /= 0) then 
         call error(routine_name, 'Error in Cholesky solve', lapack_info)
      end if

      ! correct search direction vector
      ! res <- res - V*(V'V)^(-1)*V'*res
      do isub_loc = 1,nsub_loc
         krylov_data(isub_loc)%vec_in = krylov_data(isub_loc)%vec_in &
                                      - matmul(recycling_basis(isub_loc)%v(:,1:nactive_cols_recycling_basis,1), &
                                               vtr(1:nactive_cols_recycling_basis) )
      end do

      deallocate(vtr)

      end subroutine

  !*********************************************************************************
      subroutine krylov_orthogonalize_cgs(comm_all,krylov_data,lkrylov_data, nu,lnu)
  !*********************************************************************************
      ! project vector P onto the stored Krylov space A*p
      ! using classical Gram-Schmidt orthogonalization
      use module_levels
      use module_densela
      use module_utils

      implicit none
      
      include "mpif.h"

      ! parallel variables
      integer,intent(in) :: comm_all 

      ! data for PCG
      integer,intent(in) ::                         lkrylov_data
      type(common_krylov_data_type),intent(inout) :: krylov_data(lkrylov_data) 

      ! data for recycling according to Saad
      integer,intent(in) ::   lnu
      real(kr),intent(out) :: nu(lnu)

      ! local vars
      character(*),parameter:: routine_name = 'KRYLOV_ORTHOGONALIZE_CGS'
      integer,parameter :: ilevel = 1

      integer ::              lwtp
      real(kr), allocatable :: wtp(:)
      real(kr), allocatable :: wtp_loc(:)
      real(kr) :: wtp_sub
      integer ::              laux
      real(kr), allocatable :: aux(:)

      ! LAPACK
      integer :: lapack_info
      integer :: incx, incy
      character(1) :: trans
      real(kr) :: lapack_alpha, lapack_beta

      integer :: isub_loc, ibasis, nsub, nsub_loc 
      integer :: ierr

      ! find number of subdomains
      call levels_get_number_of_subdomains(ilevel,nsub,nsub_loc)

      lwtp     = nactive_cols_recycling_basis 
      allocate(wtp_loc(lwtp))
      wtp_loc = 0._kr
      allocate(wtp(lwtp))

      ! W'*p
      do isub_loc = 1,nsub_loc
         ! copy the vector to auxiliary value
         laux = krylov_data(isub_loc)%lvec_in
         allocate(aux(laux))
         aux = krylov_data(isub_loc)%vec_in
         ! apply the weight for partition of unity
         call levels_dd_weightsi_apply(1,isub_loc,aux,laux)
         !do ibasis = 1,nactive_cols_recycling_basis
         !   call levels_dd_dotprod_local(ilevel,isub_loc,&
         !                                recycling_basis(isub_loc)%w(:,ibasis),recycling_basis(isub_loc)%lw1, &
         !                                krylov_data(isub_loc)%vec_in,krylov_data(isub_loc)%lvec_in, &
         !                                wtp_sub)
         !   wtp_loc(ibasis) = wtp_loc(ibasis) + wtp_sub
         !end do
         !wtp_loc = wtp_loc + matmul(transpose(recycling_basis(isub_loc)%w(:,1:nactive_cols_recycling_basis)), &
         !                           aux)
         trans = 'T'
         lapack_alpha = 1._kr
         lapack_beta  = 1._kr
         incx  = 1
         incy  = 1
         if (recycling_basis(isub_loc)%is_dv_prepared) then
            ! use the GPU version
            call densela_gemv_matrix_on_gpu(DENSELA_MAGMA, trans, &
                                            recycling_basis(isub_loc)%lw1, nactive_cols_recycling_basis, &
                                            lapack_alpha, recycling_basis(isub_loc)%dw, recycling_basis(isub_loc)%lw1, &
                                            aux, incx, lapack_beta, wtp_loc, incy)
         else
            ! use the CPU version
            call densela_gemv(DENSELA_LAPACK, trans, &
                              recycling_basis(isub_loc)%lw1, nactive_cols_recycling_basis, &
                              lapack_alpha, recycling_basis(isub_loc)%w, recycling_basis(isub_loc)%lw1, &
                              aux, incx, lapack_beta, wtp_loc, incy)
         end if
         deallocate(aux)
      end do
!***************************************************************PARALLEL
      call MPI_ALLREDUCE(wtp_loc,wtp, lwtp, MPI_DOUBLE_PRECISION,&
                         MPI_SUM, comm_all, ierr) 
!***************************************************************PARALLEL
      deallocate(wtp_loc)

      ! inv(V'W) * W' * p
      call recycling_solve_vtw(wtp,lwtp)
      !wtp = wtp * recycling_idvtw(1:nactive_cols_recycling_basis)

      ! At this point, wtp is nu by Saad 2000
      nu = wtp

      ! correct search direction vector
      ! p <- p - V*inv(D)*W'p = p - V*IDIAG*W'p
      do isub_loc = 1,nsub_loc
         !krylov_data(isub_loc)%vec_in = krylov_data(isub_loc)%vec_in &
         !                             - matmul(recycling_basis(isub_loc)%v(:,1:nactive_cols_recycling_basis), &
         !                                      wtp(1:nactive_cols_recycling_basis) )
         trans = 'N'
         lapack_alpha = -1._kr
         lapack_beta  =  1._kr
         incx  = 1
         incy  = 1
         if (recycling_basis(isub_loc)%is_dv_prepared) then
            ! use the GPU version
            call densela_gemv_matrix_on_gpu(DENSELA_MAGMA, trans, &
                                            recycling_basis(isub_loc)%lv1, nactive_cols_recycling_basis, &
                                            lapack_alpha, recycling_basis(isub_loc)%dv, recycling_basis(isub_loc)%lv1, &
                                            wtp, incx, lapack_beta, krylov_data(isub_loc)%vec_in, incy)
         else
            ! use the CPU version
            call densela_gemv(DENSELA_LAPACK, trans, &
                              recycling_basis(isub_loc)%lv1, nactive_cols_recycling_basis, &
                              lapack_alpha, recycling_basis(isub_loc)%v, recycling_basis(isub_loc)%lv1, &
                              wtp, incx, lapack_beta, krylov_data(isub_loc)%vec_in, incy)
         end if
      end do

      deallocate(wtp)

      end subroutine

  !**********************************************************************************
      subroutine krylov_orthogonalize_icgs(comm_all,krylov_data,lkrylov_data, nu,lnu)
  !**********************************************************************************
      ! project vector P onto the stored Krylov space A*p
      ! using iterated classical Gram-Schmidt orthogonalization
      ! based on Algorithm A3 from 
      ! Tebbens, Hnetynkova, Plesinger, Strakos, Tichy
      ! Analyza metod pro maticove vypocty
      ! Matfyzpress, Praha, 2012

      use module_levels
      use module_utils

      implicit none
      
      include "mpif.h"

      ! parallel variables
      integer,intent(in) :: comm_all 

      ! data for PCG
      integer,intent(in) ::                         lkrylov_data
      type(common_krylov_data_type),intent(inout) :: krylov_data(lkrylov_data) 

      ! data for recycling according to Saad
      integer,intent(in) ::   lnu
      real(kr),intent(out) :: nu(lnu)

      ! local vars
      integer :: i

      integer :: laux
      real(kr),allocatable :: aux(:)

      ! perform two iterations of classical Gram-Schmidt
      laux = lnu
      allocate(aux(laux))
      do i = 1,2
         call krylov_orthogonalize_cgs( comm_all, krylov_data, lkrylov_data, aux, laux)
         ! store nu only from the first iteration of the iterative Gram-Schmidt
         if (i == 1) then
            nu = aux
         else
            nu = nu + aux
         end if
      end do
      deallocate(aux)

      end subroutine

  !!*************************************************************************
  !    subroutine krylov_orthogonalize_mgs(comm_all,krylov_data,lkrylov_data)
  !!*************************************************************************
  !    ! project vector P onto the stored Krylov space A*p
  !    ! using modified Gram-Schmidt orthogonalization
  !    ! this algorithm needs a lot of synchronization by global MPI functions
  !    use module_levels
  !    use module_utils

  !    implicit none
  !    
  !    include "mpif.h"

  !    ! parallel variables
  !    integer,intent(in) :: comm_all 

  !    ! data for PCG
  !    integer,intent(in) ::                         lkrylov_data
  !    type(common_krylov_data_type),intent(inout) :: krylov_data(lkrylov_data) 

  !    ! local vars
  !    character(*),parameter:: routine_name = 'KRYLOV_ORTHOGONALIZE_MGS'
  !    integer,parameter :: ilevel = 1

  !    real(kr) :: wtp
  !    real(kr) :: wtp_loc
  !    real(kr) :: wtp_sub

  !    integer :: isub_loc, ibasis, nsub, nsub_loc 
  !    integer :: ierr

  !    ! find number of subdomains
  !    call levels_get_number_of_subdomains(ilevel,nsub,nsub_loc)

  !    ! W'*p
  !    do ibasis = 1,nactive_cols_recycling_basis
  !       wtp_loc = 0._kr
  !       do isub_loc = 1,nsub_loc
  !          call levels_dd_dotprod_local(ilevel,isub_loc,&
  !                                       recycling_basis(isub_loc)%w(:,ibasis),recycling_basis(isub_loc)%lw1, &
  !                                       krylov_data(isub_loc)%vec_in,krylov_data(isub_loc)%lvec_in, &
  !                                       wtp_sub)
  !          wtp_loc = wtp_loc + wtp_sub
  !       end do
!*!**************************************************************PARALLEL
  !       call MPI_ALLREDUCE(wtp_loc,wtp, 1, MPI_DOUBLE_PRECISION,&
  !                          MPI_SUM, comm_all, ierr) 
!*!**************************************************************PARALLEL

  !       ! inv(D) * W' * p
  !       !wtp = wtp * recycling_idvtw(ibasis)

  !       ! correct search direction vector
  !       ! p <- p - V*inv(D)+W'p = p - V*IDIAG*W'p
  !       do isub_loc = 1,nsub_loc
  !          krylov_data(isub_loc)%vec_in = krylov_data(isub_loc)%vec_in &
  !                                       - wtp * recycling_basis(isub_loc)%v(:,ibasis) 
  !       end do
  !    end do

  !    end subroutine

      !***************************************
      subroutine recycling_solve_vtw(vec,lvec)
      !***************************************
      ! application of the inverse of the diagonal matrix in recycling
      use module_utils

      implicit none

      integer,intent(in)     :: lvec
      real(kr),intent(inout) ::  vec(lvec) 

      ! local vars
      character(*),parameter:: routine_name = 'RECYCLING_SOLVE_VTW'
      integer :: lapack_info 
      integer :: ldvtw, ldvec

      if (lvec /= nactive_cols_recycling_basis) then
         call error( routine_name, 'size mismatch', lvec )
      end if
      if ( .not. recycling_is_inverse_prepared ) then
         call error( routine_name, 'VTW matrix is not prepared, cannot solve with it', lvec )
      end if

      ldvtw = max(1,recycling_lvtw)
      ldvec = max(1,lvec)
      call DPOTRS('U', recycling_lvtw, 1, recycling_vtw, ldvtw, vec, ldvec, lapack_info)
      if (lapack_info /= 0) then 
         call error(routine_name, 'Error in Cholesky solve:', lapack_info)
      end if

      end subroutine

      !****************************************************
      !subroutine recycling_apply_diagonal_inverse(vec,lvec)
      !!****************************************************
      !! application of the inverse of the diagonal matrix in recycling
      !use module_utils

      !implicit none

      !integer,intent(in)     :: lvec
      !real(kr),intent(inout) ::  vec(lvec) 

      !! local vars
      !character(*),parameter:: routine_name = 'RECYCLING_APPLY_DIAGONAL_INVERSE'
      !!integer :: nrhs 
      !!integer :: lapack_info 

      !if (lvec /= nactive_cols_recycling_basis) then
      !   call error( routine_name, 'size mismatch', lvec )
      !end if
      !! only diagonal
      !! do nothing because there are ones on the diagonal
      !!vec(1:lvec) = vec(1:lvec) * recycling_idvtw(1:nactive_cols_recycling_basis)

      !!print *, 'diagonal:', recycling_idvtw(1:nactive_cols_recycling_basis)
      
      !! actually apply the inverse of the Grammian
      !!if ( .not. recycling_is_inverse_prepared ) then
      !!   call error( routine_name, 'Gramian of the basis is not factorized', lvec )
      !!end if

      !!nrhs = 1
      !!call DGETRS('N', lvec, nrhs, recycling_vtw, lvec, recycling_ipiv, vec, lvec, lapack_info)
      !!if (lapack_info /= 0) then
      !!   call error( routine_name, 'error in LAPACK, info ', lapack_info )
      !!end if

      !end subroutine

      !***************************************************
      subroutine recycling_process_basis(comm_all,nbuffer, common_krylov_data)
      !***************************************************
      ! convert the stored search directions to a basis for deflation
      use module_levels
      use module_utils

      implicit none

      include "mpif.h"

      ! parallel variables
      integer,intent(in) :: comm_all 

      ! number of vectors from the buffer
      integer,intent(inout) :: nbuffer

      ! common Krylov data
      type (common_krylov_data_type), allocatable :: common_krylov_data(:)

      ! local vars
      character(*),parameter:: routine_name = 'RECYCLING_PROCESS_BASIS'

      integer,parameter :: ilevel = 1

      ! recycling strategy
      ! 0 - appending until full
      ! 1 - appending with replacement
      ! 2 - harmonic Ritz vectors
      integer,parameter :: recycling_strategy = 2

      integer :: isub_loc, nsub, nsub_loc
      integer :: room, nvectors_to_copy, lstored, nreplace, shift

      integer ::              lG
      real(kr), allocatable :: G(:,:)
      integer ::              lF
      real(kr), allocatable :: F(:,:)
      real(kr), allocatable :: eigvecs(:,:)

      integer :: lvtw22
      real(kr), allocatable :: vtw22(:,:)
      real(kr), allocatable :: vtw22_loc(:,:)
      real(kr) :: vtw22_sub
      integer :: nbuffer_reduced

      ! LAPACK QR related variables
      integer :: lapack_info
      ! LAPACK eigenproblems
      integer::              lwork2
      real(kr),allocatable :: work2(:)
      integer::              leigvals
      real(kr),allocatable :: eigvals(:)

      integer::              laux1, laux2
      real(kr),allocatable :: aux(:,:)

      real(kr) :: diff_ritz, norm_ritz, diff_ritz_rel

      integer :: nallvec, nstore, capacity, startv, endv, startw, endw, j
      integer :: nconverged
      integer :: myid, ierr
      integer :: ibasis, jbasis, jcol
      integer :: ind

      logical, parameter :: deflate_constant = .false.

      ! which part of the Ritz vectors consider in the deflation
      logical :: take_largest = .true.

      call MPI_COMM_RANK(comm_all,myid,ierr)

      ! find number of subdomains
      call levels_get_number_of_subdomains(ilevel,nsub,nsub_loc)

      ! construct V'*W for the new vectors, also called Ftilde in Ritz-based deflation below
      ! V'*W_(2,2)
      lvtw22 = nbuffer
      allocate(vtw22(lvtw22,lvtw22))
      allocate(vtw22_loc(lvtw22,lvtw22))
      vtw22_loc = 0._kr
      do isub_loc = 1,nsub_loc
         laux1 = recycling_basis(isub_loc)%lap_buffer1
         laux2 = nbuffer
         allocate(aux(laux1,laux2))
         aux = recycling_basis(isub_loc)%ap_buffer(:,1:nbuffer,1)
         do j = 1,nbuffer
            call levels_dd_weightsi_apply(1,isub_loc,aux(:,j),laux1)
         end do
         vtw22_loc = vtw22_loc + matmul(transpose(recycling_basis(isub_loc)%p_buffer(:,1:nbuffer,1)), &
                                        aux(:,1:nbuffer))
         deallocate(aux)
      !do ibasis = 1,nbuffer
      !   do jbasis = 1,nbuffer
      !      do isub_loc = 1,nsub_loc
      !         call levels_dd_dotprod_local(ilevel,isub_loc,&
      !                                      recycling_basis(isub_loc)%p_buffer(:,ibasis,1),recycling_basis(isub_loc)%lp_buffer1, &
      !                                      recycling_basis(isub_loc)%ap_buffer(:,jbasis,1),recycling_basis(isub_loc)%lap_buffer1, &
      !                                      vtw22_sub)
      !         vtw22_loc(ibasis,jbasis) = vtw22_loc(ibasis,jbasis) + vtw22_sub
      !      end do
      !   end do
      !end do
      end do
    !***************************************************************PARALLEL
      call MPI_ALLREDUCE(vtw22_loc,vtw22, lvtw22*lvtw22, &
                         MPI_DOUBLE_PRECISION, MPI_SUM, comm_all, ierr) 
    !***************************************************************PARALLEL
      deallocate(vtw22_loc)

      ! analyze the first row of VTW to see loss of orthogonality among the new direction vectors
      nbuffer_reduced = nbuffer
      if (nbuffer > 1) then
         !if (myid == 0) then
         !   write(*,'(a,a,50f9.6)') routine_name,': first row of VTW: ', vtw22(1,:)
         !end if
         do jcol = 2,nbuffer
            if (abs(vtw22(1,jcol)) > 1.e-8) then
               ! reduce the size of nbuffer
               nbuffer_reduced = max(1,jcol-1)
               exit
            end if
         end do
      end if
      if (nbuffer_reduced < nbuffer) then 
         if (myid == 0) then
            call warning(routine_name, "Reducing number of stored new vectors to: ", nbuffer_reduced)
         end if
      end if
      nbuffer = nbuffer_reduced

      select case (recycling_strategy)
      case(0)
         ! append buffered vectors to the stored basis until it is full

         do isub_loc = 1,nsub_loc
         
            room = recycling_basis(isub_loc)%lv2 - nactive_cols_recycling_basis
            nvectors_to_copy = min(nbuffer,room)

            recycling_basis(isub_loc)%v(:,nactive_cols_recycling_basis+1:nactive_cols_recycling_basis+nvectors_to_copy,1) = &
            recycling_basis(isub_loc)%p_buffer(:,1:nvectors_to_copy,1) 

            recycling_basis(isub_loc)%w(:,nactive_cols_recycling_basis+1:nactive_cols_recycling_basis+nvectors_to_copy,1) = &
            recycling_basis(isub_loc)%ap_buffer(:,1:nvectors_to_copy,1) 

         !   recycling_idvtw(nactive_cols_recycling_basis+1:nactive_cols_recycling_basis+nvectors_to_copy) = 1._kr
         end do
         ! increase the active basis
         nactive_cols_recycling_basis = nactive_cols_recycling_basis + nvectors_to_copy 

      case(1)
         ! append buffered vectors to the stored basis and shift it if it is full
         do isub_loc = 1,nsub_loc
         
            nreplace = (nactive_cols_recycling_basis + nbuffer) - recycling_basis(isub_loc)%lv2
            shift = max(0,nreplace)

            if (shift > 0) then
               lstored = nactive_cols_recycling_basis - shift
               recycling_basis(isub_loc)%v(:,1:lstored,1) = recycling_basis(isub_loc)%v(:,shift+1:nactive_cols_recycling_basis,1)
               recycling_basis(isub_loc)%w(:,1:lstored,1) = recycling_basis(isub_loc)%w(:,shift+1:nactive_cols_recycling_basis,1)

               !recycling_idvtw(nactive_cols_recycling_basis+1:nactive_cols_recycling_basis+nbuffer) = 1._kr
            end if

            recycling_basis(isub_loc)%v(:,nactive_cols_recycling_basis-shift+1:nactive_cols_recycling_basis-shift+nbuffer,1) = &
            recycling_basis(isub_loc)%p_buffer(:,1:nbuffer,1) 

            recycling_basis(isub_loc)%w(:,nactive_cols_recycling_basis-shift+1:nactive_cols_recycling_basis-shift+nbuffer,1) = &
            recycling_basis(isub_loc)%ap_buffer(:,1:nbuffer,1) 

            !recycling_idvtw(nactive_cols_recycling_basis+1:nactive_cols_recycling_basis+nbuffer) = 1._kr
         end do
         ! increase the active basis
         nactive_cols_recycling_basis = nactive_cols_recycling_basis - shift + nbuffer 

      case(2)
         ! compress the basis with harmonic Ritz vectors according to Saad 2000
         ! i.e., solve the eigenvalue problem
         ! W' M^(-1) W u = lambda V' W

         ! Number of recomputed Ritz vectors.
         nallvec = nactive_cols_recycling_basis + nbuffer

         ! Construct the left-hand side of the eigenvalue problem.
         lG = nallvec
         allocate(G(lG,lG))
         G = 0.
         if (nactive_cols_recycling_basis > 0) then

            ! the [1,1] block of the matrix is embedded from previous steps
            G(1:nactive_cols_recycling_basis,1:nactive_cols_recycling_basis) = recycling_YTGY

            ! the [1,2] block of the matrix is V'AV*Delta*L

            ! compute first the product of Delta * L
            do j = 1,nbuffer
               recycling_delta(1:nactive_cols_recycling_basis,j) &
                  = recycling_delta(1:nactive_cols_recycling_basis,j)   * recycling_L(j) &
                  - recycling_delta(1:nactive_cols_recycling_basis,j+1) * recycling_L(j) 
            end do
            ! now construct the [1,2] block
            G(1:nactive_cols_recycling_basis,nactive_cols_recycling_basis+1:nallvec) &
               = matmul(recycling_YTFY, recycling_delta(1:nactive_cols_recycling_basis,1:nbuffer))
            do j = 1,nbuffer
               G(1:nactive_cols_recycling_basis,nactive_cols_recycling_basis+j) & 
                  = G(1:nactive_cols_recycling_basis,nactive_cols_recycling_basis+j) &
                  * recycling_scaling_of_basis(j)
            end do
            
            ! the [2,1] block is symmetric
            G(nactive_cols_recycling_basis+1:nallvec,1:nactive_cols_recycling_basis) &
               = transpose(G(1:nactive_cols_recycling_basis,nactive_cols_recycling_basis+1:nallvec))
         end if
         ! the [2,2] block 
         G(nactive_cols_recycling_basis+1:nallvec,nactive_cols_recycling_basis+1:nallvec) = recycling_Gtilde(1:nbuffer,1:nbuffer)

         ! copy G to eigvecs, which will be overwritten by eigenvectors
         allocate(eigvecs(lG,lG))
         eigvecs = G

         !if (myid.eq.0) then
         !   write(*,'(a)') "Matrix G:"
         !   call write_matrix(6,G)
         !   !write(*,*) "scaling:", recycling_scaling_of_basis(1:nbuffer)
         !end if

         ! Construct the right-hand side of the eigenvalue problem.
         lF = nallvec
         allocate(F(lF,lF))
         F = 0.
         if (nactive_cols_recycling_basis > 0) then
            ! the [1,1] block of the matrix is embedded from previous steps
            F(1:nactive_cols_recycling_basis,1:nactive_cols_recycling_basis) = recycling_YTFY
            ! the block [1,2] and [2,1] blocks are zero
         end if
         ! the block [2,2] block should be close to identity, take it from VTW
         !do i = nactive_cols_recycling_basis+1,nallvec
         !   F(i,i) = 1.
         !end do
         F(nactive_cols_recycling_basis+1:nallvec,nactive_cols_recycling_basis+1:nallvec) = &
            vtw22(1:nbuffer,1:nbuffer)

         !if (myid.eq.0) then
         !   write(*,'(a)') "Matrix F:"
         !   !call write_matrix(6,F,'(E8.4)')
         !   call write_matrix(6,F)
         !end if

         ! Matrices G and F are ready, call LAPACK generalized eigensolver.
         leigvals = nallvec
         allocate(eigvals(leigvals))
         ! determine size of work array
         lwork2 = 1
         allocate(work2(lwork2))
         lwork2 = -1
         ! first call routine just to find optimal size of WORK2
         call DSYGV( 1,'V','U', nallvec, eigvecs, nallvec, F, nallvec, eigvals, work2,lwork2, lapack_info)
         if (lapack_info.ne.0) then
            call error(routine_name,'in LAPACK during finding size for eigenproblem solution:',lapack_info)
         end if
         lwork2 = int(work2(1))
         deallocate(work2)
         allocate(work2(lwork2))
         ! now call LAPACK to solve the eigenproblem
         ! eigenvectors are stored in eigvecs after the solve
         call DSYGV( 1,'V','U', nallvec, eigvecs, nallvec, F, nallvec, eigvals, work2,lwork2, lapack_info)
         deallocate(work2)
         if (lapack_info.ne.0) then
            call error(routine_name,'in LAPACK during solving eigenproblems:',lapack_info)
         end if

         ! Get the new basis from the smallest or largest eigenvalues.
         ! find the maximal capacity
         if (nsub_loc > 0) then
            capacity = recycling_basis(1)%lv2
         else
            capacity = 0
         end if

         ! Selection of size of the new recycling basis.
         nstore = min(nallvec, capacity)
         ! Which part of the spectrum do we want to take?
         if (take_largest) then
            startv = nallvec - nstore + 1
            endv   = startv+nactive_cols_recycling_basis - 1
            startw = endv+1
            endw   = nallvec
         else
            startv = 1
            endv   = startv+nactive_cols_recycling_basis - 1
            startw = endv+1
            endw   = nstore
         end if

         if (myid.eq.0) then
            call info(routine_name,'Condensing number of vectors', nallvec)
            call info(routine_name,'              to this number', nstore)
            !write(*,'(a,a,50f9.6)') routine_name,': harmonic Ritz values: ', eigvals(startv:endw)
            call info(routine_name,'minimal harmonic Ritz value: ', eigvals(startv))
            call info(routine_name,'maximal harmonic Ritz value: ', eigvals(endw))
         end if
         ! quit recomputing the Ritz vectors if they are converged
         if (.not.allocated(recycling_previous_eigvals)) then
            lrecycling_previous_eigvals = capacity
            allocate(recycling_previous_eigvals(lrecycling_previous_eigvals))
            recycling_previous_eigvals = 0._kr
         end if
         if (nstore == capacity) then ! it is no longer expanding
            if (all_ritz_values_must_be_converged) then
               ! difference in Ritz vectors measured component-wise, i.e. all Ritz values have to converge
               diff_ritz_rel = maxval(abs((eigvals(startv:endw)-recycling_previous_eigvals) / eigvals(startv:endw))) 
            else
               ! difference in Ritz vectors measured by norm
               diff_ritz = norm2(eigvals(startv:endw) - recycling_previous_eigvals) 
               norm_ritz = norm2(eigvals(startv:endw))
               diff_ritz_rel = diff_ritz / norm_ritz
            end if
            if (myid == 0) then
               write(*,'(a,a,50f13.6)') routine_name,': Difference in Ritz values ', diff_ritz_rel
            end if
            nconverged = 0
            if (diff_ritz_rel < tol_ritz_values) then
               is_recycling_ritz_converged = .true.
               ! count the number of converged Ritz values
               do j = endw, startv, -1
                  if (myid == 0) then
                     write(*,'(i8,2f13.8)') j, eigvals(j), abs((eigvals(j)-recycling_previous_eigvals(j-startv+1)) / eigvals(j)) 
                  end if
                  ! count the number of Ritz values converged to the required precision
                  if (abs((eigvals(j)-recycling_previous_eigvals(j-startv+1)) / eigvals(j)) < tol_ritz_values) then
                     nconverged = nconverged + 1
                  else
                     exit
                  end if
               end do
               ind = min(endw-nconverged+1,endw)
               if (myid == 0) then
                  write(*,'(a,a)') routine_name,': Ritz values and their relative difference'
                  write(*,'(a,a,i8)') routine_name,': Number of Ritz values converged to given precision: ', nconverged
                  write(*,'(a,a,f13.8,f13.8)') routine_name,': Final converged Ritz value and its precision: ', &
                  eigvals(ind), abs((eigvals(ind)-recycling_previous_eigvals(ind-startv+1)) / eigvals(ind))
               end if
            end if
         end if
         ! store eigvals - mind the shift in indexing
         recycling_previous_eigvals(1:nstore) = eigvals(startv:endw)
         ind_previous_eigvals = ind - (nallvec-nstore)
         deallocate(eigvals)

         ! If the Ritz values are converged, reduce the number of the stored vectors to 
         if (is_recycling_ritz_converged .and. nconverged < nstore) then
            if (nconverged > 0) then
               if (myid == 0) then
                  write(*,'(a,a,i8)') routine_name,': Reducing number of stored vectors to: ', nconverged
               end if
               nstore = nconverged
               if (take_largest) then
                  startv = nallvec - nstore + 1
                  endv   = startv+nactive_cols_recycling_basis - 1
                  startw = endv+1
                  endw   = nallvec
               else
                  call error(routine_name, "This functionality is not allowed for this case.")
               end if
            else
               call error(routine_name, "Ritz values are converged, but none of them is converged to the required precision.")
            end if
         end if

         ! Generate the matrices for the next step.
         if (allocated(recycling_YTGY)) then
            deallocate(recycling_YTGY)
         end if
         lrecycling_YTGY = nstore
         allocate(recycling_YTGY(lrecycling_YTGY,lrecycling_YTGY))
         recycling_YTGY = matmul(transpose(eigvecs(:,startv:endw)),matmul(G,eigvecs(:,startv:endw)))

         if (allocated(recycling_YTFY)) then
            deallocate(recycling_YTFY)
         end if
         lrecycling_YTFY = nstore
         allocate(recycling_YTFY(lrecycling_YTFY,lrecycling_YTFY))
         recycling_YTFY = matmul(transpose(eigvecs(:,startv:endw)),matmul(F,eigvecs(:,startv:endw)))

         ! Store the first eigenvectors to V and W
         do isub_loc = 1,nsub_loc
            recycling_basis(isub_loc)%v(:,1:nstore,1) &
               = matmul(recycling_basis(isub_loc)%v(:,1:nactive_cols_recycling_basis,1), &
                        eigvecs(1:nactive_cols_recycling_basis,startv:endw)) &
               + matmul(recycling_basis(isub_loc)%p_buffer(:,1:nbuffer,1), &
                        eigvecs(nactive_cols_recycling_basis+1:nallvec,startv:endw))
            recycling_basis(isub_loc)%w(:,1:nstore,1) &
               = matmul(recycling_basis(isub_loc)%w(:,1:nactive_cols_recycling_basis,1), &
                        eigvecs(1:nactive_cols_recycling_basis,startv:endw)) &
               + matmul(recycling_basis(isub_loc)%ap_buffer(:,1:nbuffer,1), &
                        eigvecs(nactive_cols_recycling_basis+1:nallvec,startv:endw))
         end do
         nactive_cols_recycling_basis = nstore

         deallocate(eigvecs)
         deallocate(G)
         deallocate(F)

         ! deflate a constant vector, e.g. to be able to solve a pure Neumann problem
         if (deflate_constant .and. nactive_cols_recycling_basis > 0) then
            do isub_loc = 1,nsub_loc
               recycling_basis(isub_loc)%v(:,1:1,1) = 1._kr
               common_krylov_data(isub_loc)%lvec_in  = recycling_basis(isub_loc)%lv1
               common_krylov_data(isub_loc)%vec_in  => recycling_basis(isub_loc)%v(:,1,1)
               common_krylov_data(isub_loc)%lvec_out = recycling_basis(isub_loc)%lw1
               common_krylov_data(isub_loc)%vec_out => recycling_basis(isub_loc)%w(:,1,1)
            end do
            call levels_sm_apply(common_krylov_data,nsub_loc)
         end if
      end select

      ! Sign the VTW matrix as outdated due to the update of the recycling basis.
      recycling_is_inverse_prepared = .false.

      end subroutine

      !**********************************************************************
      subroutine krylov_is_recycling_ritz_converged(recycling_ritz_converged)
      !**********************************************************************
      ! Routine to check if the harmonic Ritz values are already converged
      ! Just gets the module private variable.
            implicit none
            logical,intent(out) :: recycling_ritz_converged

            recycling_ritz_converged = is_recycling_ritz_converged
      end subroutine

      !**********************************************************************
      subroutine krylov_get_spectral_bounds_estimate(eigmin, eigmax)
      !**********************************************************************
      ! Routine to check if the harmonic Ritz values are already converged
      ! Just gets the module private variable.
            use module_levels
            use module_utils
            implicit none

            ! estimated bounds on eigenvalues
            real(kr),intent(out) :: eigmin, eigmax

            ! auxiliary variables
            character(*),parameter:: routine_name = 'KRYLOV_GET_SPECTRAL_BOUNDS_ESTIMATE'

            real(kr) :: smallest_ritz_value, lanczos_eigenvalue

            ! For BDDC, the lowest eigenvalue is 1.
            eigmin = 1._kr
            ! Get the estimate from the harmonic Ritz values.
            if (.not. allocated(recycling_previous_eigvals) .or. .not. is_recycling_ritz_converged) then
               call error(routine_name, "Ritz values not allocated, or they are not converged.")
            end if
            !smallest_ritz_value = recycling_previous_eigvals(1)
            smallest_ritz_value = recycling_previous_eigvals(ind_previous_eigvals)
            lanczos_eigenvalue  = previous_eigmax_from_lanczos
            !eigmax = max(smallest_ritz_value,lanczos_eigenvalue)
            ! take as the bound the largest from minimal Ritz value and the largest estimate from the Lanczos process
            ! Three options to get the upper bound for Chebyshev:
            ! Get the estimate of the largest eigenvalue from the adaptive BDDC.
            !eigmax = levels_max_eigenvalue
            ! Get the estimate from the Ritz values from Krylov subspace recycling
            eigmax = smallest_ritz_value
            ! Get the estimate from previsus Lanzcos process in the Krylov solver
            !eigmax = lanczos_eigenvalue
      end subroutine

      !**************************************************************
      subroutine krylov_condsparse(myid,nw,d,ld,e,le, eigmin, eigmax)
      !**************************************************************
      ! Routine that estimates condition number of a real symmetric tridiagonal matrix 
      ! using LAPACK
            use module_utils
            implicit none
      
      ! ID of process
            integer,intent(in) :: myid

      ! used dimension of matrix
            integer,intent(in) :: nw
      
      ! diagonal of matrix
            integer,intent(in) :: ld
            real(kr),intent(in) :: d(ld)
      ! subdiagonal of matrix
            integer,intent(in) :: le
            real(kr),intent(in) :: e(le)
      
      ! estimate of the lowest eigenvalue
            real(kr),intent(out) :: eigmin

      ! estimate of the largest eigenvalue
            real(kr),intent(out) :: eigmax
      
            ! auxiliary variables
            character(*),parameter:: routine_name = 'KRYLOV_CONDSPARSE'
            integer ::  iaux
            real(kr) :: raux(1)
      
            ! LAPACK
            integer :: lapack_info
      
            ! checks
            if (ld.ne.nw .or. le .ne. ld-1) then
               call error(routine_name,'Dimensions mismatch.')
            end if
      
            ! return silently if only 1 or less iterations were performed
            if (nw.le.1) then
               eigmin = 1._kr
               eigmax = 1._kr
               return
            end if
      
            ! LAPACK routine for searching eigenvalues (returned in ascending order)
            iaux = 1
            call DSTEV( 'N', nw, d, e, raux, iaux, raux, lapack_info)
            !if (debug .and. myid == 0) then
            !   write(*,*) 'eigenvalues = '
            !   write(*,*) d(1:nw)
            !end if
      
            ! compute condition number
            eigmin = d(1)
            eigmax = d(nw)
            ! do not get the lowest eigenvalue from the Lanczos sequence - the Ritz value may not converge (cf Treffethen, Bau)
            if (debug .and. myid == 0) then
               write(*,*) 'eigmin = ',eigmin
               write(*,*) 'eigmax = ',eigmax
            end if
      
      end subroutine

      !*******************************
      subroutine krylov_set_profile_on
      !*******************************
      ! auxiliary routine to switch profiling flag on
      profile = .true.
      end subroutine
      
      !********************************
      subroutine krylov_set_profile_off
      !********************************
      ! auxiliary routine to switch profiling flag off
      profile = .false.
      end subroutine

      !*************************
      subroutine krylov_finalize
      !*************************
      use module_densela
      ! deallocating data from recycling
      !local vars
      integer :: i

      do i = 1, lrecycling_basis
         if (allocated(recycling_basis(i)%v)) then
            deallocate(recycling_basis(i)%v)
            recycling_basis(i)%lv1 = 0
            recycling_basis(i)%lv2 = 0
         end if
         if (recycling_basis(i)%is_dv_prepared) then
            call densela_clear_matrix_on_gpu(DENSELA_MAGMA, recycling_basis(i)%dv)
            recycling_basis(i)%is_dv_prepared = .false.
         end if
         if (allocated(recycling_basis(i)%w)) then
            deallocate(recycling_basis(i)%w)
            recycling_basis(i)%lw1 = 0
            recycling_basis(i)%lw2 = 0
         end if
         if (recycling_basis(i)%is_dw_prepared) then
            call densela_clear_matrix_on_gpu(DENSELA_MAGMA, recycling_basis(i)%dw)
            recycling_basis(i)%is_dw_prepared = .false.
         end if
      end do
      if (allocated(recycling_basis)) then
         deallocate(recycling_basis)
         lrecycling_basis = 0
         nactive_cols_recycling_basis = 0
      end if
      if (allocated(recycling_vtw)) then
         deallocate(recycling_vtw)
         recycling_lvtw = 0
      end if
      if (allocated(recycling_L)) then
         deallocate(recycling_L)
      end if
      if (allocated(recycling_Gtilde)) then
         deallocate(recycling_Gtilde)
      end if
      if (allocated(recycling_delta)) then
         deallocate(recycling_delta)
      end if
      if (allocated(recycling_scaling_of_basis)) then
         deallocate(recycling_scaling_of_basis)
      end if
      if (allocated(recycling_YTGY)) then
         deallocate(recycling_YTGY)
      end if
      if (allocated(recycling_previous_eigvals)) then
         deallocate(recycling_previous_eigvals)
      end if
      is_recycling_prepared = .false.

! finalize dense LA library
      if (krylov_use_gpus) then
         call densela_finalize(DENSELA_MAGMA)
      end if

      end subroutine

end module
