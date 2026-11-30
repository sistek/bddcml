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


! The main module supposed to be used from Fortran applications
! to exploit multilevel adaptive BDDC solver 
! Jakub Sistek, Praha 12/2010

module module_bddcml
!*******************
! Module for BDDCML interface
! Jakub Sistek, Praha 2015

use, intrinsic :: iso_fortran_env
implicit none

! type of real variables
integer,parameter,private :: kr = REAL64

contains

!*****************************************************************************************************************
subroutine bddcml_init(nl, nsublev,lnsublev, nsub_loc_1, comm_init, verbose_level, numbase, just_direct_solve_int) 
!*****************************************************************************************************************
! initialization of LEVELS module
      use module_levels, only : levels_init, levels_set_profile_on
      use module_utils , only : suppress_output_on, integer2logical, warning, error
      use module_krylov , only : krylov_set_profile_on
      implicit none
      include "mpif.h"

! given number of levels
      integer,intent(in) :: nl

! GLOBAL numbers of subdomains in all levels
      integer,intent(in) :: lnsublev
      integer,intent(in) ::  nsublev(lnsublev)

! LOCAL number of subdomains assigned to the process
!     >= 0 - number of local subdomains - sum up across processes to nsublev(1)
!     -1   - let solver decide, then the value is returned ( determining linear partition )
      integer, intent(inout):: nsub_loc_1 

! initial global communicator (possibly MPI_COMM_WORLD)
      integer, intent(in):: comm_init 

! level of verbosity
!     0 - only errors printed
!     1 - some output
!     2 - detailed output
      integer, intent(in):: verbose_level 

! first index of arrays ( 0 for C, 1 for Fortran )
      integer, intent(in) :: numbase

! if >0, only perform parallel solve by a direct solver, e.g. parallel MUMPS
! if ==0 perform regular solve by BDDC
      integer, intent(in)::     just_direct_solve_int 

      ! local vars
      character(*),parameter:: routine_name = 'BDDCML_INIT'
      logical :: just_direct_solve
      integer :: nproc, ierr

      call integer2logical(just_direct_solve_int,just_direct_solve)

      call MPI_COMM_SIZE(comm_init,nproc,ierr)
      if (nsublev(1) == 1 .and. nproc == 1) then
          call warning( routine_name, 'Running on just one core with one subdomain - falling back to direct solve.')
          just_direct_solve = .true.
      end if

      select case ( verbose_level )
      case (0)
         call suppress_output_on
      case (1)
         continue ! default behaviour
      case (2)
         call krylov_set_profile_on
         call levels_set_profile_on
      end select

      if (nsublev(1) < nproc) then
         call error(routine_name, 'It is not possible to assign more processors than subdomains in this version of the code.')
      end if
      call levels_init(nl,nsublev,lnsublev,nsub_loc_1,comm_init,numbase,just_direct_solve)

end subroutine

!**************************************************************************************
subroutine bddcml_upload_global_data(nelem,nnod,ndof,ndim,meshdim,&
                                     inet,linet,nnet,lnnet,nndf,lnndf,xyz,lxyz1,lxyz2,&
                                     ifix,lifix, fixv,lfixv, rhs,lrhs, sol,lsol, idelm, &
                                     neighbouring, load_division_int)
!**************************************************************************************
! Subroutine for loading global data as zero level
      use module_levels
      use module_utils
      implicit none

      ! GLOBAL number of elements
      integer, intent(in):: nelem
      ! GLOBAL number of nodes
      integer, intent(in):: nnod
      ! GLOBAL number of degrees of freedom
      integer, intent(in):: ndof

      ! space dimensions
      integer,intent(in) :: ndim 

      ! mesh dimension
      ! for 3D problems, = ndim
      ! for 3D shells = 2
      ! for 3D beams  = 1
      integer,intent(in) :: meshdim


      ! GLOBAL Indices of Nodes on ElemenTs
      integer, intent(in):: linet
      integer, intent(in)::  inet(linet)

      ! GLOBAL Number of Nodes on ElemenTs
      integer, intent(in):: lnnet
      integer, intent(in)::  nnet(lnnet)

      ! GLOBAL Number of Nodal Degrees of Freedom
      integer, intent(in):: lnndf
      integer, intent(in)::  nndf(lnndf)

      ! GLOBAL Coordinates of nodes (X | Y | Z) or as one array (all X, all Y, all Z)
      integer, intent(in):: lxyz1, lxyz2
      real(kr), intent(in):: xyz(lxyz1,lxyz2)

      ! GLOBAL Indices of FIXed variables - all dof with Dirichlet BC are marked with its number
      integer, intent(in):: lifix
      integer, intent(in)::  ifix(lifix)

      ! GLOBAL FIXed Variables - where IFIX is nonzero, value of Dirichlet BC
      integer, intent(in):: lfixv
      real(kr), intent(in):: fixv(lfixv)

      ! GLOBAL Right-Hand Side
      integer, intent(in):: lrhs
      real(kr), intent(in):: rhs(lrhs)

      ! GLOBAL initial SOLution - initial approximation for iterative method
      integer, intent(in):: lsol
      real(kr), intent(in):: sol(lsol)

      ! opened unit with unformatted file with element matrices
      integer,intent(in) :: idelm  

      ! how many nodes should be shared for calling element adjacent in graph?
      integer,intent(in) :: neighbouring 

      ! use division from 'partition_l1.ES' file?
      integer,intent(in) :: load_division_int


      ! local variables
      logical :: load_division          

      call integer2logical(load_division_int,load_division)

      call levels_upload_global_data(nelem,nnod,ndof,ndim,meshdim,&
                                     inet,linet,nnet,lnnet,nndf,lnndf,xyz,lxyz1,lxyz2,&
                                     ifix,lifix,fixv,lfixv,rhs,lrhs, sol,lsol, idelm, &
                                     neighbouring,load_division)

end subroutine

!**************************************************************************************
subroutine bddcml_upload_subdomain_data(nelem, nnod, ndof, ndim, meshdim, &
                                        isub, nelems, nnods, ndofs, &
                                        inet,linet, nnet,lnnet, nndf,lnndf, &
                                        isngn,lisngn, isvgvn,lisvgvn, isegn,lisegn, &
                                        xyz,lxyz1,lxyz2, &
                                        ifix,lifix, fixv,lfixv, &
                                        rhs,lrhs, nrhs, is_rhs_complete_int, &
                                        sol,lsol, &
                                        matrixtype, i_sparse, j_sparse, a_sparse, la, is_assembled_int,&
                                        user_constraints,luser_constraints1,luser_constraints2,&
                                        element_data,lelement_data1,lelement_data2, &
                                        dof_data,ldof_data, &
                                        find_components_int, use_dual_mesh_graph_int, neighbouring)
!**************************************************************************************
! Subroutine for loading global data as zero level
! If NRHS is greater than 1, RHS, SOL, and FIXV each carry NRHS
! stacked blocks of length LRHS/NRHS, LSOL/NRHS, LFIXV/NRHS respectively -
! block K occupies indices (K-1)*ndofs+1 : K*ndofs (the same flattened
! convention used throughout the solver for multiple right-hand sides).
! IFIX is unaffected - which DOFs are fixed is shared by every right-hand side.
      use module_levels
      use module_utils
      implicit none

      ! GLOBAL number of elements
      integer, intent(in):: nelem
      ! GLOBAL number of nodes
      integer, intent(in):: nnod
      ! GLOBAL number of degrees of freedom
      integer, intent(in):: ndof
      ! GLOBAL number of spacial dimensions
      integer, intent(in):: ndim
      ! mesh dimension
      ! for 3D problems, = ndim
      ! for 3D shells = 2
      ! for 3D beams  = 1
      integer,intent(in) :: meshdim

      ! GLOBAL index of subdomain
      integer, intent(in):: isub
      ! LOCAL number of elements
      integer, intent(in):: nelems
      ! LOCAL number of nodes
      integer, intent(in):: nnods
      ! LOCAL number of degrees of freedom
      integer, intent(in):: ndofs

      ! LOCAL Indices of Nodes on ElemenTs
      integer, intent(in):: linet
      integer, intent(in)::  inet(linet)

      ! LOCAL Number of Nodes on ElemenTs
      integer, intent(in):: lnnet
      integer, intent(in)::  nnet(lnnet)

      ! LOCAL Number of Nodal Degrees of Freedom
      integer, intent(in):: lnndf
      integer, intent(in)::  nndf(lnndf)

      ! Indices of Subdomain Nodes in Global Numbering (local to global map of nodes)
      integer, intent(in):: lisngn
      integer, intent(in)::  isngn(lisngn)

      ! Indices of Subdomain Variables in Global Variable Numbering (local to global map of variables)
      integer, intent(in):: lisvgvn
      integer, intent(in)::  isvgvn(lisvgvn)

      ! Indices of Subdomain Elements in Global Numbering (local to global map of elements)
      integer, intent(in):: lisegn
      integer, intent(in)::  isegn(lisegn)

      ! LOCAL Coordinates of nodes (X | Y | Z (if present) ) or as one array (all X, all Y, all Z) 
      ! lxyz1 = NNODS, lxyz2 = NDIM
      integer, intent(in):: lxyz1, lxyz2
      real(kr), intent(in):: xyz(lxyz1,lxyz2)

      ! LOCAL Indices of FIXed variables - all dof with Dirichlet BC are marked with its local number
      integer, intent(in):: lifix
      integer, intent(in)::  ifix(lifix)

      ! LOCAL FIXed Variables - where IFIX is nonzero, value of Dirichlet BC
      integer, intent(in):: lfixv
      real(kr), intent(in):: fixv(lfixv)

      ! LOCAL Right-Hand Side (where nodes of subdomains coincide, values are repeated)
      integer, intent(in):: lrhs
      real(kr), intent(in):: rhs(lrhs)
      ! number of right-hand sides stacked in RHS/SOL/FIXV
      integer, intent(in):: nrhs

      ! LOCAL initial SOLution - initial approximation for iterative method
      integer, intent(in):: lsol
      real(kr), intent(in):: sol(lsol)
      integer, intent(in)::  is_rhs_complete_int  ! is the right-hand side complete?  
                                                  !  0 = no, e.g. if it is assembled subdomain-by-subdomain 
                                                  !      and the interface entries are not interchanged
                                                  !  1 = yes, e.g. if it was created as a restriction of
                                                  !      the global RHS array and so entries on interface are
                                                  !      contained in several subdomains - weights will be applied

      ! LOCAL matrix triplet i, j, a(i,j) 
      ! Type of the matrix
      ! 0 - unsymmetric
      ! 1 - symmetric positive definite
      ! 2 - general symmetric
      integer, intent(in)::  matrixtype 
      integer, intent(in)::  la            ! length of previous arrays (= number of nonzeros for assembled matrix)
      integer, intent(in)::  i_sparse(la)  ! array of row indices
      integer, intent(in)::  j_sparse(la)  ! array of column indices
      real(kr), intent(in):: a_sparse(la)  ! array of values
      integer, intent(in)::  is_assembled_int  ! is the array assembled? 
                                               !  0 = no, it can contain repeated entries
                                               !  1 = yes, it is sorted and doesn't contain repeated index pairs
      ! LOCAL array of constraints defined by user
      integer, intent(in)::  luser_constraints1 ! number of rows in matrix of constraints, i.e. number of user constraints
      integer, intent(in)::  luser_constraints2 ! number of columns in matrix of constraints, ( = NNODS)
      real(kr), intent(in):: user_constraints(luser_constraints1*luser_constraints2) ! array for additional constraints

      ! LOCAL array of additional element data - can be used e.g. for construction of averaging operator E
      integer, intent(in)::  lelement_data1 ! number of rows in matrix of element data, i.e. number of data per element
      integer, intent(in)::  lelement_data2 ! number of columns in matrix of constraints, ( = NELEMS)
      real(kr), intent(in):: element_data(lelement_data1*lelement_data2) ! array for data on elements

      ! LOCAL array of additional data at degrees of freedom 
      integer, intent(in)::  ldof_data  ! number of entries in dof_data ( = NDOFS)
      real(kr), intent(in):: dof_data(ldof_data) ! array for data on degrees of freedom

      ! should the mesh components be detected ? 
      ! Should be the same for all subdomains.
      integer, intent(in)::  find_components_int  ! 0 = mesh components will not be detected and the subdomain is considered to be connected
                                                  ! 1 = components will be detected based on the dual graph of the mesh 
                                                  ! This is recommended for unstructured meshes where a subdomains might be of disconnected parts. 
                                                  ! However it may become expensive for high order elements.

      ! if find_components_int = 1, should the dual graph of mesh be used for detecting components? 
      ! Not accessed if detection of subdomain components is switched off by find_components_int = 0.
      ! Should be the same for all subdomains.
      integer, intent(in)::  use_dual_mesh_graph_int  ! 0 = mesh components will be detected from primal graph of the mesh, 
                                                      !     where element nodes are graph vertices and a graph edge is introduced 
                                                      !     if they are connected by the same element
                                                      ! 1 = dual graph of mesh will be used for detecting components.
                                                      !     Dual graph of mesh contains elements as graph vertices and a graph edge is
                                                      !     introduced if two elements share at least the number of nodes prescribed by
                                                      !     the neighbouring parameter.

      ! How many nodes need to be shared by two elements to declare a graph edge between them? 
      ! Accessed only if find_components_int = 1 and use_dual_mesh_graph_int = 1. A graph edge is introduced between two elements if
      ! they share number of nodes >= neighbouring. Should be the same for all subdomains.
      integer, intent(in)::  neighbouring

      ! local vars
      logical :: is_assembled
      logical :: is_rhs_complete
      logical :: find_components
      logical :: use_dual_mesh_graph

      ! translate integer to logical
      call integer2logical(is_assembled_int,         is_assembled)
      call integer2logical(is_rhs_complete_int,      is_rhs_complete)
      call integer2logical(find_components_int,      find_components) 
      call integer2logical(use_dual_mesh_graph_int,  use_dual_mesh_graph) 

      call levels_upload_subdomain_data(nelem, nnod, ndof, ndim, meshdim, &
                                        isub, nelems, nnods, ndofs, &
                                        inet,linet, nnet,lnnet, nndf,lnndf, &
                                        isngn,lisngn, isvgvn,lisvgvn, isegn,lisegn, &
                                        xyz,lxyz1,lxyz2, &
                                        ifix,lifix, fixv,lfixv, &
                                        rhs,lrhs, is_rhs_complete, &
                                        sol,lsol, &
                                        matrixtype, i_sparse, j_sparse, a_sparse, la, is_assembled, &
                                        user_constraints,luser_constraints1,luser_constraints2, &
                                        element_data,lelement_data1,lelement_data2, &
                                        dof_data,ldof_data, &
                                        find_components, use_dual_mesh_graph, neighbouring, &
                                        nrhs)

end subroutine

!************************************************************************************************
subroutine bddcml_setup_preconditioner(matrixtype, use_defaults_int, &
                                       parallel_division_int, &
                                       use_corner_constraints_int, &
                                       use_arithmetic_constraints_int, &
                                       use_adaptive_constraints_int, &
                                       use_user_constraints_int, &
                                       weights_type)
!************************************************************************************************
! setup multilevel preconditioner
      use module_levels
      use module_utils

      implicit none

      ! numerical properties of the matrix (MUMPS-like notation)
      !  0 - general
      !  1 - symmetric positive definite
      !  2 - symmetric general
      integer,intent(in) :: matrixtype 

      ! use default values for all other settings?
      integer,intent(in) :: use_defaults_int

      ! should parallel division be used (ParMETIS instead of METIS)?
      integer,intent(in) :: parallel_division_int

      ! use continuity at corners as constraints?
      integer,intent(in) :: use_corner_constraints_int

      ! use arithmetic constraints?
      integer,intent(in) :: use_arithmetic_constraints_int

      ! use adaptive constraints?
      integer,intent(in) :: use_adaptive_constraints_int

      ! use user constraints?
      integer,intent(in) :: use_user_constraints_int

      ! what type of weights should be used on the interface ?
      ! 0 - weights by cardinality
      ! 1 - weights by diagonal stiffness
      ! 2 - weights based on first row of element data
      ! 3 - weights based on dof data
      ! 4 - weights by Marta Certikova - unit load
      ! 5 - weights by Marta Certikova - unit jump
      ! 6 - weights by Schur row sums for whole subdomain
      ! 7 - weights by Schur row sums computed face by face
      integer,intent(in) :: weights_type

      ! local variables
      ! ######################################
      ! default values of levels parameters
      logical :: levels_parallel_division          = .true.
      logical :: levels_use_corner_constraints     = .true.
      logical :: levels_use_arithmetic_constraints = .true.
      logical :: levels_use_adaptive_constraints   = .false. ! experimental - not used by default
      logical :: levels_use_user_constraints       = .false. ! experimental - not used by default
      integer :: levels_weights_type               = 0       ! arithmetic averaging - should always work
      ! ######################################
      logical :: use_defaults
      logical :: parallel_division
      logical :: use_corner_constraints
      logical :: use_arithmetic_constraints
      logical :: use_adaptive_constraints
      logical :: use_user_constraints

      character(*),parameter:: routine_name = 'BDDCML_SETUP_PRECONDITIONER'

      ! convert logical parameters (entered as integers for C compatibility)
      call integer2logical(use_defaults_int,use_defaults)

      if (use_defaults) then
         call info(routine_name,'using default preconditioner parameters')
      else
         call integer2logical(parallel_division_int,parallel_division)
         call integer2logical(use_corner_constraints_int,use_corner_constraints)
         call integer2logical(use_arithmetic_constraints_int,use_arithmetic_constraints)
         call integer2logical(use_adaptive_constraints_int,use_adaptive_constraints)
         call integer2logical(use_user_constraints_int,use_user_constraints)
         levels_parallel_division      =  parallel_division    
         levels_use_corner_constraints     = use_corner_constraints
         levels_use_arithmetic_constraints = use_arithmetic_constraints
         levels_use_adaptive_constraints   = use_adaptive_constraints
         levels_use_user_constraints       = use_user_constraints         
         levels_weights_type               = weights_type
      end if

      ! setup preconditioner
      call levels_pc_setup(levels_parallel_division,&
                           matrixtype,&
                           levels_use_corner_constraints,&
                           levels_use_arithmetic_constraints,&
                           levels_use_adaptive_constraints,&
                           levels_use_user_constraints,&
                           levels_weights_type)

end subroutine


!******************************************************************
subroutine bddcml_solve(comm_all,method,tol,maxit,ndecrmax, &
                        recycling_int, max_number_of_stored_vectors, &
                        num_iter,converged_reason,condition_number, &
                        condition_number_all)
!******************************************************************
! solution of problem by a Krylov subspace iterative method
! If multiple right-hand sides were uploaded (NRHS>1, see
! BDDCML_UPLOAD_SUBDOMAIN_DATA), CONDITION_NUMBER reports the worst
! (maximum) condition number over all of them; CONDITION_NUMBER_ALL, if
! present, must be sized NRHS and receives the full per-RHS breakdown
! (PCG method only - other Krylov methods do not estimate it).
      use module_levels
      use module_krylov
      use module_utils
      implicit none
      include "mpif.h"

      ! parallel variables
      integer,intent(in) :: comm_all 

      ! optional paramaters - use either none or all of them
      ! preferable Krylov method
      ! -1 - use defaults (tol, maxit, and ndecrmax not accessed)
      ! 0 - PCG
      ! 1 - BICGSTAB
      ! 2 - steepest descent method
      ! 3 - Chebyshev iteration
      ! 4 - hybrid PCG/Chebyshev iteration
      ! 5 - direct solve by MUMPS
      integer, intent(in) :: method

      ! desired accuracy of relative residual
      real(kr), intent(in) :: tol

      ! limit on iterations
      integer, intent(in) :: maxit

      ! limit on iterations with increasing residual
      integer, intent(in) :: ndecrmax

      ! Should the Krylov subspace be recycled? If yes, basis will be stored and
      ! used for subsequent right hand sides. It also launches re-orthogonalization 
      ! of the Krylov basis.
      integer, intent(in) :: recycling_int

      ! If the Krylov subspace is recycled, what is the upper bound for the number of stored vectors?
      ! With increasing number, the memory consumption also increases.
      integer, intent(in) :: max_number_of_stored_vectors

      ! resulting number of iterations
      integer,intent(out) :: num_iter

      ! convergence reason
      !  =  0 - converged relative residual
      !  = -1 - reached limit on number of iterations
      !  = -2 - reached limit on number of iterations with nondecreasing residual
      integer,intent(out) :: converged_reason

      ! estimated condition number ( for PCG only )
      real(kr),intent(out) :: condition_number

      ! estimated condition number for each right-hand side independently
      ! (PCG only; optional, sized NRHS when present)
      real(kr),intent(out),optional :: condition_number_all(:)

      ! local variables
      ! ######################################
      ! default values of krylov parameters

      integer ::  krylov_method                       = 1
      real(kr) :: krylov_tol                          = 1.e-6_kr
      integer ::  krylov_maxit                        = 1000
      integer ::  krylov_ndecrmax                     = 30
      logical ::  krylov_recycling                    = .false.
      integer ::  krylov_max_number_of_stored_vectors = 100
      ! ######################################
      character(*),parameter:: routine_name = 'BDDCML_SOLVE'
      logical :: recycling

      integer :: myid, ierr
      logical :: ritz_values_converged

      ! Bounds on the spectrum (only relevant for the Chebyshev iteration, ignored otherwise)
      ! minimal eigenvalue bound
      real(kr) :: eigmin_bound = 1._kr
      ! maximal eigenvalue bound
      real(kr) :: eigmax_bound = 1._kr

      call integer2logical(recycling_int,recycling)

      call MPI_COMM_RANK(comm_all, myid, ierr)

      ! determine Krylov method and parameters
      if (method .ne. -1) then
         krylov_method    = method
         krylov_tol       = tol
         krylov_maxit     = maxit
         krylov_ndecrmax  = ndecrmax
         krylov_recycling = recycling
         krylov_max_number_of_stored_vectors = max_number_of_stored_vectors
      else
         call info(routine_name,'using default Krylov solver parameters')
      end if

      if (levels_just_direct_solve .and. krylov_method /= 5) then
         call warning( routine_name, 'Ignoring user KRYLOV_METHOD and just performing backsubstitution by direct solver.')
         krylov_method = 5
      end if

      select case(krylov_method)
      case (0)
         ! use PCG
         call krylov_bddcpcg(comm_all,krylov_tol,krylov_maxit,krylov_ndecrmax, &
                             krylov_recycling, krylov_max_number_of_stored_vectors, &
                             num_iter, converged_reason, condition_number, condition_number_all)
      case (1)
         ! use BICGSTAB
         call krylov_bddcbicgstab(comm_all,krylov_tol,krylov_maxit,krylov_ndecrmax, &
                                  num_iter, converged_reason)
         condition_number = -1._kr ! condition number is not computed for BICGSTAB
         if (present(condition_number_all)) condition_number_all = -1._kr
      case (2)
         ! use steepest descent iteration
         call krylov_bddcsteepestdescent(comm_all,krylov_tol,krylov_maxit,krylov_ndecrmax, &
                                         num_iter, converged_reason)
         condition_number = -1._kr ! condition number is not computed for steepest descent
         if (present(condition_number_all)) condition_number_all = -1._kr
      case (3)
         ! use Chebyshev iteration
         eigmin_bound = 1._kr
         ! estimate maximal eigenvalue as an estimate of the largest eigenvalue times safety factor
         eigmax_bound = levels_max_eigenvalue
         call krylov_bddcchebyshev(comm_all,krylov_tol,krylov_maxit,krylov_ndecrmax, &
                                   krylov_recycling, krylov_max_number_of_stored_vectors, &
                                   eigmin_bound, eigmax_bound, &
                                   num_iter, converged_reason)
         condition_number = -1._kr ! condition number is not computed for Chebyshev iteration
         if (present(condition_number_all)) condition_number_all = -1._kr
      case (4)
         ! hybrid PCG, later deflated Chebyshev iteration
         ! use PCG until the Ritz values converge
         call krylov_is_recycling_ritz_converged(ritz_values_converged)
         if (.not. ritz_values_converged) then
            if (myid == 0) then
               call info(routine_name, "Within the hybrid CG/Chebyshev method, calling PCG.")
            end if
            call krylov_bddcpcg(comm_all,krylov_tol,krylov_maxit,krylov_ndecrmax, &
                                krylov_recycling, krylov_max_number_of_stored_vectors, &
                                num_iter, converged_reason, condition_number, condition_number_all)
         else
            if (myid == 0) then
               call info(routine_name, "Within the hybrid CG/Chebyshev method, calling Chebyshev.")
            end if
            call krylov_get_spectral_bounds_estimate(eigmin_bound, eigmax_bound)
            !eigmin_bound = 1._kr
            ! estimate maximal eigenvalue as an estimate of the largest eigenvalue times safety factor
            !eigmax_bound = levels_max_eigenvalue * 1.2_kr
            call krylov_bddcchebyshev(comm_all,krylov_tol,krylov_maxit,krylov_ndecrmax, &
                                      krylov_recycling, krylov_max_number_of_stored_vectors, &
                                      eigmin_bound, eigmax_bound, &
                                      num_iter, converged_reason)
            condition_number = -1._kr ! condition number is not computed for Chebyshev iteration
            if (present(condition_number_all)) condition_number_all = -1._kr
         end if
      case (5)
         ! use direct solve from the levels module
         call levels_jds_solve
         num_iter = 0
         condition_number = -1._kr ! condition number is not computed for steepest descent
         if (present(condition_number_all)) condition_number_all = -1._kr
         converged_reason = 0
      case default
         call error(routine_name,'unknown iterative method',krylov_method)
      end select

end subroutine

!**********************************************************
subroutine bddcml_download_local_solution(isub, sols,lsols, nrhs)
!**********************************************************
! Subroutine for getting local solution,
! i.e. restriction of solution vector to subdomain (no weights are applied)
! SOLS may carry NRHS stacked blocks of length LSOLS/NRHS - see
! BDDCML_UPLOAD_SUBDOMAIN_DATA for the flattened multi-RHS convention.
      use module_levels
      use module_utils
      implicit none

      ! GLOBAL index of subdomain
      integer, intent(in)::  isub

      ! LOCAL solution
      integer, intent(in)::  lsols
      real(kr), intent(out):: sols(lsols)

      ! number of right-hand sides stacked in SOLS (default 1)
      integer, intent(in), optional :: nrhs

      call levels_dd_download_solution(isub, sols,lsols, nrhs)

end subroutine

!****************************************************
subroutine bddcml_download_global_solution(sol, lsol, nrhs)
!****************************************************
! Subroutine for getting global solution at root process
! SOL may carry NRHS stacked blocks of length LSOL/NRHS.
      use module_levels
      use module_utils
      implicit none

      ! GLOBAL solution - required to be allocated only at root
      integer, intent(in)::  lsol
      real(kr), intent(out):: sol(lsol)

      ! number of right-hand sides stacked in SOL (default 1)
      integer, intent(in), optional :: nrhs

      call levels_get_global_solution(sol,lsol, nrhs)

end subroutine

!***********************************************************
subroutine bddcml_download_local_reactions(isub, reas,lreas)
!***********************************************************
! Subroutine for getting local reactions at Dirichlet BC,
! i.e. restriction of vector of reactions to subdomain (no weights are applied)
      use module_levels
      use module_utils
      implicit none

      ! GLOBAL index of subdomain
      integer, intent(in)::  isub

      ! LOCAL reactions 
      integer, intent(in)::  lreas
      real(kr), intent(out):: reas(lreas)

      call levels_dd_download_reactions(isub, reas,lreas)

end subroutine

!*****************************************************
subroutine bddcml_download_global_reactions(rea, lrea)
!*****************************************************
! Subroutine for getting global vector of reactions at Dirichlet BC at root process
      use module_levels
      use module_utils
      implicit none

      ! GLOBAL  - required to be allocated only at root
      integer, intent(in)::  lrea
      real(kr), intent(out):: rea(lrea)

      call levels_get_global_reactions(rea,lrea)

end subroutine

!*******************************************************************************
subroutine bddcml_change_global_data(ifix,lifix, fixv,lfixv, rhs,lrhs, sol,lsol)
!*******************************************************************************
! Subroutine for changing global RHS, and values of Dirichlet boundary conditions
      use module_levels
      use module_utils
      implicit none

      ! GLOBAL Indices of FIXed variables - all dof with Dirichlet BC are marked with its number
      integer, intent(in):: lifix
      integer, intent(in)::  ifix(lifix)

      ! GLOBAL FIXed Variables - where IFIX is nonzero, value of Dirichlet BC
      integer, intent(in):: lfixv
      real(kr), intent(in):: fixv(lfixv)

      ! GLOBAL Right-Hand Side
      integer, intent(in):: lrhs
      real(kr), intent(in):: rhs(lrhs)

      ! GLOBAL initial SOLution - initial approximation for iterative method
      integer, intent(in):: lsol
      real(kr), intent(in):: sol(lsol)

      call levels_change_global_data(ifix,lifix,fixv,lfixv,rhs,lrhs, sol,lsol)

end subroutine

!***********************************************************************
subroutine bddcml_change_subdomain_data(isub, &
                                        ifix,lifix, fixv,lfixv, &
                                        rhs,lrhs, is_rhs_complete_int, &
                                        sol,lsol, &
                                        nrhs)
!***********************************************************************
! Subroutine for loading global data as zero level
! RHS/SOL/FIXV may carry NRHS stacked blocks - see BDDCML_UPLOAD_SUBDOMAIN_DATA.
      use module_levels
      use module_utils
      implicit none

      ! GLOBAL index of subdomain
      integer, intent(in):: isub

      ! LOCAL Indices of FIXed variables - all dof with Dirichlet BC are marked with its local number
      ! cannot change - just for reference
      integer, intent(in):: lifix
      integer, intent(in)::  ifix(lifix)

      ! LOCAL FIXed Variables - where IFIX is nonzero, value of Dirichlet BC
      integer, intent(in):: lfixv
      real(kr), intent(in):: fixv(lfixv)

      ! LOCAL Right-Hand Side (where nodes of subdomains coincide, values are repeated)
      integer, intent(in):: lrhs
      real(kr), intent(in):: rhs(lrhs)

      ! LOCAL initial SOLution - initial approximation for iterative method
      integer, intent(in):: lsol
      real(kr), intent(in):: sol(lsol)
      integer, intent(in)::  is_rhs_complete_int  ! is the right-hand side complete?  
                                                  !  0 = no, e.g. if it is assembled subdomain-by-subdomain 
                                                  !      and the interface entries are not interchanged
                                                  !  1 = yes, e.g. if it was created as a restriction of
                                                  !      the global RHS array and so entries on interface are
                                                  !      contained in several subdomains - weights will be applied

      ! number of right-hand sides stacked in RHS/SOL/FIXV (default 1)
      integer, intent(in), optional :: nrhs

      ! local vars
      logical :: is_rhs_complete

      ! translate integer to logical
      call integer2logical(is_rhs_complete_int, is_rhs_complete)

      call levels_change_subdomain_data(isub, &
                                        ifix,lifix, fixv,lfixv, &
                                        rhs,lrhs, is_rhs_complete, &
                                        sol,lsol, &
                                        nrhs)
end subroutine

!*******************************
subroutine bddcml_setup_new_data
!*******************************
! finalization of LEVELS module
      use module_levels
      implicit none

      call levels_setup_new_data
end subroutine

!*******************************************************************************
subroutine bddcml_dotprod_subdomain( isub, vec1,lvec1, vec2,lvec2, dotprod )
!*******************************************************************************
! Auxiliary subroutine to compute scalar product of two vectors of lenght of
! subdomain exploiting interface weights from the solver. This routine is useful 
! if we want to compute global norm or dot product based on vectors restricted to 
! subdomains. Since interface values are contained in several vectors for
! several subdomains, this dot product or norm cannot be determined without
! weights.
      use module_levels
      implicit none

      ! GLOBAL index of subdomain
      integer,intent(in) ::   isub 
      ! vectors to multiply
      integer,intent(in) ::  lvec1        ! length of the first vector
      real(kr), intent(in) :: vec1(lvec1) ! first vector
      integer,intent(in) ::  lvec2        ! length of the second vector
      real(kr), intent(in) :: vec2(lvec2) ! second vector - may be same as first
      
      ! result = vec1' * weights * vec2
      real(kr), intent(out) :: dotprod

      ! local vars
      integer,parameter :: ilevel = 1

      call levels_dd_dotprod_subdomain_local(ilevel, isub, vec1,lvec1, vec2,lvec2, dotprod)

end subroutine

!*************************
subroutine bddcml_finalize
!*************************
! finalization of LEVELS module
      use module_levels
      use module_krylov
      implicit none

      call levels_finalize
      call krylov_finalize
end subroutine

end module module_bddcml
