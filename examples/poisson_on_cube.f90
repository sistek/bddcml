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

!**********************
program poisson_on_cube
!**********************
! '===========Possion on cube solver==========='
! ' Solves problem                             '
! '         -/\u = 1 on D = [0,1]^3,           '
! '            u = 0 on dD,                    '
! ' using FEM and the BDDCML solver.           '
! '============================================'
 
! basic bddcml module
      use module_bddcml
! utilities for error prints, etc.
      use module_utils
! functions for exporting to ParaView format
      use module_paraview
! data types for float numbers
      use, intrinsic :: iso_fortran_env

      implicit none
      
      include "mpif.h"

! precision of floats - depends on precision chosen for compiling the BDDCML library, do not change
      integer,parameter :: kr = REAL64

! **************************
! GENERAL BDDCML PARAMETERS:
! **************************

! beginning index of arrays ( 0 for C, 1 for Fortran )
      integer, parameter :: numbase = 1

! Just a direct solve by MUMPS?
      integer, parameter :: just_direct_solve_int = 0

! verbosity of BDDCML ( 0 - only fatal errors, 1 - mild output, 2 - detailed output )
      integer,parameter:: verbose_level = 1

! export solution to VTU files?
      logical,parameter :: export_solution = .false.

! what is the name of that file (resp. collection of files)
      character(*),parameter :: output_file_prefix = 'poisson_solution'

! *************************
! KRYLOV METHOD PARAMETERS:
! *************************

! Krylov subspace iterative method to be used
!     -1 - use solver defaults
!     0 - PCG
!     1 - BICGSTAB (choose for general symmetric and general matrices)
!     2 - steepest descent method
!     3 - Chebyshev iteration (only to be used in connection to adaptive BDDC)
!     5 - direct solve by MUMPS
      integer,parameter :: krylov_method = 0

! use recycling of Krylov subspace
!     0 - no recycling used
!     1 - basis of the Krylov subspace will be orthogonalized and also used for new right hand sides
      integer,parameter :: recycling_int = 0
! size of the Krylov subspace basis to store
      integer,parameter :: max_number_of_stored_vectors = 50

! maximum number of iterations of a Krylov subspace method
      integer,parameter :: maxit = 500

! maximum number of iterations of a Krylov subspace method with non-decreasing residual
      integer,parameter :: ndecrmax = 50

! relative precision of the Krylov subspace method ||residual||/||right-hand side||
      real(kr),parameter :: tol = 1.e-6_kr

! *******************************
! BDDC PRECONDITIONER PARAMETERS:
! *******************************

! use default values in preconditioner? In such case, all other parameters are ignored
      integer,parameter :: use_preconditioner_defaults = 0

! use continuity at corners as constraints?
      integer,parameter :: use_corner_constraints = 1

! use arithmetic constraints on edges and faces?
      integer,parameter :: use_arithmetic_constraints = 1

! use adaptive constraints on faces?
      integer,parameter :: use_adaptive_constraints = 1

! use user constraints? - not used in this example
      integer,parameter :: use_user_constraints = 0

! what type of weights use on interface?
      ! 0 - weights by cardinality
      ! 1 - weights by diagonal stiffness
      ! 2 - weights based on first row of element data
      ! 3 - weights based on dof data
      ! 4 - weights by Marta Certikova - unit load
      ! 5 - weights by Marta Certikova - unit jump
      ! 6 - weights by Schur row sums for whole subdomain
      ! 7 - weights by Schur row sums computed face by face
      ! 8 - weights by Schur diagonal - available for explicit Schur complements
      integer,parameter :: weights_type = 0

! should parallel division be used (ParMETIS instead of METIS) on the first level?
      integer,parameter :: parallel_division = 1

! find components of the mesh and handle them as independent subdomains when selecting coarse dofs 
! recommended for unstructured meshes, but could be switched off for these simple cubes
      integer,parameter :: find_components_int = 1

! if yes, should dual graph of the mesh be used for detecting components?
      integer,parameter :: use_dual_mesh_graph_int = 1

! if yes, how many nodes need two element to share to define them as neighbours? Usually, enough nodes to mark a face, but not
! edge or just vertex.
      integer,parameter :: neighbouring = 3

! *******************
! PROBLEM PARAMETERS:
! *******************
! numerical properties of the matrix (MUMPS-like notation)
!     0 - general (full storage)
!     1 - symmetric positive definite (only triangle stored)
!     2 - symmetric general (only triangle stored)
      integer,parameter :: matrixtype = 1  

! assuming tri-linear hexahedral finite elements
!     z
!   ^
!   |                                                                        
!   |                                                                        
!   5----------8            
!   |\         |\           
!   | \        | \          
!   |  \       |  \         
!   |   6----------7        
!   |   |      |   |        
!   1---|------4---|--> y   
!    \  |       \  |        
!     \ |        \ |        
!      \|         \|        
!       2----------3        
!        \
!         \
!         `'
!           x

! number of degrees of freedom on element
      integer,parameter :: ndof_per_element = 8

! element matrix on reference element [0,1]^3
      real(kr) :: element_matrix_ref(ndof_per_element * ndof_per_element) = &
      (/ 1._kr/3._kr , 0._kr       ,-1._kr/12._kr, 0._kr       , 0._kr       ,-1._kr/12._kr,-1._kr/12._kr,-1._kr/12._kr,&
         0._kr       , 1._kr/3._kr , 0._kr       ,-1._kr/12._kr,-1._kr/12._kr, 0._kr       ,-1._kr/12._kr,-1._kr/12._kr,&
        -1._kr/12._kr, 0._kr       , 1._kr/3._kr , 0._kr       ,-1._kr/12._kr,-1._kr/12._kr, 0._kr       ,-1._kr/12._kr,&
         0._kr       ,-1._kr/12._kr, 0._kr       , 1._kr/3._kr ,-1._kr/12._kr,-1._kr/12._kr,-1._kr/12._kr, 0._kr       ,&
         0._kr       ,-1._kr/12._kr,-1._kr/12._kr,-1._kr/12._kr, 1._kr/3._kr , 0._kr       ,-1._kr/12._kr, 0._kr       ,&
        -1._kr/12._kr, 0._kr       ,-1._kr/12._kr,-1._kr/12._kr, 0._kr       , 1._kr/3._kr , 0._kr       ,-1._kr/12._kr,&
        -1._kr/12._kr,-1._kr/12._kr, 0._kr       ,-1._kr/12._kr,-1._kr/12._kr, 0._kr       , 1._kr/3._kr , 0._kr       ,&
        -1._kr/12._kr,-1._kr/12._kr,-1._kr/12._kr, 0._kr       , 0._kr       ,-1._kr/12._kr, 0._kr       , 1._kr/3._kr /)

! spacial dimension
      integer,parameter :: ndim    = 3 

! topological dimension of elements elements, would be lower for shells or beams
      integer,parameter :: meshdim = 3 

      character(*),parameter:: routine_name = 'POISSON_ON_CUBE'

      ! input read from command line
      integer  :: num_el_per_sub_edge, num_sub_per_cube_edge ! basic properties of the cubes-in-cubes problem
      integer  :: nrhs               ! number of right-hand sides to solve together (batched), default 1
      integer  :: rhs_pattern_select ! which single RHS pattern to use when NRHS==1 (1,2, or 3) - used for
                                      ! baseline comparison runs against a batched NRHS>1 run

      integer  :: num_el_per_cube_edge                        
      real(kr) :: hsize, el_vol                              ! elements size and volume

      !  parallel variables
      integer :: myid, comm_all, nproc, ierr

      integer :: nsub  ! number of subdomains on the first level 
      integer :: nelem ! number of elements 
      integer :: ndof  ! number of degrees of freedom 
      integer :: nnod  ! number of nodes

      integer :: nlevels ! number of levels
      ! subdomains in levels
      integer ::            lnsublev
      integer,allocatable :: nsublev(:)
      integer ::             nsub_loc_1
      ! bounds of subdomain numbers for each process
      integer ::            lsub2proc
      integer,allocatable::  sub2proc(:)

      ! scaled element matrix
      real(kr) :: element_matrix(ndof_per_element * ndof_per_element)

      ! local subdomain data
      integer :: nelems  ! subdomain number of elements
      integer :: ndofs   ! subdomain number on degrees of freedom
      integer :: nnods   ! subdomain number of nodes
      integer ::           linets,   lnnets,   lnndfs
      integer,allocatable:: inets(:), nnets(:), nndfs(:)
      integer ::           lxyzs1,   lxyzs2
      real(kr),allocatable:: xyzs(:,:)
      integer ::            lifixs
      integer,allocatable::  ifixs(:)
      integer ::            lfixvs
      real(kr),allocatable:: fixvs(:)
      integer ::            lrhss
      real(kr),allocatable:: rhss(:)
      integer ::            lsols
      real(kr),allocatable:: sols(:)
      integer ::           lisegns,   lisngns,   lisvgvns
      integer,allocatable:: isegns(:), isngns(:), isvgvns(:)

      ! matrix in coordinate format - triplets (i,j,a_ij)
      integer ::            la
      integer,allocatable::  i_sparse(:)
      integer,allocatable::  j_sparse(:)
      real(kr),allocatable:: a_sparse(:)

      ! user constraints - not really used here
      integer ::              luser_constraints1
      integer ::              luser_constraints2
      real(kr),allocatable ::  user_constraints(:)

      ! data for elements - not really used here
      integer ::              lelement_data1
      integer ::              lelement_data2
      real(kr),allocatable ::  element_data(:)

      ! data for dofs - not really used here
      integer ::              ldof_data
      real(kr),allocatable ::  dof_data(:)

      ! data about resulting convergence
      integer ::  num_iter, converged_reason 
      real(kr) :: condition_number
      real(kr),allocatable :: condition_number_all(:)
      real(kr),allocatable :: normRn_sol(:), normRn2(:), normRn2_loc(:)
      real(kr) :: normRn2_sub
      real(kr),allocatable :: normL2_sol(:), normL2_loc(:)
      real(kr) :: normL2_sub
      real(kr),allocatable :: normLinf_sol(:), normLinf_loc(:)

      ! time variables
      real(kr) :: t_total, t_load, t_pc_setup, t_krylov

      ! small variables - indices, etc.
      integer :: ia, indinets, nne, idof, jdof, lelm
      integer :: ie, i, isub, j, ir
      integer :: irhs, ipattern
      integer :: is_rhs_complete_int
      integer :: is_assembled_int
      character(len=32) :: aux
      real(kr) :: coarsening
      character(len=256) :: command

      ! MPI initialization
!***************************************************************PARALLEL
      call MPI_INIT(ierr)
      ! Communicator
      comm_all  = MPI_COMM_WORLD
      call MPI_COMM_RANK(comm_all,myid,ierr)
      call MPI_COMM_SIZE(comm_all,nproc,ierr)
!***************************************************************PARALLEL

! measuring time
      call MPI_BARRIER(comm_all,ierr)
      call time_start

! Initial screen
      if (myid.eq.0) then
         write(*,'(a)') ' ===========Possion on cube solver=========== '
         write(*,'(a)') '| Solves problem                             |'
         write(*,'(a)') '|        -/\u = 1 on D = [0,1]^3,            |'
         write(*,'(a)') '|           u = 0 on dD,                     |'
         write(*,'(a)') '| using FEM and the BDDCML solver.           |'
         write(*,'(a)') ' ============================================ '
      end if

! Number of elements in an edge of a subdomain and number of subdomains in an edge of the unit cube
      nrhs               = 1
      rhs_pattern_select = 1
      if (command_argument_count().ge.3 .and. command_argument_count().le.5) then
         call get_command_argument(1,aux)
         read(aux,*) num_el_per_sub_edge
         call get_command_argument(2,aux)
         read(aux,*) num_sub_per_cube_edge
         call get_command_argument(3,aux)
         read(aux,*) nlevels
         if (command_argument_count().ge.4) then
            call get_command_argument(4,aux)
            read(aux,*) nrhs
         end if
         if (command_argument_count().ge.5) then
            call get_command_argument(5,aux)
            read(aux,*) rhs_pattern_select
         end if
      else
         if ( myid .eq. 0 ) then
            write (*,'(a)') ' Usage: mpirun -np X ./poisson_on_cube NUM_EL_PER_SUB_EDGE NUM_SUB_PER_CUBE_EDGE NLEVELS'//&
                            ' [NRHS] [RHS_PATTERN_SELECT]'
            call error(routine_name,'trouble getting problem sizes')
         end if
      end if

! number of elements on an edge of the unit cube
      num_el_per_cube_edge = num_el_per_sub_edge * num_sub_per_cube_edge
! element size
      hsize = 1._kr/ num_el_per_cube_edge
! element volume
      el_vol = hsize**ndim
! total number of elements
      nelem = num_el_per_cube_edge**ndim
! total number of subdomains
      nsub  = num_sub_per_cube_edge**ndim
! total number of nodes
      nnod  = (num_el_per_cube_edge+1)**ndim
! total number of degrees of freedom - equal to number of nodes for scalar problem
      ndof  = nnod

! initialize levels
      lnsublev = nlevels
      allocate(nsublev(lnsublev))
      if (nlevels.eq.2) then
         nsublev(1) = nsub
         nsublev(2) = 1
      else if (nlevels.gt.2) then
         ! determine coarsening factor
         coarsening = nsub**(1._kr/(nlevels-1))
         ! prescribe number of subdomains on levels so that coarsening is fixed between levels
         nsublev(1) = nsub
         do i = 2,nlevels-1
            ir = nlevels - i + 1
            nsublev(i) = int(coarsening**(ir-1))
            if (mod(nsublev(i),2).ne.0) then
               nsublev(i) = nsublev(i) + 1
            end if
         end do
         nsublev(nlevels) = 1
      else
         call error(routine_name,'Unsupported number of levels:',nlevels)
      end if

! Basic properties 
      if (myid.eq.0) then
         write(*,*)'Characteristics of the problem :'
         write(*,*)'  number of processors            nproc =',nproc
         write(*,*)'  number of dimensions             ndim =',ndim
         write(*,*)'  mesh dimension                meshdim =',meshdim
         write(*,*)'  number of elements global       nelem =',nelem
         write(*,*)'  number of subdomains             nsub =',nsub
         write(*,*)'  number of nodes global           nnod =',nnod
         write(*,*)'  number of DOF                    ndof =',ndof
         write(*,*)'  number of levels              nlevels =',nlevels
         write(*,*)'  number of subdomains in levels        =',nsublev
         write(*,*)'  number of right-hand sides       nrhs =',nrhs
         write(*,*)'Characteristics of iterational process:'
         write(*,*)'  tolerance of error                tol =',tol
         write(*,*)'  maximum number of iterations    maxit =',maxit
         write(*,*)'  number of incresing residual ndecrmax =',ndecrmax
         write(*,*)'  using recycling of Krylov method ?     ',recycling_int
         call flush(6)
      end if

      if (myid.eq.0) then
         write (*,'(a)') 'Initializing BDDCML ...'
         call flush(6)
      end if
      ! tell me how much subdomains should I load
      nsub_loc_1 = -1
      call bddcml_init(nlevels, nsublev,lnsublev, nsub_loc_1, comm_all, verbose_level, numbase, just_direct_solve_int)
      if (myid.eq.0) then
         write (*,'(a)') 'Initializing BDDCML done.'
         call flush(6)
      end if

      lsub2proc = nproc + 1
      allocate(sub2proc(lsub2proc))
!***************************************************************PARALLEL
      call MPI_ALLGATHER( nsub_loc_1, 1, MPI_INTEGER, sub2proc(1), 1, MPI_INTEGER, comm_all, ierr)
!***************************************************************PARALLEL
      ! the array now contains counts, change it to starts
      do i = 2,nproc
         sub2proc(i) = sub2proc(i-1) + sub2proc(i)
      end do

      ! shift it one back and add one 
      do ir = 0, nproc - 1 ! reverse index
         i = nproc + 1 - ir

         sub2proc(i) = sub2proc(i-1) + 1
      end do
      ! put one in the beginning
      sub2proc(1) = 1

      ! create and load subdomains
      if (myid.eq.0) then
         write (*,'(a)') 'Loading data ...'
         call flush(6)
      end if
      call time_start
      ! Loop over subdomains and load them to BDDCML
      do isub = sub2proc(myid+1), sub2proc(myid+2) - 1

         ! create mesh for subdomain
         nelems   = num_el_per_sub_edge**ndim
         nnods    = (num_el_per_sub_edge+1)**ndim
         ndofs    = nnods
         linets   = nelems * 8
         lnnets   = nelems
         lnndfs   = nnods
         lisegns  = nelems
         lisngns  = nnods
         lisvgvns = ndofs
         allocate(inets(linets),nnets(lnnets),nndfs(lnndfs),isegns(lisegns),isngns(lisngns),isvgvns(lisvgvns))
         lxyzs1   = nnods
         lxyzs2   = ndim
         allocate(xyzs(lxyzs1,lxyzs2))
         lifixs   = nnods
         lfixvs   = nnods
         allocate(ifixs(lifixs),fixvs(lfixvs))

         ! create subdomain mesh and boundary conditions
         call prepare_subdomain_data(isub, num_sub_per_cube_edge, num_el_per_sub_edge, hsize, &
                                     inets,linets, nnets,lnnets, nndfs,lnndfs, &
                                     isegns,lisegns, isngns,lisngns, isvgvns,lisvgvns, &
                                     xyzs,lxyzs1,lxyzs2, &
                                     ifixs,lifixs, fixvs,lfixvs)

         ! create local right hand side(s) - NRHS stacked blocks, one per right-hand side,
         ! block K (1-based) occupying rhss((K-1)*ndofs+1 : K*ndofs)
         lrhss = ndofs*nrhs
         allocate(rhss(lrhss))
         do irhs = 1,nrhs
            ! pick one of 3 distinct patterns, cycling if nrhs > 3; when nrhs==1,
            ! RHS_PATTERN_SELECT picks the single pattern (for baseline comparison runs)
            if (nrhs == 1) then
               ipattern = rhs_pattern_select
            else
               ipattern = mod(irhs-1,3) + 1
            end if
            select case (ipattern)
            case (1)
               ! pattern 1: constant unit source (the original single-RHS example)
               rhss((irhs-1)*ndofs+1:irhs*ndofs) = 1._kr * el_vol
            case (2)
               ! pattern 2: linear ramp in x
               rhss((irhs-1)*ndofs+1:irhs*ndofs) = el_vol * xyzs(:,1)
            case (3)
               ! pattern 3: quadratic bump centered at x=0.5
               rhss((irhs-1)*ndofs+1:irhs*ndofs) = el_vol * (xyzs(:,1) - 0.5_kr)**2
            case default
               call error(routine_name,'Unknown RHS pattern:',ipattern)
            end select
         end do
         ! erase right-hand side at the boundary, for every right-hand side block
         do irhs = 1,nrhs
            where (ifixs.gt.0) rhss((irhs-1)*ndofs+1:irhs*ndofs) = 0._kr
         end do
         is_rhs_complete_int = 1

         ! create local initial solution(s) - all zero, same NRHS stacking as rhss
         lsols = ndofs*nrhs
         allocate(sols(lsols))
         sols = 0._kr

         ! create local subdomain matrix for each subdomain
         ! full element matrix scaled based on element size
         element_matrix = hsize * element_matrix_ref 

         ! how much space the upper triangle of the element matrix occupies
         lelm = ndof_per_element * (ndof_per_element + 1) / 2
         ! space for all upper triangles of element matrics
         la   = nelems*lelm
         allocate(i_sparse(la), j_sparse(la), a_sparse(la))

         ! copy the upper triangle of the element matrix to the sparse triplet
         ia = 0
         indinets = 0
         do ie = 1,nelems
            nne = nnets(ie)
            do j = 1,ndof_per_element
               jdof = inets(indinets+j)
               do i = 1,j
                  idof = inets(indinets+i)
                  ia = ia + 1

                  if (idof.le.jdof) then
                     i_sparse(ia) = idof
                     j_sparse(ia) = jdof
                  else
                     ! transpose the entry
                     i_sparse(ia) = jdof
                     j_sparse(ia) = idof
                  end if
                  a_sparse(ia) = element_matrix((j-1)*ndof_per_element + i)

               end do
            end do
            indinets = indinets + nne
         end do
         is_assembled_int = 0

         ! prepare user constraints - not really used here
         luser_constraints1 = 0
         luser_constraints2 = 0
         allocate(user_constraints(luser_constraints1*luser_constraints2))

         ! prepare element data - not really used
         lelement_data1 = 0
         lelement_data2 = 0
         allocate(element_data(lelement_data1*lelement_data2))

         ! prepare dof data - not really used
         ldof_data = 0 
         allocate(dof_data(ldof_data))

         call bddcml_upload_subdomain_data(nelem, nnod, ndof, ndim, meshdim, &
                                           isub, nelems, nnods, ndofs, &
                                           inets,linets, nnets,lnnets, nndfs,lnndfs, &
                                           isngns,lisngns, isvgvns,lisvgvns, isegns,lisegns, &
                                           xyzs,lxyzs1,lxyzs2, &
                                           ifixs,lifixs, fixvs,lfixvs, &
                                           rhss,lrhss, nrhs, is_rhs_complete_int, &
                                           sols,lsols, &
                                           matrixtype, i_sparse, j_sparse, a_sparse, la, is_assembled_int, &
                                           user_constraints,luser_constraints1,luser_constraints2, &
                                           element_data,lelement_data1,lelement_data2,&
                                           dof_data,ldof_data, &
                                           find_components_int, use_dual_mesh_graph_int, neighbouring)

         deallocate(inets,nnets,nndfs,isegns,isngns,isvgvns)
         deallocate(xyzs)
         deallocate(ifixs,fixvs)
         deallocate(rhss)
         deallocate(sols)
         deallocate(i_sparse, j_sparse, a_sparse)
         deallocate(user_constraints)
         deallocate(element_data)
         deallocate(dof_data)
      end do
      call MPI_BARRIER(comm_all,ierr)
      call time_end(t_load)
      if (myid.eq.0) then
         write (*,'(a)') 'Loading data done.'
         call flush(6)
      end if

      if (myid.eq.0) then
         write (*,'(a)') 'Preconditioner set-up ...'
         call flush(6)
      end if
! PRECONDITIONER SETUP
      call MPI_BARRIER(comm_all,ierr)
      call time_start
      call bddcml_setup_preconditioner(matrixtype,&
                                       use_preconditioner_defaults, &
                                       parallel_division,&
                                       use_corner_constraints,&
                                       use_arithmetic_constraints,&
                                       use_adaptive_constraints,&
                                       use_user_constraints,&
                                       weights_type)
      call MPI_BARRIER(comm_all,ierr)
      call time_end(t_pc_setup)

      if (myid.eq.0) then
         write (*,'(a)') 'Preconditioner set-up done.'
         call flush(6)
      end if

      ! call Krylov method
      if (myid.eq.0) then
         write (*,'(a)') 'Calling Krylov method ...'
         call flush(6)
      end if
      allocate(condition_number_all(nrhs))
      call MPI_BARRIER(comm_all,ierr)
      call time_start
      ! call with setting of iterative properties
      call bddcml_solve(comm_all, krylov_method, tol,maxit,ndecrmax, recycling_int, max_number_of_stored_vectors, &
                        num_iter, converged_reason, condition_number, condition_number_all)
      call MPI_BARRIER(comm_all,ierr)
      call time_end(t_krylov)
      if (myid.eq.0) then
         write (*,'(a)') 'Krylov method done.'
         call flush(6)
      end if
      if (myid.eq.0) then
         write(*,'(a)')          ' Output of PCG: =============='
         write(*,'(a,i7)')       ' Number of iterations: ', num_iter
         write(*,'(a,i1)')       ' Convergence reason:   ', converged_reason
         if ( condition_number .ge. 0._kr ) then
            write(*,'(a,f11.3)') ' Condition number (worst over all RHS): ', condition_number
            do irhs = 1,nrhs
               write(*,'(a,i4,a,f11.3)') ' Condition number for RHS ', irhs, ': ', condition_number_all(irhs)
            end do
         end if
         write(*,'(a)')          ' ============================='
         call flush(6)
      end if

      allocate(normRn2_loc(nrhs), normL2_loc(nrhs), normLinf_loc(nrhs))
      normRn2_loc  = 0._kr
      normL2_loc   = 0._kr
      normLinf_loc = 0._kr
      if (export_solution) then
         ! make sure the directory exists
         if (myid.eq.0) then
            command = 'mkdir -p '//trim(output_file_prefix)
            call system(trim(command))
         end if
         call MPI_BARRIER(comm_all,ierr)
      end if
      do isub = sub2proc(myid+1), sub2proc(myid+2) - 1

         ! download local solution(s) - NRHS stacked blocks, same convention as rhss
         nnods    = (num_el_per_sub_edge+1)**ndim
         ndofs    = nnods
         lsols = ndofs*nrhs
         allocate(sols(lsols))
         call bddcml_download_local_solution(isub, sols,lsols, nrhs)

         ! compute norm of local solution, for each right-hand side
         do irhs = 1,nrhs
            if (nsub > 1) then
               if (just_direct_solve_int == 0) then
                  call bddcml_dotprod_subdomain( isub, sols((irhs-1)*ndofs+1:irhs*ndofs),ndofs, &
                                                 sols((irhs-1)*ndofs+1:irhs*ndofs),ndofs, normRn2_sub )
               else
                  ! cannot determine norm for solution by a direct solver
                  normRn2_sub = 0._kr
               end if
            else
               normRn2_sub = dot_product(sols((irhs-1)*ndofs+1:irhs*ndofs),sols((irhs-1)*ndofs+1:irhs*ndofs))
            end if

            normRn2_loc(irhs) = normRn2_loc(irhs) + normRn2_sub
         end do

         ! re-create mesh for subdomain
         nelems   = num_el_per_sub_edge**ndim
         nnods    = (num_el_per_sub_edge+1)**ndim
         ndofs    = nnods
         linets   = nelems * 8
         lnnets   = nelems
         lnndfs   = nnods
         lisegns  = nelems
         lisngns  = nnods
         lisvgvns = ndofs
         allocate(inets(linets),nnets(lnnets),nndfs(lnndfs),isegns(lisegns),isngns(lisngns),isvgvns(lisvgvns))
         lxyzs1   = nnods
         lxyzs2   = ndim
         allocate(xyzs(lxyzs1,lxyzs2))
         lifixs   = nnods
         lfixvs   = nnods
         allocate(ifixs(lifixs),fixvs(lfixvs))

         call prepare_subdomain_data(isub, num_sub_per_cube_edge, num_el_per_sub_edge, hsize, &
                                     inets,linets, nnets,lnnets, nndfs,lnndfs, &
                                     isegns,lisegns, isngns,lisngns, isvgvns,lisvgvns, &
                                     xyzs,lxyzs1,lxyzs2, &
                                     ifixs,lifixs, fixvs,lfixvs)

         ! compute L_2 norm of the solution, for each right-hand side
         do irhs = 1,nrhs
            normL2_sub = 0._kr
            indinets = 0
            do ie = 1,nelems
               ! number of nodes on element
               nne = nnets(ie)
               normL2_sub = normL2_sub &
                           + el_vol * sum(sols((irhs-1)*ndofs+inets(indinets+1:indinets+nne))) / nne
               indinets = indinets + nne
            end do
            normL2_loc(irhs) = normL2_loc(irhs) + normL2_sub
         end do

         ! find maximum of the solution, for each right-hand side
         do irhs = 1,nrhs
            normLinf_loc(irhs) = max(normLinf_loc(irhs),maxval(sols((irhs-1)*ndofs+1:irhs*ndofs)))
         end do

         if (export_solution) then
            ! export only the first right-hand side's solution
            call export_vtu_file_with_solution(output_file_prefix, &
                                               isub, nelems, nnods, &
                                               inets,linets, nnets,lnnets, &
                                               xyzs,lxyzs1,lxyzs2, &
                                               sols(1:ndofs),ndofs)
         end if
         deallocate(inets,nnets,nndfs,isegns,isngns,isvgvns)
         deallocate(xyzs)
         deallocate(ifixs,fixvs)
         deallocate(sols)
      end do
      if (export_solution) then
         ! export the umbrella PVD file
         if (myid.eq.0) then
            call paraview_export_pvd_file('poisson_solution', nsub)
         end if
      end if

      if (myid.eq.0) then
         write (*,'(a)') 'Finalizing BDDCML ...'
         call flush(6)
      end if
      call bddcml_finalize
      if (myid.eq.0) then
         write (*,'(a)') 'Finalizing BDDCML done.'
         call flush(6)
      end if

      allocate(normRn2(nrhs), normRn_sol(nrhs))
      allocate(normL2_sol(nrhs))
      allocate(normLinf_sol(nrhs))

      ! find global R^n norm of solution
      call MPI_ALLREDUCE(normRn2_loc, normRn2, nrhs, MPI_DOUBLE_PRECISION, MPI_SUM, comm_all, ierr)
      normRn_sol = sqrt( normRn2 )

      ! find global L_2 norm of solution
      call MPI_ALLREDUCE(normL2_loc, normL2_sol, nrhs, MPI_DOUBLE_PRECISION, MPI_SUM, comm_all, ierr)

      ! find global L_inf norm of solution
      call MPI_ALLREDUCE(normLinf_loc, normLinf_sol, nrhs, MPI_DOUBLE_PRECISION, MPI_MAX, comm_all, ierr)

      if (myid.eq.0) then
         do irhs = 1,nrhs
            write(*,'(a,i4,a)') ' Solution properties for RHS ', irhs, ' ========'
            write(*,'(a,f15.10)') ' L_2 norm:   ', normL2_sol(irhs)
            write(*,'(a,f15.10)') ' L_inf norm: ', normLinf_sol(irhs)
            if (just_direct_solve_int == 0) then
               write(*,'(a,f15.10)') ' R^n norm:   ', normRn_sol(irhs)
            end if
            write(*,'(a)') ' ==========================='
         end do
      end if

      call MPI_BARRIER(comm_all,ierr)
      call time_end(t_total)

      ! Information about times
      if (myid.eq.0) then
         write(*,'(a)')         ' Profiling infirmation==========='
         write(*,'(a)')         ' TIMES OF RUN OF ROUTINES:'
         write(*,'(a,f11.3,a)') '  loading           ',t_load, ' s'
         write(*,'(a,f11.3,a)') '  pc_setup          ',t_pc_setup, ' s'
         write(*,'(a,f11.3,a)') '  Krylov method     ',t_krylov, ' s'
         write(*,'(a,f11.3,a)') '  Krylov method/rhs ',t_krylov/nrhs, ' s'
         write(*,'(a)')         '  _______________________________'
         write(*,'(a,f11.3,a)') '  total             ',t_total,    ' s'
         write(*,'(a)')         ' ================================'
      end if

      ! MPI finalization
!***************************************************************PARALLEL
      call MPI_FINALIZE(ierr)
!***************************************************************PARALLEL

      deallocate(nsublev)
      deallocate(sub2proc)

      end program

!************************************************************************************************
      subroutine prepare_subdomain_data(isub,num_sub_per_cube_edge, num_el_per_sub_edge, hsize, &
                                        inets,linets, nnets,lnnets, nndfs,lnndfs, &
                                        isegns,lisegns, isngns,lisngns, isvgvns,lisvgvns, &
                                        xyzs,lxyzs1,lxyzs2, &
                                        ifixs,lifixs, fixvs,lfixvs)
!************************************************************************************************
! subroutine creating data for one subdomain
      use module_utils
      use, intrinsic :: iso_fortran_env

      implicit none
! precision of floats
      integer,parameter :: kr = REAL64

      integer, intent(in) :: isub                  ! global subdomain index
      integer, intent(in) :: num_sub_per_cube_edge ! number of subdomains in one edge of a cube 
      integer, intent(in) :: num_el_per_sub_edge   ! number of elements in one edge of a subdomain 
      real(kr), intent(in) :: hsize                ! element size

      integer, intent(in) :: linets 
      integer, intent(out) :: inets(linets)
      integer, intent(in) :: lnnets 
      integer, intent(out) :: nnets(lnnets)
      integer, intent(in) :: lnndfs 
      integer, intent(out) :: nndfs(lnndfs)
      integer, intent(in) :: lisegns
      integer, intent(out) :: isegns(lisegns)
      integer, intent(in) :: lisngns
      integer, intent(out) :: isngns(lisngns)
      integer, intent(in) :: lisvgvns
      integer, intent(out) :: isvgvns(lisvgvns)
      integer, intent(in) ::  lxyzs1,lxyzs2
      real(kr), intent(out) :: xyzs(lxyzs1,lxyzs2)
      integer, intent(in) :: lifixs
      integer, intent(out) :: ifixs(lifixs)
      integer, intent(in) ::  lfixvs
      real(kr), intent(out) :: fixvs(lfixvs)

      ! local vars
      character(*),parameter:: routine_name = 'PREPARE_SUBDOMAIN_DATA'
      integer ::  num_sub_xy
      integer ::  ind_sub_x, ind_sub_y, ind_sub_z
      integer ::  num_el_per_cube_edge
      integer ::  num_nodes_per_sub_edge, num_nodes_per_cube_edge
      integer ::  i, j, k
      integer ::  ig, jg, kg
      integer ::  indng, indns
      integer ::  indelg, indels
      integer ::  indinets
      integer ::  nne
      integer ::  n1, n2, n3, n4, n5, n6, n7, n8

      ! number of elements on one edge of the cube
      num_el_per_cube_edge = num_el_per_sub_edge*num_sub_per_cube_edge

      ! determine subdomain indices along coordinate axes
      ! intentional integer divisons
      num_sub_xy = num_sub_per_cube_edge**2

      ind_sub_z = (isub-1)/num_sub_xy + 1
      ind_sub_y = (isub - ((ind_sub_z-1) * num_sub_xy) - 1)/num_sub_per_cube_edge + 1
      ind_sub_x =  isub - ((ind_sub_z-1) * num_sub_xy) - ((ind_sub_y-1) * num_sub_per_cube_edge) 

      ! debug
      !write(*,*) 'subdomain index and coord indices:',isub, ind_sub_x, ind_sub_y, ind_sub_z

      ! initialize boundary conditions
      ifixs = 0
      fixvs = 0._kr

      ! number nodes and degrees of freedom
      num_nodes_per_sub_edge  = num_el_per_sub_edge + 1
      num_nodes_per_cube_edge = num_el_per_cube_edge + 1

      indns = 0
      do k = 1,num_nodes_per_sub_edge
         kg = (ind_sub_z-1)*(num_nodes_per_sub_edge-1) + k
         do j = 1,num_nodes_per_sub_edge
            jg = (ind_sub_y-1)*(num_nodes_per_sub_edge-1) + j
            do i = 1,num_nodes_per_sub_edge
               ig = (ind_sub_x-1)*(num_nodes_per_sub_edge-1) + i

               ! increase counter of local nodes
               indns = indns + 1
               ! compute global node index
               indng = ig + (jg-1)*num_nodes_per_cube_edge + (kg-1)*num_nodes_per_cube_edge**2

               isngns(indns) = indng

               ! compute coordinates 
               xyzs(indns,1) = (ig-1)*hsize
               xyzs(indns,2) = (jg-1)*hsize
               xyzs(indns,3) = (kg-1)*hsize

               ! for Poisson problem, there is only one dof per node, 
               nndfs(indns) = 1
               !and thus the numbering of nodes and dofs is the same,
               isvgvns(indns) = indng

               ! if node is on the boundary, fix boundary conditions
               if ( ig.eq.1 .or. ig.eq.num_nodes_per_cube_edge .or. &
                    jg.eq.1 .or. jg.eq.num_nodes_per_cube_edge .or. &
                    kg.eq.1 .or. kg.eq.num_nodes_per_cube_edge ) then

                    ifixs(indns) = 1
                    fixvs(indns) = 0._kr
               end if
            end do
         end do
      end do
      if (indns.ne.lisngns) then
         call error( routine_name, 'Some bug in node index computing for sub', isub )
      end if
      ! debug
      !write(*,*) 'isub',isub,'isngns',isngns


      ! create element connectivity
      indels = 0
      indinets = 0
      nne = 8
      do k = 1,num_el_per_sub_edge
         kg = (ind_sub_z-1)*num_el_per_sub_edge + k
         do j = 1,num_el_per_sub_edge
            jg = (ind_sub_y-1)*num_el_per_sub_edge + j
            do i = 1,num_el_per_sub_edge
               ig = (ind_sub_x-1)*num_el_per_sub_edge + i

               ! increase counter of local elements
               indels = indels + 1
               ! compute global element index
               indelg = ig + (jg-1)*num_el_per_cube_edge + (kg-1)*num_el_per_cube_edge**2

               ! compute local node index of the first node
               indns  = i + (j-1)*num_nodes_per_sub_edge + (k-1)*num_nodes_per_sub_edge**2

               ! compute indices of the eight nodes of each element
               n1 = indns
               n2 = indns + 1
               n3 = n2 + num_nodes_per_sub_edge
               n4 = n3 - 1
               n5 = n1 + num_nodes_per_sub_edge**2
               n6 = n2 + num_nodes_per_sub_edge**2
               n7 = n3 + num_nodes_per_sub_edge**2
               n8 = n4 + num_nodes_per_sub_edge**2

               inets(indinets + 1) = n1
               inets(indinets + 2) = n2
               inets(indinets + 3) = n3
               inets(indinets + 4) = n4
               inets(indinets + 5) = n5
               inets(indinets + 6) = n6
               inets(indinets + 7) = n7
               inets(indinets + 8) = n8

               indinets = indinets + nne

               ! number of nodes on element is constant for all elements
               nnets(indels) = nne

               ! embedding of local elements into global numbers
               isegns(indels) = indelg
            end do
         end do
      end do
      ! debug
      !write(*,*) 'isub',isub,'isegns',isegns
      !write(*,*) 'isub',isub,'inets',inets
      !write(*,*) 'isub',isub,'xyzs',xyzs
      !write(*,*) 'isub',isub,'ifixs',ifixs
      !write(*,*) 'isub',isub,'fixvs',fixvs

      end subroutine

!************************************************************************************************
      subroutine export_vtu_file_with_solution(prefix, &
                                               isub, nelems, nnods, &
                                               inets,linets, nnets,lnnets, &
                                               xyzs,lxyzs1,lxyzs2, &
                                               sols,lsols)
!************************************************************************************************
! subroutine for exporting a VTU file
      use module_utils
      use module_paraview
      use, intrinsic :: iso_fortran_env

      implicit none
! precision of floats
      integer,parameter :: kr = REAL64

      character(*), intent(in) :: prefix           ! basename of vtu files
      integer, intent(in) :: isub                  ! global subdomain index
      integer, intent(in) :: nelems                ! subdomain number of elements
      integer, intent(in) :: nnods                 ! subdomain number of nodes

      integer, intent(in) :: linets 
      integer, intent(in) :: inets(linets)
      integer, intent(in) :: lnnets 
      integer, intent(in) :: nnets(lnnets)
      integer, intent(in) :: lxyzs1,lxyzs2
      real(kr), intent(in) :: xyzs(lxyzs1,lxyzs2)
      integer, intent(in) :: lsols
      real(kr), intent(in) :: sols(lsols)

      ! local vars
      character(*),parameter:: routine_name = 'EXPORT_VTU_FILE_WITH_SOLUTION'
      integer ::  idvtu
      integer ::             lsubdomain
      integer, allocatable :: subdomain(:)
      integer,parameter ::   meshdim = 3

      ! write solution to a separate VTU file
      call paraview_open_subdomain_file(prefix,isub,idvtu)

      ! write header of VTU file
      call paraview_write_mesh(idvtu, nelems,nnods, meshdim, inets,linets, nnets,lnnets, xyzs,lxyzs1,lxyzs2)

      ! write cell data
      call paraview_open_celldata(idvtu)

      lsubdomain = nelems
      allocate( subdomain(lsubdomain) )
      subdomain = isub
      call paraview_write_dataarray(idvtu,1,'subdomain',subdomain,lsubdomain)
      deallocate( subdomain )
      call paraview_close_celldata(idvtu)

      ! write point data
      call paraview_open_pointdata(idvtu)
      ! export solution
      call paraview_write_dataarray(idvtu,1,'Solution',sols,lsols)
      call paraview_close_pointdata(idvtu)

      ! finalize the file
      call paraview_finalize_file(idvtu)
    
      ! close file
      call paraview_close_subdomain_file(idvtu)

      end subroutine
