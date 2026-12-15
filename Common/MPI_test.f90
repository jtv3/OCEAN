! Copyright (C) 2026 OCEAN collaboration
!
! This file is part of the OCEAN project and distributed under the terms 
! of the University of Illinois/NCSA Open Source License. See the file 
! `License' in the root directory of the present distribution.
!
!
! by John Vinson 12-2026
!
program mpi_locality
#ifdef MPI_f08
    use mpi_f08
#elif defined(MPI)
    use mpi
#endif
    implicit none

#if defined(MPI) || defined(MPI_f08)
#ifdef MPI_f08
    type(MPI_Comm) :: node_comm
#else
    integer :: node_comm
#endif

    integer :: ierr
    integer :: world_rank, world_size
    integer :: node_rank, node_size
    integer :: num_nodes, is_leader
    integer :: min_node_size, max_node_size

    call MPI_Init(ierr)

    call MPI_Comm_rank(MPI_COMM_WORLD, world_rank, ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, world_size, ierr)

    ! Split into groups of processes sharing memory.
    call MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, &
                             world_rank, MPI_INFO_NULL, node_comm, ierr)

    call MPI_Comm_rank(node_comm, node_rank, ierr)
    call MPI_Comm_size(node_comm, node_size, ierr)

    ! Count the number of compute nodes.
    is_leader = 0
    if (node_rank == 0) is_leader = 1

    call MPI_Allreduce(is_leader, num_nodes, 1, MPI_INTEGER, &
                       MPI_SUM, MPI_COMM_WORLD, ierr)

    ! Check that every node has the same number of MPI ranks.
    call MPI_Allreduce(node_size, min_node_size, 1, MPI_INTEGER, &
                       MPI_MIN, MPI_COMM_WORLD, ierr)

    call MPI_Allreduce(node_size, max_node_size, 1, MPI_INTEGER, &
                       MPI_MAX, MPI_COMM_WORLD, ierr)

    if (world_rank == 0) then
        write(6,*) 'Total MPI ranks:', world_size
        write(6,*) 'Total nodes:', num_nodes

        if (min_node_size == max_node_size) then
            write(6,*) 'MPI ranks per node:', min_node_size
        else
            write(6,*) 'ERROR: Unequal MPI ranks per node!'
            write(6,*) 'Minimum ranks per node:', min_node_size
            write(6,*) 'Maximum ranks per node:', max_node_size
        endif
    endif

    if (min_node_size /= max_node_size) then
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    endif

    call MPI_Comm_free(node_comm, ierr)
    call MPI_Finalize(ierr)

#else
    write(6,*) 'No MPI'
#endif

end program mpi_locality
