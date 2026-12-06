module mpi_procedures
    use mpi_f08
    use matrix_glueball_3d_parameters
    implicit none

    integer(int32) :: my_rank, num_ranks, num_workers, mpierr, my_LT, my_t_start, my_t_stop
    integer(int32), allocatable :: rank_lookup_table(:), rank_LT(:)
    type(mpi_status) :: recv_status_config
    type(mpi_status), allocatable :: send_status_config(:)
    type(mpi_request) :: recv_request_config
    type(mpi_request), allocatable :: send_request_config(:)
    logical :: all_measurements_complete

    contains

    ! Initialise MPI and associated variables
    subroutine initialise_mpi()
        implicit none

        integer(int32) :: t, rank, local_LT

        ! Initialise mpi
        call mpi_init(mpierr)

        ! Get rank and number of ranks
        call mpi_comm_rank(mpi_comm_world, my_rank, mpierr)
        call mpi_comm_size(mpi_comm_world, num_ranks, mpierr)
        num_workers = num_ranks - 1

        ! Check there is more than one rank
        if (num_ranks < 2) then
            write(*, '(a, 4x, a)') "[Error][initialise_mpi]", &
            "This version requires more than one MPI rank. Aborting..."
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Check there are not too many ranks
        if (num_ranks > LT + 1) then
            write(*, '(a, 4x, a)') &
            "[Error][initialise_mpi]", &
            "This version cannot use more worker ranks than the number of time slices. Aborting..."
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! On rank 0, calculate what ranks will be sending rank 0 information for a given time slice. On other ranks, assign time slices.
        if (my_rank == 0) then
            ! Allocate lookup table to map between time slices and ranks, as well as array to store temporal extent of every rank
            allocate(rank_lookup_table(LT), rank_LT(num_workers))
            rank_lookup_table = 0

            ! Calculate temporal extent of every rank and add into lookup table
            t = 0
            do rank = 1, num_workers
                ! Calculate number of time slices calculated by this rank
                local_LT = LT / (num_workers)
                if (rank <= mod(LT, num_workers)) then
                    local_LT = local_LT + 1
                endif

                ! Add value into array
                rank_LT(rank) = local_LT

                ! Fill this many values of the lookup table
                rank_lookup_table(t+1 : t+local_LT) = rank

                ! Advance time slice
                t = t + local_LT
            enddo
        else
            ! Assign time slices to ranks
            ! Rank 0 is responsible for constructing the correlation matrices, and therefore does not get assigned any time slices.
            ! Other ranks get floor(N_t / (num_workers)) by default. Any extra time slices are given to the first ranks until none are left.
            my_LT = LT / (num_workers)
            my_t_start = (my_rank - 1) * (LT / (num_ranks - 1)) + 1
            if (my_rank <= mod(LT, num_workers)) then
                my_LT = my_LT + 1
                my_t_start = my_t_start + my_rank - 1
            else
                my_t_start = my_t_start + mod(LT, num_workers)
            endif
            my_t_stop = my_t_start + my_LT - 1
        endif

        ! Allocate arrays on master rank for sending gauge field configurations from master to worker ranks
        if (my_rank == 0) then
            allocate(send_status_config(num_workers), send_request_config(num_workers))
        endif

        ! Synchronise ranks
        call mpi_barrier(mpi_comm_world, mpierr)
    end subroutine

    ! Send field configuration to workers
    subroutine send_gauge_field(gauge_field)
        implicit none
        complex(real32), intent(in) :: gauge_field(NCOL, NCOL, LATTICE_VOLUME, 3)

        complex(real32), asynchronous :: &
        gauge_field_my_slices(NCOL, NCOL, SLICE_VOLUME, 2, my_t_start : my_t_stop)
        integer(int32) :: t, rank

        ! Check this has been called on the master rank
        if (my_rank /= 0) then
            write(*, '(a, 4x, a)') "[Error][send_gauge_field]", &
            "Gauge field must be sent from the master rank"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Pack time slices into contiguous array
        do t = 1, LT
            gauge_field_my_slices(:, :, :, :, t) = gauge_field(:, :, (t-1)*SLICE_VOLUME+1 : t*SLICE_VOLUME, 1:2)
        enddo

        ! Send each rank's time slices to workers
        t = 1
        do rank = 1, num_workers
            call mpi_isend(&
                gauge_field_my_slices(1, 1, 1, 1, t), &
                rank_LT(rank) * NCOL2 * SLICE_VOLUME * 2, &
                mpi_complex, &
                rank, &
                0, &
                mpi_comm_world, &
                send_request_config(rank), &
                mpierr &
            )
        enddo
    end subroutine

    ! Recieve gauge field from master rank
    subroutine recv_gauge_field(gauge_field_my_slices)
        implicit none
        complex(real32), intent(out) :: &
        gauge_field_my_slices(NCOL, NCOL, SLICE_VOLUME, 2, my_t_start:my_t_stop)

        ! Recieve field configuration from master rank
        call mpi_irecv(&
            gauge_field_my_slices, &
            my_LT * NCOL2 * SLICE_VOLUME * 2, &
            mpi_complex, &
            0, &
            0, &
            mpi_comm_world, &
            recv_request_config, &
            mpierr&
        )

        ! Wait for recieve of gauge field to finish
        call mpi_wait(recv_request_config, recv_status_config)
    end subroutine
end module