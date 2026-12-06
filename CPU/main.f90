program main_mpi
    use matrix_glueball_3d_parameters
    use mpi_procedures
    use lattice, only: setup_lattice
    use monte_carlo, only: &
        setup_monte_carlo, &
        compound_sweep, &
        renormalise_links_Gram_Schmidt, &
        average_plaquette
    use staggered_fermion_matrix, only: setup_matrix, get_twisted_propagators
    use D4_loops, only: loop_length, initialise_all_loops, all_loops
    use D4_states, only: glueball_state_1d_irrep, glueball_state_2d_irrep

    implicit none

    ! ---------------------------------------- Initialise variables ---------------------------------------- !

    ! MPI variables
    logical :: all_measurements_complete

    ! Monte Carlo variables
    complex(real32), allocatable :: gauge_field(:,:,:,:)
    complex(real32), allocatable, asynchronous :: gauge_field_my_slices(:, :, :, :, :)
    integer(int32), allocatable :: sweep_sequence(:)

    ! Propagator matrices
    complex(real32), allocatable :: propagator_matrices(:,:,:,:,:,:)

    ! Measurement variables
    complex(real64) :: avg_plaquette, avg_plaquette_error
    complex(real64), allocatable :: avg_plaquette_bins(:)
    integer(int32) :: bin_index, total_number_of_distinct_loops
    complex(real64), allocatable :: loop(:, :, :, :, :), glueball_loops(:, :)

    ! States
    type(glueball_state_1d_irrep) :: glueball_1d_irrep(4)
    type(glueball_state_2d_irrep) :: glueball_2d_irrep(2)

    ! Loop variables
    integer(int32) :: measurement, state, config, t, loop_type, loop_index, distinct_loop_index


    ! ----------------------------------------- Set up calculation ----------------------------------------- !

    ! Initialise MPI
    call mpi_init(mpierr)

    ! Load all parameters from input file
    call initialise_parameters("parameter_file.txt")

    ! Initialise mpi procedures
    call initialise_mpi()

    ! Setup lattice movers
    call setup_lattice()

    ! Setup monte carlo data on master rank and propagator calculation data on worker ranks
    if (my_rank == 0) then
        ! Allocate arrays
        allocate(&
            gauge_field(NCOL, NCOL, SLICE_VOLUME, 3), &
            sweep_sequence(LATTICE_VOLUME), &
            avg_plaquette_bins(NUM_BINS) &
        )

        ! Setup Monte Carlo data
        call setup_monte_carlo(gauge_field, sweep_sequence, random_start=.true., offset=0)

        ! Initialise average plaquette accumulator to zero
        avg_plaquette_bins = cmplx(0.0_real64, 0.0_real64, kind=real64)
    else
        ! Allocate arrays
        allocate(&
            gauge_field_my_slices(NCOL, NCOL, SLICE_VOLUME, 2, my_t_start : my_t_stop), &
            propagator_matrices(NCOL, NCOL, SLICE_VOLUME, SLICE_VOLUME, 0:NCOL-1, 0:NCOL-1), &
            loop(0:NCOL-1, 0:NCOL-1, LS, LS, 8), &
            glueball_loops(2, 8) &
        )

        ! Setup matrix inversion
        call setup_matrix()
    endif

    ! Initialise loops used in calculation
    call initialise_all_loops(4, load_info=.true.)

    ! Get total number of distinct loops in calculation
    total_number_of_distinct_loops = 0
    do loop_type = 1, size(all_loops)
        total_number_of_distinct_loops = total_number_of_distinct_loops &
        + all_loops(loop_type)%get_number_of_distinct_loops()
    enddo

    ! Initialise glueball states
    call glueball_1d_irrep(1)%init(0, 1) ! J=0, P=1
    call glueball_1d_irrep(2)%init(0, -1) ! J=0, P=-1
    call glueball_1d_irrep(3)%init(2, 1) ! J=2, P=1
    call glueball_1d_irrep(4)%init(2, -1) ! J=2, P=-1
    call glueball_2d_irrep(1)%init(1) ! J=1, P=1
    call glueball_2d_irrep(2)%init(-1) ! J=1, P=-1

    ! TODO: Output calculation info

    ! Synchronise ranks before starting main simulation
    call mpi_barrier(mpi_comm_world, mpierr)


    ! ------------------------------- Calculate vevs and correlation matrices ------------------------------- !

    ! Broadcast initial field configuration to workers
    if (my_rank == 0) then
        ! Send gauge field slices to worker ranks
        call send_gauge_field(gauge_field)

        ! Wait for communication of field configuration to finish before performing the first update
        call mpi_waitall(num_workers, send_request_config, send_status_config, mpierr)
    endif

    ! Conduct main iteration over generated configurations
    do measurement = 1, NMEASURE
        ! Set bin into which measurements will be placed
        bin_index = (measurement - 1) / MEASURE_PER_BIN + 1

        if (my_rank == 0) then
            ! Recieve operators from all ranks
            do state = 1, 4
                call glueball_1d_irrep(state)%recv_operators()
            enddo
            do state = 1, 2
                call glueball_2d_irrep(state)%recv_operators()
            enddo

            ! Update average plaquette
            avg_plaquette_bins(bin_index) = avg_plaquette_bins(bin_index) + average_plaquette(gauge_field)

            ! Update configuration ready for the next measurement until all operators have been recieved
            if (measurement /= NMEASURE) then
                ! Update configuration for at least 20 trajectories
                do config = 1, 20
                    call compound_sweep(gauge_field, sweep_sequence)
                    NCONFIG = NCONFIG + 1
                enddo

                ! TODO: Test if all operators have been recieved

                ! Continue to update configuration until all lines have been recieved
                do while (.not.all_measurements_complete)
                    ! Update gauge field and configuration count
                    call compound_sweep(gauge_field, sweep_sequence)
                    NCONFIG = NCONFIG + 1

                    ! TODO: Test if all operators have been recieved
                enddo

                ! Renormalise links so that they remain in SU(N), ready for the next measurement
                call renormalise_links_Gram_Schmidt(gauge_field)
            else
                ! TODO: Wait for all operators to be recieved
            endif
        else
            ! Recieve gauge field from master rank
            call recv_gauge_field(gauge_field_my_slices)

            ! Measure over time slices assigned to this rank
            do t = my_t_start, my_t_stop
                ! Calculate all twisted propagators on this time slice
                propagator_matrices = get_twisted_propagators(&
                    gauge_field_my_slices(:,:,:,:,t), &
                    BARE_MASS, &
                    TOL_CG&
                )

                ! Measure glueball loops and calculate operators individually for each loop and its symmetry transformations
                distinct_loop_index = 0
                do loop_type = 1, size(all_loops)
                    ! Measure loop sets and operators for all distinct loops in this loop type
                    do loop_index = 1, all_loops(loop_type)%get_number_of_loops()
                        ! Check that this loop is distinct
                        if (all_loops(loop_type)%is_distinct(loop_index)) then
                            ! Advance overall distinct loop index
                            distinct_loop_index = distinct_loop_index + 1
                            
                            ! Check distinct_loop_index is valid
                            if (distinct_loop_index > total_number_of_distinct_loops) then
                                write(*, '(a, 4x, a)') "[Error]", &
                                "distinct_loop_index is greater than total number of distinct loops"
                                call mpi_abort(mpi_comm_world, 1, mpierr)
                            endif

                            ! Measure loop
                            loop = all_loops(loop_type)%loop_twisted_propagator(loop_index, propagator_matrices)

                            ! Measure glueball loops
                            glueball_loops = all_loops(loop_type)%get_glueball_loops(loop_index, loop)

                            ! Measure operators for all states
                            do state = 1, 4
                                call glueball_1d_irrep(state)%get_operator(&
                                    glueball_loops, &
                                    distinct_loop_index, &
                                    t &
                                )
                            enddo
                            do state = 1, 2
                                call glueball_2d_irrep(state)%get_operator(&
                                    glueball_loops, &
                                    distinct_loop_index, &
                                    t &
                                )
                            enddo
                        else
                            cycle
                        endif
                    enddo
                enddo
            enddo

            ! TODO: Wait for sending of all operators to master rank to complete
        endif

        ! Wait for all measurements on this configuration to have been recieved
        call mpi_barrier(mpi_comm_world, mpierr)

        ! Worker ranks now start measuring the next configuration whilst master rank updates the vevs and correlation matrices. Operators on master rank are safe as the next measurements have not yet been recieved into operators.
        if (my_rank == 0) then
            ! Broadcast gauge field to workers (for all measurements but the last)
            if (measurement == NMEASURE) then
                send_request_config = mpi_request_null
            else
                ! Send gauge field to workers
                call send_gauge_field(gauge_field)
            endif

            ! Update vevs and correlation matrices of all states
            do state = 1, 4
                call glueball_1d_irrep(state)%update_vevs(bin_index)
                call glueball_1d_irrep(state)%update_vevs(bin_index)
            enddo
            do state = 1, 2
                call glueball_2d_irrep(state)%update_vevs(bin_index)
                call glueball_2d_irrep(state)%update_corr_matrix(bin_index)
            enddo

            ! Wait for communication of field configuration to finish (for all measurements but the last)
            call mpi_waitall(num_workers, send_request_config, send_status_config, mpierr)
        endif
    enddo
end program