program main_mpi
    use matrix_glueball_3d_parameters
    use elementary_functions, only: jackknife_error
    use mpi_procedures
    use lattice, only: setup_lattice
    use monte_carlo, only: &
        setup_monte_carlo, &
        compound_sweep, &
        renormalise_links_Gram_Schmidt, &
        average_plaquette
    use staggered_fermion_matrix, only: &
        setup_matrix, &
        get_twisted_propagators
    use D4_loops, only: &
        loop_length, &
        load_all_loops, &
        all_loops, &
        setup_loops
    use D4_states, only: &
        glueball_state_1d_irrep, &
        glueball_state_2d_irrep, &
        torelon_state, &
        torelon_momentum_state

    implicit none

    ! ---------------------------------------- Initialise variables ---------------------------------------- !

    ! MPI variables
    logical :: all_measurements_complete

    ! Monte Carlo variables
    complex(real32), allocatable :: gauge_field(:, :, :, :)
    complex(real32), allocatable, asynchronous :: gauge_field_my_slices(:, :, :, :, :)
    integer(int32), allocatable :: sweep_sequence(:)

    ! Propagator matrices
    complex(real32), allocatable :: propagator_matrices(:, :, :, :, :, :)

    ! Measurement variables
    complex(real64) :: avg_plaquette, avg_plaquette_error
    complex(real64), allocatable :: avg_plaquette_bins(:)
    integer(int32) :: bin_index, total_number_of_distinct_loops
    complex(real64), allocatable :: loop(:, :, :, :, :), glueball_loops(:, :), torelon_loops(:, :), &
    torelon_momentum_loops(:, :, :)

    ! States
    type(glueball_state_1d_irrep), asynchronous :: glueball_1d_irrep(4)
    type(glueball_state_2d_irrep), asynchronous :: glueball_2d_irrep(2)
    type(torelon_state), asynchronous :: torelon(4)
    type(torelon_momentum_state), asynchronous :: torelon_momentum(4)

    ! Loop variables
    integer(int32) :: measurement, state, config, t, loop_type, loop_index, distinct_loop_index, rank, q


    ! ----------------------------------------- Set up calculation ----------------------------------------- !

    ! Initialise MPI
    call mpi_init(mpierr)

    ! Load all parameters from input file
    call mpi_comm_rank(mpi_comm_world, my_rank, mpierr)
    call initialise_parameters("parameter_file.txt", my_rank)

    ! Initialise mpi procedures
    call initialise_mpi()

    ! Setup lattice movers
    call setup_lattice()

    ! Setup monte carlo data on master rank and propagator calculation data on worker ranks
    if (my_rank == 0) then
        ! Allocate arrays
        allocate(&
            gauge_field(NCOL, NCOL, LATTICE_VOLUME, 3), &
            gauge_field_my_slices(NCOL, NCOL, SLICE_VOLUME, 2, LT), &
            sweep_sequence(LATTICE_VOLUME), &
            avg_plaquette_bins(NUM_BINS) &
        )

        ! Setup Monte Carlo data (seed the ranlux generator using system clock)
        call setup_monte_carlo(gauge_field, sweep_sequence, random_start=.true., offset=0)

        ! Initialise average plaquette accumulator to zero
        avg_plaquette_bins = cmplx(0.0_real64, 0.0_real64, kind=real64)
    else
        ! Allocate arrays
        allocate(&
            gauge_field_my_slices(NCOL, NCOL, SLICE_VOLUME, 2, my_t_start : my_t_stop), &
            propagator_matrices(NCOL, NCOL, SLICE_VOLUME, SLICE_VOLUME, 0:NCOL-1, 0:NCOL-1), &
            loop(0:NCOL-1, 0:NCOL-1, LS, LS, 8), &
            glueball_loops(2, 8), &
            torelon_loops(2, 8), &
            torelon_momentum_loops(2, 8, 2) &
        )

        ! Setup matrix inversion
        call setup_matrix()
    endif

    ! Setup loop data
    call setup_loops()

    ! Initialise loops used in calculation
    call load_all_loops(3)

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

    ! Initialise torelon states
    call torelon(1)%init(1, 1) ! P=1, R=1
    call torelon(2)%init(1, -1) ! P=-1, R=1
    call torelon(3)%init(-1, 1) ! P=1, R=-1
    call torelon(4)%init(-1, -1) ! P=-1, R=-1
    call torelon_momentum(1)%init(1, 1) ! P=1, q=1
    call torelon_momentum(2)%init(-1, 1) ! P=-1, q=1
    call torelon_momentum(3)%init(1, 2) ! P=1, q=2
    call torelon_momentum(4)%init(-1, 2) ! P=-1, q=2

    ! Check output files are avilable for all states
    if (my_rank == 0) then
        do state = 1, 4
            call glueball_1d_irrep(state)%check_output_files()
        enddo
        do state = 1, 2
            call glueball_2d_irrep(state)%check_output_files()
        enddo
        do state = 1, 4
            call torelon(state)%check_output_files()
        enddo
        do state = 1, 4
            call torelon_momentum(state)%check_output_files()
        enddo
    endif

    ! Output calculation info
    call output_calc_info()

    ! Synchronise ranks before starting main simulation
    call mpi_barrier(mpi_comm_world, mpierr)


    ! ------------------------------- Calculate vevs and correlation matrices ------------------------------- !

    ! Broadcast initial field configuration to workers
    if (my_rank == 0) then
        ! Renormalise links so that they remain in SU(N)
        call renormalise_links_Gram_Schmidt(gauge_field)
        
        ! Pack gauge field into contiguous array
        gauge_field_my_slices = pack_gauge_field(gauge_field)

        ! Send gauge field slices to worker ranks
        t = 1
        do rank = 1, num_workers
            call mpi_isend(&
                gauge_field_my_slices(1, 1, 1, 1, t), &
                rank_LT(rank) * gauge_field_slice_size, &
                mpi_complex, &
                rank, &
                0, &
                mpi_comm_world, &
                send_request_config(rank), &
                mpierr &
            )
            t = t + rank_LT(rank)
        enddo

        ! Wait for communication of field configuration to finish before performing the first update
        call mpi_waitall(num_workers, send_request_config, send_status_config, mpierr)
    endif

    ! Conduct main iteration over generated configurations
    do measurement = 1, NMEASURE
        ! Set bin into which measurements will be placed
        ! Measurements are placed into contiguous blocks
        bin_index = (measurement - 1) / MEASURE_PER_BIN + 1

        if (my_rank == 0) then
            ! Recieve operators from all ranks
            do state = 1, 4
                call glueball_1d_irrep(state)%recv_operators()
            enddo
            do state = 1, 2
                call glueball_2d_irrep(state)%recv_operators()
            enddo
            do state = 1, 4
                call torelon(state)%recv_operators()
            enddo
            do state = 1, 4
                call torelon_momentum(state)%recv_operators()
            enddo

            ! Update average plaquette
            avg_plaquette_bins(bin_index) = avg_plaquette_bins(bin_index) + average_plaquette(gauge_field)

            ! Update configuration ready for the next measurement until all operators have been recieved
            if (measurement /= NMEASURE) then
                ! Update configuration for at least CONFIG_STEP trajectories
                do config = 1, CONFIG_STEP
                    call compound_sweep(gauge_field, sweep_sequence)
                    NCONFIG = NCONFIG + 1
                enddo

                ! Continue to update configuration until all lines have been recieved
                do
                    ! Test if all operators have been recieved on each individual state
                    do state = 1, 4
                        call glueball_1d_irrep(state)%test_recv_operators()
                    enddo
                    do state = 1, 2
                        call glueball_2d_irrep(state)%test_recv_operators()
                    enddo
                    do state = 1, 4
                        call torelon(state)%test_recv_operators()
                    enddo
                    do state = 1, 4
                        call torelon_momentum(state)%test_recv_operators()
                    enddo

                    ! Retrieve flags for all states and test if all operators have been recieved for all states
                    all_measurements_complete = all([&
                        (glueball_1d_irrep(state)%get_all_measurements_complete(), state = 1, 4), &
                        (glueball_2d_irrep(state)%get_all_measurements_complete(), state = 1, 2), &
                        (torelon(state)%get_all_measurements_complete(), state = 1, 4), &
                        (torelon_momentum(state)%get_all_measurements_complete(), state = 1, 4) &
                    ])

                    ! If all operators have been received for all states, stop updating configuration
                    if (all_measurements_complete) exit

                    ! Update gauge field and configuration count
                    call compound_sweep(gauge_field, sweep_sequence)
                    NCONFIG = NCONFIG + 1
                enddo

                ! Renormalise links so that they remain in SU(N), ready for the next measurement
                call renormalise_links_Gram_Schmidt(gauge_field)
            else
                ! Wait for all operators to be recieved
                do state = 1, 4
                    call glueball_1d_irrep(state)%wait_recv_operators()
                enddo
                do state = 1, 2
                    call glueball_2d_irrep(state)%wait_recv_operators()
                enddo
                do state = 1, 4
                    call torelon(state)%wait_recv_operators()
                enddo
                do state = 1, 4
                    call torelon_momentum(state)%wait_recv_operators()
                enddo
            endif
        else
            ! Recieve gauge field from master rank
            call recv_gauge_field(gauge_field_my_slices)

            ! Prepare to measure operators on time slices assigned to this rank
            do state = 1, 4
                call glueball_1d_irrep(state)%reset_operators()
            enddo
            do state = 1, 2
                call glueball_2d_irrep(state)%reset_operators()
            enddo
            do state = 1, 4
                call torelon(state)%reset_operators()
            enddo
            do state = 1, 4
                call torelon_momentum(state)%reset_operators()
            enddo

            ! Measure over time slices assigned to this rank
            do t = my_t_start, my_t_stop
                ! Reset operator_index for every state, ready for measurement on this time slice
                do state = 1, 4
                    call glueball_1d_irrep(state)%reset_operator_index()
                enddo
                do state = 1, 2
                    call glueball_2d_irrep(state)%reset_operator_index()
                enddo
                do state = 1, 4
                    call torelon(state)%reset_operator_index()
                enddo
                do state = 1, 4
                    call torelon_momentum(state)%reset_operator_index()
                enddo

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
                        ! Advance overall distinct loop index
                        distinct_loop_index = distinct_loop_index + 1
                        
                        ! Check distinct_loop_index is valid
                        if (distinct_loop_index > total_number_of_distinct_loops) then
                            write(*, '(a, 4x, a)') "[Error]", &
                            "distinct_loop_index is greater than total number of distinct loops"
                            call mpi_abort(mpi_comm_world, 1, mpierr)
                        endif

                        ! Measure loop
                        loop = all_loops(loop_type)%loop_twisted_propagator(&
                            loop_index, &
                            propagator_matrices, &
                            override=[1,2,7,8]&
                        )

                        ! Measure glueball loops
                        glueball_loops = all_loops(loop_type)%get_glueball_loops(loop_index, loop)

                        ! Measure torelon loops
                        torelon_loops = all_loops(loop_type)%get_torelon_loops(loop_index, loop)

                        ! Measure torelon loops with nonzero momentum
                        do q = 1, 2
                            torelon_momentum_loops(:, :, q) &
                            = all_loops(loop_type)%get_torelon_momentum_loops(loop, q)
                        enddo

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
                        do state = 1, 4
                            call torelon(state)%get_operator(&
                                torelon_loops, &
                                distinct_loop_index, &
                                t &
                            )
                        enddo
                        do state = 1, 2
                            call torelon_momentum(state)%get_operator(&
                                torelon_momentum_loops(:, :, 1), &
                                distinct_loop_index, &
                                t &
                            )
                        enddo
                        do state = 3, 4
                            call torelon_momentum(state)%get_operator(&
                                torelon_momentum_loops(:, :, 2), &
                                distinct_loop_index, &
                                t &
                            )
                        enddo
                    enddo
                enddo

                ! Check all distinct loop indices have been accessed
                if (distinct_loop_index /= total_number_of_distinct_loops) then
                    write(*, '(a, 4x, a)') "[Error]", &
                    "Not all distinct loops have been calculated"
                    error stop
                endif
            enddo

            ! Send all operators to master rank
            do state = 1, 4
                call glueball_1d_irrep(state)%send_operators(my_LT)
            enddo
            do state = 1, 2
                call glueball_2d_irrep(state)%send_operators(my_LT)
            enddo
            do state = 1, 4
                call torelon(state)%send_operators(my_LT)
            enddo
            do state = 1, 4
                call torelon_momentum(state)%send_operators(my_LT)
            enddo

            ! Wait for sending of all operators to master rank to complete
            do state = 1, 4
                call glueball_1d_irrep(state)%wait_send_operators()
            enddo
            do state = 1, 2
                call glueball_2d_irrep(state)%wait_send_operators()
            enddo
            do state = 1, 4
                call torelon(state)%wait_send_operators()
            enddo
            do state = 1, 4
                call torelon_momentum(state)%wait_send_operators()
            enddo
        endif

        ! Wait for all measurements on this configuration to have been recieved
        call mpi_barrier(mpi_comm_world, mpierr)

        ! Worker ranks now start measuring the next configuration whilst master rank updates the vevs and correlation matrices. Operators on master rank are safe as the next measurements have not yet been recieved into operators.
        if (my_rank == 0) then
            ! Broadcast gauge field to workers (for all measurements but the last)
            if (measurement == NMEASURE) then
                send_request_config = mpi_request_null
            else
                ! Pack gauge field into contiguous array
                gauge_field_my_slices = pack_gauge_field(gauge_field)

                ! Send gauge field slices to worker ranks
                t = 1
                do rank = 1, num_workers
                    call mpi_isend(&
                        gauge_field_my_slices(1, 1, 1, 1, t), &
                        rank_LT(rank) * gauge_field_slice_size, &
                        mpi_complex, &
                        rank, &
                        0, &
                        mpi_comm_world, &
                        send_request_config(rank), &
                        mpierr &
                    )
                    t = t + rank_LT(rank)
                enddo
            endif

            ! Update vevs and correlation matrices of all states
            do state = 1, 4
                call glueball_1d_irrep(state)%update_vevs(bin_index)
                call glueball_1d_irrep(state)%update_corr_matrix(bin_index)
            enddo
            do state = 1, 2
                call glueball_2d_irrep(state)%update_vevs(bin_index)
                call glueball_2d_irrep(state)%update_corr_matrix(bin_index)
            enddo
            do state = 1, 4
                call torelon(state)%update_vevs(bin_index)
                call torelon(state)%update_corr_matrix(bin_index)
            enddo
            do state = 1, 4
                call torelon_momentum(state)%update_vevs(bin_index)
                call torelon_momentum(state)%update_corr_matrix(bin_index)
            enddo

            ! Wait for communication of field configuration to finish (for all measurements but the last)
            call mpi_waitall(num_workers, send_request_config, send_status_config, mpierr)
        endif
    enddo

    ! Evaluate average plaquette with errors
    if (my_rank == 0) then
        avg_plaquette_bins = avg_plaquette_bins / NMEASURE
        avg_plaquette = sum(avg_plaquette_bins)

        if (NUM_BINS > 1) then
            do bin_index = 1, NUM_BINS
                avg_plaquette_bins(bin_index) = (avg_plaquette - avg_plaquette_bins(bin_index)) &
                * real(NUM_BINS) / real(NUM_BINS - 1)
            enddo
        endif

        avg_plaquette_error%re = jackknife_error(avg_plaquette_bins%re)
        avg_plaquette_error%im = jackknife_error(avg_plaquette_bins%im)
    endif


    ! ------------------------------------ Output results of calculation ------------------------------------ !

    ! Output results
    if (my_rank == 0) then
        write(*, '(a)') " *"
        write(*, '(a, i0)') "[Info][Measurements]      Number of configurations = ", NCONFIG
        write(*, '(a, f16.14, a, f16.14, a, f16.14, a, f16.14, a)') &
        "[Info][Average plaquette] <P> = ", avg_plaquette%re, " + ", avg_plaquette%im, "i +- ", &
        avg_plaquette_error%re, " + ", avg_plaquette_error%im, "i"

        do state = 1, 4
            call glueball_1d_irrep(state)%output_results()
        enddo
        do state = 1, 2
            call glueball_2d_irrep(state)%output_results()
        enddo
        do state = 1, 4
            call torelon(state)%output_results()
        enddo
        do state = 1, 4
            call torelon_momentum(state)%output_results()
        enddo

        write(*, '(a)') " *"
        write(*, '(a)') " *******************************************************"
    endif

    ! Finalise MPI
    call mpi_finalize(mpierr)

    contains

    ! Output calculation info
    subroutine output_calc_info()
        implicit none
        integer(int32) :: loop_type, num_vertices, num_distinct_loops

        if (my_rank == 0) then
            write(*, '(a)') " *******************************************************"
            write(*, '(a)') " *"
            write(*, '(a, 6x, 3(a, i0))') "[Info][Lattice Size]", "V = ", LS, "x", LS, "x", LT
            write(*, '(a, 11x, a, i0)') "[Info][Colours]", "Number of Colours = ", NCOL
            write(*, '(a)') " *"
            write(*, '(a)') " *******************************************************"
            write(*, '(a)') " *"
            write(*, '(a, 6x, a, i0)') "[Info][Measurements]", "Number of measurements = ", NMEASURE
            write(*, '(a, 6x, a, i0)') "[Info][Measurements]", "Number of bins = ", NUM_BINS
            write(*, '(a, 6x, a, i0)') "[Info][Measurements]", "Measurements per bin = ", MEASURE_PER_BIN
            write(*, '(a)') " *"
            write(*, '(a)') " *******************************************************"
            write(*, '(a)') " *"
            write(*, '(a, 9x, a, i0)') "[Info][Operators]", "Number of loop types = ", size(all_loops)
            do loop_type = 1, size(all_loops)
                num_vertices = all_loops(loop_type)%get_number_of_vertices()
                num_distinct_loops = all_loops(loop_type)%get_number_of_distinct_loops()
                write(*, '(a, 9x, a, i0, a, i0)') "[Info][Operators]", "Number of distinct ", num_vertices, &
                "-site loops = ", num_distinct_loops
            enddo
            write(*, '(a, 9x, a, i0)') "[Info][Operators]", &
            "Total number of distinct loops = ", total_number_of_distinct_loops
            write(*, '(a)') " *"
            write(*, '(a)') " *******************************************************"
            write(*, '(a)') " *"
            write(*, '(a, 3x, a)') "[Info][Glueball states]", " J    P    #"
            write(*, '(a, 3x, a)') "[Info][Glueball states]", "---------------"
            write(*, '(a, 3x, a, i0)') "[Info][Glueball states]", " 0   +1    ", &
            glueball_1d_irrep(1)%get_number_of_operators()
            write(*, '(a, 3x, a, i0)') "[Info][Glueball states]", " 0   -1    ", &
            glueball_1d_irrep(2)%get_number_of_operators()
            write(*, '(a, 3x, a, i0)') "[Info][Glueball states]", " 1   +1    ", &
            glueball_2d_irrep(1)%get_number_of_operators()
            write(*, '(a, 3x, a, i0)') "[Info][Glueball states]", " 1   -1    ", &
            glueball_2d_irrep(2)%get_number_of_operators()
            write(*, '(a, 3x, a, i0)') "[Info][Glueball states]", " 2   +1    ", &
            glueball_1d_irrep(3)%get_number_of_operators()
            write(*, '(a, 3x, a, i0)') "[Info][Glueball states]", " 2   -1    ", &
            glueball_1d_irrep(4)%get_number_of_operators()
            write(*, '(a)') " *"
            write(*, '(a)') " *******************************************************"
        endif
    end subroutine
end program