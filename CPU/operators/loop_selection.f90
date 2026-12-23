program loop_selection
    use matrix_glueball_3d_parameters
    use lattice, only: setup_lattice
    use monte_carlo, only: load_gauge_field
    use staggered_fermion_matrix, only: setup_matrix, invert_matrix_vanilla
    use D4_loops, only: setup_loops, loop_length, all_loops, create_all_loops, load_all_loops

    implicit none

    ! ------------------------------------------------------------------------------------------------------- !
    ! LOOP SELECTION
    !
    ! This program evaluates all loops supplied (up to a given number of vertices) on a lattice of given input
    ! size, and determines which loops are distinct and therefore suitable for calculation. It also determines
    ! which symmetry transformations of each of these loops are distinct or equivalent.
    !
    ! All relevant data is the saved to files, which can then be read by a main simulation script for the
    ! calculation of correlation matrices. It is checked at the end of this script that these files are read
    ! correctly by the subroutines available in D4_loops.f90
    !
    ! ------------------------------------------------------------------------------------------------------- !

    complex(real32), allocatable :: gauge_field(:,:,:,:)
    complex(real32), allocatable :: propagator_matrix(:,:,:,:)
    integer(int32) :: max_number_of_vertices, nargs, vertices, loop_type, num_vertices, num_distinct_loops, &
    total_number_of_distinct_loops
    real(real64) :: min_perimeter, max_perimeter
    real(real32) :: keep_loop_probability
    character(len=15) :: arg

    ! Provide help for program usage
    nargs = command_argument_count()
    if (nargs /= 3) then
        write(*, '(a, 4x, a)') "[Info]", &
        "Usage: ./loop_selection <maximum number of vertices> <min. perimeter> <max. perimeter> <proportion>"
        stop
    endif

    ! Get max number of vertices from console
    call get_command_argument(1, arg)
    read(arg, *) max_number_of_vertices

    ! Get minimum perimeter of loops from console
    call get_command_argument(2, arg)
    read(arg, *) min_perimeter

    ! Get maximum perimeter for loops from console
    call get_command_argument(3, arg)
    read(arg, *) max_perimeter

    ! Get proportion of loops to keep
    call get_command_argument(4, arg)
    read(arg, *) keep_loop_probability

    ! Check number of vertices is valid
    if (max_number_of_vertices < 1) then
        write(*, '(a, 4x, a)') "[Error]", &
        "Maxmimum number of vertices must be a positive integer"
        error stop
    endif
    if (max_number_of_vertices > 8) then
        write(*, '(a, 4x, a)') "[Warning]", &
        "Maximum number of vertices cannot exceed 8. Calculating loops upto and including 8 vertices."
        max_number_of_vertices = 8
    endif

    ! Check perimeters are valid
    if (min_perimeter < 0 .or. max_perimeter < 0) then
        write(*, '(a, 4x, a)') "[Error]", &
        "Permieter limits must be positive"
        error stop
    endif
    if (min_perimeter >= max_perimeter) then
        write(*, '(a, 4x, a)') "[Error]", &
        "minimum perimeter must be less than maximum perimeter"
        error stop
    endif

    ! Check proportion of loops to keep is valid
    if (keep_loop_probability < 0) then
        write(*, '(a, 4x, a)') "[Error]", &
        "proportion of loops to keep must be positive"
        error stop
    endif
    if (keep_loop_probability > 1.0) then
        write(*, '(a, 4x, a)') "[Warning]", &
        "Input proportion of loops to keep greater than 1. Keeping all loops."
        keep_loop_probability = 1.0_real32
    endif

    ! Load all parameters from file
    call initialise_parameters("parameter_file.txt")

    ! Setup lattice movers
    call setup_lattice()

    ! Setup data for calculating propagators
    allocate(&
        gauge_field(NCOL, NCOL, LATTICE_VOLUME, 3), &
        propagator_matrix(NCOL, NCOL, SLICE_VOLUME, SLICE_VOLUME) &
    )

    ! Load gauge field into memory
    call load_gauge_field(gauge_field)

    ! Setup matrix inversion
    call setup_matrix()

    ! Calculate propagator matrix on first time slice of field configuration
    propagator_matrix = invert_matrix_vanilla(&
        gauge_field(:, :, 1:SLICE_VOLUME, 1:2), &
        BARE_MASS, &
        TOL_CG&
    )

    ! Setup loop data
    call setup_loops()

    ! Create loops based on number of vertices requested
    call create_all_loops(max_number_of_vertices, min_perimeter, max_perimeter, keep_loop_probability)

    ! Get degeneracies of all loops
    do vertices = 1, max_number_of_vertices
        call all_loops(vertices)%get_degeneracies(propagator_matrix)
    enddo

    ! Save degeneracies to files
    do vertices = 1, max_number_of_vertices
        call all_loops(vertices)%save_loop_info()
    enddo

    ! Clean data and reload loop info
    deallocate(all_loops)
    call load_all_loops(max_number_of_vertices)

    ! Output data about loops
    write(*, '(a, 9x, a, i0)') "[Info][Operators]", "Number of loop types = ", size(all_loops)
    write(*, '(a, 9x, a, f0.2)') "[Info][Operators]", "Minimum perimeter = ", min_perimeter
    write(*, '(a, 9x, a, f0.2)') "[Info][Operators]", "Maximum perimeter = ", max_perimeter
    write(*, '(a, 9x, a, f4.2)') "[Info][Operators]", "Proportion of kept loops = ", keep_loop_probability
    total_number_of_distinct_loops = 0
    do loop_type = 1, size(all_loops)
        num_vertices = all_loops(loop_type)%get_number_of_vertices()
        num_distinct_loops = all_loops(loop_type)%get_number_of_distinct_loops()
        total_number_of_distinct_loops = total_number_of_distinct_loops + num_distinct_loops
        write(*, '(a, 9x, a, i0, a, i0)') "[Info][Operators]", "Number of distinct ", num_vertices, &
        "-site loops = ", num_distinct_loops
    enddo
    write(*, '(a, 9x, a, i0)') "[Info][Operators]", &
    "Total number of distinct loops = ", total_number_of_distinct_loops
end program loop_selection