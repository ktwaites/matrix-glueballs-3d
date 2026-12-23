module D4_loops
    use matrix_glueball_3d_parameters
    use elementary_functions, only: exp_phase, is_close, is_small, is_in
    use linalg, only: trace
    use lattice, only: site_coordinates, site_index, periodic
    use luxury, only: ranlux
    
    implicit none

    private :: transform_loop_vertices, translated_paths_match, reset_loop_classification

    complex(real64), allocatable :: momentum_phase(:,:,:), winding_phase_factor(:,:)
    integer(int32) :: multiply_D4_elements(8,8) = 0

    type loop_length
        private

        character(len=255) :: identifier ! Name of loop set
        integer(int32) :: number_of_vertices = 0 ! Number of vertices in loops
        integer(int32) :: number_of_loops = 0 ! Number of sets of loops of this length
        integer(int32) :: number_of_distinct_loops = 0 ! Number of distinct sets of loops of this length
        integer(int32), allocatable :: vertex_coordinates(:,:,:) ! Coordinates of vertices of loops
        logical, allocatable :: distinct_loops(:) ! Labels as to which sets of loops are degenerate with others
        integer(int32), allocatable :: distinct_loop_index(:) ! Provides mapping of indices from [1,...,<number of loops>] to [1,...,<number of distinct loops>]. This is used to access the correct element of equivalent_index.
        integer(int32), allocatable :: equivalent_index(:,:) ! Labels as to which transformations are degenerate in a set of symmetry transformations of a given loop
        logical :: compressed_storage = .false. ! Flag that is TRUE if only distinct loops are stored in arrays. This is the case if loop data is loaded from storage, and should always be true in any large calculation.

        contains
            procedure :: init=>init_loop
            procedure :: load_loop_info
            procedure :: save_loop_info
            procedure :: loop_propagator
            procedure :: loop_twisted_propagator
            procedure :: path_intraloop_degeneracy
            procedure :: path_interloop_degeneracy
            procedure :: reset_loop_classification
            procedure :: get_number_of_vertices
            procedure :: get_number_of_loops
            procedure :: get_number_of_distinct_loops
            procedure :: get_degeneracies
            procedure :: get_distinct_loops
            procedure :: get_distinct_loop_index
            procedure :: get_vertex_coordinates
            procedure :: get_equivalent_index
            procedure :: is_distinct

            procedure :: get_glueball_loops
            procedure :: get_torelon_loops
            procedure :: get_torelon_momentum_loops
    end type

    ! Variables for calculation of all loops
    type(loop_length), allocatable :: all_loops(:)

    contains

    ! Get the minimum Euclidean distance between two integer-indexed lattice points on the torus
    function Euclidean_distance(point_a, point_b)
        implicit none
        integer(int32), intent(in) :: point_a(2), point_b(2)
        real(real64) :: Euclidean_distance

        integer(int32) :: separation(2)

        separation = abs(periodic(point_b) - periodic(point_a))
        separation = min(separation, LS - separation)
        Euclidean_distance = sqrt(sum(real(separation, kind=real64)**2))
    end function

    ! Get the perimeter of a loop given by a set of ordered vetrtex coordinates
    function loop_perimeter(vertex_coordinates)
        implicit none
        integer(int32), intent(in) :: vertex_coordinates(:,:)
        real(real64) :: loop_perimeter

        integer(int32) :: number_of_vertices, i

        ! Check input vertices are in 2 dimensions
        if (size(vertex_coordinates, dim=1) /= 2) then
            write(*, '(a, 4x, a)') "[Error][loop_perimeter]", &
            "vertex_coordiantes must have shape (2, <number of vertices>)"
            error stop
        endif

        ! Get number of vertices
        number_of_vertices = size(vertex_coordinates, dim=2)

        ! Compute perimeter by summing minimum distances between successive points
        loop_perimeter = Euclidean_distance(&
            vertex_coordinates(:, number_of_vertices), &
            vertex_coordinates(:, 1) &
        )
        do i = 1, number_of_vertices - 1
            loop_perimeter = loop_perimeter + Euclidean_distance(&
                vertex_coordinates(:, i), &
                vertex_coordinates(:, i+1) &
            )
        enddo
    end function

    ! Check loop classes used in calculation are valid and get number of distinct loops
    subroutine validate_loops()
        implicit none

        integer(int32) :: number_of_loop_types, loop_type, i, j
        integer(int32), allocatable :: number_of_distinct_loops(:), number_of_vertices(:)
        logical :: equal_vertex_count

        ! Check all_loops has been allocated
        if (.not. allocated(all_loops)) then
            write(*, '(a, 4x, a)') "[Error][validate_loops]", &
            "all_loops not allocated"
            error stop
        endif

        ! Get number of loop types
        number_of_loop_types = size(all_loops)

        ! Allocate storage for loop data
        allocate(number_of_distinct_loops(number_of_loop_types), &
        number_of_vertices(number_of_loop_types))

        ! Get loop data for each loop type
        do loop_type = 1, number_of_loop_types
            number_of_distinct_loops(loop_type) = all_loops(loop_type)%get_number_of_distinct_loops()
            number_of_vertices(loop_type) = all_loops(loop_type)%get_number_of_vertices()
        enddo

        ! Check if any loop members have the same number of vertices and reject if they do
        equal_vertex_count = .false.
        do i = 1, number_of_loop_types
            do j = i+1, number_of_loop_types
                if (number_of_vertices(i) == number_of_vertices(j)) then
                    equal_vertex_count = .true.
                    exit
                endif
            enddo
            if (equal_vertex_count) exit
        enddo
        if (equal_vertex_count) then
            write(*, '(a, 4x, a)') "[Error][validate_loops]", &
            "Two instances of loop_length cannot have the same number of vertices"
            error stop
        endif
    end subroutine

    ! Setup function for loop calculations
    ! Pre-calculate all momentum phases to be used in momentum sums
    ! Assign D4 group multiplication table elements
    ! table(i, j) = g(i) * g(j)
    ! Group element indices:
    !  * g=1 -> id
    !  * g=2 -> R
    !  * g=3 -> R2
    !  * g=4 -> R3
    !  * g=5 -> P
    !  * g=6 -> PR
    !  * g=7 -> PR2
    !  * g=8 -> PR3
    subroutine setup_loops()
        implicit none

        integer(int32) :: q, x, Id(2,2), R(2,2), P(2,2), result(2,2), group_elements(2,2,8), i, j, k, n_x, n_y

        ! Allocate momentum phases array
        if (allocated(momentum_phase)) deallocate(momentum_phase)
        allocate(momentum_phase(LS, LS, -(LS/2 - 1) : LS/2))

        ! Calculate phase factor for each site for each momentum index q
        do q = -(LS/2 - 1), LS/2
            do x = 1, LS
                ! Calculate phase factor
                momentum_phase(x, :, q) &
                = exp_phase(2.0_real64 * PI * real(q, kind=real64) * real(x, kind=real64) &
                / real(LS, kind=real64))
            enddo
        enddo

        !! Define D4 group multiplication table by explicitely multiplying matrices
        ! Define group elements
        Id(1, :) = [1, 0]
        Id(2, :) = [0, 1]
        R(1, :) = [0, -1]
        R(2, :) = [1, 0]
        P(1, :) = [-1, 0]
        P(2, :) = [0, 1]
        group_elements(:,:,1) = Id
        group_elements(:,:,2) = R
        group_elements(:,:,3) = matmul(R, R)
        group_elements(:,:,4) = matmul(R, matmul(R, R))
        group_elements(:,:,5) = P
        group_elements(:,:,6) = matmul(P, R)
        group_elements(:,:,7) = matmul(P, matmul(R, R))
        group_elements(:,:,8) = matmul(P, matmul(R, matmul(R, R)))

        ! Multiply group elements and compare with look-up table to find index
        do j = 1, 8
            do i = 1, 8
                ! result = g(i) * g(j)
                result = matmul(group_elements(:,:,i), group_elements(:,:,j))

                ! Compare with group elements to find what group element this is
                multiply_D4_elements(i, j) = 0
                do k = 1, 8
                    if (all(result == group_elements(:,:,k))) then
                        multiply_D4_elements(i, j) = k
                        exit
                    endif
                enddo
                
                ! Check a group element was found
                if (multiply_D4_elements(i, j) == 0) then
                    write(*, '(a, 4x, a)') "[Error][setup_loops]", &
                    "Product of group elements not found in list of group elements"
                    error stop
                endif
            enddo
        enddo

        ! Allocate winding phase factor storage array
        if (allocated(winding_phase_factor)) deallocate(winding_phase_factor)
        allocate(winding_phase_factor(0:NCOL-1, 0:NCOL-1))

        ! Calculate winding phase factors
        do n_y = 0, NCOL-1
            do n_x = 0, NCOL-1
                winding_phase_factor(n_x, n_y) = exp_phase(&
                    -2.0_real64 * PI * real(n_x, kind=real64) / real(NCOL, kind=real64) &
                )
            enddo
        enddo
    end subroutine

    ! Create all loops by finding vertices of all loops up to a given number of vertices
    subroutine create_all_loops(max_number_of_vertices, minimum_perimeter, maximum_perimeter, proportion)
        implicit none
        integer, intent(in) :: max_number_of_vertices
        real(real64), intent(in) :: minimum_perimeter, maximum_perimeter
        real(real32), intent(in) :: proportion

        integer(int32) :: points_per_axis, number_of_vertices, number_of_loops
        integer(int32) :: loop_index, vertex, remaining_index, selected_index
        character(len=32) :: loop_set_name
        integer(int32), allocatable :: all_vertex_coordinates(:,:,:), vertex_coordinates(:,:,:)
        logical, allocatable :: loop_filter(:)
        real(real64) :: perimeter
        real(real32) :: rand_num(1)

        ! Verify lattice has positive extent
        if (LS <= 0) then
            write(*, '(a, 4x, a)') "[Error][create_all_loops]", &
            'lattice size must be positive'
            error stop
        endif

        ! Set number of lattice points each vertex explores along each coordinate axis
        points_per_axis = 1 + LS/2

        ! Check the largest loop count before allocating any coordinate arrays.
        ! Each additional vertex contributes one factor of points_per_axis per axis.
        number_of_loops = 1
        do number_of_vertices = 2, max_number_of_vertices
            if (number_of_loops > huge(number_of_loops) / points_per_axis / points_per_axis) then
                write(*, '(a, 4x, a)') "[Error][create_all_loops]", &
                'loop count exceeds integer range'
                error stop
            endif
            number_of_loops = number_of_loops * points_per_axis * points_per_axis
        enddo

        if (allocated(all_loops)) deallocate(all_loops)
        allocate(all_loops(max_number_of_vertices))
        do number_of_vertices = max_number_of_vertices, 1, -1
            ! Allocate vertex_coordinates to contain coordinates of all loops
            allocate(&
                all_vertex_coordinates(2, number_of_vertices, number_of_loops), &
                loop_filter(number_of_loops)&
            )

            ! Read each zero-based index as digits in base points_per_axis.
            ! The x coordinate varies fastest, then y, then the next vertex.
            ! The digits of remaining_index in base points_per_axis are unique, and completely cover the basis of lattice points that are desired.
            do loop_index = 1, number_of_loops
                all_vertex_coordinates(:, 1, loop_index) = 0
                remaining_index = loop_index - 1
                do vertex = 2, number_of_vertices
                    all_vertex_coordinates(1, vertex, loop_index) = mod(remaining_index, points_per_axis)
                    remaining_index = remaining_index / points_per_axis
                    all_vertex_coordinates(2, vertex, loop_index) = mod(remaining_index, points_per_axis)
                    remaining_index = remaining_index / points_per_axis
                enddo

                ! Test if loop has a perimeter within the required range and assign the appropriate flag
                ! Only pass test if path is randonly selected with probability proportion
                if (number_of_vertices > 2) then
                    perimeter = loop_perimeter(all_vertex_coordinates(:, :, loop_index))
                    if (perimeter >= minimum_perimeter .and. perimeter <= maximum_perimeter) then
                        call ranlux(rand_num, 1)
                        loop_filter(loop_index) = (rand_num(1) < proportion)
                    else
                        loop_filter(loop_index) = .false.
                    endif
                else
                    loop_filter(loop_index) = .true.
                endif
            enddo

            ! Allocate vertex coordiantes to store only selected vertices
            allocate(vertex_coordinates(2, number_of_vertices, count(loop_filter)))

            ! Save selected vertex coordiantes in container
            selected_index = 0
            do loop_index = 1, number_of_loops
                if (loop_filter(loop_index)) then
                    selected_index = selected_index + 1
                    vertex_coordinates(:, :, selected_index) = all_vertex_coordinates(:, :, loop_index)
                endif
            enddo

            ! Check all selected loop indices have been saved
            if (selected_index /= count(loop_filter)) then
                write(*, '(a, 4x, a)') "[Error][create_all_loops]", &
                "selected_index invalid"
                error stop
            endif

            ! Deallocate all vertex coordinates container and flags ready for next length loops
            deallocate(all_vertex_coordinates, loop_filter)

            ! Define loop set name
            write(loop_set_name, '(a,i0,a)') 'all_loops_', number_of_vertices, '_vertices'

            ! Initialise loop with vertex coordinates found
            call all_loops(number_of_vertices)%init(&
                loop_set_name, &
                vertex_coords=vertex_coordinates &
            )

            ! Deallocate vertex coordinates ready for next length loops
            deallocate(vertex_coordinates)

            ! The next length has one fewer free vertex.
            number_of_loops = number_of_loops / points_per_axis / points_per_axis
        enddo
    end subroutine

    ! Allocate and load data for all loops with given number of vertices
    subroutine load_all_loops(max_number_of_vertices)
        implicit none
        integer, intent(in) :: max_number_of_vertices

        integer(int32) :: number_of_vertices
        integer(int32) :: load_error
        character(len=32) :: loop_set_name

        ! Verify lattice has positive extent
        if (LS <= 0) then
            write(*, '(a, 4x, a)') "[Error][load_all_loops]", &
            'lattice size must be positive'
            error stop
        endif

        ! Load loop data for all requested loops
        allocate(all_loops(max_number_of_vertices))
        do number_of_vertices = max_number_of_vertices, 1, -1
            ! Define loop set name
            write(loop_set_name, '(a,i0,a)') 'all_loops_', number_of_vertices, '_vertices'

            ! Initialise loop with vertex coordinates found
            call all_loops(number_of_vertices)%init(&
                loop_set_name, &
                load_info=.true., &
                ierr=load_error &
            )

            ! If loop data was intended to be loaded and was not, throw an error
            if (load_error /= 0) then
                write(*, '(a, 4x, a, a)') "[Error][load_all_loops]", &
                "Failed to load loop info for ", trim(loop_set_name)
                error stop
            endif
        enddo
    end subroutine

    ! ------------------------------------- Calculate matrix operators ------------------------------------- !
    !
    ! An operator with a given set of symmetry transformation coefficients {c_g}, with a given winding w and
    ! a given lattice x-momentum q is given by:
    ! O({c_g}, w, q) = \sum_{g \in G[w]) c_g \sum_{x} e^{2 PI i q x / LS} Re[\sum_{n} e^{-2 PI i w n / NCOL}
    !     phi(n, x, g)]
    !
    ! This function therefore calculates phi(n, x, g) for all x, g on a given time slice from a given twisted
    ! configuration, labelled by n.
    !
    ! Inputs:
    !  * vertex_coordinates(2, <number of sites>): the coordinates of the vertices of the calculated operator
    !    wrt the origin
    !  * propagator_matrix(NCOL, NCOL, SLICE_VOLUME, SLICE_VOLUME): matrix containing propagators from any
    !    site to any other site on the time slice, measured on a single twisted configuration
    !  * calculate_loop(8): boolean array containing whether the symmetry transformation should be calculated 
    !    or not
    !
    ! Outputs:
    !  * phi(LS, LS, 8): phi(x, y, g) uses translation (x, y), with x,y in [1, LS].
    !
    ! -----------------------------------------------------------------------------------------------------  !

    ! Apply the same D4 transformation convention everywhere paths are used.
    subroutine transform_loop_vertices(vertex_coordinates, g, transformed_coords)
        implicit none
        integer(int32), intent(in) :: vertex_coordinates(:,:), g
        integer(int32), intent(out) :: transformed_coords(:,:)

        select case (g)
        case (1) ! Id
            transformed_coords = vertex_coordinates
        case (2) ! R
            transformed_coords(1,:) = -vertex_coordinates(2,:)
            transformed_coords(2,:) = vertex_coordinates(1,:)
        case (3) ! R2
            transformed_coords = -vertex_coordinates
        case (4) ! R3
            transformed_coords(1,:) = vertex_coordinates(2,:)
            transformed_coords(2,:) = -vertex_coordinates(1,:)
        case (5) ! P
            transformed_coords(1,:) = -vertex_coordinates(1,:)
            transformed_coords(2,:) = vertex_coordinates(2,:)
        case (6) ! PR
            transformed_coords(1,:) = vertex_coordinates(2,:)
            transformed_coords(2,:) = vertex_coordinates(1,:)
        case (7) ! PR2
            transformed_coords(1,:) = vertex_coordinates(1,:)
            transformed_coords(2,:) = -vertex_coordinates(2,:)
        case (8) ! PR3
            transformed_coords(1,:) = -vertex_coordinates(2,:)
            transformed_coords(2,:) = -vertex_coordinates(1,:)
        case default
            error stop 'transform_loop_vertices: invalid D4 transformation'
        end select
    end subroutine transform_loop_vertices

    ! Calculate trace of path-ordered product of matrix elements around a closed loop
    function path_ordered_product(propagator_matrix, sites, number_of_vertices)
        implicit none
        complex(real32), intent(in) :: propagator_matrix(NCOL, NCOL, SLICE_VOLUME, SLICE_VOLUME)
        integer(int32), intent(in) :: sites(number_of_vertices)
        integer(int32), intent(in) :: number_of_vertices
        complex(real64) :: path_ordered_product

        complex(real64) :: loop_matrix(NCOL, NCOL)
        integer(int32) :: vertex

        ! Initialise matrix as propagator from last site to first site
        loop_matrix = cmplx(propagator_matrix(:, :, sites(number_of_vertices), sites(1)), kind=real64)

        ! Multiply matrices in path-order around the loop
        do vertex = 1, number_of_vertices-1
            loop_matrix = matmul(&
                loop_matrix, &
                cmplx(propagator_matrix(:, :, sites(vertex), sites(vertex + 1)), kind=real64)&
            )
        enddo

        ! Trace over resulting propagator
        path_ordered_product = trace(loop_matrix)
    end function

    ! Calculate representative transformations, or all of them if calculate_all
    ! is true. Geometric equivalents can differ at fixed position or momentum.
    function loop_propagator(loops, loop_index, propagator_matrix, calculate_all) result(loop)
        implicit none
        class(loop_length), intent(in) :: loops
        integer(int32), intent(in) :: loop_index
        complex(real32), intent(in) :: propagator_matrix(NCOL, NCOL, SLICE_VOLUME, SLICE_VOLUME)
        logical, intent(in), optional :: calculate_all
        complex(real64) :: loop(LS, LS, 8)

        integer(int32), allocatable :: transformed_coords(:,:), coords(:,:), sites(:)
        integer(int32) :: g, x, y, i
        logical :: calculate_all_

        ! This function must only be called if storage if identical loops are included in storage
        if (loops%compressed_storage) then
            write(*, '(a, 4x, a)') "[Error][loop_propagator]", &
            "Loops should only be calculated on only the untwisted configuration in loop setup"
            error stop
        endif

        if (.not. allocated(loops%distinct_loops)) then
            write(*, '(a, 4x, a)') "[Error][loop_propagator]", &
            'initialize loops first'
            error stop
        endif
        if (loop_index < 1 .or. loop_index > loops%number_of_loops) then
            write(*, '(a, 4x, a)') "[Error][loop_propagator]", &
            'invalid loop index'
            error stop
        endif

        ! Set default flag to calculate all symmetry transformations
        calculate_all_ = .false.
        if (present(calculate_all)) calculate_all_ = calculate_all

        ! Check if loop should be calculated, and output 0.0 if not
        if (.not. loops%distinct_loops(loop_index)) then
            loop = 0.0_real64
            return
        endif

        ! Allocate site coordiante and index arrays
        allocate(transformed_coords(2, loops%number_of_vertices), &
        coords(2, loops%number_of_vertices), &
        sites(loops%number_of_vertices))

        ! Calculate all symmetry transformations and translations of the loop defined by vertex_coordinates
        do g = 1, 8
            ! Ignore symmetry transfomations that are not needed
            if (calculate_all_ .or. loops%equivalent_index(g, loops%distinct_loop_index(loop_index)) == 0) then
                ! Transform loop by symmetry transformation indexed by g
                call transform_loop_vertices(loops%vertex_coordinates(:, :, loop_index), g, transformed_coords)

                ! Calculate all loops on lattice
                do y = 1, LS
                    do x = 1, LS
                        ! Translate the transformed path, wrapping coordinates into [1, LS].
                        coords(1, :) = periodic(transformed_coords(1, :) + x)
                        coords(2, :) = periodic(transformed_coords(2, :) + y)

                        ! Convert vertex coordinates to site indices
                        do i = 1, loops%number_of_vertices
                            sites(i) = site_index(coords(:, i))
                        enddo

                        ! Trace over path-ordered product of matrix elements around loop to define operator phi[n](x, g)
                        ! If the loop is a parity inversion, then compute CP\phi by taking the complex conjugate of the trace around the loop
                        select case (g)
                        case (1, 2, 3, 4)
                            ! In this case there is no parity flip, so preserve the original orientation
                            loop(x, y, g) = path_ordered_product(propagator_matrix, sites, loops%number_of_vertices)
                        case (5, 6, 7, 8)
                            ! In this case, there has been a parity flip, so reverse the orientation of the loop
                            loop(x, y, g) = conjg(&
                                path_ordered_product(propagator_matrix, sites, loops%number_of_vertices) &
                            )
                        end select
                    enddo
                enddo
            else
                loop(:, :, g) = 0.0_real64
            endif
        enddo
    end function

    ! Calculate loop propagator on all twisted configurations
    ! Function should only be called when loop data has been loaded from a file, so only data about distinct loops is stored. Therefore loop_index iterates through all loops in storage, which are automatically all distinct.
    ! override is an integer array containing indices of loops that should be calculated regardless of equivalent_index
    function loop_twisted_propagator(loops, loop_index, twisted_propagators, override) result(loop)
        implicit none
        class(loop_length), intent(inout) :: loops
        integer(int32) :: loop_index
        complex(real32) :: twisted_propagators(NCOL, NCOL, SLICE_VOLUME, SLICE_VOLUME, 0:NCOL-1, 0:NCOL-1)
        integer(int32), intent(in), optional :: override(:)
        complex(real64) :: loop(0:NCOL-1, 0:NCOL-1, LS, LS, 8)

        integer :: n_x, n_y
        integer(int32), allocatable :: transformed_coords(:,:), coords(:,:), sites(:), override_(:)
        integer(int32) :: g, x, y, i

        ! This function should only be called if loops have been loaded from a file, and so only data about distinct loops is kept
        if (.not. loops%compressed_storage) then
            write(*, '(a, 4x, a, a)') "[Error][loop_twisted_propagator]", &
            "Loops should only be calculated on all twisted configurations using this function", &
            " if loop data is in compressed format"
            error stop
        endif

        if (.not. allocated(loops%distinct_loops)) then
            write(*, '(a, 4x, a)') "[Error][loop_propagator]", &
            'initialize loops first'
            error stop
        endif
        if (loop_index < 1 .or. loop_index > loops%number_of_loops) then
            write(*, '(a, 4x, a)') "[Error][loop_propagator]", &
            'invalid loop index'
            error stop
        endif

        if (present(override)) then
            ! Check override contains only valid loop indices
            if (any(override < 1) .or. any(override > 8)) then
                write(*, '(a, 4x, a)') "[Error][loop_propagator]", &
                "invalid loop index in override"
                error stop
            endif

            ! Set default indices of symmetry transformations to always calculate
            allocate(override_(size(override)))
            override_ = override
        endif

        ! Check if loop should be calculated, and output 0.0 if not
        if (.not. loops%distinct_loops(loop_index)) then
            loop = 0.0_real64
            return
        endif

        ! Allocate site coordiante and index arrays
        allocate(transformed_coords(2, loops%number_of_vertices), &
        coords(2, loops%number_of_vertices), &
        sites(loops%number_of_vertices))

        ! Calculate all symmetry transformations and translations of the loop defined by vertex_coordinates
        do g = 1, 8
            ! Ignore symmetry transfomations that are not needed
            if (is_in(g, override_) .or. loops%equivalent_index(g, loop_index) == 0) then
                ! Transform loop by symmetry transformation indexed by g
                call transform_loop_vertices(loops%vertex_coordinates(:, :, loop_index), g, transformed_coords)

                ! Calculate all loops on lattice
                do y = 1, LS
                    do x = 1, LS
                        ! Translate the transformed path, wrapping coordinates into [1, LS].
                        coords(1, :) = periodic(transformed_coords(1, :) + x)
                        coords(2, :) = periodic(transformed_coords(2, :) + y)

                        ! Convert vertex coordinates to site indices
                        do i = 1, loops%number_of_vertices
                            sites(i) = site_index(coords(:, i))
                        enddo

                        ! Compute propagators on all twisted configurations
                        ! If the loop is a parity inversion, then compute CP\phi by taking the complex conjugate of the trace around the loop
                        ! This is also compatible with torelon winding: with this conjugation, all symmetry transformations of the loop 'face' the same way as the identity transformation, so can all be given the same winding factor
                        select case (g)
                        case (1, 2, 3, 4)
                            ! In this case there is no parity flip, so preserve the original orientation
                            do n_y = 0, NCOL-1
                                do n_x = 0, NCOL-1
                                    ! Trace over path-ordered product of matrix elements around loop to define operator phi[n](x, g)
                                    loop(n_x, n_y, x, y, g) = path_ordered_product(&
                                        twisted_propagators(:, :, :, :, n_x, n_y), &
                                        sites, &
                                        loops%number_of_vertices&
                                    )
                                enddo
                            enddo
                        case (5, 6, 7, 8)
                            ! In this case, there has been a parity flip, so reverse the orientation of the loop
                            do n_y = 0, NCOL-1
                                do n_x = 0, NCOL-1
                                    ! Trace over path-ordered product of matrix elements around loop to define operator phi[n](x, g)
                                    loop(n_x, n_y, x, y, g) = conjg(path_ordered_product(&
                                        twisted_propagators(:, :, :, :, n_x, n_y), &
                                        sites, &
                                        loops%number_of_vertices&
                                    ))
                                enddo
                            enddo
                        end select
                    enddo
                enddo
            else
                loop(:, :, :, :, g) = 0.0_real64
            endif
        enddo
    end function

    ! Calculate zero-momentum glueball-winding loops for given loop set
    ! Function should only be called when loop data has been loaded from a file, so only data about distinct loops is stored. Therefore loop_index iterates through all loops in storage, which are automatically all distinct.
    function get_glueball_loops(loops, loop_index, loop) result(glueball_loops)
        implicit none
        class(loop_length), intent(inout) :: loops
        integer(int32), intent(in) :: loop_index
        complex(real64), intent(in) :: loop(0:NCOL-1, 0:NCOL-1, LS, LS, 8)
        complex(real64) :: glueball_loops(2, 8)

        integer(int32) :: n_x, n_y, x, y, g
        complex(real64) :: winding_sum(LS, LS)
        real(real64) :: lattice_sum(2)

        ! This function should only be called if loops have been loaded from a file, and so only data about distinct loops is kept
        if (.not. loops%compressed_storage) then
            write(*, '(a, 4x, a, a)') "[Error][get_glueball_loops]", &
            "Glueball loops should only be calculated if loop data is in compressed format"
            error stop
        endif

        ! Calculate all independant loops in the given set
        do g = 1, 8
            if (loops%equivalent_index(g, loop_index) == 0) then
                ! Calculate winding sum
                winding_sum = cmplx(0.0_real64, 0.0_real64, kind=real64)
                do n_y = 0, NCOL-1
                    do n_x = 0, NCOL-1
                        winding_sum = winding_sum + loop(n_x, n_y, :, :, g)
                    enddo
                enddo

                ! Calculate lattice sum
                lattice_sum = 0.0_real64
                do y = 1, LS
                    do x = 1, LS
                        lattice_sum(1) = lattice_sum(1) + winding_sum(x, y)%re
                        lattice_sum(2) = lattice_sum(2) + winding_sum(x, y)%im
                    enddo
                enddo

                ! Output result
                glueball_loops(:, g) = cmplx(lattice_sum, 0.0_real64, kind=real64)
            else
                ! Output 0.0 if loop is not needed
                glueball_loops(:, g) = cmplx(0.0_real64, 0.0_real64, kind=real64)
            endif
        enddo
    end function

    ! Calculate all zero-momentum torelon x-winding loops for given loop set
    ! Function should only be called when loop data has been loaded from a file, so only data about distinct loops is stored. Therefore loop_index iterates through all loops in storage, which are automatically all distinct.
    function get_torelon_loops(loops, loop_index, loop) result(torelon_loops)
        implicit none
        class(loop_length), intent(inout) :: loops
        integer(int32), intent(in) :: loop_index
        complex(real64), intent(in) :: loop(0:NCOL-1, 0:NCOL-1, LS, LS, 8)
        complex(real64) :: torelon_loops(2, 8)

        integer(int32) :: n_x, n_y, x, y, g
        complex(real64) :: winding_sum(LS, LS)
        real(real64) :: lattice_sum(2)

        ! This function should only be called if loops have been loaded from a file, and so only data about distinct loops is kept
        if (.not. loops%compressed_storage) then
            write(*, '(a, 4x, a, a)') "[Error][get_torelon_loops]", &
            "Torelon loops should only be calculated if loop data is in compressed format"
            error stop
        endif

        ! Calculate all independant loops in the given set
        do g = 1, 8
            if (loops%equivalent_index(g, loop_index) == 0) then
                ! Calculate winding sum
                winding_sum = cmplx(0.0_real64, 0.0_real64, kind=real64)
                do n_y = 0, NCOL-1
                    do n_x = 0, NCOL-1
                        winding_sum = winding_sum + winding_phase_factor(n_x, n_y) * loop(n_x, n_y, :, :, g)
                    enddo
                enddo

                ! Calculate lattice sum
                lattice_sum = 0.0_real64
                do y = 1, LS
                    do x = 1, LS
                        lattice_sum(1) = lattice_sum(1) + winding_sum(x, y)%re
                        lattice_sum(2) = lattice_sum(2) + winding_sum(x, y)%im
                    enddo
                enddo

                ! Output result
                torelon_loops(:, g) = cmplx(lattice_sum, 0.0_real64, kind=real64)
            else
                ! Output 0.0 if loop is not needed
                torelon_loops(:, g) = cmplx(0.0_real64, 0.0_real64, kind=real64)
            endif
        enddo
    end function

    ! Calculate all nonzero-momentum torelon x-winding loops for given loop set
    ! Function should only be called when loop data has been loaded from a file, so only data about distinct loops is stored. Therefore loop_index iterates through all loops in storage, which are automatically all distinct.
    ! Calculate all loops regardless of equivalent_index, as this does not contain translation information
    function get_torelon_momentum_loops(loops, loop, momentum) &
        result(torelon_momentum_loops)
        implicit none
        class(loop_length), intent(inout) :: loops
        integer(int32), intent(in) :: momentum
        complex(real64), intent(in) :: loop(0:NCOL-1, 0:NCOL-1, LS, LS, 8)
        complex(real64) :: torelon_momentum_loops(2, 8)

        integer(int32) :: n_x, n_y, x, y, g
        complex(real64) :: winding_sum(LS, LS)
        complex(real64) :: lattice_sum(2)

        ! This function should only be called if loops have been loaded from a file, and so only data about distinct loops is kept
        if (.not. loops%compressed_storage) then
            write(*, '(a, 4x, a, a)') "[Error][get_torelon_momentum_loops]", &
            "Torelon loops should only be calculated if loop data is in compressed format"
            error stop
        endif

        ! Calculate all independant loops in the given set
        do g = 1, 8
            ! Calculate winding sum
            winding_sum = cmplx(0.0_real64, 0.0_real64, kind=real64)
            do n_y = 0, NCOL-1
                do n_x = 0, NCOL-1
                    winding_sum = winding_sum + winding_phase_factor(n_x, n_y) * loop(n_x, n_y, :, :, g)
                enddo
            enddo

            ! Calculate lattice sum
            lattice_sum = cmplx(0.0_real64, 0.0_real64, kind=real64)
            do y = 1, LS
                do x = 1, LS
                    lattice_sum(1) = lattice_sum(1) &
                    + momentum_phase(x, y, momentum) * real(winding_sum(x, y)%re, kind=real64)
                    lattice_sum(2) = lattice_sum(2) &
                    + momentum_phase(x, y, momentum) * real(winding_sum(x, y)%im, kind=real64)
                enddo
            enddo

            ! Output result
            torelon_momentum_loops(:, g) = lattice_sum
        enddo
    end function


    ! --------------------------------------- Setup loops class member -------------------------------------- !

    ! Print loading file error message and close file
    subroutine print_load_error(file_unit, error_message, iostat)
        implicit none
        integer(int32), intent(in) :: file_unit
        character(len=*), intent(in) :: error_message
        integer(int32), intent(out) :: iostat

        write(*, '(a, 4x, a)') '[Error][load_loop_info]', trim(error_message)
        close(file_unit, iostat=iostat)
    end subroutine

    ! Load loop degeneracy info from file
    subroutine load_loop_info(loops, ierr)
        implicit none
        class(loop_length), intent(inout) :: loops
        integer(int32), intent(out) :: ierr

        integer :: unit, close_status, int_units
        integer(int32) :: file_ls, nvertices, nloops, g, i
        integer(int64) :: file_units, header_units, per_loop_units, remaining_units
        integer(int32), allocatable :: coordinates(:,:,:), equivalent(:,:)
        character(len=255) :: msg

        ! Read into temporary arrays so a failed load leaves the object unchanged.
        open(&
            newunit=unit, &
            file=trim(LOOP_DATA) // "loop_info_" // trim(loops%identifier) // ".dat", &
            form='unformatted', &
            access='stream', &
            status='old', &
            action='read', &
            iostat=ierr, &
            iomsg=msg&
        )
        if (ierr /= 0) then
            write(*, '(a, 4x, a)') "[Error][load_loop_info]", msg
            return
        endif
        inquire(unit=unit, size=file_units, iostat=ierr, iomsg=msg)
        if (ierr /= 0) then
            call print_load_error(unit, msg, close_status)
            return
        endif

        ! Read LS from file and check against expected value
        read(unit, iostat=ierr, iomsg=msg) file_ls
        if (ierr /= 0) then
            call print_load_error(unit, msg, close_status)
            return
        endif
        if (file_ls /= LS) then
            ierr = 1
            write(msg, '(a,i0,a,i0)') 'Lattice size in file is ', file_ls, ', expected ', LS
            call print_load_error(unit, msg, close_status)
            return
        endif

        ! Read number of vertices from file and save in temporary storage
        read(unit, iostat=ierr, iomsg=msg) nvertices
        if (ierr /= 0) then
            call print_load_error(unit, msg, close_status)
            return
        endif

        ! Read number of (distinct) loops and save in temporary storage
        read(unit, iostat=ierr, iomsg=msg) nloops
        if (ierr /= 0) then
            call print_load_error(unit, msg, close_status)
            return
        endif

        ! Validate numbers of loops and vertices are sensible values
        if (nvertices < 0 .or. nloops < 0 .or. (nloops > 0 .and. nvertices == 0)) then
            ierr = 1
            msg = 'Invalid vertex or loop count in file'
            call print_load_error(unit, msg, close_status)
            return
        endif

        ! Bound dimensions by the stream size before allocating. IOLENGTH and
        ! SIZE use file storage units, so this matches the existing file format.
        inquire(iolength=int_units) nvertices
        header_units = 3_int64 * int_units
        per_loop_units = 2_int64 * int_units * int(nvertices, int64)
        if (file_units < header_units) then
            ierr = 1
            msg = 'Invalid loop information file size'
            call print_load_error(unit, msg, close_status)
            return
        endif
        if (int(nloops, int64) > (file_units - header_units) / per_loop_units) then
            ierr = 1
            msg = 'Loop dimensions exceed the data in the file'
            call print_load_error(unit, msg, close_status)
            return
        endif

        ! Allocate temporary storage for vertex coordinates
        allocate(coordinates(2, nvertices, nloops), stat=ierr, errmsg=msg)
        if (ierr /= 0) then
            call print_load_error(unit, msg, close_status)
            return
        endif

        ! Read vertex coordinates of distinct loops from file
        read(unit, iostat=ierr, iomsg=msg) coordinates
        if (ierr /= 0) then
            call print_load_error(unit, msg, close_status)
            return
        endif

        ! Check amount of data in file matches expected size of equivalent_index
        remaining_units = file_units - header_units - int(nloops, int64) * per_loop_units
        if (remaining_units /= 8_int64 * int_units * int(nloops, int64)) then
            ierr = 1
            msg = 'Invalid or incomplete equivalence data in file'
            call print_load_error(unit, msg, close_status)
            return
        endif

        ! Allocate temporary storage for equivalent indices
        allocate(equivalent(8, nloops), stat=ierr, errmsg=msg)
        if (ierr /= 0) then
            call print_load_error(unit, msg, close_status)
            return
        endif

        ! Read equivalent indices from file
        read(unit, iostat=ierr, iomsg=msg) equivalent
        if (ierr /= 0) then
            call print_load_error(unit, msg, close_status)
            return
        endif

        ! Check elements of trial equivalent_index array are valid
        do g = 1, 8
            if (any(equivalent(g,:) < 0) .or. any(equivalent(g,:) >= g)) then
                ierr = 1
                msg = 'Invalid equivalence index in file'
                call print_load_error(unit, msg, close_status)
                return
            endif
        enddo

        ! Close file
        close(unit, iostat=ierr, iomsg=msg)
        if (ierr /= 0) then
            write(*, '(a, 4x, a)') '[Error][load_loop_info]', trim(msg)
            return
        endif

        ! Check each nonzero equivalence index points directly to a retained representative
        do i = 1, nloops
            do g = 1, 8
                if (equivalent(g, i) /= 0) then
                    if (equivalent(equivalent(g, i), i) /= 0) then
                        write(*, '(a, 4x, a)') "[Error][load_loop_info]", &
                        "Nonzero equivalent index does not point directly to retained representative"
                        error stop
                    endif
                endif
            enddo
        enddo

        ! Deallocate all loop member arrays
        if (allocated(loops%vertex_coordinates)) deallocate(loops%vertex_coordinates)
        if (allocated(loops%equivalent_index)) deallocate(loops%equivalent_index)
        if (allocated(loops%distinct_loop_index)) deallocate(loops%distinct_loop_index)
        if (allocated(loops%distinct_loops)) deallocate(loops%distinct_loops)

        ! Reallocate all loop member arrays
        allocate(&
            loops%vertex_coordinates(2, nvertices, nloops), &
            loops%equivalent_index(8, nloops), &
            loops%distinct_loop_index(nloops), &
            loops%distinct_loops(nloops) &
        )

        ! Assign read data to loops
        loops%number_of_vertices = nvertices
        loops%number_of_loops = nloops
        loops%number_of_distinct_loops = nloops
        loops%vertex_coordinates = coordinates
        loops%equivalent_index = equivalent

        ! Populate distinct loop arrays so that every loop is distinct
        loops%distinct_loop_index = [(i, i = 1, nloops)]
        loops%distinct_loops = .true.

        ! Set compressed storage flag
        loops%compressed_storage = .false.

        ! Check all loops are distinct
        call loops%path_interloop_degeneracy()
        if (any(.not.loops%distinct_loops)) then
            write(*, '(a, 4x, a)') "[Error][load_loop_info]", &
            "Not all loaded loops are distinct"
            error stop
        endif

        ! Check equivalent indices align with expectations
        call loops%path_intraloop_degeneracy()
        if (any(loops%equivalent_index /= equivalent)) then
            write(*, '(a, 4x, a)') "[Error][load_loop_info]", &
            "Loaded equivalent indices do not agree with loaded loops"
            error stop
        endif

        ! Set compressed storage flag
        loops%compressed_storage = .true.

        return
    end subroutine load_loop_info

    ! Print saving file error message and close file
    subroutine print_save_error(file_unit, error_message, iostat)
        implicit none
        integer(int32), intent(in) :: file_unit
        character(len=*), intent(in) :: error_message
        integer(int32), intent(out) :: iostat

        write(*, '(a, 4x, a)') '[Error][save_loop_info]', trim(error_message)
        close(file_unit, iostat=iostat)
    end subroutine

    ! Save loop degeneracy info to file
    ! Only save info about distinct loops, discarding info about non-distinct loops
    subroutine save_loop_info(loops)
        implicit none
        class(loop_length), intent(inout) :: loops

        integer(int32) :: ierr, loop_index, distinct_loop_index
        character(len=255) :: msg
        integer(int32), allocatable :: distinct_vertex_coordinates(:,:,:)

        ! Check arrays are allocated
        if (.not.allocated(loops%vertex_coordinates)) then
            write(*, '(a, 4x, a)') "[Error][save_loop_info]", &
            "vertex_coordinates must be allocated at save time"
            error stop
        endif
        if (.not.allocated(loops%distinct_loops)) then
            write(*, '(a, 4x, a)') "[Error][save_loop_info]", &
            "distinct_loops must be allocated at save time"
            error stop
        endif
        if (.not.allocated(loops%equivalent_index)) then
            write(*, '(a, 4x, a)') "[Error][save_loop_info]", &
            "equivalent_index must be allocated at save time"
            error stop
        endif

        !! Create array of vertex coordinates of only distinct loops
        ! Allocate distinct vertex coordinates array
        allocate(distinct_vertex_coordinates(2, loops%number_of_vertices, loops%number_of_distinct_loops))

        ! Loop over all loop sets in class
        distinct_loop_index = 0
        do loop_index = 1, loops%number_of_loops
            ! Only save vertex coordinates of distinct loops
            if (loops%distinct_loops(loop_index)) then
                ! Advance distinct loop counter
                distinct_loop_index = distinct_loop_index + 1

                ! Check distinct loop counter has not gone out of bounds
                if (distinct_loop_index > loops%number_of_distinct_loops) then
                    write(*, '(a, 4x, a)') "[Error][save_loop_info]", &
                    "Too many distinct loops accessed when creating distinct_vertex_coordinates"
                    error stop
                endif

                ! Add vertex coordinates to temporary storage array
                distinct_vertex_coordinates(:, :, distinct_loop_index) &
                = loops%vertex_coordinates(:, :, loop_index)
            endif
        enddo

        ! Check all distinct loops have been accessed
        if (distinct_loop_index /= loops%number_of_distinct_loops) then
            write(*, '(a, 4x, a)') "[Error][save_loop_info]", &
            "Could not access all distinct loops when creating distinct_vertex_coordinates"
            error stop
        endif

        !! Save data to file
        ! Open file
        open(&
            10, &
            file=trim(LOOP_DATA) // "loop_info_" // trim(loops%identifier) // ".dat", &
            form='unformatted', &
            access='stream', &
            status='replace', &
            action='write', &
            iostat=ierr, &
            iomsg=msg&
        )
        if (ierr /= 0) then
            write(*, '(a, 4x, a)') "[Error][load_loop_info]", msg
            return
        endif

        ! Write parameters to file
        write(10, iostat=ierr, iomsg=msg) LS
        if (ierr /= 0) then
            call print_save_error(10, msg, ierr)
            return
        endif
        write(10, iostat=ierr, iomsg=msg) loops%number_of_vertices
        if (ierr /= 0) then
            call print_save_error(10, msg, ierr)
            return
        endif
        write(10, iostat=ierr, iomsg=msg) loops%number_of_distinct_loops
        if (ierr /= 0) then
            call print_save_error(10, msg, ierr)
            return
        endif

        ! Write vertex cooridnates of distinct loops to file
        write(10, iostat=ierr, iomsg=msg) distinct_vertex_coordinates
        if (ierr /= 0) then
            call print_save_error(10, msg, ierr)
            return
        endif

        ! Write equivalent_index array (already only contains info about distinct loops)
        write(10, iostat=ierr, iomsg=msg) loops%equivalent_index
        if (ierr /= 0) then
            call print_save_error(10, msg, ierr)
            return
        endif

        ! Close file
        close(10, iostat=ierr, iomsg=msg)
        if (ierr /= 0) then
            write(*, '(a, 4x, a)') "[Error][save_loop_info]", trim(msg)
            return
        endif
    end subroutine

    ! ierr = 0 -> loops successfully loaded from file
    ! ierr /= 0 -> supplied vertex_coords used
    subroutine init_loop(loops, loop_set_name, load_info, vertex_coords, ierr)
        implicit none
        class(loop_length), intent(inout) :: loops
        character(len=*), intent(in) :: loop_set_name
        logical, intent(in), optional :: load_info
        integer(int32), intent(in), optional :: vertex_coords(:,:,:)
        integer(int32), intent(out), optional :: ierr

        ! Define loop set name
        loops%identifier = loop_set_name

        ! Check which inputs have been supplied
        if (present(vertex_coords)) then
            ! Attempt to load info from file, if unsuccessful use vertex_coords supplied
            if (present(load_info)) then
                if (load_info) then
                    ! Attempt to load info from file
                    if (present(ierr)) then
                        call loops%load_loop_info(ierr)
                    else
                        write(*, '(a, 4x, a)') "[Error][init_loop]", "ierr must be passed alongside load_info"
                        error stop
                    endif

                    ! If successful, leave function
                    if (ierr == 0) then
                        ! Declare storage as being compressed
                        loops%compressed_storage = .true.
                        return
                    else
                        write(*, '(a, 4x, a)') "[Warning][init_loop]", &
                        "Could not load loop info, defaulting to vertex_coords supplied"
                    endif
                endif
            endif

            ! Declare storage as being uncompressed
            loops%compressed_storage = .false.

            ! Check vertex_coords gives valid coordinates in 2 dimensions
            if (size(vertex_coords, dim=1) /= 2) then
                write(*, '(a, 4x, a)') "[Error][init_loop]", &
                "vertex_coords must give coordinates in 2 dimensions. First dimensions must have size 2."
                error stop
            endif

            if (size(vertex_coords, dim=2) < 1 .and. size(vertex_coords, dim=3) > 0) then
                write(*, '(a, 4x, a)') "[Error][init_loop]", &
                'paths must have at least one vertex'
                error stop
            endif

            if (allocated(loops%vertex_coordinates)) deallocate(loops%vertex_coordinates)
            if (allocated(loops%distinct_loops)) deallocate(loops%distinct_loops)

            ! Get number of vertices of loops and number of loop sets from vertex_coords
            loops%number_of_vertices = size(vertex_coords, dim=2)
            loops%number_of_loops = size(vertex_coords, dim=3)

            ! Set vertex coordinates of loops member
            allocate(loops%vertex_coordinates(2, loops%number_of_vertices, loops%number_of_loops))
            loops%vertex_coordinates = vertex_coords

            ! Allocate interloop degeneracy array
            allocate(loops%distinct_loops(loops%number_of_loops))
            loops%distinct_loops = .true.
            call reset_loop_classification(loops)

            ! Save info code as 1 if supplied
            if (present(ierr)) ierr = 1
        else
            ! Attempt to load info from file
            if (present(load_info)) then
                if (load_info) then
                    ! Attempt to load info from file
                    if (present(ierr)) then
                        call loops%load_loop_info(ierr)
                    else
                        write(*, '(a, 4x, a)') "[Error][init_loop]", "ierr must be passed alognside load_info"
                        error stop
                    endif

                    ! If successful, leave function
                    if (ierr == 0) then
                        ! Declare storage as being compressed
                        loops%compressed_storage = .true.
                        return
                    else
                        write(*, '(a, 4x, a)') "[Error][init_loop]", &
                        "Could not load loop info, no vertex_coords supplied"
                    endif
                else
                    write(*, '(a, 4x, a)') "[Error][init_loop]", &
                    "vertex_coords must be supplied if init_loop=false"
                    error stop
                endif
            else
                write(*, '(a, 4x, a)') "[Error][init_loop]", &
                "load_info or vertex_coords must be supplied"
                error stop
            endif
        endif
    end subroutine

    ! Reset the compact map and compute all transformations until classified.
    subroutine reset_loop_classification(loops)
        implicit none
        class(loop_length), intent(inout) :: loops
        integer(int32) :: i, n

        ! This function must only be called if storage if identical loops are included in storage
        if (loops%compressed_storage) then
            write(*, '(a, 4x, a)') "[Error][reset_loop_classification]", &
            "Loops can only be reclassified if identical loops are potentially in storage"
            error stop
        endif

        ! Allocate distinct_loop_index and equivalent_index
        if (allocated(loops%distinct_loop_index)) deallocate(loops%distinct_loop_index)
        if (allocated(loops%equivalent_index)) deallocate(loops%equivalent_index)
        allocate(loops%distinct_loop_index(loops%number_of_loops), &
        loops%equivalent_index(8, count(loops%distinct_loops)))

        ! Reset distinct_loop_index and equivalent_index to 0
        loops%distinct_loop_index = 0
        loops%equivalent_index = 0

        ! Populate distinct_loop_index based on distinct_loops flags
        n = 0
        do i = 1, loops%number_of_loops
            if (loops%distinct_loops(i)) then
                n = n + 1
                loops%distinct_loop_index(i) = n
            endif
        enddo

        ! Set number_of_distinct_loops based on distinct_loops flags
        loops%number_of_distinct_loops = count(loops%distinct_loops)
    end subroutine reset_loop_classification


    ! --------------------------------- Get elements of loop_length object --------------------------------- !

    ! Retrieve number of vertices
    function get_number_of_vertices(loops) result(output)
        implicit none
        class(loop_length), intent(in) :: loops
        integer(int32) :: output
        output = loops%number_of_vertices
    end function

    ! Retrieve number of loops
    function get_number_of_loops(loops) result(output)
        implicit none
        class(loop_length), intent(in) :: loops
        integer(int32) :: output
        output = loops%number_of_loops
    end function

    ! Retrieve number of distinct loops
    function get_number_of_distinct_loops(loops) result(output)
        implicit none
        class(loop_length), intent(in) :: loops
        integer(int32) :: output
        output = loops%number_of_distinct_loops
    end function

    ! Retrieve distinct_loops
    function get_distinct_loops(loops) result(values)
        implicit none
        class(loop_length), intent(in) :: loops
        logical, allocatable :: values(:)
        if (.not. allocated(loops%distinct_loops)) then
            write(*, '(a, 4x, a)') "[Error][get_distinct_loops]", &
            'initialize loops first'
            error stop
        endif
        values = loops%distinct_loops
    end function get_distinct_loops

    ! Retrieve distinct_loop_index
    function get_distinct_loop_index(loops) result(values)
        implicit none
        class(loop_length), intent(in) :: loops
        integer(int32), allocatable :: values(:)
        if (.not. allocated(loops%distinct_loop_index)) then
            write(*, '(a, 4x, a)') "[Error][get_distinct_loop_index]", &
            'initialize loops first'
            error stop
        endif
        values = loops%distinct_loop_index
    end function get_distinct_loop_index

    ! Retrieve vertex coordinates
    function get_vertex_coordinates(loops) result(values)
        implicit none
        class(loop_length), intent(in) :: loops
        integer(int32), allocatable :: values(:,:,:)
        if (.not. allocated(loops%vertex_coordinates)) then
            write(*, '(a, 4x, a)') "[Error][get_vertex_coordinates]", &
            'initialize loops first'
            error stop
        endif
        values = loops%vertex_coordinates
    end function get_vertex_coordinates

    ! Retrieve equivalent_index
    function get_equivalent_index(loops) result(values)
        implicit none
        class(loop_length), intent(in) :: loops
        integer(int32), allocatable :: values(:,:)
        if (.not. allocated(loops%equivalent_index)) then
            write(*, '(a, 4x, a)') "[Error][get_equivalent_index]", &
            'initialize loops first'
            error stop
        endif
        values = loops%equivalent_index
    end function get_equivalent_index

    ! Determine if a loop, given by a given loop index, is distinct
    function is_distinct(loops, loop_index)
        implicit none
        class(loop_length), intent(inout) :: loops
        integer(int32), intent(in) :: loop_index
        logical :: is_distinct

        is_distinct = loops%distinct_loops(loop_index)
    end function is_distinct


    ! ------------------------------------------ Loop degeneracies ------------------------------------------ !
    !
    ! There are two types of loop degeneracy we must find:
    !  * Intra-loop: degeneracies between transformations of the same loop. These affect which states a given
    !    loop will project onto, and the weighting each symmetry transformation should be given when
    !    constructing states from that loop
    !  * Inter-loop: degeneracies between different loops. We say two loops are degenerate with each other if
    !    one is a symmetry transformation of the other. These affect which loops should be included in the
    !    operator basis for a given state, as degenerate loops will lead to a singular correlation matrix.
    !
    ! ------------------------------------------------------------------------------------------------------- !

    ! Classify the eight transformed vertex paths up to a single periodic translation
    ! and a cyclic change of starting vertex. Require reversed traversal only
    ! when the two transformations have different parity.
    ! equivalent_index(g) is zero for a new class, otherwise the first earlier matching g.
    subroutine path_intraloop_degeneracy(loops)
        implicit none
        class(loop_length), intent(inout) :: loops

        integer(int32) :: n, g, previous, loop_index
        integer(int32) :: transformed_coordinates(2, loops%number_of_vertices, 8)

        ! This function must only be called if storage if identical loops are included in storage
        if (loops%compressed_storage) then
            write(*, '(a, 4x, a)') "[Error][path_intraloop_degeneracy]", &
            "Loop degeneracies can only be found if identical loops are potentially in storage"
            error stop
        endif

        ! Verify distinct_loops has been allocated
        if (.not. allocated(loops%distinct_loops)) then
            write(*, '(a, 4x, a)') "[Error][path_intraloop_degeneracy]", &
            'initialize loops first'
            error stop
        endif

        ! Verify lattice has a positive extent
        if (LS <= 0) then
            write(*, '(a, 4x, a)') "[Error][path_intraloop_degeneracy]", &
            'path_intraloop_degeneracy: lattice size must be positive'
            error stop
        endif

        ! Allocate equivalent index array based on how many distinct loop sets we have
        call reset_loop_classification(loops)

        ! Set all transformations of all loops to be distinct initally
        loops%equivalent_index = 0

        ! Iterate over all distinct loops
        n = 0
        do loop_index = 1, loops%number_of_loops
            ! Advance to next distinct loop set, adding to distinct loop index array as we go
            if (loops%distinct_loops(loop_index)) then
                n = n + 1
                loops%distinct_loop_index(loop_index) = n
            else
                loops%distinct_loop_index(loop_index) = 0
                cycle
            endif

            ! Get all symmetry transformations of loop
            do g = 1, 8
                call transform_loop_vertices(&
                    modulo(loops%vertex_coordinates(:, :, loop_index), LS), &
                    g, &
                    transformed_coordinates(:, :, g)&
                )
                transformed_coordinates(:, :, g) = modulo(transformed_coordinates(:, :, g), LS)
            enddo

            ! Check symmetry transformations against all previous symmetry transformations, and label first previous symmetry transformation it is degenerate with
            do g = 2, 8
                do previous = 1, g-1
                    if (translated_paths_match(&
                            transformed_coordinates(:, :, g), &
                            transformed_coordinates(:, :, previous), &
                            (g > 4) .neqv. (previous > 4)&
                        )) then
                        loops%equivalent_index(g, n) = previous
                        exit
                    endif
                enddo
            enddo
        enddo
    end subroutine path_intraloop_degeneracy

    ! Compare already-wrapped paths under one translation and a cyclic change
    ! of starting vertex, in the specified traversal direction.
    logical function translated_paths_match(path_a, path_b, reverse_traversal) result(matches)
        implicit none
        integer(int32), intent(in) :: path_a(:,:), path_b(:,:)
        logical, intent(in) :: reverse_traversal
        integer(int32) :: n, start, direction, i, j

        matches = .false.
        n = size(path_a, 2)
        if (n /= size(path_b, 2)) return
        direction = 1
        if (reverse_traversal) direction = -1
        do start = 1, n
            matches = .true.
            do i = 1, n
                j = 1 + modulo(start-1 + direction*(i-1), n)
                if (any(modulo(path_a(:,i) - path_a(:,1), LS) /= &
                        modulo(path_b(:,j) - path_b(:,start), LS))) then
                    matches = .false.
                    exit
                endif
            enddo
            if (matches) return
        enddo
    end function translated_paths_match

    ! Find distinct D4 orbits of vertex paths. vertex_coordinates has shape
    ! (2, number_of_vertices, number_of_loops). Every path uses the full vertex
    ! dimension; compare paths with different vertex counts in separate calls.
    !
    ! An already-false distinct_loops entry stays false and is not used as a
    ! reference. A later match is marked false against an earlier distinct loop.
    ! Match after one periodic translation and a cyclic change of starting
    ! vertex. Rotations preserve traversal and reflections reverse it.
    ! A translating match can add a phase at nonzero momentum.
    subroutine path_interloop_degeneracy(loops)
        implicit none
        class(loop_length), intent(inout) :: loops
        integer(int32) :: j, i, g
        integer(int32) :: transformed_coordinates(2, loops%number_of_vertices, 8)
        logical :: changed

        ! This function must only be called if storage if identical loops are included in storage
        if (loops%compressed_storage) then
            write(*, '(a, 4x, a)') "[Error][path_interloop_degeneracy]", &
            "Loop degeneracies can only be found if identical loops are potentially in storage"
            error stop
        endif

        ! Verify distinct_loops has been allocated
        if (.not. allocated(loops%distinct_loops)) then
            write(*, '(a, 4x, a)') "[Error][path_intraloop_degeneracy]", &
            'initialize loops first'
            error stop
        endif

        ! Verify lattice has a positive extent
        if (LS <= 0) then
            write(*, '(a, 4x, a)') "[Error][path_intraloop_degeneracy]", &
            'path_intraloop_degeneracy: lattice size must be positive'
            error stop
        endif

        changed = .false.

        ! Check all loops with all previous loops
        do j = 2, loops%number_of_loops
            ! Skip this loop if it has already been discounted from calculation
            if (.not. loops%distinct_loops(j)) cycle

            ! Get all symmetry transformations of loop j
            do g = 1, 8
                call transform_loop_vertices(&
                    modulo(loops%vertex_coordinates(:,:,j), LS), &
                    g, &
                    transformed_coordinates(:,:,g)&
                )
                transformed_coordinates(:,:,g) = modulo(transformed_coordinates(:,:,g), LS)
            enddo

            ! Check loop j against all previously calculated (distinct) loops
            do i = 1, j-1
                ! Ignore loop if it has already been discounted from simulation
                if (.not. loops%distinct_loops(i)) cycle

                ! Check if any symmetry transformations of loop j match loop i
                do g = 1, 8
                    if (translated_paths_match(&
                            transformed_coordinates(:,:,g), &
                            modulo(loops%vertex_coordinates(:,:,i), LS), &
                            g > 4)&
                        ) then
                        loops%distinct_loops(j) = .false.
                        changed = .true.
                        exit
                    endif
                enddo

                ! Jump out of loop after loop has been found to be degenerate with a previous loop
                if (.not. loops%distinct_loops(j)) exit
            enddo
        enddo

        ! A changed selection invalidates the compact indices and intra-loop classes.
        if (changed) call reset_loop_classification(loops)
    end subroutine path_interloop_degeneracy

    ! Determine which sets of loops are degenerate with each other
    ! phi(g) = \sum_{x,y} loop_propagator(x,y,g) 
    subroutine interloop_degeneracy(phi, distinct_loops)
        implicit none
        complex(real64), intent(in) :: phi(:,:)
        logical, intent(inout) :: distinct_loops(size(phi, dim=2))

        integer(int32) :: num_sets_loops, i, j, g, g_prime
        logical :: loop_equivilance_matrix(8,8)

        if (size(phi, 1) /= 8) error stop 'interloop_degeneracy: expected eight transformations'
        if (any(multiply_D4_elements == 0)) error stop 'interloop_degeneracy: call setup_loops first'

        ! Get number of sets of loops
        num_sets_loops = size(phi, dim=2)

        ! Compare loop j with all previous loops. If it is equivilant to any previous loop, distinct_loops(j) is set to false
        do j = 2, num_sets_loops
            ! Only test whether loop is distinct if it has not already been found to be degenerate with another loop
            if (distinct_loops(j)) then
                ! Compare loop j with all previously-calculated loops
                do i = 1, j-1
                    if (.not. distinct_loops(i)) cycle
                    ! Compute the logical matrix with elements g, g' as true if phi(g, i) = phi(gg', j) and false otherwise
                    do concurrent (g = 1:8, g_prime = 1:8)
                        loop_equivilance_matrix(g, g_prime) = is_close(&
                            phi(g, i), &
                            phi(multiply_D4_elements(g, g_prime), j)&
                        )
                    enddo

                    ! Loops phi(i) and phi(j) are defined as equivilant if there exists a g' such that phi(g, i) = phi(gg', j) for all g. This means phi(i) and phi(j) are equivilant if the logical matrix contains a column where all elements are true.
                    if (any(all(loop_equivilance_matrix, dim=1))) then
                        distinct_loops(j) = .false.
                        exit
                    endif
                enddo
            endif
        enddo
    end subroutine

    ! Determine which transformations of the same loop are degenerate with each other, and find the indices of the transformation they are degenerate with
    subroutine intraloop_degeneracy(phi, distinct_loops, equivalent_index)
        implicit none
        complex(real64), intent(in) :: phi(:,:)
        logical, intent(in) :: distinct_loops(size(phi, dim=2))
        integer(int32), allocatable, intent(out) :: equivalent_index(:,:)

        integer(int32) :: g, g_prime, i, loop, num_distinct_loops

        if (size(phi, 1) /= 8) error stop 'intraloop_degeneracy: expected eight transformations'

        ! Find number of distinct loops in basis
        num_distinct_loops = count(distinct_loops)

        ! Only store equivalent indices for distinct loops to prevent storage of redundant information
        allocate(equivalent_index(8, num_distinct_loops))

        ! Initialise all equivalent indices to zero
        equivalent_index = 0

        ! Iterate over all provided loops
        i = 0
        do loop = 1, size(phi, dim=2)
            ! Only check equivalence if the loop has not already been found to be degenerate
            if (distinct_loops(loop)) then
                ! Update distinct loop index
                i = i + 1

                ! Check all transformations against all previous transformations for equivalence
                do g = 1, 8
                    do g_prime = 1, g-1
                        if (is_close(phi(g, loop), phi(g_prime, loop))) then
                            ! In this case, phi(g') is equal to phi(g) (g is equivalent to g' for this loop), so equivalent_index(g) = g'
                            equivalent_index(g, i) = g_prime
                            exit
                        endif
                    enddo
                enddo
            endif
        enddo
    end subroutine

    ! Filter small zero-momentum loops and find geometric degeneracies.
    ! Each call starts from the selection supplied to init.
    subroutine get_degeneracies(loops, propagator_matrix)
        implicit none
        class(loop_length), intent(inout) :: loops
        complex(real32), intent(in) :: propagator_matrix(NCOL, NCOL, SLICE_VOLUME, SLICE_VOLUME)

        complex(real64) :: phi(LS, LS, 8)
        integer(int32) :: i

        ! This function must only be called if storage if identical loops are included in storage
        if (loops%compressed_storage) then
            write(*, '(a, 4x, a)') "[Error][get_degeneracies]", &
            "Loop degeneracies can only be found if identical loops are potentially in storage"
            error stop
        endif

        ! Check distinct_loops has been allocated
        if (.not. allocated(loops%distinct_loops)) then
            write(*, '(a, 4x, a)') "[Error][get_degeneracies]", &
            'get_degeneracies: initialize loops first'
            error stop
        endif

        ! Initialise all loops as being distinct
        loops%distinct_loops = .true.

        ! Ignore any loops where the whole set is degenerate with another
        call loops%path_interloop_degeneracy()

        ! Allocate distinct_loop_index and equivalent_index
        call reset_loop_classification(loops)

        ! Ignore any loops where any of the set of transformations are zero
        ! This is determined only on the untwisted configuration. If this is small, the operator will not be a good operator to use, and since all twisted configurations are sampled with equal weight from the parition function, if an operator is small on this configuration it will be small on all other twisted configurations. The resulting correlation matix should nevertheless be checked for near-zero entries in the analysis code.
        do i = 1, loops%number_of_loops
            if (.not. loops%distinct_loops(i)) cycle
            ! Calculate loop
            phi = loops%loop_propagator(i, propagator_matrix)

            ! Check if loop is vanishingly small
            if (any(is_small(sum(sum(phi, dim=2), dim=1)))) then
                loops%distinct_loops(i) = .false.
            endif
        enddo

        ! Populate distinct_loop_index based on which loops have been found to be distinct
        call reset_loop_classification(loops)

        ! Get degeneracies of symmetry transformations of distinct loops
        call loops%path_intraloop_degeneracy()
    end subroutine
end module D4_loops
