module D4_loops
    use matrix_glueball_3d_parameters
    use elementary_functions, only: exp_phase, is_close, is_small
    use linalg, only: trace
    use lattice, only: site_coordinates, site_index, periodic
    
    implicit none

    private :: transform_loop_vertices, translated_paths_match

    complex(real64), allocatable :: momentum_phase(:,:,:)
    integer(int32) :: multiply_D4_elements(8,8)

    contains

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

        integer(int32) :: q, x, Id(2,2), R(2,2), P(2,2), result(2,2), group_elements(2,2,8), i, j, k

        ! Allocate momentum phases array
        allocate(momentum_phase(0:LS-1, 0:LS-1, -(LS/2 - 1) : LS/2))

        ! Calculate phase factor for each site for each momentum index q
        do q = -(LS/2 - 1), LS/2
            do x = 0, LS-1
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
    !  * phi(LS, LS, 8): translations and symmetry transformations of matrix operator constructed from
    !    vertex_coordinates. phi(x+1, y+1, g) uses translation (x, y), with x and y in [0, LS-1].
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

    ! Calculate all translations and symmetry transformations of a given matrix operator defined through vertex_coordinates
    function loop_propagator(vertex_coordinates, propagator_matrix, calculate_loop) result(phi)
        implicit none
        integer(int32), intent(in) :: vertex_coordinates(:,:)
        complex(real32), intent(in) :: propagator_matrix(NCOL, NCOL, SLICE_VOLUME, SLICE_VOLUME)
        logical, intent(in) :: calculate_loop(8)
        complex(real64) :: phi(LS, LS, 8)

        complex(real64) :: loop_matrix(NCOL, NCOL)
        integer(int32), allocatable :: transformed_coords(:,:), coords(:,:), sites(:)
        integer(int32) :: n, g, x, y, i

        ! Get number of sites on path
        n = size(vertex_coordinates, dim=2)

        ! Allocate site coordiante and index arrays
        allocate(transformed_coords(2, n), coords(2, n), sites(n))

        ! Calculate all symmetry transformations and translations of the loop defined by vertex_coordinates
        do g = 1, 8
            call transform_loop_vertices(vertex_coordinates, g, transformed_coords)

            do y = 0, LS-1
                do x = 0, LS-1
                    ! Calculate propagator
                    if (calculate_loop(g)) then
                        ! Translate the transformed path, wrapping coordinates into [1, LS].
                        coords(1, :) = periodic(transformed_coords(1, :) + x)
                        coords(2, :) = periodic(transformed_coords(2, :) + y)

                        ! Convert vertex coordinates to site indices
                        do i = 1, n
                            sites(i) = site_index(coords(:, i))
                        enddo

                        ! Initialise matrix as propagator from last site to first site
                        loop_matrix = cmplx(propagator_matrix(:, :, sites(n), sites(1)), kind=real64)

                        ! Multiply matrices in path-order around the loop
                        do i = 1, n-1
                            loop_matrix = matmul(loop_matrix, propagator_matrix(:, :, sites(i), sites(i+1)))
                        enddo

                        ! Trace over total propagator matrix to define operator phi[n](x, g)
                        phi(x+1, y+1, g) = trace(loop_matrix)
                    else
                        ! Set loop to zero as it will not be used
                        phi(x+1, y+1, g) = 0.0_real64
                    endif
                enddo
            enddo
        enddo
    end function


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
    ! and a cyclic change of starting vertex. By default, paths traversed in reverse
    ! are also treated as equivalent; pass allow_reversal=.false. to retain orientation.
    ! Reversal is a geometric equivalence: equality of complex loop values additionally
    ! depends on the propagator and observable. No propagator or setup_loops is needed.
    ! A translating match gives equal zero-momentum sums; nonzero momentum may add a phase.
    ! equivalent_index(g) is zero for a new class, otherwise the first earlier matching g.
    subroutine path_intraloop_degeneracy(vertex_coordinates, equivalent_index, allow_reversal)
        implicit none
        integer(int32), intent(in) :: vertex_coordinates(:,:)
        integer(int32), intent(out) :: equivalent_index(8)
        logical, intent(in), optional :: allow_reversal

        integer(int32) :: n, g, previous
        integer(int32) :: paths(2, size(vertex_coordinates,2), 8)
        logical :: reverse_paths

        n = size(vertex_coordinates, 2)
        if (size(vertex_coordinates, 1) /= 2 .or. n < 1) &
            error stop 'path_intraloop_degeneracy: expected a nonempty 2-by-n vertex array'
        if (LS <= 0) error stop 'path_intraloop_degeneracy: lattice size must be positive'

        reverse_paths = .true.
        if (present(allow_reversal)) reverse_paths = allow_reversal
        do g = 1, 8
            call transform_loop_vertices(modulo(vertex_coordinates, LS), g, paths(:,:,g))
            paths(:,:,g) = modulo(paths(:,:,g), LS)
        enddo

        equivalent_index = 0
        do g = 2, 8
            do previous = 1, g-1
                if (translated_paths_match(paths(:,:,g), paths(:,:,previous), reverse_paths)) then
                    equivalent_index(g) = previous
                    exit
                endif
            enddo
        enddo
    end subroutine path_intraloop_degeneracy

    ! Compare already-wrapped paths under one translation and a cyclic change
    ! of starting vertex, optionally allowing the opposite traversal direction.
    logical function translated_paths_match(path_a, path_b, allow_reversal) result(matches)
        implicit none
        integer(int32), intent(in) :: path_a(:,:), path_b(:,:)
        logical, intent(in) :: allow_reversal
        integer(int32) :: n, start, direction, first_direction, i, j

        matches = .false.
        n = size(path_a, 2)
        if (n /= size(path_b, 2)) return
        first_direction = 1
        if (allow_reversal) first_direction = -1
        do direction = first_direction, 1, 2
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
        enddo
    end function translated_paths_match

    ! Find distinct D4 orbits of vertex paths. vertex_coordinates has shape
    ! (2, max_vertices, number_of_loops). For mixed path lengths, num_vertices
    ! supplies the number of vertices used in each loop; remaining entries are
    ! ignored. Without it, every loop uses max_vertices vertices.
    !
    ! An already-false distinct_loops entry stays false and is not used as a
    ! reference. A later match is marked false against an earlier distinct loop.
    ! A match allows a D4 transformation, one periodic translation and cyclic
    ! starting-point changes. Reversal is allowed by default; set allow_reversal
    ! false for oriented paths. Reversal is geometric and need not imply equality
    ! of complex loop values for an arbitrary propagator. Translation describes
    ! equivalence of zero-momentum sums; at nonzero momentum it can add a phase.
    subroutine path_interloop_degeneracy(vertex_coordinates, distinct_loops, allow_reversal, num_vertices)
        implicit none
        integer(int32), intent(in) :: vertex_coordinates(:,:,:)
        logical, intent(inout) :: distinct_loops(:)
        logical, intent(in), optional :: allow_reversal
        integer(int32), intent(in), optional :: num_vertices(:)

        integer(int32) :: nloops, max_vertices, j, i, g, n
        integer(int32) :: counts(size(vertex_coordinates,3))
        integer(int32) :: paths(2, size(vertex_coordinates,2), 8)
        logical :: reverse_paths

        nloops = size(vertex_coordinates, 3)
        max_vertices = size(vertex_coordinates, 2)
        if (size(vertex_coordinates, 1) /= 2 .or. size(distinct_loops) /= nloops) &
            error stop 'path_interloop_degeneracy: incompatible array shapes'
        if (LS <= 0) error stop 'path_interloop_degeneracy: lattice size must be positive'

        counts = max_vertices
        if (present(num_vertices)) then
            if (size(num_vertices) /= nloops) &
                error stop 'path_interloop_degeneracy: incompatible vertex counts'
            counts = num_vertices
        endif
        if (any(counts < 1) .or. any(counts > max_vertices)) &
            error stop 'path_interloop_degeneracy: invalid vertex count'
        reverse_paths = .true.
        if (present(allow_reversal)) reverse_paths = allow_reversal

        do j = 2, nloops
            if (.not. distinct_loops(j)) cycle
            n = counts(j)
            do g = 1, 8
                call transform_loop_vertices(modulo(vertex_coordinates(:,1:n,j), LS), g, paths(:,1:n,g))
                paths(:,1:n,g) = modulo(paths(:,1:n,g), LS)
            enddo
            do i = 1, j-1
                if (.not. distinct_loops(i)) cycle
                if (counts(i) /= n) cycle
                do g = 1, 8
                    if (translated_paths_match(paths(:,1:n,g), &
                            modulo(vertex_coordinates(:,1:n,i), LS), reverse_paths)) then
                        distinct_loops(j) = .false.
                        exit
                    endif
                enddo
                if (.not. distinct_loops(j)) exit
            enddo
        enddo
    end subroutine path_interloop_degeneracy

    ! Determine which sets of loops are degenerate with each other
    ! phi(g) = \sum_{x,y} loop_propagator(x,y,g) 
    subroutine interloop_degeneracy(phi, distinct_loops)
        implicit none
        complex(real64), intent(in) :: phi(:,:)
        logical, intent(inout) :: distinct_loops(size(phi, dim=2))

        integer(int32) :: num_sets_loops, i, j, g, g_prime
        logical :: loop_equivilance_matrix(8,8)

        ! Get number of sets of loops
        num_sets_loops = size(phi, dim=2)

        ! Compare loop j with all previous loops. If it is equivilant to any previous loop, distinct_loops(j) is set to false
        do j = 2, num_sets_loops
            ! Only test whether loop is distinct if it has not already been found to be degenerate with another loop
            if (distinct_loops(j)) then
                ! Compare loop j with all previously-calculated loops
                do i = 1, j-1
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

    ! Find interloop and intraloop degeneracies
    subroutine get_degeneracies(phi, distinct_loops, equivalent_index)
        implicit none
        complex(real64), intent(in) :: phi(:,:)
        logical, intent(out) :: distinct_loops(size(phi, dim=2))
        integer(int32), allocatable, intent(out) :: equivalent_index(:,:)

        integer(int32) :: i

        ! Initialise array of distinct loop identifiers as all loops being distinct
        distinct_loops = .true.

        ! Ignore any loops where any of the set of transformations are zero
        do i = 1, size(phi, dim=2)
            if (any(is_small(phi(:, i)))) then
                distinct_loops(i) = .false.
            endif
        enddo

        ! Ignore any loops where the whole set is degenerate with another
        call interloop_degeneracy(phi, distinct_loops)

        ! Get degeneracies of symmetry transformations of distinct loops
        call intraloop_degeneracy(phi, distinct_loops, equivalent_index)
    end subroutine
end module D4_loops
