program main_mpi
    use matrix_glueball_3d_parameters
    use mpi_procedures
    use lattice, only: setup_lattice
    use monte_carlo, only: compound_sweep, renormalise_links_Gram_Schmidt
    use staggered_fermion_matrix, only: get_twisted_propagators
    use D4_loops, only: loop_length
    use D4_states, only: glueball_state_1d_irrep, glueball_state_2d_irrep

    implicit none

    ! ---------------------------------------- Initialise variables ---------------------------------------- !

    ! MPI variables
    logical :: all_measurements_complete

    ! Monte Carlo variables
    complex(real32), allocatable :: gauge_field(:,:,:,:)
    integer(int32), allocatable :: sweep_sequence(:)

    ! Propagator matrices
    complex(real32), allocatable :: propagator_matrices(:,:,:,:,:)

    ! Measurement variables
    complex(real64) :: avg_plaquette, avg_plaquette_error
    complex(real64), allocatable :: avg_plaquette_bins(:)
    integer(int32) :: bin_index

    ! States
end program