# Staggered fermion inversion

`invert_matrix_vanilla` returns `M_inv(colour_row, colour_column, site_row,
site_column)` in the full lattice site order. It uses even/odd block conjugate
gradient and assumes an even spatial extent and unitary gauge links.

The column solves can run in parallel with OpenMP. Compile the staggered
fermion module and link the program with OpenMP enabled (for gfortran, add
`-fopenmp` to both compilation and linking), and set `OMP_NUM_THREADS` to the
desired thread count. Without OpenMP the directives are ignored and the solver
runs serially. Use a thread-safe BLAS/LAPACK and, when using a threaded BLAS,
consider setting its thread count to one to avoid oversubscription.

To run the small independent inverse-residual tests:

```sh
make -C propagators/tests check
make -C propagators/tests clean
make -C propagators/tests check FFLAGS='-O2 -fopenmp' OMP_NUM_THREADS=4
```

The original solver's stopping rules are retained: a growing residual or the
iteration limit can stop a column before it reaches the requested tolerance.
The full inversion interface does not currently report those failures, so
applications requiring a guaranteed tolerance should check the inverse residual.
