# Staggered fermion inversion

`invert_matrix_vanilla` returns `M_inv(colour_row, colour_column, site_row,
site_column)` in the full lattice site order. It uses even/odd block conjugate
gradient and assumes an even spatial extent and unitary gauge links.

To run the small independent inverse-residual tests:

```sh
make -C propagators/Testing check
```

The original solver's stopping rules are retained: a growing residual or the
iteration limit can stop a column before it reaches the requested tolerance.
The full inversion interface does not currently report those failures, so
applications requiring a guaranteed tolerance should check the inverse residual.
