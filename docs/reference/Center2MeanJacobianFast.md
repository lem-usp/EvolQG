# Centered jacobian residuals

Centers the log determinants of a set of jacobian matrices describing a
local aspect of shape deformation for a given set of volumes, returning
log determinants of deviations from the mean jacobian (Woods, 2003). The
mean of the log determinants is the log determinant of the Karcher
(log-Euclidean) mean jacobian, so the result is
`logdet(J_i) - mean(logdet(J))`.

## Usage

``` r
Center2MeanJacobianFast(jacobArray)
```

## Arguments

- jacobArray:

  Arrays of Jacobian calculated in the JacobianArray function

## Value

vector of centered log determinants of the jacobians, with mean zero

## References

Woods, Roger P. 2003. “Characterizing Volume and Surface Deformations in
an Atlas Framework: Theory, Applications, and Implementation.”
NeuroImage 18 (3):769-88.

## Author

Guilherme Garcia

Diogo Melo
