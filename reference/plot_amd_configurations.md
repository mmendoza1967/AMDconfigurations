# Plot configurations together with the AMD curve

Draws, side by side and always together, three synchronised views of the
configurations of one resolution `c`:

1.  the AMD curve with the chosen `c` marked (and the fuzzifier used);

2.  the *Euclidean plane of the prototypes*: observations and prototypes
    projected on the two axes that best separate the prototypes, which
    keeps differences of level ("low / medium / high"); the percentage
    of the between-prototype separation captured by the plane is
    printed;

3.  the *disc of directions*: each observation is reduced to its
    direction from a reference centre (its length is discarded) and
    projected on the same plane, with a ray towards the direction of
    every prototype; the mean fraction of each direction that fits in
    the plane (`r^2`) is printed so that the reader knows how much is
    out of view.

## Usage

``` r
plot_amd_configurations(
  amd_object,
  data,
  c,
  main = NULL,
  palette = NULL,
  point_cex = 0.75,
  max_points = 5000L,
  open_device = FALSE,
  ...
)
```

## Arguments

- amd_object:

  A current `amd_curve` from
  [`compute_amd_curve()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compute_amd_curve.md).

- data:

  The data matrix used to build `amd_object` (all input rows, or only
  the complete rows), with the same variables. Numerical compatibility
  with the stored fit is checked; supply the original matrix in its
  original row order.

- c:

  The explicit number of configurations to display.

- main:

  Optional overall title.

- palette:

  Optional vector of `c` colours.

- point_cex:

  Point size.

- max_points:

  Maximum number of observations drawn (a deterministic subsample is
  used above it; the plane and `r^2` still use all rows).

- open_device:

  Logical; open a new device first.

- ...:

  Currently unused; accepted so that graphical arguments passed through
  [`plot_AMD()`](https://mmendoza1967.github.io/AMDconfigurations/reference/plot_AMD.md)
  or [`plot()`](https://rdrr.io/r/graphics/plot.default.html) do not
  cause an error.

## Value

Invisibly, a list with the geometry used (`c`, `m`, `reference_center`,
`plane_center`, `basis`, `points_2d`, `prototypes_2d`, `directions_2d`,
`prototype_directions_2d`, `cluster`, `between_prototype_energy_pct`,
`mean_direction_r2`).

## How to read the panels

The ordinary plane is like a map: distances and levels are kept. The
disc is like a compass: it ignores how large each value is and shows
*where the response points*. Groups that differ in direction are cleanly
separated on the disc; groups that differ mainly in magnitude (the same
pattern at a higher or lower level) overlap there. That is why the three
panels are always drawn together and the disc is never offered alone.

The plane is always built around the barycentre of the prototypes. For
`c >= 3` it is spanned by the first two singular axes of the prototypes
centred on that barycentre (for `c = 3` it holds 100 percent of their
separation, also when the rows are unit vectors); for `c = 2` it is
spanned by the axis joining the two prototypes and the first principal
direction of the data orthogonal to it. The *reference centre of the
directions* is the origin when every row is already a unit vector and
the barycentre of the prototypes otherwise. The plane and the mean
captured fraction `r^2` are computed from all observations; `max_points`
only limits how many points are drawn. If all prototypes coincide the
separation percentage is undefined (`NA`).

## See also

[`plot_AMD()`](https://mmendoza1967.github.io/AMDconfigurations/reference/plot_AMD.md),
[`assign_configurations()`](https://mmendoza1967.github.io/AMDconfigurations/reference/assign_configurations.md)

## Examples

``` r
set.seed(4)
X <- rbind(matrix(rnorm(90, 0, .6), ncol = 3), matrix(rnorm(90, 4, .6), ncol = 3),
           matrix(rnorm(90, 8, .6), ncol = 3))
curve <- compute_amd_curve(X, its = 2, nin = 2, nsp = 4, seeds = 1:6, verbose = FALSE)
geo <- plot_amd_configurations(curve, X, c = 3)

geo$between_prototype_energy_pct
#> [1] 100
```
