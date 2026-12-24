# Plot an AMD curve

Plots the primary AMD curve returned by
[`compute_amd_curve()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compute_amd_curve.md).
Historical restart summaries remain available as diagnostic
alternatives. With `type = "configurations"` the curve is drawn together
with the prototype plane and the disc of directions of one chosen `c`;
see
[`plot_amd_configurations()`](https://mmendoza1967.github.io/AMDconfigurations/reference/plot_amd_configurations.md)
(the disc is never drawn alone).

## Usage

``` r
plot_AMD(
  amd_object,
  type = c("curve", "mean", "max", "configurations"),
  open_device = FALSE,
  ...,
  data = NULL,
  c = NULL
)
```

## Arguments

- amd_object:

  An object returned by
  [`compute_amd_curve()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compute_amd_curve.md).

- type:

  Curve to plot: `"curve"` (default) uses the minimum-objective
  converged fit at every `c`; `"mean"` and `"max"` show historical
  summaries across all random starts, including nonconverged starts.
  They are retained only for diagnostics and compatibility.
  `"configurations"` draws the three synchronised panels of
  [`plot_amd_configurations()`](https://mmendoza1967.github.io/AMDconfigurations/reference/plot_amd_configurations.md)
  and requires `data` and `c`.

- open_device:

  Logical; open a new graphics device before plotting. The default uses
  the active device, as is conventional for S3 plot methods.

- ...:

  Additional graphical parameters passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).

- data, c:

  Used only by `type = "configurations"`: the data matrix used to build
  the curve and the explicit number of configurations to display.

## Value

Invisibly returns `NULL` (or, for `type = "configurations"`, the
geometry list returned by
[`plot_amd_configurations()`](https://mmendoza1967.github.io/AMDconfigurations/reference/plot_amd_configurations.md)).

## Details

Objects saved by public version 0.1.0 can still be plotted from their
stored `mean` or `max` restart summaries. Because those objects do not
contain the minimum-objective primary curve, the method warns and does
not attempt to reconstruct it.
