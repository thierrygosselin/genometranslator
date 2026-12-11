# Read a VCF Zarr store

Convert a standards-based VCF Zarr (VCZ) store to a temporary VCF with
`vcztools`, then import it through the validated
[`read_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcf.md)
path. `read_zarr()` is a convenience alias for `read_vcz()`.

## Usage

``` r
read_vcz(
  data,
  strata = NULL,
  filename = NULL,
  vcf.stats = FALSE,
  parallel.core = parallel::detectCores() - 1,
  verbose = TRUE,
  all.sites = NULL,
  vcztools.path = "vcztools",
  ...
)

read_zarr(...)
```

## Arguments

- data:

  Path or supported URL to a VCF Zarr store ending in `.vcz` or `.zarr`.

- strata:

  Optional sample metadata passed to
  [`read_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcf.md).

- filename:

  Optional output GDS filename or prefix passed to
  [`read_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcf.md).

- vcf.stats:

  Logical; generate VCF statistics during import.

- parallel.core:

  Number of processor cores used by the VCF importer.

- verbose:

  Logical; display progress messages.

- all.sites:

  Whether invariant and reference-block records should be retained;
  passed to
  [`read_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcf.md).

- vcztools.path:

  Name or path of the `vcztools` executable.

- ...:

  Additional arguments passed to
  [`read_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcf.md).

## Value

An open SeqArray GDS object returned by
[`read_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcf.md).

## Details

The initial implementation uses `vcztools view` as the reference VCZ
decoder. Its output is written directly to a temporary file rather than
captured in R memory. The temporary VCF is removed on exit. The
resulting GDS contains a `vcz.provenance` node recording the original
store and converter version.

Install `vcztools` inside the activated `genomics` environment. If it is
unavailable from the configured Conda-compatible channels, use the
necessary PyPI fallback: `python -m pip install vcztools`. Start R or
RStudio from that activated environment so the executable is on `PATH`.

This reader accepts VCF Zarr stores, not arbitrary Zarr datasets.

## References

White S, et al. Analysis-ready VCF at Biobank scale using Zarr.
GigaScience. 2025;14:giaf049. doi:10.1093/gigascience/giaf049

## Examples

``` r
if (FALSE) { # \dontrun{
genome <- read_vcz("tuna.vcz", strata = "tuna_strata.tsv")
genome <- read_zarr("tuna.zarr")
genome <- read_genome("tuna.vcz")
} # }
```
