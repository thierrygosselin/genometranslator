# Write VCF Zarr

Convert the active variants and samples in a SeqArray GDS dataset to a
standards-based VCF Zarr store using the reference `vcf2zarr` converter
from bio2zarr.

## Usage

``` r
write_zarr(
  data,
  filename = NULL,
  path.folder = getwd(),
  variants.chunk.size = NULL,
  samples.chunk.size = NULL,
  parallel.core = NULL,
  zarr.version = 2L,
  local.alleles = FALSE,
  overwrite = FALSE,
  vcf2zarr.path = "vcf2zarr",
  verbose = TRUE
)
```

## Arguments

- data:

  An open SeqArray GDS object or the path to a GDS file. Active sample
  and variant whitelists are respected.

- filename:

  Output store name or path. The conventional `.vcz` extension is added
  when neither `.vcz` nor `.zarr` is present.

- path.folder:

  Output directory used when `filename` is a basename.

- variants.chunk.size:

  Optional positive number of variants per chunk.

- samples.chunk.size:

  Optional positive number of samples per chunk.

- parallel.core:

  Number of worker processes used by `vcf2zarr`. The default uses all
  detected cores except one, or one worker when the available core count
  cannot be determined.

- zarr.version:

  Zarr storage format version, either 2 or 3. Version 2 is the default
  of the current VCF Zarr specification and `vcf2zarr`.

- local.alleles:

  Logical; use local-allele fields to reduce storage.

- overwrite:

  Logical; replace an existing output store after successful creation of
  its replacement.

- vcf2zarr.path:

  Name or path of the `vcf2zarr` executable.

- verbose:

  Logical; display conversion progress.

## Value

Invisibly returns the normalized path to the created VCF Zarr store.

## Details

This function first creates a temporary VCF containing the active GDS
selection, then asks `vcf2zarr convert` to create a VCF Zarr store. The
temporary VCF is removed on exit. No variants or samples are silently
filtered and no missing genotypes are imputed.

Install the external converter from Bioconda, preferably with
`mamba install -n genomics -c conda-forge -c bioconda bio2zarr`; the
equivalent `conda` command is also supported. If Conda-compatible
environments are unavailable, use
`python -m pip install "bio2zarr[vcf]"`. Ensure `vcf2zarr` is on `PATH`,
or supply its full path.

## References

White S, et al. Analysis-ready VCF at Biobank scale using Zarr.
GigaScience. 2025;14:giaf049. doi:10.1093/gigascience/giaf049

## Examples

``` r
if (FALSE) { # \dontrun{
write_zarr("study.gds", filename = "study.vcz")
write_genome("study.gds", output = "zarr", filename = "study.zarr")
} # }
```
