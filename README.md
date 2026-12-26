# gwflow-hmftools-purple

Fit tumor purity, ploidy, and copy numbers for a matched GRCh38 tumor and
normal pair with [PURPLE 4.4](https://github.com/hartwigmedical/hmftools/blob/purple-v4.4/purple/README.md).
Use AMBER and COBALT profiles alone, or supply `variants=PurpleVariants(...)`
for variant-assisted fitting and driver analysis. Profile-only fits omit charts.

Pass the somatic and germline PAVE outputs, ESVEE outputs, driver panel TSV,
and somatic and germline hotspot VCFs as shown in the [example](example/workflow.py).
The task tracks each VCF and Tabix index. In addition to the four profile
outputs, it retains `somatic_drivers`, `germline_drivers`, and four pairs
of VCFs and indexes. Use the keys `somatic_vcf`, `germline_vcf`,
`somatic_sv_vcf`, and `germline_sv_vcf`, replacing `_vcf` with `_tbi`
for indexes. Existing profile-only calls work unchanged.

Variant-assisted fits also retain `purple_segments` for the LINX visualizer,
`chromosome_arm_copy_numbers`,
`germline_amp_del`, and eight PNG files under `plot/` for ORANGE.
Use the keys `plot_circos`, `plot_input`, `plot_copy_number`, `plot_minor_allele`,
`plot_purity_range`, `plot_clonality`, `plot_rainfall`, and `plot_variant_copy_number`.
The runtime provides Circos and R.

## Register a fit

Supply distinct sample names matching the two profiles. Pass the named
outputs of your AMBER and COBALT Tasks or mappings of file paths as in the
[standalone example](example/workflow.py). Use the same indexed FASTA,
sequence dictionary, GC profile, and GRCh38 HMF Ensembl cache for the pair.

```python
from gwflow_hmftools_purple import PurpleReference, purple

fit = gwf.task(
    purple(
        tumor="T", normal="N",
        amber=frequencies.outputs,
        cobalt=depth.outputs,
        fasta="ref.fa", fai="ref.fa.fai", sequence_dict="ref.dict",
        gc_profile="gc.cnp",
        reference=PurpleReference("ensembl_gene_data.csv", "ensembl_trans_exon_data.csv"),
        resources={"cores": 4, "memory": "8g", "walltime": "01:00:00"},
        image="/shared/purple.sif",
    ),
    key="pair",
)
```

| Input | Required keys |
| --- | --- |
| AMBER | `b_allele_frequencies` (gzipped TSV), `tumor_segments` (PCF), `quality_control` |
| COBALT | `read_depth_ratios` (gzipped TSV), `tumor_segments` (PCF), `normal_segments` (PCF) |

Use `fit.outputs["purity"]` for the fit table including ploidy. Inspect
`purple_qc` before using the results. The `somatic_copy_numbers` and
`gene_copy_numbers` tables report segment and gene estimates, respectively.
All exposed outputs survive cleanup.

Set cores, memory, and walltime for each pair. The Task passes the core
count to PURPLE and reserves three quarters of the memory for the Java
heap. Slurm users can also specify account and queue. Development builds
require an absolute path to the SIF. Release builds can use the published
image by digest when you omit `image`.

## Build and validate

Use native x86-64 Linux, Apptainer with local build privileges, Conda with
conda-build, Python 3.12, bgzip, and tabix. The [runtime lock](images/runtime/envs/runtime/conda-linux-64.lock)
pins Java 17 and Bioconda `hmftools-purple=4.4=hdfd78af_1`.

```bash
scratch=$(mktemp -d)
GITHUB_SHA=$(git rev-parse HEAD) python scripts/runtime_image.py ci "$scratch/image"
bash scripts/build-package.sh "$scratch/package"
bash scripts/validate-package.sh "$scratch"/package/*.conda \
  "$scratch/image/runtime.sif" "$scratch/test" 1.2.1
```

With the package installed and local gwflow workers running in the example
directory, run the artificial chromosome 21 pair once in a clean directory.

```bash
cd example
export PURPLE_SIF="$scratch/image/runtime.sif"
python prepare.py
gwflow config set backend local
gwflow run purple__example
gwflow wait purple__example --interval 2
cat results/purple__example/T.purple.qc
gwflow clean purple__example --delete
gwflow run purple__example
```

The [fixture](example/prepare.py) generates an artificial reference, a
depth and allele-balance shift, and invented annotations. Use it only to
test software behavior. Scientific concordance with a full variant-assisted
analysis has not been evaluated. See [the release guide](docs/releasing.md)
for image verification and publication.
