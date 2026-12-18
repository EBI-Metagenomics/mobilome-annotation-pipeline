
# Mobilome Annotation Pipeline (MAP)

Bacteria can acquire genetic material through horizontal gene transfer, allowing them to rapidly adapt to changing environmental conditions. These mobile genetic elements can be classified into three main categories: plasmids, phages, and integrative elements. Plasmids are mostly extrachromosomal; phages can be found extrachromosomal or as temperate phages (prophages); whereas integrons are stably inserted in the chromosome. Autonomous elements are those integrative elements capable of excising themselves from the chromosome and reintegrating elsewhere. They can use a transposase (like insertion sequences and transposons) or an integrase/excisionase (like ICEs and IMEs).

<p align="center" width="100%">
   <img src="media/mges_schema.png" width="100%"/>
</p>

The Mobilome Annotation Pipeline integrates the output of different tools designed for the prediction of plasmids, phages, insertion sequences, integrative mobile genetic elements (ICEs, IMEs), integrons, and non-autonomous mobile genetic elements in prokaryotic genomes and metagenomes. The primary output is a compressed GFF3 file of the mobilome annotation. Since v5, MAP also runs functional annotation subworkflows for antimicrobial resistance (AMR), virulence factors, and biosynthetic gene clusters (BGCs), producing a combined per-protein report.

## Contents

<img src="media/map_logo_v3.png" align="right" width="235" alt="Mobilome Annotation Pipeline logo">

- [Workflow](#wf)
- [Install and dependencies](#install)
- [Usage](#usage)
- [Functional annotation](#functional)
- [Outputs](#out)
- [Tests](#test)
- [License and Attribution](#license)
- [Citation](#cite)

Full documentation: [docs/usage.md](docs/usage.md) · [docs/outputs.md](docs/outputs.md)

<a name="wf"></a>

## Workflow

<p align="center" width="100%">
   <img src="media/map_v5_numbers.png" width="90%"/>
</p>

The pipeline has five main stages:

**1. Preprocessing** — Contigs are filtered by length and renamed to short IDs (`RENAME`). CDS are annotated with [Prodigal](https://github.com/hyattpd/prodigal); tRNAs with [ARAGORN](https://github.com/morloclib/aragorn).

**2. MGE prediction** (parallel) — [geNomad](https://github.com/apcamargo/genomad) (plasmids/phages), ICEfinder2-lite (ICEs/IMEs detection refactored from [ICEfinder2](https://github.com/EBI-Metagenomics/icefinder2/)), [Integron_Finder](https://github.com/gem-pasteur/Integron_Finder) (integrons), [ISEScan](https://github.com/xiezhq/ISEScan) (insertion sequences), and a compositional outlier detection subworkflow (contigs ≥100 kb). [Virify](https://github.com/EBI-Metagenomics/emg-viral-pipeline) results can be ingested (optional input).

**3. Integration** — All predictions are merged into a single `sample_mobilome.gff.gz`. Predictions <500 bp or with no CDS are discarded.

**4. Functional annotation** — Three independent subworkflows annotate virulence factors, antimicrobial resistance genes (ARG) and biosynthetic gene clusters (BGC):
- **PATHOFACT2**: toxin and virulence factor prediction via machine learning ([Pathofact2](https://gitlab.com/uniluxembourg/lcsb/systems-ecology/pathofact2)) and [DIAMOND](https://github.com/bbuchfink/diamond) vs [VFDB](https://www.mgc.ac.cn/VFs/).
- **AMR_ANNOTATION**: antimicrobial resistance gene detection with [AMRFinderPlus](https://github.com/ncbi/amr), [DeepARG](https://github.com/gaarangoa/deeparg), and [RGI](https://github.com/arpcard/rgi) ([CARD](https://card.mcmaster.ca/)).
- **BGC_ANNOTATION**: biosynthetic gene cluster prediction and overlps merging with [SanntiS](https://github.com/Finn-Lab/SanntiS), [GECCO](https://github.com/zellerlab/GECCO), and [antiSMASH](https://github.com/antismash/antismash).

**5. Pathofact2-style report** — Virulence factor and ARG report in the context of BGCs and MGEs.


<a name="install"></a>

## Install and dependencies

The only prerequisites are [Nextflow](https://www.nextflow.io/) >=24.04.0 and a container tool such as [Docker](https://www.docker.com/) or [Singularity](https://docs.sylabs.io/guides/3.5/user-guide/introduction.html).

Download all required databases with:

```bash
nextflow run EBI-Metagenomics/mobilome-annotation-pipeline \
    --download_dbs /path/to/dbs \
    -profile singularity/docker
```

On completion the pipeline prints a ready-to-paste params config block. See [docs/usage.md](docs/usage.md) for the full setup guide including the config snippet and InterProScan notes.

A warning regarding InterProScan and SignalP:

InterProScan (~100 GB) is not included on the donwload dbs subworkflow due to its size. Download it manually following the [InterProScan documentation](https://interproscan-docs.readthedocs.io/en/v5/HowToDownload.html) if you need it. It is only required for SanntiS BGC prediction; the pipeline can run without it.
If you want SignalP results in the Pathofact2 combined report, you can either provide an InterProScan table containing SignalP annotations or add the license and executables to your local InterProScan install as described [here](https://interproscan-docs.readthedocs.io/en/v5/ActivatingLicensedAnalyses.html#signalp).

<a name="usage"></a>

## Usage

Prepare a samplesheet (only `sample` and `assembly` are required):

```csv
sample,assembly,proteins_gff,proteins_faa,virify_gff,interproscan_tsv
sample1,/PATH/assembly.fasta,,,,
sample2,/PATH/assembly.fasta,/PATH/proteins.gff,/PATH/proteins.faa,,/PATH/ips.tsv
```

```bash
nextflow run EBI-Metagenomics/mobilome-annotation-pipeline \
    --input samplesheet.csv \
    -c my_paths.config \
    -profile singularity/docker
```

To run on a laptop or workstation, add the `local` profile (for example `-profile docker,local`). It caps each task at 8 CPUs, 12 GB of memory and 8 h, so tasks that request more than the machine has can still run. Use it for both the database download and the main run.

See [docs/usage.md](docs/usage.md) for the full samplesheet column reference, InterProScan details, skip flags, and mobilome-only mode.

<a name="functional"></a>

## Functional annotation

MAP runs three independent functional annotation subworkflows after mobilome prediction: **PATHOFACT2** (toxins/virulence), **AMR_ANNOTATION** (AMRFinderPlus, DeepARG, RGI), and **BGC_ANNOTATION** (SanntiS, GECCO, antiSMASH). Each tool can be skipped individually.

See [docs/usage.md](docs/usage.md) for skip flags, mobilome-only mode, and annotation manifest reuse.

<a name="out"></a>

## Outputs

Results are written to `--outdir` (default: `results/`). The main outputs are the sample/gff/sample_mobilome.gff.gz and the sample/sample_combined_report.tsv files.
See [docs/outputs.md](docs/outputs.md) for the full directory layout, discarded prediction reasons, GFF feature type definitions, and combined report column reference.

<a name="test"></a>

## Tests

Nextflow integration tests use [nf-test](https://github.com/askimed/nf-test). The full suite takes ~10 minutes.

```bash
cd mobilome-annotation-pipeline/
nf-test test --profile test,singularity
```

Individual test tags: `positive`, `negative`, `pathofact`.

Python unit tests for `bin/` scripts use [pytest](https://pytest.org/):

```bash
task setup-venv   # once
task test
```

## Development Tasks

This project uses [Task](https://taskfile.dev/) and [uv](https://docs.astral.sh/uv/) for development workflow management.

```bash
task setup-venv              # Bootstrap Python virtual environment
task test                    # Run all pytest tests
task test-verbose            # Run pytest with verbose output
task test-coverage           # Run pytest with HTML coverage report
task test-specific -- <pat>  # Run a specific test file or pattern
task clean                   # Remove virtual environment
```

<a name="license"></a>

## License and Attribution

### ICEfinder2 Attribution

This pipeline includes scripts derived from or inspired by ICEfinder2 algorithms and methods. The following scripts contain code adapted from ICEfinder2:

- `bin/ice_boundary_refinement.py` — ICE boundary refinement and direct repeat processing
- `bin/map_tools/icefinder_process.py` — ICE result processing and data formatting
- `bin/prescan_to_fasta.py` — ICE prescanning and candidate detection methods

**ICEfinder2 License**: These algorithms are used under the Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International License (CC BY-NC-SA 4.0).

- Original work: ICEfinder2 (http://creativecommons.org/licenses/by-nc-sa/4.0/)
- Modifications: Licensed under Apache 2.0 by EMBL-EBI

<a name="cite"></a>

## Citation

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).

