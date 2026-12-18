# MAP Usage Guide

## Contents

- [Install and dependencies](#install)
- [Downloading databases](#databases)
- [Samplesheet format](#samplesheet)
- [Running the pipeline](#running)
- [Running on a laptop](#laptop)
- [Functional annotation options](#functional)
- [Annotation manifest (reuse mode)](#manifest)

<a name="install"></a>

## Install and dependencies

The only prerequisites are [Nextflow](https://www.nextflow.io/) >=24.04.0 and a container tool such as [Docker](https://www.docker.com/) or [Singularity](https://docs.sylabs.io/guides/3.5/user-guide/introduction.html).

If this is the first time running Nextflow, refer to [this page](https://www.nextflow.io/index.html#GetStarted).

<a name="databases"></a>

## Downloading databases

Run the pipeline with `--download_dbs` pointing to a target directory:

```bash
nextflow run EBI-Metagenomics/mobilome-annotation-pipeline \
    --download_dbs /path/to/dbs \
    -profile singularity
```

This downloads and sets up all databases in parallel:

| Database | Tool | Purpose |
|---|---|---|
| geNomad v1.9 | geNomad | Plasmid/phage prediction |
| CheckV DB | CheckV | QC of geNomad viral predictions |
| ICEfinder2-lite | ICEfinder2 | ICE/IME prediction |
| PATHOFACT2 models | PATHOFACT2 | Toxin/virulence ML models |
| VFDB (`VFDB_setB_pro.dmnd`) | DIAMOND + PATHOFACT2 | Virulence factor search |
| CDD | local-cd-search | Domain annotation (used when no IPS provided) |
| AMRFinderPlus DB | AMRFinderPlus | AMR gene detection |
| DeepARG DB | DeepARG | AMR gene detection |
| CARD | RGI | AMR gene detection |
| antiSMASH DB | antiSMASH | BGC prediction |

> **InterProScan** (~34 GB) is not included due to its size. Download it manually following the [InterProScan documentation](https://interproscan-docs.readthedocs.io/en/v5/HowToDownload.html) if you need it. It is only required for SanntiS BGC prediction; the pipeline can run without it.
>
> **Download the version that the pipeline uses, 5.76-107.0.** The data paths hold a version for each member database, for example `data/prosite/2025_01`. A different data pack holds other versions, and InterProScan then stops with `Cannot open data/prosite/<version>/prosite_patterns.dat : No such file or directory`. The `--interproscan_db_version` parameter only labels the output; it does not select the container.
>
> ```bash
> wget http://ftp.ebi.ac.uk/pub/databases/interpro/iprscan/5/5.76-107.0/alt/interproscan-data-5.76-107.0.tar.gz
> tar -xzf interproscan-data-5.76-107.0.tar.gz
> ```

On completion, the pipeline prints a ready-to-paste config block with the exact paths for your system. Save it to a file (e.g. `my_paths.config`) and pass it on every run with `-c my_paths.config`:

```nextflow
params {
    // Mobilome
    genomad_db                   = "/path/to/dbs/genomad/genomad_db_v1.9"
    checkv_db                    = "/path/to/dbs/checkV/checkv-db-v1.5"
    icefinder_macsyfinder_models = "/path/to/dbs/icefinder2/icf2_dbs/macsydata"
    icefinder_hmm_models         = "/path/to/dbs/icefinder2/icf2_dbs/icehmm/icescan.hmm"
    icefinder_prokka_uniprot_db  = "/path/to/dbs/icefinder2/icf2_dbs/icefinder_prokka_uniprot"

    // PATHOFACT2
    pathofact_models             = "/path/to/dbs/pathofact"
    virulencefactors_db          = "/path/to/dbs/virulence/VFDB_setB_pro.dmnd"
    ncbi_cdd                     = "/path/to/dbs/localcdsearch/database"

    // AMR
    amrfinderplus_db             = "/path/to/dbs/amrfinderplus/amrfinderdb"
    deeparg_db                   = "/path/to/dbs/deeparg/db"
    rgi_db                       = "/path/to/dbs/rgi/card_database_processed"

    // BGC
    antismash_db                 = "/path/to/dbs/antismash/antismash_db"
    // SanntiS requires InterProScan output (provided via samplesheet or run internally)
}
```

### Database sources

The versions and locations that `--download_dbs` fetches are params with defaults in `nextflow.config`, so moving to a new database release only means overriding them:

| Parameter | Default | Description |
|---|---|---|
| `--genomad_db_version` | `1.9` | geNomad DB version; sets the expected `genomad_db_v<version>.tar.gz` and the output `genomad/genomad_db_v<version>` |
| `--genomad_zenodo_id` | `14886553` | Zenodo record of the geNomad DB |
| `--checkv_db_version` | `1.5` | CheckV DB version. `checkv download_database` picks the release itself, so set this to match the `checkv-db-v<version>` folder it creates; it only sets the printed `checkv_db` path |
| `--icefinder2_db_url` | EBI FTP `icf2_dbs.tar.gz` | ICEfinder2-lite database bundle |
| `--pathofact_zenodo_id` | `18223764` | Zenodo record of the PathoFact2 models |
| `--vfdb_url` | VFDB `VFDB_setB_pro.fas.gz` | VFDB protein FASTA (URL or local path) |

The geNomad Zenodo record holds several files. The database tarball is selected with `--file-index 1` in `conf/download_dbs.config`, so check that index when changing `--genomad_zenodo_id`.

The VFDB server can block automated downloads and send an HTML bot-check page instead of the file. The download then stops with the message that the VFDB file is not gzip. In that case, download [`VFDB_setB_pro.fas.gz`](https://www.mgc.ac.cn/VFs/Down/VFDB_setB_pro.fas.gz) in a web browser, check it with `file VFDB_setB_pro.fas.gz` (it must say `gzip compressed data`), and run again with the local path and `-resume`:

```bash
nextflow run EBI-Metagenomics/mobilome-annotation-pipeline \
    --download_dbs /path/to/dbs \
    --vfdb_url /path/to/VFDB_setB_pro.fas.gz \
    -profile docker \
    -resume
```

<a name="samplesheet"></a>

## Samplesheet format

Prepare a CSV with your input data:

```csv
sample,assembly,proteins_gff,proteins_faa,virify_gff,interproscan_tsv
sample1,/PATH/assembly.fasta,,,,
sample2,/PATH/assembly.fasta,/PATH/proteins.gff,/PATH/proteins.faa,,
sample3,/PATH/assembly.fasta,/PATH/proteins.gff,/PATH/proteins.faa,,/PATH/ips.tsv
```

Only `sample` and `assembly` are required. Optional columns:

| Column | Description |
|---|---|
| `proteins_gff` | Pre-computed CDS annotation GFF (PROKKA or equivalent). If absent, MAP runs Prodigal and fix the protein IDs in the gffg file. |
| `proteins_faa` | Protein FASTA matching `proteins_gff`. |
| `virify_gff` | VIRify ≥3.0.0 output GFF. Prophage predictions are incorporated into the mobilome. |
| `interproscan_tsv` | Pre-computed InterProScan TSV. See below. |

### InterProScan input

MAP uses InterProScan (IPS) for two purposes:

1. **SanntiS BGC prediction** — SanntiS requires IPS output to identify BGCs. If no IPS is available, MAP runs IPS internally.
2. **SignalP annotation in the combined report** — SignalP entries from the IPS TSV are passed directly into the PATHOFACT2 combined report as the `signalP` column. They are not used for MGE prediction.

When MAP runs IPS internally, it uses the following applications:

| Application | Purpose |
|---|---|
| CDD | Conserved domain detection |
| TIGRFAM | TIGR protein family HMMs |
| GENE3D | CATH structural annotation |
| PRINTS | Protein fingerprint motifs |
| PROSITEPATTERNS | PROSITE pattern matches |
| PFAM | Pfam domain annotation |

[SignalP](https://services.healthtech.dtu.dk/services/SignalP-6.0/) is added automatically when `--interpro_licensed_software true` is set (SignalP is a licensed database not distributed with IPS by default).

If you provide a pre-computed `interproscan_tsv` in the samplesheet, MAP skips the internal IPS run entirely and uses your file for both SanntiS and the SignalP column.

<a name="running"></a>

## Running the pipeline

```bash
nextflow run EBI-Metagenomics/mobilome-annotation-pipeline \
    --input samplesheet.csv \
    -c my_paths.config \
    -profile singularity
```

<a name="laptop"></a>

## Running on a laptop

Add the `local` profile, for example `-profile docker,local`. It caps each task at 8 CPUs,
12 GB of memory and 8 h, so tasks that request more than the machine holds can still run.
It also sets `--genomad_splits 8`.

On macOS and Windows, Docker and Podman run inside their own virtual machine. Nextflow
reads the resources of the host, not of that machine, so it can start tasks that the
machine cannot hold. Give the virtual machine at least the memory of the profile in use
(12 GB for `local`), in Docker Desktop under Settings → Resources. A task that asks for
more memory than the machine holds is killed with signal 9. The error names the tool, not
the memory, as in `mmseqs prefilter ... died with <Signals.SIGKILL: 9>`.

`--genomad_splits <n>` splits the geNomad MMseqs2 search into chunks. Each chunk holds
less of the 2.7 GB database in memory, so geNomad runs in less memory but takes longer.
Raise the number when geNomad is killed for lack of memory.

### Apple silicon and other arm64 hosts

Add the `arm` profile as well, for example `-profile docker,local,arm`. Most biocontainers
hold x86-64 images only, which the host runs under emulation. GECCO and MultiQC fail there
with a segmentation fault (exit status 139), because their polars build uses AVX2
instructions that the translation layer does not execute correctly. Rosetta does not avoid
this. The profile gives GECCO and MultiQC native arm64 images instead. Use the profile only
on an arm64 host, because these images cannot run on x86-64.

If another tool fails with status 139, the same cause is likely. Either add a native image
for it to the `arm` profile, or skip that tool with its skip flag.

<a name="functional"></a>

## Functional annotation options

### Mobilome-only mode (v4 behaviour)

The functional annotation subworkflows are enabled by default but can be disabled individually. To run MAP in mobilome-only mode, skip all functional annotation:

```bash
nextflow run EBI-Metagenomics/mobilome-annotation-pipeline \
    --input samplesheet.csv \
    --skip_virulence \
    --skip_amrfinderplus \
    --skip_deeparg \
    --skip_rgi \
    --skip_sanntis \
    --skip_gecco \
    --skip_antismash 
```

### Skip flags

| Parameter | Default | Description |
|---|---|---|
| `--skip_virulence` | `false` | Skip PATHOFACT2 toxin/virulence annotation and VFDB search |
| `--skip_amrfinderplus` | `false` | Skip AMRFinderPlus for antimicrobial resistance prediction |
| `--skip_deeparg` | `false` | Skip DeepARG for antimicrobial resistance prediction |
| `--skip_rgi` | `false` | Skip RGI (CARD) for antimicrobial resistance prediction |
| `--skip_sanntis` | `false` | Skip SanntiS BGC prediction |
| `--skip_gecco` | `false` | Skip GECCO BGC prediction |
| `--skip_antismash` | `false` | Skip antiSMASH BGC prediction |

### DeepARG settings

These have working defaults and only need changing if you use a different DeepARG database or container.

| Parameter | Default | Description |
|---|---|---|
| `--deeparg_model` | `LS` | DeepARG model: `LS` for genes/proteins (what MAP provides), `SS` for short reads |
| `--deeparg_db_version` | `2` | DeepARG database version, recorded in the hAMRonization output |
| `--deeparg_tool_version` | `1.0.4` | DeepARG tool version, recorded in the hAMRonization output |

<a name="manifest"></a>

## Annotation manifest (reuse mode)

When running MAP on assemblies that were previously processed by the following MGnify pipelines: [Genomes Catalogues pipeline](https://github.com/EBI-Metagenomics/genomes-catalogue-pipeline), [Assembly Analysis Pipeline](https://github.com/EBI-Metagenomics/assembly-analysis-pipeline), and [Mettanotator](https://github.com/EBI-Metagenomics/mettannotator); pre-computed annotation outputs (IPS, AMRFinderPlus, antiSMASH, GECCO, SanntiS) can be reused directly to avoid redundant computation.

See [annotation_manifest.md](annotation_manifest.md) for the manifest format and column reference.
