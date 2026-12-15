
# lepto

Author: Miles Roberts

## Inputs

All workflow parameters are in `config/config.yaml`

For population genetic analysis and group-specific k-mer mapping, you also need `config/samples.tsv`

## Workflows

Each workflow described below with its (target rule, snakemake rule file) in parentheses

### group-specific k-mer mapping (`kmc_all`, `kmc.smk`)

**Make sure to update config/samples.tsv**. 

Read pairing doesn't matter for kmer analysis, so you can cat paired-end reads into one fastq.
 
`snakemake --sdm conda kmc_all`

### update with other workflows

## External datasets `resources/`

### pool-seq sample metadata

LeptoGWAStissues
* shared over google drive
* owner: Kathleeen Kay, Yaniv

### Leptosiphon parviflorus assembly

### Leptosiphon parviflorus annotation

### Leptosiphon pool-seq data
