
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

Description: This workflow takes fastq files of sequencing reads, counts all of the k-mers in those read set to create a k-mer set for each read set, then intersects and unions each k-mer set by a grouping variable (e.g. combining all reads from pink plants into a pink pool). The intersection operation finds all k-mers that are **found in all** pools of the grouping variable. The union operation compiles all k-mers found in **any** of the k-mer sets of the group at least once. These intersections and unions then go through a subtraction operation: the intersection minus the union gives only k-mers found in all sets of a group but absent from all sets of another group. The kmers that survive the subtratction operation are given a simple count filter (low copy k-mers are almost all sequencing errors, default: 10) and the k-mers that survive the count filter are mapped back to a reference with `bwa mem`, keeping only exact matches.  

### update with other workflows

## External datasets `resources/`

### pool-seq sample metadata

LeptoGWAStissues
* shared over google drive
* owner: Kathleeen Kay, Yaniv

### Leptosiphon parviflorus assembly

### Leptosiphon parviflorus annotation

### Leptosiphon pool-seq data
