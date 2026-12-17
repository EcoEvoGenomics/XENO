# XENO: Expedient Genotyping for Nonmodel Organisms
## What is XENO?
![A metro diagram of XENO constructed with nf-metro v. 2.1.0](docs/xeno_metro.svg)
XENO is a beginner-friendly genotyping pipeline built for speciation and population genomics. XENO trims raw reads, aligns them to a reference genome, optionally downsamples the alignments to a target depth, calls variants against that same reference, and collects quality control statistics into a single report. The outputs (trimmed reads, alignments, and variant calls) are organised to be passed directly to analysis workflows in XENO's companion repository [RIPLEY](https://github.com/EcoEvoGenomics/RIPLEY). RIPLEY handles variant filtering and common speciation and population genomic analyses.

The Wiki describes XENO in greater detail. There you will also find guides for some specific use-cases or users.

## Installation
### Prerequisites
*In short: Nextflow 25.10.2, Slurm, Apptainer, Internet access.*

XENO is intended to run on a high-performance computing (HPC) system and is built with [Nextflow](https://www.nextflow.io/) version 25.10 (tested with 25.10.2). Earlier versions are not supported. Note that the XENO launcher pins the Nextflow version for you, so Nextflow fetches version 25.10.2 at launch if it is not already present. Out of the box, XENO also depends on the HPC job manager Slurm and the software container system Apptainer. Users familiar with Nextflow may alternatively write a [site configuration](#site-configuration) for another job manager and another Docker-compatible container system, but regrettably we are unable to provide much support for such use cases. Once you have installed Nextflow on an HPC with Slurm and Apptainer, XENO automatically fetches the remaining software requirements. Note that XENO therefore must be run from an environment with internet access.

### Installing XENO
The intended way to "install" XENO is simply to clone this GitHub repository to a suitable location on your HPC environment:
```sh
git clone https://github.com/EcoEvoGenomics/XENO
```
Be mindful that XENO can and often will produce terabytes of working files. It is therefore ill-advised to install XENO to a location with limited storage space and especially to locations where you share limited storage space with others (unless you are certain what you are doing).

### Installing a development version of XENO
While XENO is not in active development for new features, we do strive to maintain it. For instance we try to respond to bug reports and improve robustness to different inputs as more users bring their unique data to XENO. As such, there will on occasion be branches that are more recent than `main`. If you wish to use an in-development version you can obtain a specific branch, e.g. `dev`:
```sh
git clone -b dev https://github.com/EcoEvoGenomics/XENO
```

## Quickstart
### Summary

1. Ensure XENO has direct read-access to your (`fastq.gz`) sequencing files. If they are stored externally, you must usually download them.
2. Ensure XENO has direct read-access to your reference genome files and that the reference files are correctly formatted (see [here](#required-reference-files)).
3. Prepare two input files in comma-separated (`.csv`) format: a reads file listing read files per sample (see [here](#how-to-correctly-format-your-reads-file)) and a designations file giving the sex, the aligner and the target depth of each sample (see [here](#how-to-correctly-format-your-designations-file)).
4. Write a site configuration and an options file and finally launch XENO (see [here](#how-to-launch-xeno)).

### Required reference files
XENO requires three mandatory pieces of reference information. They are:

- A reference genome in uncompressed fasta format (`.fa`, `.fasta`). This must have been separately indexed with `bwa index`, and the index output files (`.amb`, `.ann`, `.bwt`, `.fai`, `.pac`, and `.sa`) must be found at the same path. Please note that the name of every contig (including detached scaffolds) in the reference genome **must** be exclusively alphanumeric. You can easily rename contigs and build the required bwa index with [MORPH](https://github.com/EcoEvoGenomics/MORPH).
- Optionally, a list of prefixes distinguishing scaffolds from chromosomes. Many reference genomes distinguish loosely assembled scaffolds from full chromosomes (e.g. `chr1`, `chr2`, ...) by prefixing their names with different strings. For instance, NCBI reference genomes may prefix chromosomes with "NC" and scaffolds with "NW". Providing the prefixes characteristic of scaffolds (e.g. `[ NW ]`) enables more efficient distribution of genotyping windows, because scaffolds are then genotyped in groups rather than one by one. Omit the option if your reference genome has no unattached scaffolds, and every contig is treated as a chromosome.
- A ploidy file. This file is required to call sex chromosomes, haploid chromosomes, mtDNA, or other non-diploid chromosomes correctly.

Read about ploidy files in the BCFtools documentation: [--ploidy-file](https://samtools.github.io/bcftools/bcftools.html#ploidy). For quick reference, the ploidy file must specify the following information: contig name, start position, end position, sex code, and ploidy. An asterisk (`*`) is a wildcard matching any contig, position, or sex code. The sex codes must correspond to those used in your [designations file](#how-to-correctly-format-your-designations-file). To treat every contig in every sample as diploid:
```
* * * F 2
* * * M 2
```
If the sex chromosomes, e.g. `chrZ` and `chrW`, and the mitochondrial contig `mtDNA` should be handled differently (here for a species with ZW sex determination):
```
chrZ 1 100000000 F 1
chrW 1 100000000 F 1
chrZ 1 100000000 M 2
chrW 1 100000000 M 0
mtDNA 1 100000000 F 1
mtDNA 1 100000000 M 1
* * * F 2
* * * M 2
```
The end positions here are arbitrary. They must be at least as large as the length of the contig, and the contig names must match those in your reference genome exactly.

### How to correctly format your input CSV files
XENO takes two comma-separated input files: a reads file that lists the read files of every sample, and a designations file that gives the sex, the aligner and the target depth of every sample. Every sample listed in one file must appear in the other. **Do not include headers** in either file, and ensure that both files are formatted appropriately: separate values only by commas, add no trailing or leading spaces, and include a newline at the end. You should prepare the files in a raw text editor to avoid unexpected formatting discrepancies from spreadsheet software such as Microsoft Excel or Numbers.

#### Correctly format your reads file
The reads file has one row per pair of forward and reverse read files and three columns:

1. Sample ID. A single text string of *only* alphanumeric characters, e.g. "SAMPLE1" but not "SAMPLE_1" or "SAMPLE.1".
2. Absolute path to the forward read file (R1).
3. Absolute path to the reverse read file (R2).

These inputs must be in the above order from left to right. Give a sample one row per set of read files, repeating its ID on each row. For example:

| Sample ID | Path to R1 FASTQ.GZ file | Path to R2 FASTQ.GZ file |
|------------------|-------------------------|-------------------------|
| PDOM2024IND0001M | /path/to/1M_L001_R1.fastq.gz | /path/to/1M_L001_R2.fastq.gz |
| PDOM2024IND0001M | /path/to/1M_L002_R1.fastq.gz | /path/to/1M_L002_R2.fastq.gz |
| PDOM2024IND0002F | /path/to/2F_R1.fastq.gz | /path/to/2F_R2.fastq.gz |

For samples with multiple rows of read files, XENO assigns lane codes in the order the rows appear: `L001`, `L002`, etc. The lane codes appear in output paths and in the QC report, so **order the rows manually if the lane codes matter**. Note that reordering a sample's rows between runs renames intermediate read files, in which case tasks cached from earlier runs are not reused. Also note that each R1 file may appear only once (to prevent accidental duplication).

#### Correctly format your designations file
The designations file has exactly one row per sample and four columns:

1. Sample ID. The ID must match the ID used for that sample in the reads file.
2. Sample sex. The sex codes (e.g. F, M) are arbitrary and you can specify any number of them, but they must all correspond to the reference ploidy file (see [above](#required-reference-files)). XENO checks this before the run starts, because BCFtools would otherwise silently call an unrecognised sex code at the default ploidy. A sex code given as a whole number is rejected because a whole number would be taken as a literal ploidy (ignoring the ploidy file for that sample). Where the ploidy file gives a sex code of `*`, any sex code is accepted.
3. Aligner. One of `gpu` ([fq2bam](https://docs.nvidia.com/clara/parabricks/tool-reference/tools/fq2bam)), `mem` (bwa mem), or `aln` (bwa aln).
4. Target mean depth for downsampling. A positive nonzero integer or `0` to not downsample.

These inputs must be in the above order from left to right. For example:

| Sample ID | Sex | Aligner | Target depth |
|------------------|---|-----|----|
| PDOM2024IND0001M | M | gpu | 0  |
| PDOM2024IND0002F | F | gpu | 10 |
| PDOM2024IND0003F | F | mem | 10 |

Samples with different aligners are aligned side by side in one run. While `gpu` is the most efficient option, you need [compatible GPUs](https://docs.nvidia.com/clara/parabricks/get-started/installation-requirements#hardware-requirements) to use it. A run that mixes `gpu` with `mem` or `aln` submits tasks under both the `PARABRICKS` and the `BWA` process labels, so your [site configuration](#site-configuration) must give a suitable queue to each label (see [below](#site-configuration)).

A sample failing to align with the `gpu` aligner can be realigned with `mem` instead of ending the run. The fallback is enabled by default and can be turned off with the [`gpu_fallback` option](#setting-xeno-options). Note that a fallback is not cached, so a resumed run will attempt aligning samples that fell back to `mem` with `gpu` again.

> **Warning:** different aligners produce different alignments. Samples aligned with different aligners are therefore not strictly comparable, and genotypes called across such samples may carry aligner-driven artefacts. The `gpu` and `mem` aligners should be comparable.

Note that editing the designations file changes the input to the variant calling stage, too. Editing the aligner column therefore prevents reuse of cached genotyping tasks on a resumed run.

### How to launch XENO
#### The XENO launcher
A XENO invocation requires exactly three ordered arguments:
```sh
./XENO <stage> <options.yaml> <site.config>
```
- `<stage>` is `trim`, `align` or `call`, and selects the last stage to run.
- `<options.yaml>` is a `.yaml` file with the XENO [options](#setting-xeno-options).
- `<site.config>` is a [site configuration](#site-configuration).

All three are mandatory and none has a default. Paths are resolved relative to the directory you launch from, so you may keep your options file and site configuration anywhere. Call `./XENO` with no arguments to list the valid stages; the bundled site configurations are in the `configs/` directory of this repository. Each stage depends on the previous stage(s), so the stage runs the named stage and every stage before it: `align` runs `trim` then `align`, and `call` runs all three. Nextflow will not rerun tasks that were completed, however, so you may safely run XENO in increments by passing a later stage to subsequent runs.

#### Site configuration
The site config tells Nextflow where and how to run tasks. A template for the NRIS Saga HPC is provided in `configs/saga.config`. Copy it and adapt it to your own system, or write a config from scratch. The config sets the executor, the container engine, the ceilings on what a task may request (`resourceLimits`, which also applies to retries), and the job queues for the process labels that need a specific one:
```groovy
process {

  resourceLimits = [ memory: 64.GB, time: 48.h ]

  withLabel: "PARABRICKS" {
    resourceLimits = [ memory: 256.GB, time: 12.h ]
    clusterOptions = "--account=your_account --gpus=1"
    queue = "a100"
  }

  withLabel: "GATK" {
    resourceLimits = [ memory: 64.GB, time: 48.h ]
    queue = "bigmem"
  }

  withLabel: "GATK_SAMTOOLS" {
    resourceLimits = [ memory: 64.GB, time: 48.h ]
    queue = "bigmem"
  }

}
```
Consult the documentation for the HPC you use to select an appropriate queue for each of these labels. The `PARABRICKS` label covers GPU alignment and is required whenever any sample is assigned the `gpu` aligner. Unless you disable the [`gpu_fallback` option](#setting-xeno-options), such a run may also submit tasks under the `BWA`, `GATK` and `GATK_SAMTOOLS` labels, because samples that fail GPU alignment are realigned with bwa mem. Selecting appropriate queues is *especially* salient for the `GATK` and `GATK_SAMTOOLS` labels, whose tasks ask for a large amount of memory per core. The cost of jobs with a high memory allocation could increase drastically on a queue with limited memory - at no benefit to you (or other users of the same HPC). While to some extent we have optimised XENO's resource consumption, XENO does not (and cannot) estimate the monetary cost of a job: your use of paid (and indeed, shared) resources is your own responsibility. The site config is also where you set options such as the maximum number of concurrent tasks. See the [Nextflow documentation](https://docs.seqera.io/nextflow/config) for options.

#### Setting XENO options
You must write an options file with key-value pairs in `.yaml` format:
```yml
option_a: value
option_b: [ first_value, second_value ]
```
The available options are listed below.

| Option | Description | Required |
|--------|-------------|----------|
| `reads` | Path to the [reads file](#how-to-correctly-format-your-reads-file), e.g. `/user/path/reads.csv`. | Yes |
| `designations` | Path to the [designations file](#how-to-correctly-format-your-designations-file), e.g. `/user/path/designations.csv`. | Yes |
| `ref_genome` | Path to the [reference genome](#required-reference-files), e.g. `/user/path/ref/reference_genome.fa`. | Yes |
| `ref_ploidy_file` | Path to the [ploidy file](#required-reference-files), e.g. `/user/path/ref/reference.ploidy`. | Yes |
| `trimming_flags` | Path to a file with fastp read trimming flags, e.g. `/user/path/trim.txt`. | Yes |
| `ref_scaffold_prefixes` | List of [prefixes](#required-reference-files) marking unattached scaffolds, e.g. `[ NW ]`. Scaffolds are genotyped in groups; every other contig is genotyped as a chromosome. Omitted, every contig is a chromosome. | No |
| `exclude_flags` | List of read [flags](https://www.htslib.org/doc/samtools-flags.html) to exclude from alignments, e.g. `[ DUP ]` or `[ DUP, UNMAP ]`. A single numeric value, e.g. `[ 1024 ]`, may be given instead of names. Omitted, no reads are excluded: `[ DUP ]` is recommended. | No |
| `random_seed` | Positive integer for seeding random processes. Currently required only if the designations file gives a target depth above `0` for at least one sample. | Conditional |
| `gpu_fallback` | `true` or `false`. Whether a sample designated the `gpu` [aligner](#correctly-format-your-designations-file) is realigned with `mem` if its GPU alignment fails, rather than ending the run. Default `true` if omitted. | No |

The file path passed to `trimming_flags` is to a plain .txt file with one fastp flag per line. The flags are passed verbatim to fastp. The settings below are a sensible starting point, and you may adjust them or add other [fastp flags](https://github.com/OpenGene/fastp#filtering):

```
--qualified_quality_phred 20
--unqualified_percent_limit 40
--average_qual 20
--length_required 50
--length_limit 0
--complexity_threshold 30
--cut_window_size 1
--cut_mean_quality 20
--cut_front
--cut_tail
```

#### XENO outputs
Results are published to `output/` in the XENO repository:

| Path | Contents |
|------|----------|
| `output/trim/<SAMPLE>/<LANE>/` | Trimmed read files. |
| `output/trim/<SAMPLE>/<LANE>/qc-metrics/` | FastQC reports for raw and trimmed reads. |
| `output/align/<SAMPLE>/` | Filtered alignment (`.cram`) and its index, optionally downsampled. |
| `output/align/<SAMPLE>/qc-metrics/` | Alignment statistics and duplicate metrics. |
| `output/call/chroms/<CONTIG>/` | Per-contig variant calls (`.vcf.gz`) and their indices. |
| `output/call/` | Variant statistics. |
| `output/report/` | MultiQC quality control report. |
| `output/run.html` | Nextflow execution report for the run. |

The published variant calls include every callable position. Invariant sites are retained deliberately: you can filter the variants with [RIPLEY](https://github.com/EcoEvoGenomics/RIPLEY) downstream. Bi- and multiallelic SNPs are both included, as are short indels. Because invariant sites and indels are published together, the same base may be described by more than one record. XENO asserts the variant type contents of each contig during normalisation and ends the run if any contig contains a record that is not an invariant site, a SNP, or an indel — including spanning-deletion (`*`) alleles, symbolic alleles, and multi-nucleotide or complex substitutions.

#### Launching XENO on a screen terminal
The most robust way to launch XENO is directly from the terminal. First load the required dependencies: the exact commands depend on your HPC, so consult your HPC documentation to get information about available modules and how to activate them. Usually this should look similar to:
```sh
module load Nextflow-25.10.2
```
Then navigate to the XENO repository and invoke e.g.:
```sh
./XENO call your_options.yaml your_site.config
```
However, XENO should not usually be launched from a regular terminal window, because processes in a regular terminal window are interrupted when you exit. We recommend you use a screen terminal. If you are unfamiliar, the following is a brief introduction. Screen terminals, unlike regular terminal sessions, persist indefinitely in the background after you open them. You open a screen terminal with:
```sh
screen
```
You may "detach" (close without terminating) the screen terminal by simultaneously holding the keys Ctrl + A, then the key D on your keyboard. Then, to resume the screen session, use:
```sh
screen -r
```
If you have multiple active screen terminals, you can use the following command to list them:
```sh
screen -list
```
Then, to resume a specific screen:
```sh
screen -r session-id-here
```
Either way, on the screen terminal you can monitor Nextflow in real-time as it launches compute jobs. The individual Slurm tasks are visible through `squeue --me`. The queue is accessible from any terminal. No heavy computation is performed on the screen terminal, which primarily handles software downloads and monitors the compute jobs.

#### Resuming XENO
It is not entirely unusual for HPC jobs to stop prematurely - perhaps because your compute allocation was depleted, because you accidentally cancelled a job, or for altogether enigmatic and irreproducible reasons. Thankfully, Nextflow caches progress (in a subdirectory called `/work`) so that XENO can resume in the event of an untimely stop. Simply ensure all XENO jobs were cancelled, then relaunch. Of course, XENO most often stops in the event of (user) error. XENO is most prone to errors caused by faulty read files for individual samples. If this befalls you, you may simply remove the offending sample from both the reads file and the designations file, then relaunch XENO. We are unable to troubleshoot read files for you, but if XENO persistently exits with an error for another reason, feel free to post a GitHub Issue. Please describe the error in sufficient detail to reproduce it.

## How to cite XENO
Thank you for using XENO. If you wish to cite XENO, you should first cite the third-party software XENO uses. Below is an exhaustive list: please take care to cite appropriately to your own use-case.

### Citing third-party software
- Data flow management: [Nextflow v. 25.10.2](https://doi.org/10.1038/nbt.3820)
- Read trimming: [fastp v. 0.24.0](https://doi.org/10.1002/imt2.70078); [FastQC v. 0.12.1](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
- Alignment ("gpu" option): [Parabricks v. 4.5.0-1](https://doi.org/10.1101/2025.07.23.666378); [SAMtools v. 1.17](https://doi.org/10.1093/gigascience/giab008)
- Alignment ("[mem](https://doi.org/10.48550/arXiv.1303.3997)" and "[aln](https://pubmed.ncbi.nlm.nih.gov/19451168/)" option): [bwa v. 0.7.17](https://doi.org/10.48550/arXiv.1303.3997); [SAMtools v. 1.17](https://doi.org/10.1093/gigascience/giab008); [GATK4 v. 4.6.2.0](https://www.oreilly.com/library/view/genomics-in-the/9781491975183/)
- Variant calling: [BEDtools 2.30.0](https://doi.org/10.1093/bioinformatics/btq033); [BCFtools 1.17](https://doi.org/10.1093/gigascience/giab008)
- Quality control report: [MultiQC v. 1.28](http://dx.doi.org/10.1093/bioinformatics/btw354)

### Citing XENO
We plan to provide a citeable persistent identifier for XENO later. For the time being, you are welcome to cite this GitHub repository.

______
XENO v. 5.0.0 | 2026 | Erik Sandertun Røed & Mark Ravinet | https://github.com/EcoEvoGenomics/XENO 
