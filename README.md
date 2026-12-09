# XENO: Expedient Genotyping for Nonmodel Organisms

## What is XENO?
XENO is a beginner-friendly genotyping pipeline built for evolutionary and ecological genomics. XENO runs in four stages: `trim` trims raw reads, `align` aligns them to a reference genome, `call` calls variants against that same reference, and `report` collects quality control statistics into a single report. The stages run end-to-end in one invocation, and later stages can be switched off. XENO outputs trimmed read files, alignments, and variant call files plus quality control statistics. The outputs are designed to be passed directly to analysis workflows in XENO's companion repository [RIPLEY](https://github.com/EcoEvoGenomics/RIPLEY). RIPLEY handles variant filtering and common population genomic analyses.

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
3. Prepare an input file with sample information in comma-separated (`.csv`) format (see [here](#how-to-correctly-format-your-input-csv-file)).
4. Adjust options as necessary and finally launch XENO (see [here](#how-to-launch-xeno)).

### Required reference files
XENO requires three mandatory pieces of reference information. They are:

- A reference genome in uncompressed fasta format (`.fa`, `.fasta`). This must have been separately indexed with `bwa index`, and the index output files (`.amb`, `.ann`, `.bwt`, `.fai`, `.pac`, and `.sa`) must be found at the same path. Please note that the name of every contig (including detached scaffolds) in the reference genome **must** be exclusively alphanumeric. You can easily rename contigs and build the required bwa index with [MORPH](https://github.com/EcoEvoGenomics/MORPH).
- A prefix (as a text string) to distinguish scaffolds from contigs. Many reference genomes distinguish loosely assembled scaffolds from full contigs (e.g. `chr1`, `chr2`, ...) by prefixing their names with different strings. For instance, NCBI reference genomes may prefix contigs with "NC" and scaffolds with "NW". If applicable, you should provide the prefix characteristic of scaffolds (e.g. `NW`) to enable more efficient distribution of genotyping windows. If not applicable, you may provide an arbitrary string that matches no contig.
- A ploidy file. This file is required to call sex chromosomes, haploid chromosomes, mtDNA, or other non-diploid chromosomes correctly.

Read about ploidy files in the BCFtools documentation: [--ploidy-file](https://samtools.github.io/bcftools/bcftools.html#ploidy). For quick reference, the ploidy file must specify the following information: contig name, start position, end position, sex code, and ploidy. An asterisk (`*`) is a wildcard matching any contig, position, or sex code. The sex codes must correspond to those used in your [input CSV file](#how-to-correctly-format-your-input-csv-file). To treat every contig in every sample as diploid:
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

### How to correctly format your input CSV file
For each sample you wish to genotype, XENO requires five inputs. You must provide the inputs in a comma-separated file (`.csv`) with one row per pair of forward and reverse read files and five columns:

1. Sample ID. A single text string of *only* alphanumeric characters, e.g. "SAMPLE1" but not "SAMPLE_1" or "SAMPLE.1".
2. Sample sex. The sex codes (e.g. F, M) are arbitrary and you can specify any number of them, but they must all correspond to the reference ploidy file (see [above](#required-reference-files)).
3. Lane code to distinguish reads from the same sample from different sequencing lanes. Use the format "LXXX" where "XXX" is a number with leading zeroes (e.g. L001). If you have only one set of files per sample, use only "L001". If you have more sets of file per sample, separate them on different rows with increasing lane codes. In *principle* the format (LXXX) is arbitrary, but the QC report will only be organised correctly when this format is adhered to.
4. Absolute path to the forward read file (R1).
5. Absolute path to the reverse read file (R2).

These inputs must be in the above order from left to right. For example:

| Sample ID | Sex | Lane | Path to R1 FASTQ.GZ file | Path to R2 FASTQ.GZ file |
|------------------|---|------|-------------------------|-------------------------|
| PDOM2024IND0001M | M | L001 | /path/to/1M_L001_R1.fastq.gz | /path/to/1M_L001_R2.fastq.gz |
| PDOM2024IND0001M | M | L002 | /path/to/1M_L002_R1.fastq.gz | /path/to/1M_L002_R2.fastq.gz |
| PDOM2024IND0002F | F | L001 | /path/to/2F_R1.fastq.gz | /path/to/2F_R2.fastq.gz |

**Do not include headers** and ensure that the file corresponds to regular CSV conventions: separate values only by commas, add no trailing or leading spaces, and include a newline at the end. You should prepare the CSV in a raw text editor to avoid unexpected formatting discrepancies from spreadsheet software such as Microsoft Excel or Numbers.

### How to launch XENO
#### The XENO launcher
A XENO invocation requires exactly two ordered arguments:
```sh
./XENO <options.yaml> <site.config>
```
- `<options.yaml>` is a `.yaml` file with the XENO [options](#setting-xeno-options).
- `<site.config>` is a [site configuration](#site-configuration).

Both are mandatory and neither has a default. Paths are resolved relative to the directory you launch from, so you may keep your options file and site configuration anywhere. Call `./XENO` with no arguments to list the bundled site configurations.

#### Site configuration
The site config tells Nextflow where and how to run tasks. A template for the NRIS Saga HPC is provided in `configs/saga.config`. Copy it and adapt it to your own system, or write a config from scratch. The config sets the executor, the container engine, and the job queues for the process labels that need a specific one:
```groovy
process {

  withLabel: "PARABRICKS" {
    clusterOptions = "--account=your_account --gpus=1"
    queue = "a100"
  }

  withLabel: "GATK" {
    queue = "bigmem"
  }

  withLabel: "GATK_SAMTOOLS" {
    queue = "bigmem"
  }

}
```
Consult the documentation for the HPC you use to select an appropriate queue for each of these labels. This is *especially* salient for the `GATK` and `GATK_SAMTOOLS` labels, whose tasks ask for a large amount of memory per core. The cost of jobs with a high memory allocation could increase drastically on a queue with limited memory - at no benefit to you (or other users of the same HPC). While to some extent we have optimised XENO's resource consumption, XENO does not (and cannot) estimate the monetary cost of a job: your use of paid (and indeed, shared) resources is your own responsibility. The site config is also where you set options such as the maximum number of concurrent tasks. See the [Nextflow documentation](https://docs.seqera.io/nextflow/config) for options.

#### Setting XENO options
XENO has user-configurable options. These options are read from `options.yaml`, which you must configure before launching XENO. The available options are:

| Option | Description | Example | Default |
|--------|-------------|---------|---------|
| `samples` | Path to sample CSV file. | `/user/path/samples.csv` | |
| `trim` | Run read trimming stage? | `true` | `true` |
| `align` | Run alignment stage? Requires `trim`. | `true` | `true` |
| `call` | Run variant calling stage? Requires `align`. | `true` | `true` |
| `report` | Run quality control report stage? Requires at least one other stage. | `true` | `true` |
| `ref_genome` | Path to [reference genome](#required-reference-files). | `/user/path/ref/reference_genome.fa` | |
| `ref_scaffold_name` | [Prefix](#required-reference-files) characteristic of scaffolds in reference genome. | `NW_` | |
| `ref_ploidy_file` | Path to [ploidy file](#required-reference-files). | `/user/path/ref/reference.ploidy` | |
| `trimming_flags` | Path to a file with fastp read trimming flags. | `/user/path/trim.txt`| |
| `aligner` | Align with `gpu` ([fq2bam](https://docs.nvidia.com/clara/parabricks/tool-reference/tools/fq2bam)), `mem` (bwa mem), or `aln` (bwa aln)? While `gpu` is most efficient, you need [compatible GPUs](https://docs.nvidia.com/clara/parabricks/get-started/installation-requirements#hardware-requirements) to use it.  | `mem` | `gpu` |
| `exclude_flags` | Exclude reads with this/these flag(s) from alignments. See options [here](https://www.htslib.org/doc/samtools-flags.html). | `DUP,UNMAP` | `0x400` |
| `concatenate_raw_vcf` | If `false`, only output variants in per-chromosome files. If `true`, also create whole-genome VCF of raw variants. | `true` | `false` |

Each stage hands its results to the next in memory, so a stage cannot read the published output of a previous run: `align` requires `trim`, `call` requires `align`, and `report` requires at least one of the three. XENO stops with an error if the enabled stages do not satisfy this. Nextflow will not rerun tasks that were completed, however, so you may safely run XENO in increments by adding stages to subsequent runs.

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
| `output/align/<SAMPLE>/` | Filtered alignment (`.cram`) and its index. |
| `output/align/<SAMPLE>/qc-metrics/` | Alignment statistics and duplicate metrics. |
| `output/call/chroms/<CONTIG>/` | Per-contig variant calls (`.vcf.gz`) and their indices. |
| `output/call/` | Variant statistics, and the whole-genome VCF if `concatenate_raw_vcf` is `true`. |
| `output/report/` | MultiQC quality control report. |
| `output/run.html` | Nextflow execution report for the run. |

#### Launching XENO on a screen terminal
The most robust way to launch XENO is directly from the terminal. First load the required dependencies: the exact commands depend on your HPC, so consult your HPC documentation to get information about available modules and how to activate Conda. Usually this should look similar to:
```sh
module load Nextflow-25.10.2
```
Then navigate to the XENO repository and call:
```sh
./XENO options.yaml configs/saga.config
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
Alternatively, you may prepare a script with the necessary commands and run it directly from the screen terminal:
```sh
bash your_launch_script.sh
```
Either way, on the screen terminal you can monitor Nextflow in real-time as it launches compute jobs. The individual Slurm tasks are visible through `squeue --me`. The queue is accessible from any terminal. No heavy computation is performed on the screen terminal, which primarily handles software downloads and monitors the compute jobs.

#### Resuming XENO
It is not entirely unusual for HPC jobs to stop prematurely - perhaps because your compute allocation was depleted, because you accidentally cancelled a job, or for altogether enigmatic and irreproducible reasons. Thankfully, Nextflow caches progress (in a subdirectory called `/work`) so that XENO can resume in the event of an untimely stop. Simply ensure all XENO jobs were cancelled, then relaunch. Of course, XENO most often stops in the event of (user) error. XENO is most prone to errors caused by faulty read files for individual samples. If this befalls you, you may simply remove the offending sample from the input CSV and relaunch XENO. We are unable to troubleshoot read files for you, but if XENO persistently exits with an error for another reason, feel free to post a GitHub Issue. Please describe the error in sufficient detail to reproduce it.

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
XENO v. 4.1.0 | 2026 | Erik Sandertun Røed & Mark Ravinet | https://github.com/EcoEvoGenomics/XENO 
