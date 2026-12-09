include { RUN_GENOTYPING } from "./workflow/RUN_GENOTYPING.nf"
include { RUN_VCF_STATS } from "./workflow/RUN_VCF_STATS.nf"
include { BCFTOOLS_NORMALISE_VCF } from "./process/bcftools.nf"
include { BCFTOOLS_REHEADER_VCF } from "./process/bcftools.nf"
include { BCFTOOLS_CONCAT_VCFS } from "./process/bcftools.nf"

workflow CALL {

    take:
    crams
    samples_csv
    fasta
    fai
    ploidy
    scaffold_name
    concatenate_raw_vcf

    main:
    // Sorted by sample: staging order and task hash are deterministic so -resume works
    cram_files = crams
        .toSortedList { a, b -> a[0] <=> b[0] }
        .map { sorted_crams -> sorted_crams.collectMany { cram -> [cram[1], cram[2]] } }

    // To save time, increase parallelisation of genotyping when there are more CRAMs
    def genotyping_window_base_size = 10000000
    def cram_bucketsize = 75
    window_size = crams
        .count()
        .map { cram_count ->
            def cram_bucketcount = (cram_count + cram_bucketsize - 1) / cram_bucketsize
            (genotyping_window_base_size / cram_bucketcount) as Integer
        }

    genotypes = RUN_GENOTYPING(cram_files, samples_csv, ploidy, fasta, fai, scaffold_name, window_size)

    chromosome_vcfs = BCFTOOLS_NORMALISE_VCF(genotypes.vcf, fasta, fai) | BCFTOOLS_REHEADER_VCF
    chromosome_stats = RUN_VCF_STATS(chromosome_vcfs, "genotypes")

    def concatenated_vcf = channel.empty()
    if (concatenate_raw_vcf) {
        concatenated_vcf = BCFTOOLS_CONCAT_VCFS(
            chromosome_vcfs.flatMap { vcf -> [vcf[1], vcf[2]] }.collect(),
            fai,
            scaffold_name,
            "genotypes"
        )
    }

    emit:
    vcf = chromosome_vcfs
    genome_vcf = concatenated_vcf
    qc_files = chromosome_stats.vchk

}
