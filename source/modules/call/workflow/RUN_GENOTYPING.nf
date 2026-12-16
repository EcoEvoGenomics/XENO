include { BEDTOOLS_DEFINE_WINDOWS } from "../process/bedtools.nf"
include { BCFTOOLS_GENOTYPE_WINDOW } from "../process/bcftools.nf"
include { BCFTOOLS_CONCAT_WINDOWS } from "../process/bcftools.nf"
include { BCFTOOLS_DISCARD_INDELS } from "../process/bcftools.nf"
include { BCFTOOLS_NORMALISE_VCF } from "../process/bcftools.nf"

workflow RUN_GENOTYPING {

    take:
    cram_files
    samples_csv
    ploidy
    fasta
    fai
    scaffold_names
    window_size

    main:
    genome_windows = BEDTOOLS_DEFINE_WINDOWS(fai, window_size, scaffold_names)
    window_list = genome_windows.windows.map { path -> file(path.toString()) }.readLines()

    window_vcfs = BCFTOOLS_GENOTYPE_WINDOW(
        cram_files,
        samples_csv,
        ploidy,
        fasta,
        fai,
        genome_windows.windows_dir,
        window_list
    )

    // Windows carry their chromosome before the first colon
    concatenated_vcfs = window_vcfs
        .map { window_vcf ->
            def key = window_vcf.baseName.toString().tokenize(":").get(0)
            tuple(key, window_vcf)
        }
        .groupTuple(by: 0, sort: true)
        | BCFTOOLS_CONCAT_WINDOWS

    concatenated_snp_vcfs = BCFTOOLS_DISCARD_INDELS(concatenated_vcfs)
    chromosome_vcfs = BCFTOOLS_NORMALISE_VCF(concatenated_snp_vcfs, fasta, fai)

    emit:
    vcf = chromosome_vcfs

}
