include { SAMTOOLS_QC_ALIGNMENT as SAMTOOLS_QC_UNFILTERED } from "../process/samtools.nf"
include { SAMTOOLS_QC_ALIGNMENT as SAMTOOLS_QC_FILTERED } from "../process/samtools.nf"

workflow RUN_ALIGNMENT_QC {

    take:
    unfiltered_alignments
    filtered_alignments
    fasta
    fai
    scaffold_names

    main:
    unfiltered_qc = SAMTOOLS_QC_UNFILTERED(unfiltered_alignments, fasta, fai, scaffold_names, "unfiltered")
    filtered_qc = SAMTOOLS_QC_FILTERED(filtered_alignments, fasta, fai, scaffold_names, "filtered")

    emit:
    qc = unfiltered_qc.mix(filtered_qc)

}
