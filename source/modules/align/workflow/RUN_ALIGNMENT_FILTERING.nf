include { SAMTOOLS_FILTER_ALIGNMENT } from "../process/samtools.nf"
include { SAMTOOLS_QC_ALIGNMENT } from "../process/samtools.nf"

workflow RUN_ALIGNMENT_FILTERING {

    take:
    alignments
    fasta
    fai
    scaffold_names
    exclude_flags

    main:
    filtered_alignments = SAMTOOLS_FILTER_ALIGNMENT(alignments, fasta, fai, exclude_flags)
    filtered_qc = SAMTOOLS_QC_ALIGNMENT(filtered_alignments, fasta, fai, scaffold_names, "filtered")

    emit:
    cram = filtered_alignments
    qc = filtered_qc.map { id, tsv, flagstat -> tuple(id, [tsv, flagstat]) }
    coverage = filtered_qc.map { id, tsv, _flagstat -> tuple(id, tsv) }

}
