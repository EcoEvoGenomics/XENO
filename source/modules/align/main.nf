include { RUN_READ_ALIGNMENT } from "./workflow/RUN_READ_ALIGNMENT.nf"
include { RUN_ALIGNMENT_QC } from "./workflow/RUN_ALIGNMENT_QC.nf"
include { SAMTOOLS_FILTER_ALIGNMENT } from "./process/samtools.nf"

workflow ALIGN {

    // The emit qc_files is flattened for the report module

    take:
    reads
    fasta
    fai
    indices
    scaffold_names
    aligner
    exclude_flags

    main:
    def permitted_aligners = ["gpu", "mem", "aln"]

    if (!permitted_aligners.contains(aligner)) {
        error("Option 'aligner' must be one of ${permitted_aligners.join(', ')}, but is '${aligner}'.")
    }

    def numeric_flags = exclude_flags.findAll { flag -> flag.toString().isInteger() }
    if (numeric_flags && numeric_flags.size() != exclude_flags.size()) {
        error("Option 'exclude_flags' must hold either flag names or one numeric value, not both: ${exclude_flags.join(', ')}.")
    }
    if (numeric_flags.size() > 1) {
        error("Option 'exclude_flags' takes one numeric value at most, but has ${numeric_flags.size()}: ${exclude_flags.join(', ')}.")
    }

    unfiltered_alignments = RUN_READ_ALIGNMENT(reads, fasta, indices, aligner)
    filtered_alignments = SAMTOOLS_FILTER_ALIGNMENT(unfiltered_alignments.cram, fasta, fai, exclude_flags)
    alignment_qc = RUN_ALIGNMENT_QC(unfiltered_alignments.cram, filtered_alignments, fasta, fai, scaffold_names)

    qc = unfiltered_alignments.qc.mix(alignment_qc.qc)

    emit:
    cram = filtered_alignments
    qc = qc
    qc_files = qc.flatMap { it -> it[1] }

}
