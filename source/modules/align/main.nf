include { RUN_READ_ALIGNMENT } from "./workflow/RUN_READ_ALIGNMENT.nf"
include { RUN_ALIGNMENT_FILTERING } from "./workflow/RUN_ALIGNMENT_FILTERING.nf"

workflow ALIGN {

    // The emit qc_files is flattened for the report module

    take:
    reads
    fasta
    fai
    indices
    scaffold_names
    aligners
    exclude_flags

    main:
    def numeric_flags = exclude_flags.findAll { flag -> flag.toString().isInteger() }
    if (numeric_flags && numeric_flags.size() != exclude_flags.size()) {
        error("Option 'exclude_flags' must hold either flag names or one numeric value, not both: ${exclude_flags.join(', ')}.")
    }
    if (numeric_flags.size() > 1) {
        error("Option 'exclude_flags' takes one numeric value at most, but has ${numeric_flags.size()}: ${exclude_flags.join(', ')}.")
    }

    aligned = RUN_READ_ALIGNMENT(reads, fasta, fai, indices, scaffold_names, aligners)
    filtered = RUN_ALIGNMENT_FILTERING(aligned.cram, fasta, fai, scaffold_names, exclude_flags)

    qc = aligned.qc.mix(filtered.qc)

    emit:
    cram = filtered.cram
    qc = qc
    qc_files = qc.flatMap { it -> it[1] }

}
