include { FASTP_TRIM_READS } from "./process/fastp.nf"
include { FASTQC_READS as FASTQC_RAW_READS } from "./process/fastqc.nf"
include { FASTQC_READS as FASTQC_TRIMMED_READS } from "./process/fastqc.nf"

workflow TRIM {

    // The emit qc_files is flattened for the report module

    take:
    reads
    trimming_flags_path

    main:
    if (trimming_flags_path == null) { error("Option 'trimming_flags' is unset in options.yaml, but stage 'trim' is enabled.") }
    def trimming_flags = file("${trimming_flags_path}", checkIfExists: true)

    trimmed_reads = FASTP_TRIM_READS(reads, trimming_flags)

    raw_qc = FASTQC_RAW_READS(reads, "raw")
    trimmed_qc = FASTQC_TRIMMED_READS(trimmed_reads, "trimmed")
    qc = raw_qc.mix(trimmed_qc)

    emit:
    reads = trimmed_reads
    qc = qc
    qc_files = qc.flatMap { it -> it[2] } // Key at it[1], file at it[2]

}
