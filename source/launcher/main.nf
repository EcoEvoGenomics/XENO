include { PARSE_SAMPLES } from "./workflow/PARSE_SAMPLES.nf"
include { PARSE_REFERENCE_GENOME } from "./workflow/PARSE_REFERENCE_GENOME.nf"
include { TRIM } from "../modules/trim/main.nf"
include { ALIGN } from "../modules/align/main.nf"
include { CALL } from "../modules/call/main.nf"
include { REPORT } from "../modules/report/main.nf"

workflow {

    main:
    def run_trim = params.trim ?: false
    def run_align = params.align ?: false
    def run_call = params.call ?: false
    def run_report = params.report ?: false

    // Stages hand their results on in memory, so each stage needs the one before it
    if (!(run_trim || run_align || run_call || run_report)) {
        error("No stages are enabled in options.yaml: set at least one of trim, align, call, report to true.")
    }
    if (run_align && !run_trim) {
        error("Stage 'align' needs stage 'trim', which is disabled in options.yaml.")
    }
    if (run_call && !run_align) {
        error("Stage 'call' needs stage 'align', which is disabled in options.yaml.")
    }
    if (run_report && !(run_trim || run_align || run_call)) {
        error("Stage 'report' needs at least one of trim, align, call, which are all disabled in options.yaml.")
    }

    samples = PARSE_SAMPLES(params.samples)
    genome = PARSE_REFERENCE_GENOME(params.ref_genome, params.ref_ploidy_file, params.ref_scaffold_name)

    def trimmed = null
    def aligned = null
    def called = null
    def reported = null
    def qc_files = channel.empty()

    if (run_trim) {
        trimmed = TRIM(samples.reads, params.trimming_flags)
        qc_files = qc_files.mix(trimmed.qc_files)
    }
    if (run_align) {
        aligned = ALIGN(
            trimmed.reads,
            genome.fasta,
            genome.fai,
            genome.indices,
            params.ref_scaffold_name,
            params.aligner,
            params.exclude_flags
        )
        qc_files = qc_files.mix(aligned.qc_files)
    }
    if (run_call) {
        called = CALL(
            aligned.cram,
            samples.csv,
            genome.fasta,
            genome.fai,
            genome.ploidy,
            params.ref_scaffold_name,
            params.concatenate_raw_vcf ?: false
        )
        qc_files = qc_files.mix(called.qc_files)
    }
    if (run_report) {
        reported = REPORT(qc_files)
    }

    publish:
    trim_reads = run_trim ? trimmed.reads : channel.empty()
    trim_qc = run_trim ? trimmed.qc : channel.empty()
    align_cram = run_align ? aligned.cram : channel.empty()
    align_qc = run_align ? aligned.qc : channel.empty()
    call_vcf = run_call ? called.vcf : channel.empty()
    call_stats = run_call ? called.qc_files : channel.empty()
    call_genome_vcf = run_call ? called.genome_vcf : channel.empty()
    report_html = run_report ? reported.report : channel.empty()

}

output {

    trim_reads { path { reads -> "trim/${reads[0]}/${reads[1]}" } }
    trim_qc { path { qc -> "trim/${qc[0]}/${qc[1]}/qc-metrics" } }
    align_cram { path { cram -> "align/${cram[0]}" } }
    align_qc { path { qc -> "align/${qc[0]}/qc-metrics" } }
    call_vcf { path { vcf -> "call/chroms/${vcf[0]}" } }
    call_stats { path "call" }
    call_genome_vcf { path "call" }
    report_html { path "report" }

}
