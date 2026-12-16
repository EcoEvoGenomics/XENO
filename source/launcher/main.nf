include { asBoolean; asList } from "./library/coerce.nf"
include { PARSE_SAMPLES } from "./workflow/PARSE_SAMPLES.nf"
include { PARSE_REFERENCE_GENOME } from "./workflow/PARSE_REFERENCE_GENOME.nf"
include { TRIM } from "../modules/trim/main.nf"
include { ALIGN } from "../modules/align/main.nf"
include { CALL } from "../modules/call/main.nf"
include { REPORT } from "../modules/report/main.nf"

workflow {

    main:
    def stages = ["trim", "align", "call"]

    def stage = params.stage ?: null
    if (!(stage in stages)) {
        error("Option 'stage' must be one of ${stages.join(', ')}, not '${stage}'.")
    }

    def run_call = stage == "call"
    def run_align = run_call || stage == "align"
    def run_trim = run_align || stage == "trim"

    def gpu_fallback = asBoolean(params.gpu_fallback)
    if (gpu_fallback == null) {
        error("Option 'gpu_fallback' must be true or false, not '${params.gpu_fallback}'.")
    }

    samples = PARSE_SAMPLES(params.reads, params.designations, params.ref_ploidy_file)
    genome = PARSE_REFERENCE_GENOME(params.ref_genome, params.ref_ploidy_file, params.ref_scaffold_prefixes)

    def trimmed = null
    def aligned = null
    def called = null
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
            genome.scaffold_names,
            samples.aligners,
            gpu_fallback,
            asList(params.exclude_flags),
            samples.targets,
            params.random_seed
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
            genome.scaffold_names
        )
        qc_files = qc_files.mix(called.qc_files)
    }
    def reported = REPORT(qc_files, samples.lanes)

    publish:
    trim_reads = run_trim ? trimmed.reads : channel.empty()
    trim_qc = run_trim ? trimmed.qc : channel.empty()
    align_cram = run_align ? aligned.cram : channel.empty()
    align_qc = run_align ? aligned.qc : channel.empty()
    call_vcf = run_call ? called.vcf : channel.empty()
    call_stats = run_call ? called.qc_files : channel.empty()
    report_html = reported.report

}

output {

    trim_reads { path { reads -> "trim/${reads[0]}/${reads[1]}" } }
    trim_qc { path { qc -> "trim/${qc[0]}/${qc[1]}/qc-metrics" } }
    align_cram { path { cram -> "align/${cram[0]}" } }
    align_qc { path { qc -> "align/${qc[0]}/qc-metrics" } }
    call_vcf { path { vcf -> "call/chroms/${vcf[0]}" } }
    call_stats { path "call" }
    report_html { path "report" }

}
