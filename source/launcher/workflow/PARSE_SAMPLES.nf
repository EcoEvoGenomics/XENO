include { alphanumericIssue; alignerIssue; sexIssue; targetDepthIssue } from "../library/issues.nf"

workflow PARSE_SAMPLES {

    // CSV, aligner and target depth emits are value channels instead of queues, so they are not depleted by the first instance of a downstream process
    // Validation here fails a malformed designations or reads file before downstream tasks: readLines() is eager

    take:
    reads_path
    designations_path
    ploidy_path

    main:
    if (reads_path == null) { error("Option 'reads' is unset in the options file.") }
    if (designations_path == null) { error("Option 'designations' is unset in the options file.") }
    if (ploidy_path == null) { error("Option 'ref_ploidy_file' is unset in the options file.") }
    def reads_csv = file("${reads_path}", checkIfExists: true)
    def designations_csv = file("${designations_path}", checkIfExists: true)
    def ploidy_file = file("${ploidy_path}", checkIfExists: true)

    // Ploidy file validation would belong with reference genome, but validation included here for sample sex designations
    def ploidy_sexes = [] as Set
    ploidy_file.readLines()
        .findAll { line -> line.trim() && !line.trim().startsWith("#") }
        .each { line ->
            def cols = line.trim().split(/\s+/)

            if (cols.size() < 5) {
                error("Ploidy file ${ploidy_file.name} has a row with ${cols.size()} column(s), but five are required: CHROM, FROM, TO, SEX, PLOIDY.")
            }

            ploidy_sexes.add(cols[3])
        }

    def sample_aligners = [:]
    def sample_targets = [:]

    designations_csv.readLines()
        .findAll { line -> line.trim() }
        .each { line ->
            def cols = line.tokenize(",")

            if (cols.size() != 4) {
                error("Designations file ${designations_csv.name} has a row with ${cols.size()} column(s), but four are required: ID, SEX, ALIGNER, DEPTH.")
            }

            // Exclusively alphanumeric sample names are a critical downstream assumption. This guard is non-negotiable.
            def sample = cols[0]
            def id_issue = alphanumericIssue(sample, "sample", "Designations file ${designations_csv.name}")
            if (id_issue) { error(id_issue) }

            if (sample_aligners.containsKey(sample)) {
                error("Designations file ${designations_csv.name} gives sample '${sample}' more than once, but every sample must have exactly one row.")
            }

            def sex_issue = sexIssue(cols[1], ploidy_sexes, "Designations file ${designations_csv.name}, in the row for sample '${sample}',")
            if (sex_issue) { error(sex_issue) }

            def aligner_issue = alignerIssue(cols[2], "Designations file ${designations_csv.name}, in the row for sample '${sample}',")
            if (aligner_issue) { error(aligner_issue) }

            def target_issue = targetDepthIssue(cols[3], "Designations file ${designations_csv.name}, in the row for sample '${sample}',")
            if (target_issue) { error(target_issue) }

            sample_aligners[sample] = cols[2]
            sample_targets[sample] = cols[3].trim().toInteger()
        }

    def rows = []
    def lane_counts = [:]
    def seen_r1 = [:]

    reads_csv.readLines()
        .findAll { line -> line.trim() }
        .each { line ->
            def cols = line.tokenize(",")

            if (cols.size() != 3) {
                error("Reads file ${reads_csv.name} has a row with ${cols.size()} column(s), but three are required: ID, R1, R2.")
            }

            def sample = cols[0]
            if (!sample_aligners.containsKey(sample)) {
                error("Reads file ${reads_csv.name} gives sample '${sample}', which has no row in designations file ${designations_csv.name}.")
            }

            def r1 = file(cols[1], checkIfExists: true)
            def r2 = file(cols[2], checkIfExists: true)

            // Map .put returns the previous value, which is null until the same R1 file appears
            def previous_sample = seen_r1.put(r1.toString(), sample)
            if (previous_sample != null) {
                error("Reads file ${reads_csv.name} gives R1 file '${r1}' more than once: first for sample '${previous_sample}', then for sample '${sample}'.")
            }

            def lane_number = (lane_counts[sample] ?: 0) + 1
            if (lane_number > 999) {
                error("Reads file ${reads_csv.name} gives sample '${sample}' more than 999 rows, which the lane code format cannot number.")
            }
            lane_counts[sample] = lane_number

            rows.add([sample, String.format("L%03d", lane_number), r1, r2])
        }

    if (rows.isEmpty()) {
        error("Reads file ${reads_csv.name} has no rows, so there are no reads to process.")
    }

    def samples_without_reads = sample_aligners.keySet().findAll { sample -> !lane_counts.containsKey(sample) }
    if (samples_without_reads) {
        error("Designations file ${designations_csv.name} gives sample(s) with no row in reads file ${reads_csv.name}: ${samples_without_reads.join(', ')}.")
    }

    def lane_codes = rows.collect { row -> row[1] }.unique().sort()

    emit:
    reads = channel.fromList(rows)
    lanes = channel.value(lane_codes)
    csv = channel.value(designations_csv)
    aligners = channel.value(sample_aligners)
    targets = channel.value(sample_targets)

}
