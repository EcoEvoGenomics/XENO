include { alphanumericIssue } from "../library/filekeys.nf"

workflow PARSE_SAMPLES {

    // CSV emit is a value channel instead of a queue, so it is not depleted by the first instance of a downstream process
    // Validation here fails a malformed sample sheet before downstream tasks: readLines() is eager
    // Lane codes are not given in the sample sheet: each sample's rows take L001, L002, ... in the order they appear

    take:
    samples_path

    main:
    if (samples_path == null) { error("Option 'samples' is unset in the options file.") }
    def samples_csv = file("${samples_path}", checkIfExists: true)

    def rows = []
    def lane_counts = [:]
    def seen_r1 = [:]

    samples_csv.readLines()
        .findAll { line -> line.trim() }
        .each { line ->
            def cols = line.tokenize(",")

            if (cols.size() != 4) {
                error("Sample file ${samples_csv.name} has a row with ${cols.size()} column(s), but four are required: ID, SEX, R1, R2.")
            }

            def sample = cols[0]
            def issue = alphanumericIssue(sample, "sample", "Sample file ${samples_csv.name}")
            if (issue) { error(issue) }

            def r1 = file(cols[2], checkIfExists: true)
            def r2 = file(cols[3], checkIfExists: true)

            // Map .put returns the previous value, which is null until the same R1 file appears
            def previous_sample = seen_r1.put(r1.toString(), sample)
            if (previous_sample != null) {
                error("Sample file ${samples_csv.name} gives R1 file '${r1}' more than once: first for sample '${previous_sample}', then for sample '${sample}'.")
            }

            def lane_number = (lane_counts[sample] ?: 0) + 1
            if (lane_number > 999) {
                error("Sample file ${samples_csv.name} gives sample '${sample}' more than 999 rows, which the lane code format cannot number.")
            }
            lane_counts[sample] = lane_number

            rows.add([sample, String.format("L%03d", lane_number), r1, r2])
        }

    def lane_codes = rows.collect { row -> row[1] }.unique().sort()

    emit:
    reads = channel.fromList(rows)
    lanes = channel.value(lane_codes)
    csv = channel.value(samples_csv)

}
