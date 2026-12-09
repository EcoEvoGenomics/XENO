include { alphanumericIssue } from "../library/filekeys.nf"

workflow PARSE_SAMPLES {

    // CSV emit is a value channel instead of a queue, so it is not depleted by the first instance of a downstream process
    // Validation here fails a malformed sample sheet before downstream tasks: readLines() is eager

    take:
    samples_path

    main:
    if (samples_path == null) { error("Option 'samples' is unset in the options file.") }
    def samples_csv = file("${samples_path}", checkIfExists: true)

    def seen_keys = [] as Set
    samples_csv.readLines()
        .findAll { line -> line.trim() }
        .each { line ->
            def cols = line.tokenize(",")

            if (cols.size() != 5) {
                error("Sample file ${samples_csv.name} has a row with ${cols.size()} column(s), but five are required: ID, SEX, LANE, R1, R2.")
            }

            [["sample", cols[0]], ["lane", cols[2]]].each { kind, value ->
                def issue = alphanumericIssue(value, kind, "Sample file ${samples_csv.name}")
                if (issue) { error(issue) }
            }

            // Sets cannot contain duplicates, and .add false-returns if seen_keys does not change
            if (!seen_keys.add("${cols[0]}_${cols[2]}".toString())) {
                error("Sample file ${samples_csv.name} gives sample '${cols[0]}' more than once for lane '${cols[2]}'.")
            }

            file(cols[3], checkIfExists: true)
            file(cols[4], checkIfExists: true)
        }

    reads = channel.fromPath(samples_csv)
        .splitCsv()
        .map { cols -> tuple(cols[0], cols[2], file(cols[3]), file(cols[4])) }

    emit:
    reads = reads
    csv = channel.value(samples_csv)

}
