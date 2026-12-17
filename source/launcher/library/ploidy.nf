// A result map is returned instead of calling error() on a malformed input, as error() surfacing from inside a module function yields cryptic message
def ploidySexes(ploidy_path) {
    def sexes = [] as Set
    if (ploidy_path == null) { return [sexes: sexes, issue: "Option 'ref_ploidy_file' is unset in the options file."] }
    def ploidy_file = file("${ploidy_path}", checkIfExists: true)

    def rows = ploidy_file.readLines()
        .collect { line -> line.trim() }
        .findAll { line -> line && !line.startsWith("#") }
        .collect { line -> line.split(/\s+/) }

    def malformed = rows.find { cols -> cols.size() != 5 }
    if (malformed) {
        return [sexes: sexes, issue: "Ploidy file ${ploidy_file.name} has a row with ${malformed.size()} column(s), but five are required: CHROM, FROM, TO, SEX, PLOIDY."]
    }

    rows.each { cols -> sexes.add(cols[3]) }
    return [sexes: sexes, issue: null]
}
