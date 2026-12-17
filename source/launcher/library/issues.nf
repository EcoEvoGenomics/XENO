// The issue functions return a message instead of calling error() because error() surfacing from inside a module function yields cryptic message

def alphanumericIssue(value, kind, source) {
    def text = value?.toString()
    if (text ==~ /^[A-Za-z0-9]+$/) { return null }
    return "${source} gives ${kind} '${text}', which must be strictly alphanumeric (A-Z, a-z, 0-9)."
}

// The permitted aligners are defined here because the launcher validates them before the align module runs
def permittedAligners() {
    return ["gpu", "mem", "aln"]
}

def alignerIssue(value, source) {
    def text = value?.toString()
    if (permittedAligners().contains(text)) { return null }
    return "${source} gives aligner '${text}', which must be one of ${permittedAligners().join(', ')}."
}

def targetDepthIssue(value, source) {
    def text = value?.toString()?.trim()
    if (text ==~ /^[0-9]+$/) { return null }
    return "${source} gives target depth '${text}', which must be a whole number of 0 or more, where 0 means the alignment is never downsampled."
}

def sexIssue(value, sexes, source) {
    def text = value?.toString()?.trim()
    if (!text) { return "${source} gives no sex, but the sex codes of the ploidy file are required." }

    // bcftools call reads a whole-number sex code as a literal ploidy, ignoring the ploidy file for that sample even where the ploidy file gives that code
    if (text ==~ /^[0-9]+$/) {
        return "${source} gives sex '${text}', but a sex must not be a whole number: bcftools call would read it as a literal ploidy and ignore the ploidy file for that sample."
    }

    // A SEX of * in the ploidy file matches any sex code, so no listed code can be wrong
    if (sexes.contains("*")) { return null }
    if (sexes.contains(text)) { return null }
    def defined = sexes ? "defines ${sexes.sort().join(', ')}" : "defines no sex"
    return "${source} gives sex '${text}', but the ploidy file ${defined}."
}
