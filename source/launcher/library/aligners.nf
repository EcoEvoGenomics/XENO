// The permitted aligners are defined here because the launcher validates them before the align module runs
def permittedAligners() {
    return ["gpu", "mem", "aln"]
}

// Returns a message because error() surfacing from inside a module function yields cryptic message
def alignerIssue(value, source) {
    def text = value?.toString()
    if (permittedAligners().contains(text)) { return null }
    return "${source} gives aligner '${text}', which must be one of ${permittedAligners().join(', ')}."
}
