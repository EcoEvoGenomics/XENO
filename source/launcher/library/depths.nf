// Returns a message because error() surfacing from inside a module function yields cryptic message
def targetDepthIssue(value, source) {
    def text = value?.toString()?.trim()
    if (text ==~ /^[0-9]+$/) { return null }
    return "${source} gives target depth '${text}', which must be a whole number of 0 or more, where 0 means the alignment is never downsampled."
}
