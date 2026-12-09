// Returns a message because error() surfacing from inside a module function yields cryptic message
def alphanumericIssue(value, kind, source) {
    def text = value?.toString()
    if (text ==~ /^[A-Za-z0-9]+$/) { return null }
    return "${source} gives ${kind} '${text}', which must be strictly alphanumeric (A-Z, a-z, 0-9)."
}
