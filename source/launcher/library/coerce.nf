// Coerce a parameter that may be given as null, a scalar, or a list into a list
def asList(value) {
    if (value == null) { return [] }
    if (value instanceof List) { return value as List }
    return [value]
}

// Coerce a parameter that may deliver as a boolean or as a quoted string into a boolean
def asBoolean(value) {
    if (value instanceof Boolean) { return value as Boolean }
    def text = value?.toString()?.trim()?.toLowerCase()
    if (text == "true") { return true }
    if (text == "false") { return false }
    return null
}
