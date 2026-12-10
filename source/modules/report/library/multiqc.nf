// MultiQC merges the per-lane FastQC rows into one row per sample through table_sample_merge
// The suffixes match the read file names written by the trim module
def laneMergeConfig(lane_codes) {
    def lines = ["table_sample_merge:"]
    lane_codes.each { lane ->
        ["R1", "R2"].each { read -> lines.add("  \"(${lane} ${read} Raw)\": \"_${lane}_${read}_raw\"") }
        ["R1", "R2"].each { read -> lines.add("  \"(${lane} ${read} Trimmed)\": \"_${lane}_${read}\"") }
    }
    lines.add("  \"(Alignment)\": \"_unfiltered\"")
    lines.add("  \"(Alignment Filtered)\": \"_filtered\"")
    lines.add("  \"(Alignment Downsampled)\": \"_downsampled\"")
    return lines.join("\n") + "\n"
}
