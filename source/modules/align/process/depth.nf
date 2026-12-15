process CALCULATE_MEAN_DEPTH {

    // Contigs are weighted by length

    cpus 1
    memory 128.MB
    time 10.m

    input:
    tuple val(ID), path(coverage_tsv)

    output:
    tuple val(ID), env("MEAN_DEPTH")

    script:
    """
    MEAN_DEPTH=\$(awk '
        /^#/ { next }
        {
            contig_length = \$3 - \$2 + 1
            weighted_depth += \$7 * contig_length
            total_length += contig_length
        }
        END {
            if (total_length > 0) printf "%.6f", weighted_depth / total_length
            else printf "0.000000"
        }' ${coverage_tsv})
    """
}
