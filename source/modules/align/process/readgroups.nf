process APPEND_READGROUPS {

    cpus 1
    memory { 64.MB * task.attempt }
    time { 10.m * task.attempt }

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
    maxRetries 3

    input:
    tuple val(ID), val(LANE), path(R1), path(R2)

    output:
    tuple val(ID), val(LANE), path("${ID}_${LANE}_R1.fastq.gz"), path("${ID}_${LANE}_R2.fastq.gz"), env("READGROUP"), emit: bwa
    tuple path("${ID}_${LANE}_R1.fastq.gz"), path("${ID}_${LANE}_R2.fastq.gz"), path("${ID}_${LANE}_GROUPED.txt"), emit: parabricks

    script:
    """
    # Obtain info for for read group (https://gatk.broadinstitute.org/hc/en-us/articles/360035890671-Read-groups)
    READ_HEADER=\$(zcat ${ID}_${LANE}_R1.fastq.gz | head -1)

    INSTRUMENT=\$(echo \${READ_HEADER} | awk 'BEGIN {FS = ":"}; { print \$1}' | awk '{sub(/@/,""); print}')
    FLOWCELL=\$(echo \${READ_HEADER} | awk 'BEGIN {FS = ":"}; {print \$3}')
    INDEX=\$(echo \${READ_HEADER} | awk 'BEGIN {FS = ":"}; {print \$10}')
    PLATFORM=Illumina

    # Construct read group
    FLOWCELL_ID=\${FLOWCELL}.${LANE}
    PLATFORM_UNIT=\${FLOWCELL_ID}.\${INDEX}
    LIBRARY=${ID}.\${INDEX}

    READGROUP="@RG\\tID:\${FLOWCELL_ID}\\tLB:\${LIBRARY}\\tPL:\${PLATFORM}\\tSM:${ID}\\tPU:\${PLATFORM_UNIT}"
    printf '%s %s %s\\n' \
        "reads/${ID}_${LANE}_R1.fastq.gz" \
        "reads/${ID}_${LANE}_R2.fastq.gz" \
        "\${READGROUP}" \
    >> ${ID}_${LANE}_GROUPED.txt
    """
}
