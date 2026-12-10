process GATK_SORT_SAM {

    label "GATK"

    cpus 1
    memory { 32.GB * task.attempt }
    time { 8.h * task.attempt }

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
    maxRetries 3

    input:
    tuple val(ID), path(cram)
    path(ref_genome)
    path(ref_and_bwa_indices, stageAs: "./*")

    output:
    tuple val(ID), path("${ID}_sorted.cram")

    script:
    """
    gatk SortSam \
        --java-options -Xmx${task.memory.toGiga()}G \
        --MAX_RECORDS_IN_RAM 5000000 \
        --TMP_DIR . \
        -I ${cram} \
        -O ${ID}_sorted.cram \
        -R ${ref_genome} \
        --SORT_ORDER coordinate
    """
}

process GATK_MARK_DUPLICATES {

    label "GATK_SAMTOOLS"

    cpus 1
    memory { 32.GB * task.attempt }
    time { 8.h * task.attempt }

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
    maxRetries 3

    input:
    tuple val(ID), path(cram)
    path(ref_genome)
    path(ref_and_bwa_indices, stageAs: "./*")

    output:
    tuple val(ID), path("${ID}_marked.cram"), path("${ID}_marked.cram.crai"), emit: cram
    tuple val(ID), path("qc-metrics/*"), emit: qc

    script:
    """
    mkdir qc-metrics

    gatk MarkDuplicates \
        --java-options -Xmx${task.memory.toGiga()}G \
        --TMP_DIR . \
        -I ${cram} \
        -O ${ID}_marked.cram \
        -R ${ref_genome} \
        -M qc-metrics/duplicates.txt
    samtools index -@ ${task.cpus} ${ID}_marked.cram

    for file in qc-metrics/*.txt; do
        mv \$file qc-metrics/${ID}.\$(basename \$file .txt)
    done
    """
}
