process PARABRICKS_COLLATE_READS {

    cpus 1
    memory { 8.MB * task.attempt }
    time { 1.m * task.attempt }

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
    maxRetries 3

    input:
    tuple val(ID), path(grouped_reads, stageAs: "reads/*")

    output:
    tuple val(ID), path(grouped_reads), path("${ID}_reads.list"), env("grouped_reads_total_size")

    script:
    """
    find . -type l,f -name "${ID}*_GROUPED.txt" > lane_readgroup_files.txt
    while IFS= read -r lane_readgroup_file; do
        cat \$lane_readgroup_file >> ${ID}_reads.list
    done < lane_readgroup_files.txt
    grouped_reads_total_size=\$( du -sbL reads/ | awk '{ print \$1 }' )
    """
}

process PARABRICKS_FQ2BAM {

    // The --bwa-options="-K 10000000" matches BWA settings (currently hardcoded in both)

    label "PARABRICKS"

    cpus 8
    memory {
        task.attempt == task.maxRetries + 1
        ? 256.GB
        : task.attempt > 1
            ? (task.exitStatus != 140 ? task.previousTrace.memory * 2 : task.previousTrace.memory)
            : 1.GB * Math.max(64, (6 * Math.ceil(grouped_reads_input_size as Long / 1024 ** 3)))
    }
    time {
        task.attempt == task.maxRetries + 1
        ? 12.h
        : task.attempt > 1
            ? (task.exitStatus == 140 ? task.previousTrace.time * 2 : task.previousTrace.time)
            : 1.m * Math.max(45, (6 * Math.ceil(grouped_reads_input_size as Long / 1024 ** 3)))
    }

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
    maxRetries 2

    input:
    tuple val(ID), path(grouped_reads, stageAs: "reads/*"), path(reads_list), val(grouped_reads_input_size)
    path(ref_genome)
    path(ref_and_bwa_indices, stageAs: "./*")

    output:
    tuple val(ID), path("${ID}_marked.cram"), path("${ID}_marked.cram.crai"), emit: cram
    tuple val(ID), path("qc-metrics/*"), emit: qc

    script:
    """
    # Prepare QC directory
    mkdir qc-metrics

    # Align with Parabricks FQ2BAM
    pbrun fq2bam \
    --ref ${ref_genome} \
    --in-fq-list ${reads_list} \
    --bwa-options="-K 10000000" \
    --out-bam ${ID}_marked.cram \
    --out-qc-metrics-dir qc-metrics \
    --out-duplicate-metrics qc-metrics/duplicates.txt \
    --tmp .

    # Parse QC files
    rm qc-metrics/*.pdf
    rm qc-metrics/*.png
    for file in qc-metrics/*.txt; do
        mv \$file qc-metrics/${ID}.\$(basename \$file .txt)
    done
    """
}
