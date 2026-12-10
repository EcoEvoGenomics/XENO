process FASTQC_READS {

    // The report module matches output filenames, so they are not free to change

    label "FASTQC"

    cpus 2
    memory { 1.MB * Math.max(1024, 128 * Math.ceil((R1.size() + R2.size()) / 1024 ** 3)) * task.attempt }
    time { 1.m * Math.max(20, 3 * Math.ceil((R1.size() + R2.size()) / 1024 ** 3)) * task.attempt }

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
    maxRetries 3

    input:
    tuple val(ID), val(LANE), path(R1), path(R2)
    val(processing_stage)

    output:
    tuple val(ID), val(LANE), path("${ID}_${LANE}_R*_${processing_stage}_fastqc.zip")

    script:
    """
    mv ${R1} ${ID}_${LANE}_R1_${processing_stage}.fastq.gz
    mv ${R2} ${ID}_${LANE}_R2_${processing_stage}.fastq.gz
    zcat ${ID}_${LANE}_R1_${processing_stage}.fastq.gz | fastqc -o ./ stdin:${ID}_${LANE}_R1_${processing_stage}.fastq.gz
    zcat ${ID}_${LANE}_R2_${processing_stage}.fastq.gz | fastqc -o ./ stdin:${ID}_${LANE}_R2_${processing_stage}.fastq.gz
    """
}
