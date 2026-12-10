process BWA_MEM {

    // The flag BWA -K 10000000 matches Parabricks FQ2BAM for comparability (currently hardcoded in both)

    label "BWA"

    cpus 16
    memory { 16.GB * task.attempt }
    time { 24.h * task.attempt }

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
    maxRetries 3

    input:
    tuple val(ID), val(LANE), path(R1), path(R2), val(readgroup)
    path(ref_genome)
    path(ref_and_bwa_indices, stageAs: "./*")

    output:
    path("${ID}_${LANE}.cram")

    script:
    """
    bwa mem -t ${task.cpus} -K 10000000 -R '${readgroup}' ${ref_genome} ${R1} ${R2} \
    | samtools view -@ ${task.cpus} -T ${ref_genome} -C | samtools sort -T ${ID} -o ${ID}_${LANE}.cram
    """
}

process BWA_ALN {

    label "BWA"

    cpus 16
    memory { 16.GB * task.attempt }
    time { 24.h * task.attempt }

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
    maxRetries 3

    input:
    tuple val(ID), val(LANE), path(R1), path(R2), val(readgroup)
    path(ref_genome)
    path(ref_and_bwa_indices, stageAs: "./*")

    output:
    path("${ID}_${LANE}.cram")

    script:
    """
    bwa aln -t ${task.cpus} ${ref_genome} ${R1} > R1.sai
    bwa aln -t ${task.cpus} ${ref_genome} ${R2} > R2.sai
    bwa sampe -r '${readgroup}' ${ref_genome} R1.sai R2.sai ${R1} ${R2} \
    | samtools view -@ ${task.cpus} -T ${ref_genome} -C | samtools sort -T ${ID} -o ${ID}_${LANE}.cram
    """
}
