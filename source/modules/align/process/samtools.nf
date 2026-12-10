process SAMTOOLS_MERGE_LANES {

    label "SAMTOOLS"

    cpus 1
    memory { 4.GB * task.attempt }
    time { 4.h * task.attempt }

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
    maxRetries 3

    input:
    tuple val(ID), path(crams, stageAs: "crams/*")
    path(ref_genome)
    path(ref_and_bwa_indices, stageAs: "./*")

    output:
    tuple val(ID), path("${ID}.cram")

    script:
    def cramlist = crams instanceof List ? crams.join(" ") : crams
    """
    samtools merge -@ ${task.cpus} -rf ${ID}.cram ${cramlist}
    """
}

process SAMTOOLS_FILTER_ALIGNMENT {

    label "SAMTOOLS"

    cpus 1
    memory { 1.MB * Math.max(2048, 128 * Math.ceil(cram.size() / 1024 ** 3)) * task.attempt }
    time { 1.m * Math.max(240, 6 * Math.ceil(cram.size() / 1024 ** 3)) * task.attempt }

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
    maxRetries 3

    input:
    tuple val(ID), path(cram), path(index)
    path(ref_genome)
    path(ref_index)
    val(exclude_flags)

    output:
    tuple val(ID), path("${ID}.cram"), path("${ID}.cram.crai")

    script:
    def excluded = exclude_flags ? "--excl-flags ${exclude_flags.join(',')}" : ""
    """
    samtools view -@ ${task.cpus} --reference ${ref_genome} ${excluded} --cram ${cram} > ${ID}.cram
    samtools index -@ ${task.cpus} ${ID}.cram
    """
}

process SAMTOOLS_DOWNSAMPLE_ALIGNMENT {

    // The input alignment is staged into a subdirectory because it shares its name with the output

    label "SAMTOOLS"

    cpus 1
    memory { 1.MB * Math.max(2048, 128 * Math.ceil(cram.size() / 1024 ** 3)) * task.attempt }
    time { 1.m * Math.max(240, 6 * Math.ceil(cram.size() / 1024 ** 3)) * task.attempt }

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
    maxRetries 3

    input:
    tuple val(ID), path(cram, stageAs: "input/*"), path(index, stageAs: "input/*"), val(mean_depth), val(target_depth)
    path(ref_genome)
    path(ref_index)
    val(random_seed)

    output:
    tuple val(ID), path("${ID}.cram"), path("${ID}.cram.crai")

    script:
    """
    FRACTION=\$(awk -v target=${target_depth} -v mean=${mean_depth} 'BEGIN { printf "%.6f", target / mean }')
    samtools view -@ ${task.cpus} --reference ${ref_genome} \
        --subsample \${FRACTION} --subsample-seed ${random_seed} \
        --cram ${cram} > ${ID}.cram
    samtools index -@ ${task.cpus} ${ID}.cram
    """
}

process SAMTOOLS_QC_ALIGNMENT {

    // The report module matches output filenames, so they are not free to change

    label "SAMTOOLS"

    cpus 1
    memory { 1.MB * Math.max(2048, 128 * Math.ceil(cram.size() / 1024 ** 3)) * task.attempt }
    time { 1.m * Math.max(240, 6 * Math.ceil(cram.size() / 1024 ** 3)) * task.attempt }

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
    maxRetries 3

    input:
    tuple val(ID), path(cram), path(index)
    path(ref_genome)
    path(ref_index)
    path(scaffold_names)
    val(processing_stage)

    output:
    tuple val(ID), path("${ID}_${processing_stage}.tsv"), path("${ID}_${processing_stage}.flagstat")

    script:
    """
    samtools coverage --reference ${ref_genome} ${cram} \
    | awk -v scaffold_file="${scaffold_names}" \
        'BEGIN {
            while ((status = (getline contig < scaffold_file)) > 0) scaffolds[contig]
            if (status < 0) exit 2
        }
        !(\$1 in scaffolds) { print }' \
    > ${ID}_${processing_stage}.tsv
    samtools flagstat ${cram} > ${ID}_${processing_stage}.flagstat
    """
}
