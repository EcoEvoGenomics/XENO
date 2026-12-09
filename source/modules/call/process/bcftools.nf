process BCFTOOLS_GENOTYPE_WINDOW {

    label "BCFTOOLS"

    cpus 1
    memory { 6.GB * task.attempt }
    time { 8.h * task.attempt }

    errorStrategy "retry"
    maxRetries 3

    input:
    path(cram_files, stageAs: "crams/*")
    path(samples_csv)
    path(ploidy_file)
    path(ref_genome)
    path(ref_index)
    path(windows_dir, stageAs: "./genome_windows/")
    each(window)

    output:
    path("${window}.vcf.gz")

    script:
    """
    ls crams/*.cram | sort -V > crams.list

    pileup_contig() {
        bcftools mpileup \
        --threads ${task.cpus} \
        --ignore-RG \
        --fasta-ref ${ref_genome} \
        --annotate AD,DP,SP -d 8000 \
        --output-type b --output ${window}_pileup.bcf \
        -r ${window} \
        -b crams.list
    }

    pileup_scaffold() {
        bcftools mpileup \
        --threads ${task.cpus} \
        --ignore-RG \
        --fasta-ref ${ref_genome} \
        --annotate AD,DP,SP -d 8000 \
        --output-type b --output ${window}_pileup.bcf \
        -R ./genome_windows/${window} \
        -b crams.list
    }

    if [[ "${window}" == "scaffold"* ]]; then
        pileup_scaffold
    else
        pileup_contig
    fi

    bcftools query --list-samples ${window}_pileup.bcf > pileup_crams.txt

    while read -r cram_path; do
        cram_basename="\${cram_path##*/}"
        sample_id="\${cram_basename%.cram}"
        sample_sex=\$(grep -w \$sample_id ${samples_csv} | head -n1 | awk -F, '{print \$2}')
        echo -e "\${cram_path}\\t\${sample_sex}" >> samples.tsv
    done < "pileup_crams.txt"

    bcftools call \
    --threads ${task.cpus} \
    --samples-file samples.tsv \
    --ploidy-file ${ploidy_file} \
    --output ${window}.vcf.gz \
    -f GQ,GP -mO z \
    ${window}_pileup.bcf
    """
}

process BCFTOOLS_CONCAT_WINDOWS {

    label "BCFTOOLS"

    cpus 1
    memory { 2.GB * task.attempt }
    time { 2.h * task.attempt }

    errorStrategy "retry"
    maxRetries 3

    input:
    tuple val(key), path(window_vcfs_in_key)

    output:
    tuple val(key), path("${key}.vcf.gz"), path("${key}.vcf.gz.csi")

    script:
    """
    key_sorted_windows=\$(echo ${window_vcfs_in_key} | tr ' ' '\n' | sort -t"-" -k2 -n | tr '\n' ' ')
    bcftools concat --threads ${task.cpus} -n -O z -o ${key}.vcf.gz \${key_sorted_windows}
    bcftools index --threads ${task.cpus} ${key}.vcf.gz
    """
}

process BCFTOOLS_NORMALISE_VCF {

    label "BCFTOOLS"

    cpus 2
    memory { 1.GB * task.attempt }
    time { 48.h * task.attempt }

    errorStrategy "retry"
    maxRetries 3

    input:
    tuple val(key), path("input.vcf.gz"), path("input.vcf.gz.csi")
    path(ref_genome)
    path(ref_index)

    output:
    tuple val(key), path("${key}.vcf.gz"), path("${key}.vcf.gz.csi")

    script:
    """
    # BASIC NORMALISATION
    bcftools norm --threads ${task.cpus} --fasta-ref ${ref_genome} -O z -o ${key}_tmp.vcf.gz input.vcf.gz
    bcftools index --threads ${task.cpus} ${key}_tmp.vcf.gz

    # REMOVE SPANNING INDELS AND RE-NORMALISE
    bcftools view --threads ${task.cpus} -V indels -e 'ALT="*" | N_ALT>1' ${key}_tmp.vcf.gz \
    | bcftools norm --threads ${task.cpus} -d all -O z -o ${key}.vcf.gz
    bcftools index --threads ${task.cpus} ${key}.vcf.gz
    """
}

process BCFTOOLS_REHEADER_VCF {

    label "BCFTOOLS"

    cpus 1
    memory { 2.GB * task.attempt }
    time { 2.h * task.attempt }

    errorStrategy "retry"
    maxRetries 3

    input:
    tuple val(key), path("input.vcf.gz"), path("input.vcf.gz.csi")

    output:
    tuple val(key), path("${key}.vcf.gz"), path("${key}.vcf.gz.csi")

    script:
    """
    bcftools query -l input.vcf.gz | xargs -n 1 basename | awk -F '.' '{print \$1}' > samples.list
    bcftools reheader --threads ${task.cpus} --samples samples.list -o ${key}.vcf.gz input.vcf.gz
    bcftools index --threads ${task.cpus} ${key}.vcf.gz
    """
}

process BCFTOOLS_SUMMARISE_VCF {

    label "BCFTOOLS"

    cpus 1
    memory { 2.GB * task.attempt }
    time { 2.h * task.attempt }

    errorStrategy "retry"
    maxRetries 3

    input:
    tuple val(key), path(vcf), path(csi)

    output:
    path("${vcf.simpleName}.vchk")

    script:
    """
    bcftools query -l ${vcf} > samples.list
    bcftools stats --samples-file samples.list ${vcf} > ${vcf.simpleName}.vchk
    """
}

process BCFTOOLS_CONCAT_VCHKS {

    label "BCFTOOLS"

    cpus 1
    memory { 2.GB * task.attempt }
    time { 2.h * task.attempt }

    errorStrategy "retry"
    maxRetries 3

    input:
    path(collected_vchks, stageAs: "staged_vchks/*")
    val(collection_name)

    output:
    path("${collection_name}.vchk")

    script:
    """
    # CONCATENATE VCHKs
    plot-vcfstats --merge staged_vchks/* > ${collection_name}.vchk

    # CHANGE CONCATENATED VCHK METADATA FOR MULTIQC
    sed -i -e 's/This file was produced by plot-vcfstats/This file was produced by bcftools stats/g' \
           -e 's/\\(.*\\)\\*r[^.]*\\.vcf\\.gz/\\1${collection_name}\\.vcf\\.gz/g' ${collection_name}.vchk
    """
}

process BCFTOOLS_CONCAT_VCFS {

    label "BCFTOOLS"

    cpus 2
    memory { 1.GB * task.attempt }
    time { 4.h * task.attempt }

    errorStrategy "retry"
    maxRetries 3

    input:
    path(collected_vcfs, stageAs: "staged_vcfs/*")
    path(ref_index)
    val(ref_scaffold_name)
    val(collection_name)

    output:
    tuple path("${collection_name}.vcf.gz"), path("${collection_name}.vcf.gz.csi")

    script:
    """
    cat ${ref_index} | grep -v ${ref_scaffold_name} | awk '{print "./staged_vcfs/" \$1 ".vcf.gz"}' > reference_sorted_vcfs.list
    echo "./staged_vcfs/scaffolds.vcf.gz" >> reference_sorted_vcfs.list
    bcftools concat --threads ${task.cpus} --file-list reference_sorted_vcfs.list --naive --output-type z --output ${collection_name}.vcf.gz
    bcftools index --threads ${task.cpus} ${collection_name}.vcf.gz
    """
}
