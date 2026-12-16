process BCFTOOLS_GENOTYPE_WINDOW {

    label "BCFTOOLS"

    cpus 1
    memory { 6.GB * task.attempt }
    time { 8.h * task.attempt }

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
    maxRetries 3

    input:
    path(cram_files, stageAs: "crams/*")
    path(designations_csv)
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
        --fasta-ref ${ref_genome} \
        --annotate AD,DP,SP -d 8000 \
        --output-type b --output ${window}_pileup.bcf \
        -r ${window} \
        -b crams.list
    }

    pileup_scaffold() {
        bcftools mpileup \
        --threads ${task.cpus} \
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

    bcftools query --list-samples ${window}_pileup.bcf > pileup_samples.txt

    while read -r sample_id; do
        sample_sex=\$(awk -F, -v id="\${sample_id}" '\$1 == id { print \$2; exit }' ${designations_csv})
        if [[ -z "\${sample_sex}" ]]; then
            echo "The alignments to genotype include a sample '\${sample_id}', which has no row in ${designations_csv}." >&2
            exit 1
        fi
        printf '%s\\t%s\\n' "\${sample_id}" "\${sample_sex}" >> samples.tsv
    done < "pileup_samples.txt"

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

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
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

process BCFTOOLS_DISCARD_INDELS {

    label "BCFTOOLS"

    cpus 2
    memory { 1.GB * task.attempt }
    time { 24.h * task.attempt }

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
    maxRetries 1

    input:
    tuple val(key), path("input.vcf.gz"), path("input.vcf.gz.csi")

    output:
    tuple val(key), path("${key}.vcf.gz"), path("${key}.vcf.gz.csi")

    script:
    """
    bcftools view --threads ${task.cpus} -V indels -O z -o ${key}.vcf.gz input.vcf.gz
    bcftools index --threads ${task.cpus} ${key}.vcf.gz
    """
}

process BCFTOOLS_NORMALISE_VCF {

    label "BCFTOOLS"

    cpus 2
    memory { 1.GB * task.attempt }
    time { 48.h * task.attempt }

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
    maxRetries 1

    input:
    tuple val(key), path("input.vcf.gz"), path("input.vcf.gz.csi")
    path(ref_genome)
    path(ref_index)

    output:
    tuple val(key), path("${key}.vcf.gz"), path("${key}.vcf.gz.csi")

    script:
    """
    bcftools norm --threads ${task.cpus} --fasta-ref ${ref_genome} -d exact -O z -o ${key}.vcf.gz input.vcf.gz
    bcftools index --threads ${task.cpus} ${key}.vcf.gz

    # Every record should now be invariant or a SNP
    bcftools view --threads ${task.cpus} --no-header --drop-genotypes --include 'TYPE!="ref" && TYPE!="snp"' ${key}.vcf.gz > unexpected_records.vcf
    if [ -s unexpected_records.vcf ]; then
        echo "Assertion failed: ${key}.vcf.gz holds \$(wc -l < unexpected_records.vcf) record(s) that are neither invariant sites nor single-nucleotide polymorphisms. The first few are:" >&2
        head -n 5 unexpected_records.vcf >&2
        exit 1
    fi
    """
}

process BCFTOOLS_QC_VCF {

    label "BCFTOOLS"

    cpus 1
    memory { 2.GB * task.attempt }
    time { 2.h * task.attempt }

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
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

process BCFTOOLS_CONCAT_QC {

    label "BCFTOOLS"

    cpus 1
    memory { 2.GB * task.attempt }
    time { 2.h * task.attempt }

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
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
