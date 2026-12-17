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

    # See assertion failure message below. All tests are load-bearing. The type
    # check misses <*> and the allele pattern misses MNPs and complex substitutions.
    bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%TYPE\\n' ${key}.vcf.gz \\
    | awk -F'\\t' \\
        '\$5 != "REF" && \$5 != "SNP" && \$5 != "INDEL" ||
         \$3 !~ /^[ACGTNacgtn]+\$/ ||
         \$4 !~ /^([ACGTNacgtn]+(,[ACGTNacgtn]+)*|\\.)\$/ { n++; if (n <= 5) print }
         END { print n + 0 > "unexpected_count.txt" }' \\
        > unexpected_records.tsv

    unexpected_records=\$(cat unexpected_count.txt)
    if [ "\${unexpected_records}" -gt 0 ]; then
        echo "CRITICAL ASSERTION FAILURE: ${key}.vcf.gz holds \${unexpected_records} unexpected record(s) that are not invariant sites, SNPs, or indels. The first few are:" >&2
        cat unexpected_records.tsv >&2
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
