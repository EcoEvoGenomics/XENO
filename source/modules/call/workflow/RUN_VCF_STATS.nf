include { BCFTOOLS_QC_VCF } from "../process/bcftools.nf"
include { BCFTOOLS_CONCAT_QC } from "../process/bcftools.nf"

workflow RUN_VCF_STATS {

    take:
    chromosome_vcfs
    collection_name

    main:
    chromosome_vchks = BCFTOOLS_QC_VCF(chromosome_vcfs)
    collected_vchk = BCFTOOLS_CONCAT_QC(chromosome_vchks.collect(), collection_name)

    emit:
    vchk = collected_vchk

}
