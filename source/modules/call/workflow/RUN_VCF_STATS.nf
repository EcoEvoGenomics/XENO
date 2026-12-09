include { BCFTOOLS_SUMMARISE_VCF } from "../process/bcftools.nf"
include { BCFTOOLS_CONCAT_VCHKS } from "../process/bcftools.nf"

workflow RUN_VCF_STATS {

    take:
    chromosome_vcfs
    collection_name

    main:
    chromosome_vchks = BCFTOOLS_SUMMARISE_VCF(chromosome_vcfs)
    collected_vchk = BCFTOOLS_CONCAT_VCHKS(chromosome_vchks.collect(), collection_name)

    emit:
    vchk = collected_vchk

}
