include { MULTIQC } from "./process/multiqc.nf"

workflow REPORT {

    take:
    qc_files

    main:
    def multiqc_config = file("${moduleDir}/library/multiqc.yaml", checkIfExists: true)
    report = MULTIQC(qc_files.collect(), multiqc_config)

    emit:
    report = report

}
