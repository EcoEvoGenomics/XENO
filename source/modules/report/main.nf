include { MULTIQC } from "./process/multiqc.nf"
include { laneMergeConfig } from "./library/multiqc.nf"

workflow REPORT {

    // The lane merge config is written per run, because the default config cannot explicitly name lanes

    take:
    qc_files
    lane_codes

    main:
    def multiqc_config = file("${moduleDir}/library/multiqc.yaml", checkIfExists: true)
    lane_config = lane_codes
        .map { codes -> laneMergeConfig(codes) }
        .collectFile(name: "multiqc_lanes.yaml")
    report = MULTIQC(qc_files.collect(), multiqc_config, lane_config)

    emit:
    report = report

}
