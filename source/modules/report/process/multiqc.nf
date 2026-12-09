process MULTIQC {

    label "MULTIQC"

    cpus 1
    memory 4.GB
    time 2.h

    input:
    path(qc_files, stageAs: "qc/*")
    path(multiqc_config)
    path(lane_config)

    output:
    path("multiqc_report.html")

    script:
    """
    multiqc --config ${multiqc_config} --config ${lane_config} --force qc/
    mv *multiqc_report.html multiqc_report.html
    """
}
