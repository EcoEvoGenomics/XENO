process MULTIQC {

    label "MULTIQC"

    cpus 1
    memory 4.GB
    time 2.h

    input:
    path(qc_files, stageAs: "qc/*")
    path(multiqc_config)

    output:
    path("multiqc_report.html")

    script:
    """
    multiqc --config ${multiqc_config} --force qc/
    mv *multiqc_report.html multiqc_report.html
    """
}
