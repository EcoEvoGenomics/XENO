process FASTP_TRIM_READS {

    label "FASTP"

    cpus 16
    memory { task.attempt > 1
        ? task.previousTrace.memory * 2
        : 1.GB * Math.max(8 , 0.5 * Math.ceil((R1.size() + R2.size()) / 1024 ** 3))
    }
    time { task.attempt > 1
        ? task.previousTrace.time * 2
        : 3.m * Math.max(60 , 1.5 * Math.ceil((R1.size() + R2.size()) / 1024 ** 3))
    }

    errorStrategy { task.exitStatus in ((130..145) + 104) ? "retry" : "finish" }
    maxRetries 3

    input:
    tuple val(ID), val(LANE), path(R1), path(R2)
    path(filterfile)

    output:
    tuple val(ID), val(LANE), path("${ID}_${LANE}_R1.fastq.gz"), path("${ID}_${LANE}_R2.fastq.gz")

    script:
    """
    echo '--thread ${task.cpus}' >> fastp.args
    echo '--in1 ${R1}' >> fastp.args
    echo '--in2 ${R2}' >> fastp.args
    echo '--out1 ${ID}_${LANE}_R1.fastq.gz' >> fastp.args
    echo '--out2 ${ID}_${LANE}_R2.fastq.gz' >> fastp.args
    cat ${filterfile} >> fastp.args

    cat fastp.args | xargs fastp
    """
}
