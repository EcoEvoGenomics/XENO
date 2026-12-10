process FASTP_TRIM_READS {

    label "FASTP"

    cpus 16
    memory { task.attempt > 1
        // Double if insufficient in previous attempt - otherwise aim for real peak usage + 50 % from previous
        ? (task.exitStatus == 137 ? task.previousTrace.memory * 2 : task.previousTrace.peak_rss * 1.5)
        : 1.GB * Math.max(32 , 3 * Math.ceil((R1.size() + R2.size()) / 1024 ** 3))
    }
    time { task.attempt > 1
        // Double if insufficient in previous attempt, otherwise keep previous allocation
        ? (task.exitStatus == 140 ? task.previousTrace.time * 2 : task.previousTrace.time )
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
