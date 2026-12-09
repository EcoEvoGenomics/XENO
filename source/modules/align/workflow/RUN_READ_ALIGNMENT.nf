include { APPEND_READGROUPS } from "../process/readgroups.nf"
include { BWA_MEM } from "../process/bwa.nf"
include { BWA_ALN } from "../process/bwa.nf"
include { SAMTOOLS_MERGE_LANES } from "../process/samtools.nf"
include { GATK_SORT_SAM } from "../process/gatk.nf"
include { GATK_MARK_DUPLICATES } from "../process/gatk.nf"
include { PARABRICKS_COLLATE_READS } from "../process/parabricks.nf"
include { PARABRICKS_FQ2BAM } from "../process/parabricks.nf"

// By upstream convention, lane-wise read files carry sample names in the first underscore-separated token
def groupLanesBySample(lanewise_files) {
    return lanewise_files
        .flatten()
        .map { lanewise_file ->
            def sample_id = lanewise_file.name.toString().tokenize("_").get(0)
            tuple(sample_id, lanewise_file)
        }
        .groupTuple(by: 0, sort: true, remainder: true)
}

workflow RUN_READ_ALIGNMENT {

    // Only the chosen aligner runs; choice is validated at workflow call site

    take:
    reads
    fasta
    indices
    aligner

    main:
    readgrouped_reads = APPEND_READGROUPS(reads)

    def aligned = null
    if (aligner == "gpu") {
        collated_reads = PARABRICKS_COLLATE_READS(groupLanesBySample(readgrouped_reads.parabricks))
        aligned = PARABRICKS_FQ2BAM(collated_reads, fasta, indices)
    }
    else {
        def lanewise_alignments = null
        if (aligner == "mem") {
            lanewise_alignments = BWA_MEM(readgrouped_reads.bwa, fasta, indices)
        }
        else {
            lanewise_alignments = BWA_ALN(readgrouped_reads.bwa, fasta, indices)
        }
        merged_alignments = SAMTOOLS_MERGE_LANES(groupLanesBySample(lanewise_alignments), fasta, indices)
        sorted_alignments = GATK_SORT_SAM(merged_alignments, fasta, indices)
        aligned = GATK_MARK_DUPLICATES(sorted_alignments, fasta, indices)
    }

    emit:
    cram = aligned.cram
    qc = aligned.qc

}
