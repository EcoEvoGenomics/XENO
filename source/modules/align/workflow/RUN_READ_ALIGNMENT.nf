include { APPEND_READGROUPS } from "../process/readgroups.nf"
include { BWA_MEM } from "../process/bwa.nf"
include { BWA_ALN } from "../process/bwa.nf"
include { SAMTOOLS_MERGE_LANES } from "../process/samtools.nf"
include { GATK_SORT_SAM } from "../process/gatk.nf"
include { GATK_MARK_DUPLICATES } from "../process/gatk.nf"
include { PARABRICKS_COLLATE_READS } from "../process/parabricks.nf"
include { PARABRICKS_FQ2BAM } from "../process/parabricks.nf"
include { SAMTOOLS_QC_ALIGNMENT } from "../process/samtools.nf"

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

    // Read groups are appended once per lane, and the emit the chosen aligner does not consume is filtered away

    take:
    reads
    fasta
    fai
    indices
    scaffold_names
    aligners

    main:
    readgrouped_reads = APPEND_READGROUPS(reads)

    // The map of aligners is a value channel, so combine() tags every lane with the aligner of its sample
    lanewise_reads = readgrouped_reads.bwa
        .combine(aligners)
        .map { id, lane, r1, r2, readgroup, sample_aligners -> tuple(sample_aligners[id], id, lane, r1, r2, readgroup) }
        .branch { record ->
            mem: record[0] == "mem"
            aln: record[0] == "aln"
            gpu: record[0] == "gpu"
        }

    // Parabricks reads carry no sample ID until they are grouped, so the aligner is matched after grouping
    gpu_reads = groupLanesBySample(readgrouped_reads.parabricks)
        .combine(aligners)
        .filter { id, _grouped_reads, sample_aligners -> sample_aligners[id] == "gpu" }
        .map { id, grouped_reads, _sample_aligners -> tuple(id, grouped_reads) }
    collated_reads = PARABRICKS_COLLATE_READS(gpu_reads)
    gpu_aligned = PARABRICKS_FQ2BAM(collated_reads, fasta, indices)

    // BWA alignments are separately merged and sorted with GATK
    mem_reads = lanewise_reads.mem.map { _aligner, id, lane, r1, r2, readgroup -> tuple(id, lane, r1, r2, readgroup) }
    mem_alignments = BWA_MEM(mem_reads, fasta, indices)
    aln_reads = lanewise_reads.aln.map { _aligner, id, lane, r1, r2, readgroup -> tuple(id, lane, r1, r2, readgroup) }
    aln_alignments = BWA_ALN(aln_reads, fasta, indices)
    merged_alignments = SAMTOOLS_MERGE_LANES(groupLanesBySample(mem_alignments.mix(aln_alignments)), fasta, indices)
    sorted_alignments = GATK_SORT_SAM(merged_alignments, fasta, indices)
    cpu_aligned = GATK_MARK_DUPLICATES(sorted_alignments, fasta, indices)

    alignments = gpu_aligned.cram.mix(cpu_aligned.cram)
    alignments_qc = SAMTOOLS_QC_ALIGNMENT(alignments, fasta, fai, scaffold_names, "unfiltered")

    emit:
    cram = alignments
    qc = gpu_aligned.qc.mix(cpu_aligned.qc).mix(alignments_qc.map { id, tsv, flagstat -> tuple(id, [tsv, flagstat]) })

}
