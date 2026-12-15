include { CALCULATE_MEAN_DEPTH } from "../process/depth.nf"
include { SAMTOOLS_DOWNSAMPLE_ALIGNMENT } from "../process/samtools.nf"
include { SAMTOOLS_QC_ALIGNMENT as SAMTOOLS_QC_DOWNSAMPLED } from "../process/samtools.nf"

workflow RUN_DOWNSAMPLING {

    // Alignments at or below target depth are never resampled, and only downsampled alignments are quality controlled again

    take:
    alignments
    coverage
    targets
    fasta
    fai
    scaffold_names
    random_seed

    main:
    // Gate targets and eagerly fail if seed is missing and downsampling enabled
    targets = targets.map { sample_targets ->
        def downsampled_samples = sample_targets.findAll { _sample, target -> target > 0 }.keySet()
        if (downsampled_samples && random_seed == null) {
            error("Option 'random_seed' is unset in the options file, but the designations file gives a target depth above 0 for ${downsampled_samples.size()} sample(s): ${downsampled_samples.join(', ')}.")
        }
        if (downsampled_samples && !("${random_seed}" ==~ /^[0-9]+$/)) {
            error("Option 'random_seed' must be a whole number of 0 or more, not '${random_seed}'.")
        }
        return sample_targets
    }

    // .branch tests conditions top-to-bottom, so skip is a pass-through for alignments with target == 0
    gated_alignments = alignments
        .combine(targets)
        .map { id, cram, index, sample_targets -> tuple(id, cram, index, sample_targets[id]) }
        .branch { record ->
            measure_depth: record[3] > 0
            skip: true
        }

    gated_coverage = coverage
        .combine(targets)
        .filter { id, _tsv, sample_targets -> sample_targets[id] > 0 }
        .map { id, tsv, _sample_targets -> tuple(id, tsv) }
    
    gated_depths = CALCULATE_MEAN_DEPTH(gated_coverage)

    // keep is a pass-through for alignments where measured depth > target depth
    measured_alignments = gated_alignments.measure_depth
        .join(gated_depths)
        .map { id, cram, index, target, mean_depth -> tuple(id, cram, index, Double.parseDouble("${mean_depth}"), target) }
        .branch { record ->
            downsample: record[3] > record[4]
            keep: true
        }

    downsampled_alignments = SAMTOOLS_DOWNSAMPLE_ALIGNMENT(measured_alignments.downsample, fasta, fai, random_seed)
    downsampled_qc = SAMTOOLS_QC_DOWNSAMPLED(downsampled_alignments, fasta, fai, scaffold_names, "downsampled")

    passed_alignments = gated_alignments.skip
        .map { record -> record[0..2] }
        .mix(measured_alignments.keep.map { record -> record[0..2] })

    emit:
    cram = passed_alignments.mix(downsampled_alignments)
    qc = downsampled_qc.map { id, tsv, flagstat -> tuple(id, [tsv, flagstat]) }

}
