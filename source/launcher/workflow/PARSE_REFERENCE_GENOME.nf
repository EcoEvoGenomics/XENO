include { alphanumericIssue } from "../library/issues.nf"
include { asList } from "../library/coerce.nf"

workflow PARSE_REFERENCE_GENOME {

    // Emits are value channels instead of queues, so they are not depleted by the first instance of a downstream process
    // Validation here fails non-alphanumeric contig names because they are tokenised downstream: readLines() is eager

    take:
    genome_path
    ploidy_path
    scaffold_prefixes

    main:
    if (genome_path == null) { error("Option 'ref_genome' is unset in the options file.") }
    if (ploidy_path == null) { error("Option 'ref_ploidy_file' is unset in the options file.") }

    def prefixes = asList(scaffold_prefixes)

    def genome = file("${genome_path}", checkIfExists: true)
    def genome_fai = file("${genome_path}.fai", checkIfExists: true)
    def genome_ploidy = file("${ploidy_path}", checkIfExists: true)
    def genome_indices = files("${genome_path}*.{amb,ann,bwt,fai,pac,sa}")

    // Exclusively alphanumeric contig names are a critical downstream assumption. This guard is non-negotiable.
    def contigs = genome_fai.readLines().collect { line ->
        def contig = line.tokenize("\t").get(0)
        def issue = alphanumericIssue(contig, "contig", "Reference index ${genome_fai.name}")
        if (issue) { error(issue) }
        contig
    }

    def scaffolds = contigs.findAll { contig -> prefixes.any { prefix -> contig.startsWith(prefix) } }

    emit:
    fasta = channel.value(genome)
    fai = channel.value(genome_fai)
    ploidy = channel.value(genome_ploidy)
    indices = channel.value(genome_indices)
    scaffold_names = channel.of(scaffolds.join("\n")).collectFile(name: "scaffold_names.txt", newLine: true).first()

}
