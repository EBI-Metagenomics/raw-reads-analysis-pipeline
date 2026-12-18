process PFAM_MOLPILE {
    tag "${meta.id}"
    label 'process_medium'

    // The nucleotide pass on PFAM_PILEUP's consensus CDSs: its recruited pairs mapped by minimap2 (-ax sr, as pairs,
    // secondaries kept so a tie between targets stays visible), records sorted by target, then molpile
    // (kmer-functional-profiler crates/core/src/bin/molpile.rs): duplicates to molecules, an error model fitted on
    // the sample, P(real) per SNV, and with --polish --link the consensus set to its molecules' majority and another
    // gene's molecules (a relative, a paralog) kept apart as its own haplotype. On the Zymo mocks (kfp-ablations
    // molpile-zymo, 2026-12-11), with every gene a mapping target rather than a 200-gene sample, false calls on
    // one-strain genes were 2-13 per 100 kb against 13-37, at about 10 s and 0.7 GB a sample on 16 threads
    container "${params.pfam_pileup_sif}"

    input:
    tuple val(meta), path(consensus), path(reads)

    output:
    tuple val(meta), path("${prefix}.{snv,cov,msa,link,model}.tsv"), emit: tsv
    tuple val(meta), path("${prefix}.json"), emit: summary
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: '--polish --link'
    def map_args = task.ext.map_args ?: '--secondary=yes -N 5'
    prefix = task.ext.prefix ?: "${meta.id}_pfam_molpile"
    def fqs = (reads instanceof List ? reads : [reads]).sort { f -> f.name }
    def sort_mb = task.memory ? (task.memory.toMega() * 0.4) as long : 2048
    // molpile reads one target at a time: the header, then the records sorted by target name (column 3)
    """
    minimap2 -ax sr ${map_args} -t ${task.cpus} ${consensus} ${fqs.join(' ')} -o unsorted.sam
    awk '/^@/' unsorted.sam > sorted.sam
    # sort's buffer from the task's memory: -S 50% is half the node's, past the task's limit on a deep sample, and the
    # sort's failure then left molpile a header alone (no targets, no haplotypes: pfam-arms, 5 of 11 samples)
    awk '!/^@/' unsorted.sam | LC_ALL=C sort -s -t\$'\\t' -k3,3 -S ${sort_mb}M --parallel=${task.cpus} -T . >> sorted.sam
    rm unsorted.sam
    molpile ${consensus} sorted.sam ${prefix} --threads ${task.cpus} ${args}
    rm sorted.sam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$(minimap2 --version)
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_pfam_molpile"
    """
    touch ${prefix}.snv.tsv ${prefix}.cov.tsv ${prefix}.msa.tsv ${prefix}.link.tsv ${prefix}.model.tsv ${prefix}.json
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: stub
    END_VERSIONS
    """
}
