process PFAM_PILEUP {
    tag "${meta.id} b${meta.block}"
    label 'process_high'

    // kfp-pileup call on one block of PFAM_PILEUP_SPLIT: its targets and every neighbour of the sample as the reference,
    // its pairs' map lines (all a pair's lines to those proteins, not the gather's one protein a pair, so a read
    // near-tied between proteins stays ambiguous until its alignments decide it): read posteriors, a read whose best
    // line is a neighbour's out of the pileups, the EM over sources, then the reads back to nucleotides and a consensus
    // CDS per target with the pairs it recruited. The lines reach call through named pipes, read once and in order.
    // PFAM_PILEUP_MERGE joins the blocks
    container "${params.pfam_pileup_sif}"

    input:
    tuple val(meta), path(block), path(reads)

    output:
    tuple val(meta), path("${prefix}", type: 'dir'), emit: block
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_b${meta.block}"
    def fqs = (reads instanceof List ? reads : [reads]).sort { f -> f.name }
    def mates = (1..fqs.size()).toList()
    """
    export PYTHONFAULTHANDLER=1  # a crash in native code (exit 139) prints the Python stack to .command.err
    # each pipe's writer is waited on, so a failed gzip -dc fails the task rather than handing call a short file
    pids=()
    ${mates.collect { m -> "mkfifo r${m}.tsv && { gzip -dc ${block}/r${m}.tsv.gz > r${m}.tsv & pids+=(\$!); }" }.join('\n    ')}
    kfp-pileup call ${block} ${prefix} ${mates.collect { m -> "r${m}.tsv" }.join(' ')} \\
        ${fqs.collect { f -> "--reads ${f}" }.join(' ')} \\
        --threads ${task.cpus} \\
        --stats ${prefix}/stats.json \\
        ${args} > counts.json
    mv counts.json ${prefix}/counts.json
    cp ${block}/owned.ids ${prefix}/  # the targets merge keeps from this block
    for p in "\${pids[@]}"; do wait "\$p"; done
    rm -f ${mates.collect { m -> "r${m}.tsv" }.join(' ')}
    ${fqs.size() == 1 ? "rm -f ${prefix}/recruited_2.fq.gz" : ''}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kfp-pileup: \$(python3 -c 'import importlib.metadata as m; print(m.version("kmer-functional-profiler"))')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_b${meta.block}"
    """
    mkdir ${prefix}
    touch ${prefix}/consensus.fna ${prefix}/counts.json ${prefix}/stats.json
    echo -n | gzip > ${prefix}/recruited_1.fq.gz
    echo -n | gzip > ${prefix}/recruited.tsv.gz
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kfp-pileup: stub
    END_VERSIONS
    """
}
