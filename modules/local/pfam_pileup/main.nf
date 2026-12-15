process PFAM_PILEUP {
    tag "${meta.id}"
    label 'process_high'

    // kfp-pileup call on kap map's lines: the reference is the sample's map reference, the proteins whose expected
    // mates (the gather's EM) reach min_mates as targets and every other protein as a neighbour (bin/pfam_pileup_ref.py).
    // call takes every map line, not the gather's one protein a pair, so a read near-tied between proteins stays
    // ambiguous until its alignments decide it: read posteriors, a read whose best line is a neighbour's out of the
    // pileups, the EM over sources, then the reads back to nucleotides and a consensus CDS per target
    // (consensus.fna) with the pairs it recruited (recruited_{1,2}.fq.gz) for PFAM_MOLPILE. The lines reach call
    // through named pipes: unzipped, a deep sample's are 100+ GB, and call reads each mate's file once, in order
    container "${params.pfam_pileup_sif}"

    input:
    tuple val(meta), path(lines, stageAs: 'map/*'), path(faa), path(proteins), path(reads)
    val min_mates
    val min_neighbour

    output:
    tuple val(meta), path("${prefix}/consensus.fna"), path("${prefix}/recruited_*.fq.gz"), emit: consensus
    tuple val(meta), path("${prefix}/recruited.tsv.gz"), emit: recruited
    tuple val(meta), path("${prefix}/*.{tsv,fna,gff}"), emit: results // the large Parquet tables stay in work/
    tuple val(meta), path("${prefix}.ref.json"), path("${prefix}.counts.json"), path("${prefix}.stats.json"), emit: stats
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_pfam_pileup"
    def maps = (lines instanceof List ? lines : [lines]).sort { f -> f.name }
    def fqs = (reads instanceof List ? reads : [reads]).sort { f -> f.name }
    def pipes = maps.withIndex().collect { _f, i -> "r${i + 1}.tsv" }
    def keep = min_neighbour > 0 ? "awk -F'\\t' 'NR==FNR{k[\$1];next} \$2 in k' ref/keep.ids -" : 'cat'

    """
    pfam_pileup_ref.py ${faa} ${proteins} ${min_mates} ref ${min_neighbour} > ${prefix}.ref.json
    # each pipe's writer is waited on, so a failed gzip -dc fails the task rather than handing call a short file; with
    # min_neighbour, only the lines to the proteins kept (ref/keep.ids) reach call
    pids=()
    ${maps.withIndex().collect { f, i -> "mkfifo r${i + 1}.tsv && { (set -o pipefail; gzip -dc ${f} | ${keep}) > r${i + 1}.tsv & pids+=(\$!); }" }.join('\n    ')}
    kfp-pileup call ref ${prefix} ${pipes.join(' ')} \\
        ${fqs.collect { f -> "--reads ${f}" }.join(' ')} \\
        --threads ${task.cpus} \\
        --stats ${prefix}.stats.json \\
        ${args} > ${prefix}.counts.json
    for p in "\${pids[@]}"; do wait "\$p"; done
    rm -f ${pipes.join(' ')}
    ${fqs.size() == 1 ? "rm -f ${prefix}/recruited_2.fq.gz" : ''}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kfp-pileup: \$(python3 -c 'import importlib.metadata as m; print(m.version("kmer-functional-profiler"))')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_pfam_pileup"
    """
    mkdir ${prefix}
    touch ${prefix}/consensus.fna ${prefix}.ref.json ${prefix}.counts.json ${prefix}.stats.json
    echo -n | gzip > ${prefix}/recruited_1.fq.gz
    echo -n | gzip > ${prefix}/recruited.tsv.gz
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kfp-pileup: stub
    END_VERSIONS
    """
}
