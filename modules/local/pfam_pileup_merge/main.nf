process PFAM_PILEUP_MERGE {
    tag "${meta.id}"
    label 'process_single'

    // PFAM_PILEUP's blocks joined (bin/pfam_pileup_split.py merge) into the sample's outputs: consensus CDSs and the
    // pairs they recruited for PFAM_MOLPILE and PFAM_ASM, the tables with a block column (units are numbered within a
    // block), the counts summed and each block's stats
    container "${params.pfam_pileup_sif}"

    input:
    tuple val(meta), path(blocks, stageAs: 'blocks/*'), path(ref_json), path(split_json)

    output:
    tuple val(meta), path("${prefix}/consensus.fna"), path("${prefix}/recruited_*.fq.gz"), emit: consensus
    tuple val(meta), path("${prefix}/recruited.tsv.gz"), emit: recruited
    tuple val(meta), path("${prefix}/*.{tsv,fna,gff}"), emit: results
    tuple val(meta), path("${prefix}.ref.json"), path("${prefix}.split.json"), path("${prefix}.counts.json"), path("${prefix}.stats.json"), emit: stats
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}_pfam_pileup"
    """
    pfam_pileup_split.py merge ${prefix} ${blocks} > ${prefix}.counts.json
    mv ${prefix}/stats.json ${prefix}.stats.json
    [[ ${ref_json} == ${prefix}.ref.json ]] || cp ${ref_json} ${prefix}.ref.json
    [[ ${split_json} == ${prefix}.split.json ]] || cp ${split_json} ${prefix}.split.json
    # a sample whose blocks recruited nothing still hands PFAM_MOLPILE and PFAM_ASM their files
    [[ -e ${prefix}/consensus.fna ]] || touch ${prefix}/consensus.fna
    [[ -e ${prefix}/recruited_1.fq.gz ]] || echo -n | gzip > ${prefix}/recruited_1.fq.gz
    [[ -e ${prefix}/recruited.tsv.gz ]] || printf 'read_name\\tmate\\tseq_id\\treverse\\tweight\\n' | gzip > ${prefix}/recruited.tsv.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_pfam_pileup"
    """
    mkdir ${prefix}
    touch ${prefix}/consensus.fna ${prefix}.ref.json ${prefix}.split.json ${prefix}.counts.json ${prefix}.stats.json
    echo -n | gzip > ${prefix}/recruited_1.fq.gz
    echo -n | gzip > ${prefix}/recruited.tsv.gz
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
