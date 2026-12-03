process PFAM_MAP {
    tag "${meta.id}"
    label 'process_high'

    // kap map: every read of the sample (each mate apart) against its reference, the MGnify proteins its lookup
    // called and all their groups' members (PFAM_MAP_REF), in kfp-pileup call's columns then pident and length
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/diamond:2.2.8--he361c42_0'
        : 'biocontainers/diamond:2.2.8--he361c42_0'}"

    input:
    tuple val(meta), path(reads), path(faa)

    output:
    tuple val(meta), path("${prefix}.r*.tsv.gz"), emit: lines
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: '--sensitive -F 15 --top 10'
    prefix = task.ext.prefix ?: "${meta.id}_pfam_map"
    def mates = reads instanceof List ? reads : [reads]
    def runs = mates.withIndex().collect { r, i ->
        "diamond blastx --db ref.dmnd --query ${r} --threads ${task.cpus} ${args} " +
        "--outfmt 6 qseqid sseqid bitscore qstart qend sstart send qframe btop pident length " +
        "--out ${prefix}.r${i + 1}.tsv && gzip ${prefix}.r${i + 1}.tsv"
    }.join('\n    ')
    """
    diamond makedb --in ${faa} --db ref --threads ${task.cpus}
    ${runs}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        diamond: \$(diamond version 2>&1 | sed 's/^diamond version //')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_pfam_map"
    """
    echo -n | gzip > ${prefix}.r1.tsv.gz
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        diamond: stub
    END_VERSIONS
    """
}
