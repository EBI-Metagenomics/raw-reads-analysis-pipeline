process PFAM_MAP_SPLIT {
    tag "${meta.id}"
    label 'process_medium'

    // kap map's chunks: a sample's reads, pairs kept together, in parts of pfam_map_chunk_reads, as r<mate>.part_<n>.fq.gz
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/seqkit:2.9.0--h9ee0642_0'
        : 'biocontainers/seqkit:2.9.0--h9ee0642_0'}"

    input:
    tuple val(meta), path(reads, stageAs: "in/r?.fq.gz")
    val chunk_reads

    output:
    tuple val(meta), path("split/r*.part_*.fq.gz"), emit: chunks
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def mates = reads instanceof List ? reads : [reads]
    def input = mates.size() == 2 ? "-1 ${mates[0]} -2 ${mates[1]}" : "${mates[0]}"
    """
    seqkit split2 ${input} -s ${chunk_reads} -O split -e .gz -j ${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        seqkit: \$(seqkit version | sed 's/^seqkit v//')
    END_VERSIONS
    """

    stub:
    """
    mkdir split
    echo -n | gzip > split/r1.part_001.fq.gz
    touch versions.yml
    """
}
