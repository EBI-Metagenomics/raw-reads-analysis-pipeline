process PFAM_MAP_GATHER {
    tag "${meta.id}"
    label 'process_medium'

    // kap map's gather (kmer-functional-profiler bundle.py gather, 2026-12-09 on): an EM over the sample's every clean
    // map line, P(protein | mate) ~ pi * 2^(0.25 * bits), each mate to one protein. On the Zymo mocks' genome-expected
    // bench it was 73-96% right against 64-96% for the lookup's counts within 4 bits. From kfp 2026-12-10 a pair whose
    // mates share proteins is one unit over them (bits summed) and both mates get its call: 82.5% right against 81.8%
    // on ERR2984773. Its own image, the lookup's by default, so a new gather image does not run the lookup again under
    // -resume
    container "${params.pfam_map_gather_sif ?: params.pfam_lookup_sif}"

    input:
    tuple val(meta), path(lines) // <id>_pfam_map.r1.tsv.gz [r2]

    output:
    tuple val(meta), path("${prefix}.proteins.tsv"), emit: proteins
    tuple val(meta), path("${prefix}.calls.parquet"), emit: calls
    tuple val(meta), path("${prefix}.summary.json"), emit: summary
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def script = task.ext.bundle_py ?: '/opt/lookup/bundle.py'
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_pfam_gather"
    def maps = (lines instanceof List ? lines : [lines]).sort { f -> f.name }
    """
    POLARS_MAX_THREADS=${task.cpus} python3 ${script} gather --map ${maps.join(' ')} --out ${prefix} ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        polars: \$(python3 -c 'import polars; print(polars.__version__)')
        numpy: \$(python3 -c 'import numpy; print(numpy.__version__)')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_pfam_gather"
    """
    touch ${prefix}.proteins.tsv ${prefix}.calls.parquet ${prefix}.summary.json
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        polars: stub
    END_VERSIONS
    """
}
