process PFAM_MAP_REF {
    tag "${reads.size()} files"
    label 'process_medium'

    // The lookup's image (bundle.py reference, kfp 2026-12-03 on): every sample's mapping reference in one
    // scan of the release's protein sequences, as each sample's proteins are spread over all its row groups
    container "${params.pfam_lookup_sif}"

    input:
    path reads, stageAs: 'lookup/*' // every sample's *_pfam_lookup.reads.parquet and .classes.parquet
    val release // the MGnify release directory holding mgy_protein_sequences.parquet, or that file
    val floor

    output:
    path "ref/*.faa", emit: faa // <sample>.faa: the lookup's candidates and all their groups' members
    path "ref/*.json", emit: stats
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def script = task.ext.bundle_py ?: '/opt/lookup/bundle.py'
    """
    POLARS_MAX_THREADS=${task.cpus} python3 ${script} reference \\
        --reads lookup/*.reads.parquet \\
        --release ${release} \\
        --out-dir ref \\
        --floor ${floor}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        polars: \$(python3 -c 'import polars; print(polars.__version__)')
    END_VERSIONS
    """

    stub:
    """
    mkdir ref
    for f in lookup/*.reads.parquet; do s=\$(basename "\$f" .reads.parquet); s=\${s%_pfam_lookup}; touch ref/\$s.faa ref/\$s.json; done
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        polars: stub
    END_VERSIONS
    """
}
