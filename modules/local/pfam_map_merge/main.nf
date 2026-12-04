process PFAM_MAP_MERGE {
    tag "${meta.id}"
    label 'process_single'

    // kap map's chunks back into one file a mate: gzip members concatenate into one valid gzip, in chunk order.
    // Every mate present must have all map_chunks chunks: PFAM_MAP's task passes with one mate's file missing
    input:
    tuple val(meta), path(parts, stageAs: "parts/*")

    output:
    tuple val(meta), path("${prefix}.r*.tsv.gz"), emit: lines

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}_pfam_map"
    """
    for m in 1 2; do
        set -- parts/*.r\$m.tsv.gz
        [ -e "\$1" ] || continue
        [ \$# -eq ${meta.map_chunks} ] || { echo "mate \$m has \$# of ${meta.map_chunks} chunks" >&2; exit 1; }
        cat "\$@" > ${prefix}.r\$m.tsv.gz
    done
    [ -e ${prefix}.r1.tsv.gz ] || { echo "no mate 1" >&2; exit 1; }
    [ ${meta.single_end ? 1 : 2} -eq 1 ] || [ -e ${prefix}.r2.tsv.gz ] || { echo "no mate 2" >&2; exit 1; }
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_pfam_map"
    """
    echo -n | gzip > ${prefix}.r1.tsv.gz
    """
}
