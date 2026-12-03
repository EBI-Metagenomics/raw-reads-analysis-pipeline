process PFAM_MAP_MERGE {
    tag "${meta.id}"
    label 'process_single'

    // kap map's chunks back into one file a mate: gzip members concatenate into one valid gzip, in chunk order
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
        [ -e "\$1" ] && cat "\$@" > ${prefix}.r\$m.tsv.gz
    done
    ls ${prefix}.r*.tsv.gz > /dev/null
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_pfam_map"
    """
    echo -n | gzip > ${prefix}.r1.tsv.gz
    """
}
