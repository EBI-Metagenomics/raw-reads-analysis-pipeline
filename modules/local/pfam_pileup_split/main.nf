process PFAM_PILEUP_SPLIT {
    tag "${meta.id}"
    label 'process_medium'

    // PFAM_PILEUP's blocks (bin/pfam_pileup_split.py): the sample's pileup reference (bin/pfam_pileup_ref.py: targets
    // with at least min_mates expected mates, neighbours with at least min_neighbour), then blocks of whole target
    // components of at most max_mates expected mates, each with its pairs' map lines. Two passes over the lines, both
    // streamed through awk: the lines to targets, for the components and each pair's block; then each line to its
    // pair's block (none for a pair with no target line, or for a line to another block's target)
    container "${params.pfam_pileup_sif}"

    input:
    tuple val(meta), path(lines, stageAs: 'map/*'), path(faa), path(proteins)
    val min_mates
    val min_neighbour
    val max_mates

    output:
    tuple val(meta), path("blocks/b*", type: 'dir'), emit: blocks
    tuple val(meta), path("${prefix}.ref.json"), path("${prefix}.split.json"), emit: stats
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}_pfam_pileup"
    def maps = (lines instanceof List ? lines : [lines]).sort { f -> f.name }
    def mates = maps.withIndex().collect { f, i -> [f, i + 1] }
    // a read's name without the /1 or /2 some FASTQ files end it with, as the gather and call pair mates
    def qname = 'q = $1; sub(/\\/[12]$/, "", q)'
    """
    pfam_pileup_ref.py ${faa} ${proteins} ${min_mates} ref ${min_neighbour} > ${prefix}.ref.json

    # pass 1: the lines to targets (read, protein, bits), for the components and each pair's block
    set -o pipefail
    : > target_lines.tsv
    ${mates.collect { f, m -> "gzip -dc ${f} | awk -F'\\t' -v OFS='\\t' 'NR==FNR{t[\$1];next} \$2 in t {${qname}; print q, \$2, \$3}' ref/targets.ids - >> target_lines.tsv" }.join('\n    ')}
    pfam_pileup_split.py blocks target_lines.tsv ${proteins} ${max_mates} split > ${prefix}.split.json
    rm target_lines.tsv
    pfam_pileup_split.py refs ref split blocks > /dev/null

    # pass 2: each line to its pair's blocks (one per block of its targets), a read's lines kept together and in order (call reads them as one run);
    # every block gets a file for every mate, empty if no line goes there
    for b in blocks/b*; do for m in ${mates.collect { _f, m -> m }.join(' ')}; do echo -n | gzip > \$b/r\$m.tsv.gz; done; done
    ${mates.collect { f, m -> "gzip -dc ${f} | awk -F'\\t' -v m=${m} 'FILENAME==ARGV[1]{rb[\$1]=((\$1 in rb) ? rb[\$1] \" \" : \"\") \$2;next} FILENAME==ARGV[2]{k[\$1];next} {${qname}} (q in rb) && (\$2 in k) {n=split(rb[q], bs, \" \"); for (i=1; i<=n; i++) print | (\"gzip -1 > blocks/b\" bs[i] \"/r\" m \".tsv.gz\")}' split/reads.tsv ref/keep.ids -" }.join('\n    ')}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_pfam_pileup"
    """
    mkdir -p blocks/b0
    touch ${prefix}.ref.json ${prefix}.split.json
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
