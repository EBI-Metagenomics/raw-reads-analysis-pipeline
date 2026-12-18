process PFAM_PILEUP_SPLIT {
    tag "${meta.id}"
    label 'process_medium'

    // PFAM_PILEUP's blocks (bin/pfam_pileup_split.py): the sample's pileup reference (bin/pfam_pileup_ref.py: targets
    // with at least min_mates expected mates, neighbours with at least min_neighbour), then blocks of whole target
    // components of at most max_lines map lines (a component larger cut at its weakest links), each with its pairs'
    // lines. Two passes over the lines, both streamed through awk: the lines to targets and each read's line count, for
    // the components and the blocks; then each line to its pair's blocks (none for a pair with no target line)
    container "${params.pfam_pileup_sif}"

    input:
    tuple val(meta), path(lines, stageAs: 'map/*'), path(faa), path(proteins)
    val min_mates
    val min_neighbour
    val max_lines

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
    # and each read's lines to kept proteins (a read's lines are one run), for the reads with a target line
    ${mates.collect { f, m -> "gzip -dc ${f} | awk -F'\\t' -v OFS='\\t' -v pl=pair_lines.${m}.tsv 'FILENAME==ARGV[1]{t[\$1];next} FILENAME==ARGV[2]{k[\$1];next} {${qname}} q!=cur {if (hit) print cur, n > pl; cur=q; n=0; hit=0} (\$2 in k) {n++} (\$2 in t) {hit=1; print q, \$2, \$3} END {if (hit) print cur, n > pl}' ref/targets.ids ref/keep.ids - >> target_lines.tsv" }.join('\n    ')}
    cat pair_lines.*.tsv > pair_lines.tsv
    pfam_pileup_split.py blocks target_lines.tsv pair_lines.tsv ${max_lines} split > ${prefix}.split.json
    rm target_lines.tsv pair_lines*.tsv
    pfam_pileup_split.py refs ref split blocks > /dev/null

    # pass 2: each line to its pair's blocks (one per block of its targets), a read's lines kept together and in order (call reads them as one run);
    # every block gets a file for every mate, empty if no line goes there; lines.txt, the block's lines (its alignments
    # in call), sizes PFAM_PILEUP's memory
    for b in blocks/b*; do for m in ${mates.collect { _f, m -> m }.join(' ')}; do echo -n | gzip > \$b/r\$m.tsv.gz; done; done
    ${mates.collect { f, m -> "gzip -dc ${f} | awk -F'\\t' -v m=${m} 'FILENAME==ARGV[1]{rb[\$1]=((\$1 in rb) ? rb[\$1] \" \" : \"\") \$2;next} FILENAME==ARGV[2]{k[\$1];next} {${qname}} (q in rb) && (\$2 in k) {n=split(rb[q], bs, \" \"); for (i=1; i<=n; i++) {print | (\"gzip -1 > blocks/b\" bs[i] \"/r\" m \".tsv.gz\"); c[bs[i]]++}} END {for (b in c) print c[b] > (\"blocks/b\" b \"/lines.\" m)}' split/reads.tsv ref/keep.ids -" }.join('\n    ')}

    for b in blocks/b*; do cat \$b/lines.* 2>/dev/null | awk '{s += \$1} END {print s + 0}' > \$b/lines.txt; rm -f \$b/lines.[0-9]*; done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_pfam_pileup"
    """
    mkdir -p blocks/b0
    echo 0 > blocks/b0/lines.txt
    touch ${prefix}.ref.json ${prefix}.split.json
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
