process PFAM_ASM {
    tag "${meta.id}"
    label 'process_medium'

    // The assembly route beside the pileup (kmer-functional-profiler python/kfp_pileup/assemble.py): PFAM_PILEUP's
    // recruited pairs aligned again by DIAMOND blastx to the sample's map reference, a de Bruijn graph per target
    // component, haplotypes as paths phased by read pairs, then each path to its best protein: a target's main path,
    // its haplotypes and fragments, another protein's reads (reassigned), or a relative under 90% to every protein
    // (out_of_reference, which the pileup cannot reach); a target whose paths fail the four-gamete test is an
    // unresolved family, not haplotypes. On the Zymo mocks (kfp-ablations error-model-zymo, 2026-12-14) 109 false
    // haplotypes over 1,107 one-strain targets, where the pileup route's mixture makes 429; about half the targets
    // come back whole, the rest as fragments at low depth
    container "${params.pfam_asm_sif ?: params.pfam_pileup_sif}"

    input:
    tuple val(meta), path(consensus), path(reads), path(recruited), path(faa)

    output:
    tuple val(meta), path("${prefix}/haplotypes.{tsv,fna}"), emit: haplotypes
    tuple val(meta), path("${prefix}.json"), emit: summary
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_pfam_asm"
    def fqs = (reads instanceof List ? reads : [reads]).sort { f -> f.name }
    """
    # a crash in native code (exit 139) prints the Python stack to .command.err
    export PYTHONFAULTHANDLER=1
    kfp-pileup asm ${faa} ${consensus} ${prefix} \\
        ${fqs.collect { f -> "--reads ${f}" }.join(' ')} \\
        --assignments ${recruited} \\
        --threads ${task.cpus} ${args} > ${prefix}.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kfp-pileup: \$(python3 -c 'import importlib.metadata as m; print(m.version("kmer-functional-profiler"))')
        diamond: \$(diamond version 2>&1 | sed 's/^.*version //')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_pfam_asm"
    """
    mkdir ${prefix}
    touch ${prefix}/haplotypes.tsv ${prefix}/haplotypes.fna ${prefix}.json
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kfp-pileup: stub
    END_VERSIONS
    """
}
