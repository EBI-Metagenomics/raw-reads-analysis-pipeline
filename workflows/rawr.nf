/*
    ~~~~~~~~~~~~~~~~~~
    Imports
    ~~~~~~~~~~~~~~~~~~
*/
include { DOWNLOAD_FROM_FIRE } from '../modules/ebi-metagenomics/downloadfromfire/main'
include { FETCHDB } from '../subworkflows/local/fetchdb/main'
include { QC } from '../subworkflows/local/qc/main'
include { READSMERGE } from '../subworkflows/local/readsmerge/main'
include { DECONTAM_SHORTREAD } from '../subworkflows/local/decontam_shortread/main'
include { DECONTAM_LONGREAD } from '../subworkflows/local/decontam_longread/main'
include { MOTUS_KRONA } from '../subworkflows/local/motus_krona/main'
include { ADDHEADER_GZIP as ADDHEADER_GZIP_RRNA } from '../modules/local/addheader_gzip/main'
include { ADDHEADER_GZIP as ADDHEADER_GZIP_MOTUS } from '../modules/local/addheader_gzip/main'
include { ADDHEADER_GZIP as ADDHEADER_GZIP_PFAM } from '../modules/local/addheader_gzip/main'
include { BBMAP_REFORMAT_STANDARDISE } from '../modules/ebi-metagenomics/bbmap/reformat_standardise/main'
include { BBMAP_REPAIR } from '../modules/nf-core/bbmap/repair/main'
include { SEQKIT_SHUFFLE_FASTA } from '../modules/local/seqkit_shuffle_fasta/main'

include { RRNA_EXTRACTION } from '../subworkflows/local/rrna_extraction/main'
include { MAPSEQ_OTU_KRONA } from '../subworkflows/ebi-metagenomics/mapseq_otu_krona/main'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { MULTIQC as MULTIQC_RUN } from '../modules/nf-core/multiqc/main'
include { MULTIQC as MULTIQC_STUDY } from '../modules/nf-core/multiqc/main'
include { PFAM_LOOKUP } from '../modules/local/pfam_lookup/main'
include { PFAM_LOOKUP_MERGE } from '../modules/local/pfam_lookup_merge/main'
include { PFAM_MAP_REF } from '../modules/local/pfam_map_ref/main'
include { PFAM_MAP } from '../modules/local/pfam_map/main'
include { PFAM_MAP_SPLIT } from '../modules/local/pfam_map_split/main'
include { PFAM_MAP_MERGE } from '../modules/local/pfam_map_merge/main'
include { PFAM_MAP_GATHER } from '../modules/local/pfam_map_gather/main'
include { PFAM_PILEUP_SPLIT } from '../modules/local/pfam_pileup_split/main'
include { PFAM_PILEUP } from '../modules/local/pfam_pileup/main'
include { PFAM_PILEUP_MERGE } from '../modules/local/pfam_pileup_merge/main'
include { PFAM_MOLPILE } from '../modules/local/pfam_molpile/main'
include { PFAM_ASM } from '../modules/local/pfam_asm/main'
include { PROFILE_HMMSEARCH_PFAM } from '../subworkflows/local/profile_hmmsearch_pfam/main'
include { samplesheetToList } from 'plugin/nf-schema'


workflow PIPELINE {
    main:
    println(new File("${projectDir}/assets/header.txt").text)

    ch_versions = channel.empty()

    // Fetch databases
    db_ch = channel
        .from(
            params.databases.collect { k, v ->
                if (v instanceof Map) {
                    if (v.containsKey('chunked') && v['chunked']) {
                        v.collect { k_, v_ ->
                            if (v_ instanceof Map) {
                                if (v_.containsKey('files')) {
                                    return [id: k, chunk_id: k_] + v_
                                }
                            }
                        }
                    } else if (v.containsKey('files')) {
                        return [id: k] + v
                    }
                }
            }.flatten()
        )
        .filter { it -> it }

    FETCHDB(db_ch, "${launchDir}/${params.databases.cache_path}")
    dbs_path_ch = FETCHDB.out.dbs

    dbs_path_ch
        .branch { meta, _fp ->
            motus: meta.id == 'motus'
            host_genome: meta.id == 'host_genome'
            host_genome_minimap2: meta.id == 'host_genome_minimap2'
            phix: meta.id == 'phix'
            rfam: meta.id == 'rfam'
            silva_ssu: meta.id == 'silva_ssu'
            silva_lsu: meta.id == 'silva_lsu'
            pfam: meta.id == 'pfam'
        }
        .set { dbs }

    // Parse samplesheet and fetch reads
    def groupReads = { sample, fq1, fq2, single_end, instrument_platform ->
        def single_file = (fq2 == [])
        [
            [
                'id': sample,
                'single_end': single_end,
                'interleaved': (!single_end) && single_file,
                'instrument_platform': instrument_platform,
            ],
            single_file ? [fq1] : [fq1, fq2],
        ]
    }
    samplesheet = channel.fromList(samplesheetToList(params.samplesheet, "${workflow.projectDir}/assets/schema_input.json"))
        .map(groupReads)

    if (params.use_fire_download) {
        /*
         * For private studies we need to bypass Nextflow S3 integration until https://github.com/nextflow-io/nextflow/issues/4873 is fixed
         * The EBI parameter is needed as this only works on EBI network, FIRE is not accessible otherwise
        */
        DOWNLOAD_FROM_FIRE(
            samplesheet
        )

        ch_versions = ch_versions.mix(DOWNLOAD_FROM_FIRE.out.versions.first())
        fetch_reads_transformed = DOWNLOAD_FROM_FIRE.out.downloaded_files
    } else {
        fetch_reads_transformed = samplesheet.map { meta, reads -> [meta, reads.collect{ it -> file(it) }]}
    }

    classified_reads = fetch_reads_transformed.map { meta, reads ->
        // Long reads
        if (["OXFORD_NANOPORE", "PACBIO_SMRT"].contains(meta.instrument_platform)) {
            return [meta + [long_reads: true], reads]
        }
        else {
            return [meta + [short_reads: true], reads]
        }
    }

    classified_reads
        .filter { meta, _reads -> (meta.long_reads && (!meta.single_end)) }
        .collect { meta, _reads ->
            error "Error: Long reads (OXFORD_NANOPORE or PACBIO_SMRT) cannot be paired-end — ${meta}"
        }

    if (!params.skip_standardise) {
        // Standardise headers, De-interleave interleaved paired-end reads
        standardise_input = classified_reads.multiMap{
            meta, reads ->
            reads: [meta, reads]
            interleaved: meta.interleaved
        }
        BBMAP_REFORMAT_STANDARDISE(
            standardise_input.reads,
            standardise_input.interleaved,
            'fastq.gz'
        )
        ch_versions = ch_versions.mix(BBMAP_REFORMAT_STANDARDISE.out.versions)
        classified_reads = BBMAP_REFORMAT_STANDARDISE.out.reformated

        // Remove un-paired reads (if they should be paired)
        paired_single_reads = classified_reads
            .branch { meta, _reads ->
                single: meta.single_end
                paired: !meta.single_end
            }
        BBMAP_REPAIR(paired_single_reads.paired, false)
        ch_versions = ch_versions.mix(BBMAP_REPAIR.out.versions)
        classified_reads = BBMAP_REPAIR.out.repaired.mix(paired_single_reads.single)
    }

    // QC
    if (params.skip_qc) {
        classified_reads.set { qc_reads }
        qc_stats = channel.empty()
    }
    else {
        QC(classified_reads)
        ch_versions = ch_versions.mix(QC.out.versions)

        qc_reads = QC.out.fastq
        qc_stats = QC.out.fastp_json

        qc_read_counts = qc_stats.map {
            meta, json_file ->
            def json = new groovy.json.JsonSlurper().parseText(json_file.text)
            return tuple(
                meta,
                tuple(
                    json["summary"]["before_filtering"]["total_reads"],
                    json["summary"]["after_filtering"]["total_reads"],
                )
            )
        }

        qc_reads = qc_reads.join(qc_read_counts)
        .map{ meta, reads, counts ->
            tuple(
                meta + ['read_count': counts[0], 'qc_read_count': counts[1]],
                reads
            )
        }
        .filter{ meta, _reads -> meta.qc_read_count > 0 }
    }


    // DECONTAMINATION
    decontam_stats = channel.empty()

    if (params.skip_decontam) {
        qc_reads.set { clean_reads }
    }
    else {
        qc_reads
            .branch { meta, _reads ->
                short_reads: meta.short_reads
                long_reads: meta.long_reads
            }
            .set { reads_to_analyse }

        DECONTAM_SHORTREAD(
            reads_to_analyse.short_reads,
            dbs.host_genome,
            dbs.phix,
        )
        ch_versions = ch_versions.mix(DECONTAM_SHORTREAD.out.versions)

        DECONTAM_LONGREAD(
            reads_to_analyse.long_reads,
            dbs.host_genome_minimap2,
        )
        ch_versions = ch_versions.mix(DECONTAM_LONGREAD.out.versions)

        clean_reads = DECONTAM_SHORTREAD.out.decontaminated_reads.mix(DECONTAM_LONGREAD.out.decontaminated_reads)

    }

    // Merge reads
    READSMERGE(clean_reads)
    merged_reads = READSMERGE.out.reads_fasta

    // Get post-decontam stats
    decontam_stats = READSMERGE.out.fastp_summary_json

    decontam_read_counts = decontam_stats.map {
        meta, json_file ->
        def json = new groovy.json.JsonSlurper().parseText(json_file.text)
        return tuple(
            meta,
            tuple(
                json["summary"]["before_filtering"]["total_reads"],
                json["summary"]["after_filtering"]["total_reads"],
            )
        )
    }

    clean_reads = clean_reads
        .join(decontam_read_counts)
        .map{ meta, reads, counts ->
            tuple(
                meta + [
                    'clean_read_count': counts[0],
                    'merged_read_count': counts[1],
                ],
                reads
            )
        }
    .filter{ meta, _reads -> meta.clean_read_count > 0 }

    merged_reads = merged_reads
        .join(decontam_read_counts)
        .map{ meta, reads, counts ->
            tuple(
                meta + [
                    'clean_read_count': counts[0],
                    'merged_read_count': counts[1],
                ],
                reads
            )
        }
        .filter{ meta, _reads -> meta.merged_read_count > 0 }

    if (params.skip_taxonomic) {
        motus_status = clean_reads.map { meta, _fp -> [meta.id, false] }
        silvassu_status = merged_reads.map { meta, _fp -> [meta.id, false] }
        silvalsu_status = merged_reads.map { meta, _fp -> [meta.id, false] }
    }
    else {
        // mOTUs
        motus_db = dbs.motus
            .map { meta, fp ->
                file("${fp}/${meta.files.base_dir}")
            }
            .first()

        MOTUS_KRONA(
            clean_reads,
            motus_db,
        )
        ch_versions = ch_versions.mix(MOTUS_KRONA.out.versions)

        motus_out_ch = MOTUS_KRONA.out.krona
            .join(clean_reads, remainder: true)
            .map { meta, result, _reads ->
                def result_ = []
                def out_fn = "${meta.id}.txt"
                if (result && result.exists()) {
                    result_ = result
                    out_fn = false
                }
                return [meta, result_, out_fn]
            }
        ADDHEADER_GZIP_MOTUS(
            motus_out_ch,
            "# ${params.results_file_headers.motus_taxonomy.join('\t')}",
            true
        )

        // rrna_extraction
        rfam_db = dbs.rfam
            .map { meta, fp ->
                file("${fp}/${meta.files.models}")
            }
            .first()

        claninfo_db = dbs.rfam
            .map { meta, fp ->
                file("${fp}/${meta.files.claninfo}")
            }
            .first()

        RRNA_EXTRACTION(
            merged_reads,
            rfam_db,
            claninfo_db,
        )
        ch_versions = ch_versions.mix(RRNA_EXTRACTION.out.versions)

        lsu_db = dbs.silva_lsu
            .map { meta, fp ->
                [
                    [
                        file("${fp}/${meta.files.fasta}"),
                        file("${fp}/${meta.files.tax}"),
                        file("${fp}/${meta.files.otu}"),
                        file("${fp}/${meta.files.mscluster}"),
                        meta.id,
                    ]
                ]
            }
            .first()

        ssu_db = dbs.silva_ssu
            .map { meta, fp ->
                [
                    [
                        file("${fp}/${meta.files.fasta}"),
                        file("${fp}/${meta.files.tax}"),
                        file("${fp}/${meta.files.otu}"),
                        file("${fp}/${meta.files.mscluster}"),
                        meta.id,
                    ]
                ]
            }
            .first()

        lsu_ch = RRNA_EXTRACTION.out.lsu_fasta
            .join(merged_reads, remainder: true)
            .map{ meta, seqs, _reads -> [meta + ['db_label': 'SILVA-LSU'], seqs]}
            .combine(lsu_db)
        ssu_ch = RRNA_EXTRACTION.out.ssu_fasta
            .join(merged_reads, remainder: true)
            .map{ meta, seqs, _reads -> [meta + ['db_label': 'SILVA-SSU'], seqs]}
            .combine(ssu_db)
        rrna_ch = lsu_ch.mix(ssu_ch)
        rrna_chs = rrna_ch.multiMap { meta, seqs, db ->
            seqs: [meta, seqs]
            db: db
        }

        MAPSEQ_OTU_KRONA(
            rrna_chs.seqs.filter{ _meta, fp -> fp },
            rrna_chs.db
        )
        ch_versions = ch_versions.mix(MAPSEQ_OTU_KRONA.out.versions)


        rrna_out_ch = MAPSEQ_OTU_KRONA.out.krona_input
            .join(rrna_chs.seqs, remainder: true)
            .map { meta, result, _reads ->
                def result_ = []
                def out_fn = "${meta.id}.txt"
                if (result && result.exists()) {
                    result_ = result
                    out_fn = false
                }
                return [meta, result_, out_fn]
            }
        ADDHEADER_GZIP_RRNA(
            rrna_out_ch,
            "# ${params.results_file_headers.silva_taxonomy.join('\t')}",
            true
        )

        motus_status = MOTUS_KRONA.out.krona
        .map { meta, fp -> [meta.id, fp.exists() & (fp.readLines().size() > 0)]}

        silvassu_status = MAPSEQ_OTU_KRONA.out.krona_input
        .filter { meta, _fp -> meta.db_label == 'SILVA-SSU' }
        .map { meta, fp -> [meta.id, fp.exists() & (fp.readLines().size() > 0)]}

        silvalsu_status = MAPSEQ_OTU_KRONA.out.krona_input
        .filter { meta, _fp -> meta.db_label == 'SILVA-LSU' }
        .map { meta, fp -> [meta.id, fp.exists() & (fp.readLines().size() > 0)]}

    }

    if (params.skip_functional) {
        pfam_status = merged_reads.map { meta, _fp -> [meta.id, false] }
    }
    else {
        // Pfam profiling
        pfam_db = dbs.pfam
            .map { meta, fp ->
                file("${fp}/${meta.files.hmm}")
            }

        if (params.hmmsearch_subsampling == -1) {
            pfam_reads = merged_reads
        }
        else {
            SEQKIT_SHUFFLE_FASTA(merged_reads, params.hmmsearch_subsampling, true)
            pfam_reads = SEQKIT_SHUFFLE_FASTA.out.fasta
        }

        PROFILE_HMMSEARCH_PFAM(
            pfam_reads,
            pfam_db,
        )
        ch_versions = ch_versions.mix(PROFILE_HMMSEARCH_PFAM.out.versions)

        // Reads' Pfam alignments against the MGnify lookup bundle
        if (params.pfam_lookup.toString().toBoolean()) {
            if (!(params.pfam_search_engine in ['nail', 'kfpfam']) || !params.pfam_alignments.toString().toBoolean()) {
                error(
                    "pfam_lookup profiles the Pfam alignments, which only pfam_search_engine 'nail' or 'kfpfam' " +
                    "writes, with pfam_alignments on."
                )
            }
            if (!(params.pfam_lookup_bundle && params.pfam_lookup_sif)) {
                error(
                    "pfam_lookup needs pfam_lookup_bundle, the bundle of kmer-functional-profiler's lookup-index " +
                    "for the Pfam this run searches, and pfam_lookup_sif, the image from hpc/pfam-arms/lookup_setup.sh."
                )
            }
            // Parts of about pfam_lookup_chunk_size of alignments, each a run of families, so that a part reads and
            // decodes only its own families' blocks of the bundle; then merged, as a read's best call may be in any part
            def lookup_bundle = file(params.pfam_lookup_bundle, checkIfExists: true)
            def ch_lookup_parts = PROFILE_HMMSEARCH_PFAM.out.alignments.flatMap { meta, aln ->
                def bytes = (aln instanceof List ? aln : [aln]).sum { f -> f.size() }
                def n = Math.max(1, Math.ceil(bytes / MemoryUnit.of(params.pfam_lookup_chunk_size.toString()).toBytes()) as int)
                (1..n).collect { i -> tuple(meta + [lookup_part: i, lookup_parts: n], aln, "${i}/${n}") }
            }
            PFAM_LOOKUP(
                ch_lookup_parts,
                lookup_bundle,
                params.pfam_lookup_floor,
                params.pfam_lookup_k,
                params.pfam_lookup_second,
                params.pfam_lookup_margin,
            )
            PFAM_LOOKUP_MERGE(
                PFAM_LOOKUP.out.reads
                    .map { meta, reads ->
                        def sample = meta.findAll { k, _v -> !(k in ['lookup_part', 'lookup_parts']) }
                        tuple(groupKey(sample, meta.lookup_parts), reads)
                    }
                    .groupTuple()
                    // each part's calls and, beside them, its groups (.classes.parquet)
                    .map { key, parts -> tuple(key.getGroupTarget(), parts.flatten()) },
                lookup_bundle,
                params.pfam_lookup_floor,
            )
            ch_versions = ch_versions.mix(PFAM_LOOKUP.out.versions, PFAM_LOOKUP_MERGE.out.versions)

            // kap map: each sample's reference (its lookup's candidates and all their groups' members) from one
            // scan of the release for the whole run, then every read (each mate) against it by DIAMOND
            if (params.pfam_map.toString().toBoolean()) {
                if (!params.pfam_map_release) {
                    error("pfam_map needs pfam_map_release, the MGnify release holding mgy_protein_sequences.parquet.")
                }
                PFAM_MAP_REF(
                    PFAM_LOOKUP_MERGE.out.reads
                        .mix(PFAM_LOOKUP_MERGE.out.classes)
                        .map { _meta, f -> f }
                        .collect(),
                    params.pfam_map_release,
                    params.pfam_lookup_floor,
                )
                ch_map_ref = PFAM_MAP_REF.out.faa
                    .flatten()
                    .map { f -> tuple(f.baseName, f) }
                // chunks of pfam_map_chunk_reads reads (pairs stay together), so a deep library is many bounded tasks;
                // map_chunk orders them, map_chunks closes each sample's group, and PFAM_MAP_MERGE joins each mate's
                if (params.pfam_map_chunk_reads.toString().toLong() > 0) {
                    PFAM_MAP_SPLIT(clean_reads, params.pfam_map_chunk_reads)
                    ch_versions = ch_versions.mix(PFAM_MAP_SPLIT.out.versions)
                    ch_map_chunks = PFAM_MAP_SPLIT.out.chunks.flatMap { meta, fs ->
                        // r1.part_001.fq.gz, r2.part_001.fq.gz: one chunk a part, its mates in order
                        def parts = (fs instanceof List ? fs : [fs])
                            .groupBy { f -> f.name.replaceFirst(/^r\d\./, '') }
                            .sort { kv -> kv.key }
                        parts.values().withIndex().collect { mates, i ->
                            tuple(meta.id, meta + [map_chunk: i + 1, map_chunks: parts.size()], mates.sort { f -> f.name })
                        }
                    }
                } else {
                    ch_map_chunks = clean_reads.map { meta, reads -> tuple(meta.id, meta + [map_chunk: 1, map_chunks: 1], reads) }
                }
                ch_map_chunks = ch_map_chunks
                    .combine(ch_map_ref, by: 0)
                    .map { _id, meta, reads, faa -> tuple(meta, reads, faa) }
                PFAM_MAP(ch_map_chunks)
                PFAM_MAP_MERGE(
                    PFAM_MAP.out.lines
                        .map { meta, f -> tuple(groupKey(meta.findAll { k, _v -> k != 'map_chunk' }, meta.map_chunks), f) }
                        .groupTuple()
                        .map { meta, fs -> tuple(meta.getGroupTarget(), fs.flatten()) }
                )
                // the gather: each mate to one protein, by an EM over the sample's every map line
                PFAM_MAP_GATHER(PFAM_MAP_MERGE.out.lines)
                ch_versions = ch_versions.mix(PFAM_MAP_REF.out.versions, PFAM_MAP.out.versions, PFAM_MAP_GATHER.out.versions)

                // the pileup: kfp-pileup call on every map line (the gather only picks which proteins pile up),
                // then the recruited pairs against the consensus CDSs by minimap2 and molpile
                if (params.pfam_pileup.toString().toBoolean()) {
                    if (!params.pfam_pileup_sif) {
                        error("pfam_pileup needs pfam_pileup_sif, the image of kmer-functional-profiler's crates/py/Dockerfile.pileup.")
                    }
                    // call per block of whole target components (PFAM_PILEUP_SPLIT), each block its own task, then the
                    // blocks joined per sample
                    ch_split_in = PFAM_MAP_MERGE.out.lines
                        .map { meta, lines -> tuple(meta.id, meta, lines) }
                        .join(ch_map_ref, by: 0)
                        .join(PFAM_MAP_GATHER.out.proteins.map { meta, p -> tuple(meta.id, p) }, by: 0)
                        .map { _id, meta, lines, faa, proteins -> tuple(meta, lines, faa, proteins) }
                    PFAM_PILEUP_SPLIT(
                        ch_split_in, params.pfam_pileup_min_mates, params.pfam_pileup_min_neighbour,
                        params.pfam_pileup_block_lines,
                    )
                    ch_blocks = PFAM_PILEUP_SPLIT.out.blocks
                        .flatMap { meta, dirs ->
                            def ds = dirs instanceof List ? dirs : [dirs]
                            // lines: the block's map lines (its alignments in call), for PFAM_PILEUP's memory
                            ds.collect { d -> tuple(meta.id, meta + [block: d.name.substring(1) as int, blocks: ds.size(),
                                                                     lines: d.resolve('lines.txt').text.trim() as long], d) }
                        }
                        .combine(clean_reads.map { meta, reads -> tuple(meta.id, reads) }, by: 0)
                        .map { _id, meta, block, reads -> tuple(meta, block, reads) }
                    PFAM_PILEUP(ch_blocks)
                    PFAM_PILEUP_MERGE(
                        PFAM_PILEUP.out.block
                            .map { meta, d -> tuple(groupKey(meta.id, meta.blocks), d) }
                            .groupTuple()
                            .map { key, ds -> tuple(key.getGroupTarget(), ds) }
                            .join(PFAM_PILEUP_SPLIT.out.stats.map { meta, r, sp -> tuple(meta.id, meta, r, sp) }, by: 0)
                            .map { _id, ds, meta, r, sp -> tuple(meta, ds, r, sp) }
                    )
                    PFAM_MOLPILE(PFAM_PILEUP_MERGE.out.consensus)
                    ch_versions = ch_versions.mix(
                        PFAM_PILEUP_SPLIT.out.versions, PFAM_PILEUP.out.versions.first(), PFAM_PILEUP_MERGE.out.versions,
                        PFAM_MOLPILE.out.versions,
                    )
                    // the assembly route on the same recruited pairs: haplotypes as graph paths, relatives the
                    // pileup cannot reach, gene families flagged
                    if (params.pfam_asm.toString().toBoolean()) {
                        PFAM_ASM(
                            PFAM_PILEUP_MERGE.out.consensus
                                .join(PFAM_PILEUP_MERGE.out.recruited)
                                .map { meta, consensus, reads, recruited -> tuple(meta.id, meta, consensus, reads, recruited) }
                                .join(ch_map_ref, by: 0)
                                .map { _id, meta, consensus, reads, recruited, faa -> tuple(meta, consensus, reads, recruited, faa) }
                        )
                        ch_versions = ch_versions.mix(PFAM_ASM.out.versions)
                    }
                }
            }
        }

        pfam_out_ch = PROFILE_HMMSEARCH_PFAM.out.profile
            .join(clean_reads, remainder: true)
            .map { meta, result, _reads ->
                def result_ = []
                def out_fn = "${meta.id}.txt"
                if (result && result.exists()) {
                    result_ = result
                    out_fn = false
                }
                return [meta, result_, out_fn]
            }
        ADDHEADER_GZIP_PFAM(pfam_out_ch, false, true)

        pfam_status = PROFILE_HMMSEARCH_PFAM.out.profile
            .map { meta, fp -> [meta.id, fp.exists() && (fp.readLines().size() > 1)] }
    }

    // MultiQC
    ch_multiqc_config = channel.fromPath(
        "${projectDir}/assets/multiqc_config.yml",
        checkIfExists: true
    )
    ch_multiqc_custom_config = params.multiqc_config
        ? channel.fromPath(params.multiqc_config, checkIfExists: true)
        : channel.empty()
    ch_multiqc_logo = params.multiqc_logo
        ? channel.fromPath(params.multiqc_logo, checkIfExists: true)
        : channel.empty()

    trim_meta = { meta, v ->
        [
            [
                id: meta.id,
                single_end: meta.single_end,
                instrument_platform: meta.instrument_platform,
            ],
            v,
        ]
    }

    // per Run
    multiqc_run_ch = qc_stats
        .map(trim_meta)
        .mix(decontam_stats.map(trim_meta))
        .groupTuple()

    MULTIQC_RUN(
        multiqc_run_ch,
        [],
        ch_multiqc_config.toList(),
        ch_multiqc_custom_config.toList(),
        ch_multiqc_logo.toList(),
        [],
        [],
    )

    // Study
    multiqc_study_ch = qc_stats
        .map(trim_meta)
        .mix(decontam_stats.map(trim_meta))
        .groupTuple()
        .multiMap { meta, files ->
            names: (1..files.size()).collect { meta.id }
            files: files
        }
    multiqc_study_ch = channel
        .value([id: "study"])
        .combine(multiqc_study_ch.files.flatten().collect())
        .map { it -> [it[0], it[1..-1]] }

    MULTIQC_STUDY(
        multiqc_study_ch.map { _meta, files -> files }.collect().map { files -> [[id:"samplesheet"], files] },
        [],
        ch_multiqc_config.toList(),
        ch_multiqc_custom_config.toList(),
        ch_multiqc_logo.toList(),
        [],
        [],
    )

    // Collate software versions
    softwareVersionsToYAML(ch_versions)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'RAW_READS_ANALYSIS_PIPELINE_software_' + 'mqc_' + 'versions.yml',
            sort: true,
            newLine: true,
        )
        .set { collated_versions }

    reads_status = classified_reads.map { meta, _reads -> [meta.id, meta.read_count > 0] }

    qc_status = qc_reads.map { meta, _reads -> [meta.id, meta.qc_read_count > 0] }

    decontam_status = clean_reads.map { meta, _reads -> [meta.id, meta.clean_read_count > 0] }

    run_status = reads_status
        .join(qc_status, remainder: true)
        .join(decontam_status, remainder: true)
        .join(motus_status, remainder: true)
        .join(silvassu_status, remainder: true)
        .join(silvalsu_status, remainder: true)
        .join(pfam_status, remainder: true)

    run_status
        .filter { _meta_id, _reads, _qc, decontam, _motus, _silvassu, _silvalsu, _pfam -> decontam }
        .map { meta_id, _reads, qc, _decontam, motus, silvassu, silvalsu, pfam ->
            {
                def status = "all_results"
                if (qc == false) {
                    status = "no_reads"
                }
                if (![motus, silvassu, silvalsu, pfam].any()) {
                    status = "all_empty_results"
                }
                if (![motus, silvassu, silvalsu, pfam].every()) {
                    status = "some_empty_results"
                }
                return "${meta_id},${status}"
            }
        }
        .collectFile(name: "qc_passed_runs.csv", storeDir: params.outdir, newLine: true, cache: false)

    run_status
        .filter { _meta_id, _reads, _qc, decontam, _motus, _silvassu, _silvalsu, _pfam -> !decontam }
        .map { meta_id, _reads, qc, _decontam, motus, silvassu, silvalsu, pfam ->
            {
                def status = "all_results"
                if (qc == false) {
                    status = "no_reads"
                }
                if (![motus, silvassu, silvalsu, pfam].any()) {
                    status = "all_empty_results"
                }
                if (![motus, silvassu, silvalsu, pfam].every()) {
                    status = "some_empty_results"
                }
                return "${meta_id},${status}"
            }
        }
        .collectFile(name: "qc_failed_runs.csv", storeDir: params.outdir, newLine: true, cache: false)

    run_status
        .map { meta_id, reads, qc, decontam, motus, silvassu, silvalsu, pfam ->
            {
                def status = "all_results"
                if (decontam == false) {
                    status = "no_reads"
                }
                if (![motus, silvassu, silvalsu, pfam].any()) {
                    status = "all_empty_results"
                }
                if (![motus, silvassu, silvalsu, pfam].every()) {
                    status = "some_empty_results"
                }
                return "${meta_id},${status},${reads ? "reads_yes" : "read_no"},${qc ? "qc_yes" : "qc_no"},${decontam ? "decontam_yes" : "decontam_no"},${motus ? "motus_yes" : "motus_no"},${silvassu ? "silva-ssu_yes" : "silva-ssu_no"},${silvalsu ? "silva-lsu_yes" : "silva-lsu_no"},${pfam ? "pfam_yes" : "pfam_no"}"
            }
        }
        .collectFile(name: "run_status.csv", storeDir: params.outdir, newLine: true, cache: false)

    emit:
    versions = ch_versions  // channel: [ path(versions.yml) ]
    collated_versions = collated_versions  // channel: [ path(versions.yml) ]
}
