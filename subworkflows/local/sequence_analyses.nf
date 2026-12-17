include { SIERRAPY } from '../../modules/local/sierrapy'
include { BLASTN   } from '../../modules/local/blastn'

// Drug resistance profiling (SIERRAPY → Stanford HIVDB) and sequence
// identification (BLASTN → core_nt + los_alamos), both run in parallel
// against the medaka consensus.
//
// ch_consensus: [meta, path(consensus.contig_renamed.fa)]  meta = {id: <sample>}

workflow SEQUENCE_ANALYSES {
    take:
    ch_consensus  // channel: [meta, consensus.contig_renamed.fa]

    main:
    ch_versions = channel.empty()

    SIERRAPY(ch_consensus)
    ch_versions = ch_versions.mix(SIERRAPY.out.versions.first())

    // One element per configured database; each carries all params needed for a
    // single blastn call so they can run as independent parallel tasks.
    // Databases that are not configured are skipped (stub runs keep both, to
    // exercise the fan-out without a database).
    def db_specs = [
        [
            db_id:   'core_nt',
            db:      params.blast.core_nt_db,
            tsv_fmt: '7 qacc sacc staxid sscinames sblastnames qstart qend sstart send qcovs pident evalue bitscore'
        ],
        [
            db_id:   'los_alamos',
            db:      params.blast.los_alamos_db,
            tsv_fmt: '7 qacc sacc staxid sscinames stitle qstart qend sstart send qcovs pident evalue bitscore'
        ]
    ].findAll { spec -> spec.db || workflow.stubRun }

    if (!db_specs) {
        log.warn "[ViroWatch] sequence_analyses: no BLAST database configured, BLASTN is skipped. " +
                 "Set --blast.core_nt_db and/or --blast.los_alamos_db to enable it."
    }

    def ch_dbs = channel.fromList(db_specs)

    ch_blast_input = ch_consensus
        .combine(ch_dbs)
        .map { sample_meta, consensus_fa, db_spec ->
            def blast_meta = [
                id:      sample_meta.id,
                db_id:   db_spec.db_id,
                db:      db_spec.db,
                tsv_fmt: db_spec.tsv_fmt
            ]
            [blast_meta, consensus_fa]
        }

    BLASTN(ch_blast_input)
    ch_versions = ch_versions.mix(BLASTN.out.versions.first())

    emit:
    sierrapy   = SIERRAPY.out.results // [meta, sierrapy_result.0json]
    blast_tsv  = BLASTN.out.tsv       // [meta(+db_id), *.blast.tsv]
    blast_json = BLASTN.out.json      // [meta(+db_id), *.blast.json]
    versions   = ch_versions
}
