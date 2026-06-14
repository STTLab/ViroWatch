include { SIERRAPY } from '../../modules/local/sierrapy'
include { BLASTN   } from '../../modules/local/blastn'

// Runs SIERRAPY and BLASTN independently against the medaka consensus.
// BLASTN fans out over a two-element db channel so core_nt and los_alamos
// run as separate parallel tasks rather than sequentially in one process.
//
// ch_consensus: [meta, path(consensus.contig_renamed.fa)]  meta = {id: <sample>}

workflow RESISTANCE_BLAST {
    take:
    ch_consensus  // channel: [meta, consensus.contig_renamed.fa]

    main:
    ch_versions = Channel.empty()

    SIERRAPY(ch_consensus)
    ch_versions = ch_versions.mix(SIERRAPY.out.versions.first())

    // Build a two-element db channel; each element carries all params needed
    // for a single blastn call so they can run as independent parallel tasks.
    def ch_dbs = Channel.fromList([
        [
            db_id:   'core_nt',
            db:      params.blast.core_nt_db ?: 'NO_DB',
            tsv_fmt: '7 qacc sacc staxid sscinames sblastnames qstart qend sstart send qcovs pident evalue bitscore'
        ],
        [
            db_id:   'los_alamos',
            db:      params.blast.los_alamos_db ?: 'NO_DB',
            tsv_fmt: '7 qacc sacc staxid sscinames stitle qstart qend sstart send qcovs pident evalue bitscore'
        ]
    ])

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
    sierrapy  = SIERRAPY.out.results  // [meta, sierrapy_result.0.json]
    blast_tsv = BLASTN.out.tsv        // [meta(+db_id), *.blast.tsv]
    blast_json = BLASTN.out.json      // [meta(+db_id), *.blast.json]
    versions  = ch_versions
}
