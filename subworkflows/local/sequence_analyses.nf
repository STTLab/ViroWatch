include { SIERRAPY } from '../../modules/local/sierrapy'
include { BLASTN   } from '../../modules/local/blastn'

// Drug resistance profiling (SIERRAPY → Stanford HIVDB, unless --skip_sierrapy) and sequence
// identification (BLASTN → core_nt + los_alamos), both run in parallel.
// Per id both get the medaka consensus; for a two-fragment sample (JOIN_FRAGMENTS) SierraPy gets
// the joined genome or, when not joined, the drm fragment, and BLAST only the joined genome.

workflow SEQUENCE_ANALYSES {
    take:
    ch_sierrapy_in // channel: [meta, fasta] for SierraPy
    ch_blast_in    // channel: [meta, fasta] for BLAST
    skip_sierrapy  // boolean: --skip_sierrapy, read by main.nf

    main:
    ch_versions = channel.empty()
    ch_sierrapy = channel.empty()

    // --skip_sierrapy is the user's choice; the pipeline never sets or overrides it.
    if (skip_sierrapy) {
        log.info "[ViroWatch] sequence_analyses: SierraPy (drug resistance) skipped (--skip_sierrapy)."
    } else {
        SIERRAPY(ch_sierrapy_in)
        ch_sierrapy = SIERRAPY.out.results
        ch_versions = ch_versions.mix(SIERRAPY.out.versions.first())
    }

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

    db_specs.findAll { spec -> spec.db }.each { spec ->
        if (!files("${spec.db}.n*"))
            error "--blast.${spec.db_id}_db: no BLAST nucleotide database at '${spec.db}' " +
                  "(expected files such as ${file(spec.db).name}.nsq or .nal)"
    }

    def ch_dbs = channel.fromList(db_specs)
    def taxdb  = params.blast.taxdb ? file(params.blast.taxdb, checkIfExists: true) : []

    ch_blast_input = ch_blast_in
        .combine(ch_dbs)
        .map { sample_meta, consensus_fa, db_spec ->
            def blast_meta = sample_meta + [
                id:      sample_meta.id,
                db_id:   db_spec.db_id,
                db_name: db_spec.db ? file(db_spec.db).name : 'stub_db',
                tsv_fmt: db_spec.tsv_fmt
            ]
            [blast_meta, consensus_fa, db_spec.db ? file(db_spec.db).parent : []]
        }

    BLASTN(ch_blast_input, taxdb)
    ch_versions = ch_versions.mix(BLASTN.out.versions.first())

    emit:
    sierrapy   = ch_sierrapy          // [meta, sierrapy_result.0json]; empty with --skip_sierrapy
    blast_tsv  = BLASTN.out.tsv       // [meta(+db_id), *.blast.tsv]
    blast_json = BLASTN.out.json      // [meta(+db_id), *.blast.json]
    versions   = ch_versions
}
