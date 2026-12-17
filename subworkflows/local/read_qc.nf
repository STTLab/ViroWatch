include { SEQKIT_RMDUP } from '../../modules/local/seqkit_rmdup'
include { CHOPPER      } from '../../modules/local/chopper'
include { NANOSTAT     } from '../../modules/local/nanostat'
include { KRAKEN2      } from '../../modules/local/kraken2'

workflow READ_QC {
    take:
    ch_reads  // channel: [meta, fastq]

    main:
    ch_versions = channel.empty()

    SEQKIT_RMDUP(ch_reads)
    ch_versions = ch_versions.mix(SEQKIT_RMDUP.out.versions)

    CHOPPER(SEQKIT_RMDUP.out.reads)
    ch_versions = ch_versions.mix(CHOPPER.out.versions)

    NANOSTAT(CHOPPER.out.reads)
    ch_versions = ch_versions.mix(NANOSTAT.out.versions)

    // Optional taxonomic read-set QC: runs only when --kraken2_db is set
    ch_kraken2 = channel.empty()
    if (params.kraken2_db) {
        KRAKEN2(CHOPPER.out.reads, file(params.kraken2_db, checkIfExists: true))
        ch_kraken2  = KRAKEN2.out.report
        ch_versions = ch_versions.mix(KRAKEN2.out.versions)
    }

    emit:
    dedup_fq    = SEQKIT_RMDUP.out.reads   // [meta, dedup.fq.gz]
    filtered_fq = CHOPPER.out.reads        // [meta, filtered.fq.gz]
    nanostat    = NANOSTAT.out.stats_dir   // [meta, nanostat_dir/]
    kraken2     = ch_kraken2               // [meta, kraken2.report.txt] (empty without --kraken2_db)
    versions    = ch_versions
}
