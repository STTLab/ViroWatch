include { SEQKIT_RMDUP } from '../../modules/local/seqkit_rmdup'
include { CHOPPER      } from '../../modules/local/chopper'
include { NANOSTAT     } from '../../modules/local/nanostat'

workflow READ_QC {
    take:
    ch_reads  // channel: [meta, fastq]

    main:
    ch_versions = Channel.empty()

    SEQKIT_RMDUP(ch_reads)
    ch_versions = ch_versions.mix(SEQKIT_RMDUP.out.versions)

    CHOPPER(SEQKIT_RMDUP.out.reads)
    ch_versions = ch_versions.mix(CHOPPER.out.versions)

    NANOSTAT(CHOPPER.out.reads)
    ch_versions = ch_versions.mix(NANOSTAT.out.versions)

    emit:
    dedup_fq    = SEQKIT_RMDUP.out.reads   // [meta, dedup.fq.gz]
    filtered_fq = CHOPPER.out.reads        // [meta, filtered.fq.gz]
    nanostat    = NANOSTAT.out.stats_dir   // [meta, nanostat_dir/]
    versions    = ch_versions
}
