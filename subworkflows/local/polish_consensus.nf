include { RACON            } from '../../modules/local/racon'
include { MEDAKA_CONSENSUS } from '../../modules/local/medaka_consensus'

workflow POLISH_CONSENSUS {
    take:
    ch_assembly     // channel: [meta, assembly.fasta]
    ch_filtered_fq  // channel: [meta, filtered.fq.gz]

    main:
    ch_versions = Channel.empty()

    // Join assembly + filtered_fq on sample ID for racon input
    ch_racon_input = ch_assembly.join(ch_filtered_fq)

    RACON(ch_racon_input)
    ch_versions = ch_versions.mix(RACON.out.versions)

    // Join racon consensus + filtered_fq on sample ID for medaka input
    ch_medaka_input = RACON.out.consensus.join(ch_filtered_fq)

    MEDAKA_CONSENSUS(ch_medaka_input)
    ch_versions = ch_versions.mix(MEDAKA_CONSENSUS.out.versions)

    emit:
    racon_consensus   = RACON.out.consensus                   // [meta, final_polished.fa]
    consensus         = MEDAKA_CONSENSUS.out.consensus        // [meta, consensus.fasta]
    consensus_renamed = MEDAKA_CONSENSUS.out.consensus_renamed // [meta, consensus.contig_renamed.fa]
    versions          = ch_versions
}
