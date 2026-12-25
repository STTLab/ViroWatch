include { FRAGMENT_PICK as PICK_ISOLATE                } from '../../modules/local/fragment_pick'
include { FLYE             as FLYE_META                } from '../../modules/local/flye'
include { RACON            as RACON_META               } from '../../modules/local/racon'
include { MEDAKA_CONSENSUS as MEDAKA_CONSENSUS_META    } from '../../modules/local/medaka_consensus'

// MetaFlye fallback (--flye_mode isolate --flye_meta_fallback true, the default).
// An id whose isolate assembly gave no usable contig (FRAGMENT_PICK: a fragment needs a contig
// covering half its expected span, a full genome any contig; also when Flye failed) is assembled
// again with flye --meta, then racon and medaka, published to 01_flye_meta/, 02_racon_meta/ and
// 03_medaka_consensus_meta/. The isolate outputs stay where they are.
//
// consensus / consensus_renamed: the consensus each id goes on with: the MetaFlye one where it
// ran and gave a consensus, else the isolate one. Without the fallback they are the isolate ones.

workflow META_FALLBACK {
    take:
    ch_reads             // [meta, filtered.fq.gz]
    ch_info              // [meta, assembly_info.txt]           isolate Flye
    ch_consensus         // [meta, consensus.fasta]             isolate polish
    ch_consensus_renamed // [meta, consensus.contig_renamed.fa] isolate polish
    scheme               // path: --fragment_scheme
    ref                  // path: HXB2 FASTA
    enabled              // boolean: --flye_mode isolate and --flye_meta_fallback, read by main.nf

    main:
    ch_versions = channel.empty()
    ch_meta_info = channel.empty()
    ch_meta_renamed = channel.empty()
    ch_out_consensus = ch_consensus
    ch_out_renamed   = ch_consensus_renamed

    if (enabled) {
        // Every id, also those whose isolate Flye failed (FLYE has errorStrategy 'ignore')
        ch_isolate = ch_reads
            .map { meta, _fq -> [meta] }
            .join(ch_consensus_renamed.join(ch_info), remainder: true)
            .map { row -> row[1] ? [row[0], ['flye'], [row[1]], [row[2]]] : [row[0], [], [], []] }
        PICK_ISOLATE(ch_isolate, scheme, ref)
        ch_versions = ch_versions.mix(PICK_ISOLATE.out.versions.first())

        ch_need_meta = PICK_ISOLATE.out.decision
            .filter { _meta, pick -> pick == 'none' }
            .map { meta, _pick -> [meta] }
            .join(ch_reads)

        FLYE_META(ch_need_meta)
        RACON_META(FLYE_META.out.assembly.join(ch_reads))
        MEDAKA_CONSENSUS_META(RACON_META.out.consensus.join(ch_reads))
        ch_versions = ch_versions
            .mix(FLYE_META.out.versions.first())
            .mix(RACON_META.out.versions.first())
            .mix(MEDAKA_CONSENSUS_META.out.versions.first())
        ch_meta_info = FLYE_META.out.info

        ch_meta_renamed = MEDAKA_CONSENSUS_META.out.consensus_renamed

        // MetaFlye consensus where it exists, else the isolate one
        ch_out_consensus = ch_reads
            .map { meta, _fq -> [meta] }
            .join(ch_consensus, remainder: true)
            .join(MEDAKA_CONSENSUS_META.out.consensus, remainder: true)
            .map { row -> [row[0], row[2] ?: row[1]] }
            .filter { row -> row[1] }
        ch_out_renamed = ch_reads
            .map { meta, _fq -> [meta] }
            .join(ch_consensus_renamed, remainder: true)
            .join(MEDAKA_CONSENSUS_META.out.consensus_renamed, remainder: true)
            .map { row -> [row[0], row[2] ?: row[1]] }
            .filter { row -> row[1] }
    }

    emit:
    consensus         = ch_out_consensus     // [meta, consensus.fasta]
    consensus_renamed = ch_out_renamed       // [meta, consensus.contig_renamed.fa]
    meta_renamed      = ch_meta_renamed      // [meta, consensus.contig_renamed.fa] of MetaFlye runs
    meta_info         = ch_meta_info         // [meta, assembly_info.txt] of MetaFlye runs
    versions          = ch_versions
}
