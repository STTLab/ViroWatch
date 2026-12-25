include { FRAGMENT_PICK                                } from '../../modules/local/fragment_pick'
include { FRAGMENT_READS                               } from '../../modules/local/fragment_reads'
include { READSEED_SEED                                } from '../../modules/local/readseed_seed'
include { MEDAKA_CONSENSUS as MEDAKA_READSEED_R1       } from '../../modules/local/medaka_consensus'
include { MEDAKA_CONSENSUS as MEDAKA_READSEED_R2       } from '../../modules/local/medaka_consensus'
include { FRAGMENT_JOIN                                } from '../../modules/local/fragment_join'
include { MEDAKA_CONSENSUS as MEDAKA_GENOME            } from '../../modules/local/medaka_consensus'
include { SEQUENCE_ANALYSES as GENOME_ANALYSES         } from './sequence_analyses'

// Two-fragment samples (samplesheet column `fragment`), after each fragment went through the
// per-id steps (polish, MetaFlye fallback):
//   1. FRAGMENT_PICK: each fragment's consensus is the usable isolate contig, else the usable
//      MetaFlye contig (oriented, concatemer copy cut) ...
//   2. ... else a read-seeded consensus: READSEED_SEED, then medaka twice on the same reads.
//   3. FRAGMENT_READS: the fragment's subsampled reads (read-seeded consensus, overlap scoring
//      and the genome polish all use them).
//   4. FRAGMENT_JOIN per sample: score the overlap with the reads, decide, join.
//   5. Joined: MEDAKA_GENOME polishes the joined genome once with all reads → <S>_genome.fa;
//      SierraPy and BLAST on it. Not joined: SierraPy on the scheme's drm fragment only.
// Everything is published to <sample>/06_fragment_join/.

workflow JOIN_FRAGMENTS {
    take:
    ch_reads        // [meta, filtered.fq.gz]                fragment ids only
    ch_iso_renamed  // [meta, consensus.contig_renamed.fa]   isolate (or default) polish
    ch_iso_info     // [meta, assembly_info.txt]             01_flye
    ch_meta_renamed // [meta, consensus.contig_renamed.fa]   MetaFlye fallback (may be empty)
    ch_meta_info    // [meta, assembly_info.txt]             01_flye_meta (may be empty)
    scheme          // path
    ref             // path: HXB2 FASTA
    skip_sierrapy   // boolean

    main:
    ch_versions = channel.empty()
    def drm_fragment = new groovy.json.JsonSlurper().parseText(scheme.text).drm_fragment

    // 1. pick: isolate first, then MetaFlye, for every fragment id
    // (remainder joins also pass ids that only the consensus channels have, i.e. full-genome
    // samples: the 'fragment' marker keeps the fragment ids only)
    ch_pick_in = ch_reads
        .map { meta, _fq -> [meta, 'fragment'] }
        .join(ch_iso_renamed.join(ch_iso_info), remainder: true)
        .join(ch_meta_renamed.join(ch_meta_info), remainder: true)
        .filter { row -> row[1] == 'fragment' }
        .map { row ->
            def srcs = (row[2] ? ['flye'] : []) + (row[4] ? ['metaflye'] : [])
            def cons = (row[2] ? [row[2]] : []) + (row[4] ? [row[4]] : [])
            def infos = (row[2] ? [row[3]] : []) + (row[4] ? [row[5]] : [])
            [row[0], srcs, cons, infos]
        }
    FRAGMENT_PICK(ch_pick_in, scheme, ref)
    ch_versions = ch_versions.mix(FRAGMENT_PICK.out.versions.first())

    // 3. subsampled reads
    FRAGMENT_READS(ch_reads, ref)
    ch_versions = ch_versions.mix(FRAGMENT_READS.out.versions.first())

    // 2. read-seeded consensus where no contig was usable
    ch_readseed = FRAGMENT_PICK.out.decision
        .filter { _meta, pick -> pick == 'none' }
        .map { meta, _pick -> [meta] }
        .join(FRAGMENT_READS.out.reads)
    READSEED_SEED(ch_readseed, ref)
    MEDAKA_READSEED_R1(READSEED_SEED.out.seed.join(FRAGMENT_READS.out.reads))
    MEDAKA_READSEED_R2(MEDAKA_READSEED_R1.out.consensus.join(FRAGMENT_READS.out.reads))
    ch_versions = ch_versions
        .mix(READSEED_SEED.out.versions.first())
        .mix(MEDAKA_READSEED_R2.out.versions.first())

    // Each fragment's consensus: the picked contig, else the read-seeded one
    ch_fragment_fa = FRAGMENT_PICK.out.fasta.mix(MEDAKA_READSEED_R2.out.consensus)

    // 4. join per sample; a fragment without a consensus is missing (remainder)
    ch_join_in = ch_fragment_fa
        .join(FRAGMENT_READS.out.reads)
        .join(FRAGMENT_PICK.out.tsv)
        .map { meta, fa, reads, pick ->
            [groupKey(meta.sample, 2), meta.fragment, fa, reads, pick, meta.scheme]
        }
        .groupTuple(remainder: true)
        .map { sample, frags, fas, reads, picks, schemes ->
            def smeta = [id: sample.toString(), sample: sample.toString(), fragment: null,
                         scheme: schemes[0], genome: true]
            [smeta, frags, fas, reads, picks]
        }
    FRAGMENT_JOIN(ch_join_in, scheme, ref)
    ch_versions = ch_versions.mix(FRAGMENT_JOIN.out.versions.first())

    // 5. genome polish, then SierraPy (genome, or the drm fragment) and BLAST (genome)
    MEDAKA_GENOME(FRAGMENT_JOIN.out.joined)
    ch_versions = ch_versions.mix(MEDAKA_GENOME.out.versions.first())

    ch_unjoined_drm = FRAGMENT_JOIN.out.json
        .filter { _meta, json -> new groovy.json.JsonSlurper().parseText(json.text).status != 'joined' }
        .join(FRAGMENT_JOIN.out.fragments)
        .map { meta, _json, fas ->
            def drm = (fas instanceof List ? fas : [fas]).find { fa -> fa.name == "${meta.id}_${drm_fragment}.fa" }
            drm ? [meta, drm] : null
        }
        .filter { row -> row != null }

    GENOME_ANALYSES(
        MEDAKA_GENOME.out.consensus.mix(ch_unjoined_drm),
        MEDAKA_GENOME.out.consensus,
        skip_sierrapy
    )
    ch_versions = ch_versions.mix(GENOME_ANALYSES.out.versions)

    emit:
    json     = FRAGMENT_JOIN.out.json         // [meta(sample), join.json]
    genome   = MEDAKA_GENOME.out.consensus    // [meta(sample), consensus.fasta] joined samples
    versions = ch_versions
}
