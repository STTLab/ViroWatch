include { MINIMAP2_ALIGN  } from '../../modules/local/minimap2_align'
include { QUALIMAP_BAMQC  } from '../../modules/local/qualimap_bamqc'

workflow MAP_QC {
    take:
    ch_filtered_fq  // channel: [meta, filtered.fq.gz]
    ch_mapping_ref  // channel: [ref_fasta, ref_gff]  (single value channel)

    main:
    ch_versions = channel.empty()

    // Single mapping reference reused across every sample
    ch_ref = ch_mapping_ref.first()

    // minimap2 → samtools sort/index/stats
    MINIMAP2_ALIGN(ch_filtered_fq, ch_ref)
    ch_versions = ch_versions.mix(MINIMAP2_ALIGN.out.versions)

    // Merge BAM + BAI into one tuple for qualimap input
    ch_bam_bai = MINIMAP2_ALIGN.out.bam.join(MINIMAP2_ALIGN.out.bai)

    QUALIMAP_BAMQC(ch_bam_bai, ch_ref)
    ch_versions = ch_versions.mix(QUALIMAP_BAMQC.out.versions)

    emit:
    bam      = MINIMAP2_ALIGN.out.bam     // [meta, bam]
    bai      = MINIMAP2_ALIGN.out.bai     // [meta, bai]
    stats    = MINIMAP2_ALIGN.out.stats   // [meta, stats]
    qualimap = QUALIMAP_BAMQC.out.results // [meta, genome_results.txt]
    versions = ch_versions
}
