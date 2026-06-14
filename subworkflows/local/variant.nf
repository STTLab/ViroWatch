include { MEDAKA_VARIANT  } from '../../modules/local/medaka_variant'
include { SNPEFF          } from '../../modules/local/snpeff'
include { ANNOTATE_GENES  } from '../../modules/local/annotate_genes'

// Per-reference fan-out: for every (sample × reference) pair, call variants,
// annotate with SnpEff, then inject INFO/GENE and produce a compressed VCF.
//
// ch_filtered_fq: [meta, path(filtered.fq.gz)]     meta = {id: <sample>}
// ch_refs:        [[ref_meta, path(ref_fasta)]]     built from params.references
// snpeff_config:  path to SnpEff.config file

workflow VARIANT {
    take:
    ch_filtered_fq  // channel: [meta, filtered_fq]
    ch_refs         // channel: [ref_meta, ref_fasta]  ref_meta = {id, snpeff_db}

    main:
    ch_versions = Channel.empty()

    // Fan-out: each sample's reads × each reference
    ch_variant_input = ch_filtered_fq
        .combine(ch_refs)
        .map { sample_meta, fq, ref_meta, ref_fasta ->
            def combined_meta = [
                id:         sample_meta.id,
                ref_id:     ref_meta.id,
                snpeff_db:  ref_meta.snpeff_db
            ]
            [combined_meta, fq, ref_fasta]
        }

    MEDAKA_VARIANT(ch_variant_input)
    ch_versions = ch_versions.mix(MEDAKA_VARIANT.out.versions.first())

    // SnpEff config file — pass as a path so it lands in the work dir
    def cfg = params.snpeff_config ? file(params.snpeff_config) : file('NO_SNPEFF_CONFIG')
    SNPEFF(MEDAKA_VARIANT.out.vcf, cfg)
    ch_versions = ch_versions.mix(SNPEFF.out.versions.first())

    ANNOTATE_GENES(SNPEFF.out.vcf)
    ch_versions = ch_versions.mix(ANNOTATE_GENES.out.versions.first())

    emit:
    vcf      = ANNOTATE_GENES.out.vcf         // [meta, medaka.annotated.vcf.gz]
    vcf_idx  = ANNOTATE_GENES.out.vcf_index   // [meta, medaka.annotated.vcf.gz.gzi]
    bam      = MEDAKA_VARIANT.out.bam          // [meta, calls_to_ref.bam]
    bai      = MEDAKA_VARIANT.out.bai          // [meta, calls_to_ref.bam.bai]
    versions = ch_versions
}
