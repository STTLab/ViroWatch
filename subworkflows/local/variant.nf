include { MEDAKA_VARIANT  } from '../../modules/local/medaka_variant'
include { BCFTOOLS_PREP   } from '../../modules/local/bcftools_prep'
include { SNPEFF          } from '../../modules/local/snpeff'
include { ANNOTATE_GENES  } from '../../modules/local/annotate_genes'

// Per-reference fan-out: for every (sample × reference) pair, call variants,
// prepare the VCF (reheader + fill-tags), annotate with SnpEff, then inject
// INFO/GENE and produce a bgzip-compressed VCF with .gzi index.
//
// ch_filtered_fq: [meta, path(filtered.fq.gz)]     meta = {id: <sample>}
// ch_refs:        [[ref_meta, path(ref_fasta)]]     built from params.references
//                 ref_meta = {id, snpeff_db}

workflow VARIANT {
    take:
    ch_filtered_fq  // channel: [meta, filtered_fq]
    ch_refs         // channel: [ref_meta, ref_fasta]

    main:
    ch_versions = channel.empty()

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

    // Reheader + fill tags (bcftools container) before SnpEff annotation
    BCFTOOLS_PREP(MEDAKA_VARIANT.out.vcf)
    ch_versions = ch_versions.mix(BCFTOOLS_PREP.out.versions.first())

    // SnpEff annotation (snpEff container) — receives plain VCF from BCFTOOLS_PREP
    def cfg = params.snpeff_config ? file(params.snpeff_config, checkIfExists: true) : []
    def datadir = params.snpeff_datadir ? file(params.snpeff_datadir, checkIfExists: true) : []
    SNPEFF(BCFTOOLS_PREP.out.vcf, cfg, datadir)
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
