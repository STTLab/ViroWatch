// Reheaders the raw medaka VCF, fills INFO/END + INFO/TYPE tags, then runs
// SnpEff to annotate the effect on every variant.
// meta must contain: id (sample ID used in the reheader), snpeff_db (database key).

process SNPEFF {
    tag "${meta.id}:${meta.ref_id}"
    label 'process_medium'

    conda "${projectDir}/envs/variants.yaml"
    container "community.wave.seqera.io/library/bcftools:1.22--1f1ab78f27a34847"

    input:
    tuple val(meta), path(vcf)
    path snpeff_config

    output:
    tuple val(meta), path("annotated.vcf"),        emit: vcf
    path "snpeff.stats.csv",                        emit: stats_csv
    path "snpEff_summary.html",                     emit: stats_html
    path "snpEff_summary.genes.txt",                emit: stats_genes
    path "versions.yml",                            emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args       = task.ext.args ?: ''
    def sample_id  = meta.id
    def snpeff_db  = meta.snpeff_db
    """
    # Rename sample column to the actual sample ID
    printf '%s\\n' "${sample_id}" > sample_names.txt
    bcftools reheader -s sample_names.txt -o reheadered.vcf ${vcf}

    # Add INFO/END and INFO/TYPE tags (VCF output — SnpEff cannot read binary BCF)
    bcftools +fill-tags -Ov -o tagged.vcf reheadered.vcf -- -t INFO/END,INFO/TYPE

    # SnpEff annotation
    snpEff ann \\
        -c ${snpeff_config} \\
        ${snpeff_db} \\
        -csvStats snpeff.stats.csv \\
        -htmlStats snpEff_summary.html \\
        ${args} \\
        tagged.vcf > annotated.vcf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -1 | sed 's/bcftools //')
        snpeff: \$(snpEff -version 2>&1 | head -1 | sed 's/SnpEff //')
    END_VERSIONS
    """

    stub:
    """
    touch annotated.vcf snpeff.stats.csv snpEff_summary.html snpEff_summary.genes.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: 1.22
        snpeff: 5.2
    END_VERSIONS
    """
}
