// Annotates variants with SnpEff.
// Input VCF must already be reheadered and have INFO/END+TYPE filled
// (handled upstream by BCFTOOLS_PREP).
// meta must contain: ref_id (for tag), snpeff_db (SnpEff database key).

process SNPEFF {
    tag "${meta.id}:${meta.ref_id}"
    label 'process_medium'

    conda "${moduleDir}/../../envs/variants.yaml"
    container "quay.io/biocontainers/snpeff:5.2--hdfd78af_1"

    input:
    tuple val(meta), path(vcf)
    path snpeff_config                       // [] when not configured
    path snpeff_datadir, stageAs: 'snpeff_data'  // [] when not configured

    output:
    tuple val(meta), path("annotated.vcf"),    emit: vcf
    path "snpeff.stats.csv",                    emit: stats_csv
    path "snpEff_summary.html",                 emit: stats_html
    path "snpEff_summary.genes.txt",            emit: stats_genes
    path "versions.yml",                        emit: versions

    script:
    def args      = task.ext.args ?: ''
    def snpeff_db = meta.snpeff_db
    // No --snpeff_config: omit -c so SnpEff uses its bundled config
    def datadir   = snpeff_datadir ? "-dataDir \$PWD/${snpeff_datadir}" : ''
    def config    = snpeff_config ? "-c ${snpeff_config}" : ''
    """
    snpEff ann \\
        ${config} \\
        ${datadir} \\
        ${snpeff_db} \\
        -csvStats snpeff.stats.csv \\
        -htmlStats snpEff_summary.html \\
        ${args} \\
        ${vcf} > annotated.vcf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        snpeff: \$(snpEff -version 2>&1 | head -1 | cut -f2)
    END_VERSIONS
    """

    stub:
    """
    touch annotated.vcf snpeff.stats.csv snpEff_summary.html snpEff_summary.genes.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        snpeff: 5.2
    END_VERSIONS
    """
}
