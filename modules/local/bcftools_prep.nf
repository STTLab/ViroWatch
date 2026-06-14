// Prepares a raw medaka VCF for SnpEff: renames the sample column to the
// actual sample ID and fills in INFO/END + INFO/TYPE tags.
// Output is plain VCF (not BCF) so SnpEff can read it without issues.

process BCFTOOLS_PREP {
    tag "${meta.id}:${meta.ref_id}"
    label 'process_low'

    conda "${projectDir}/envs/variants.yaml"
    container "community.wave.seqera.io/library/bcftools:1.22--1f1ab78f27a34847"

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("tagged.vcf"), emit: vcf
    path "versions.yml",                  emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def sample_id = meta.id
    """
    printf '%s\\n' "${sample_id}" > sample_names.txt
    bcftools reheader -s sample_names.txt -o reheadered.vcf ${vcf}
    bcftools +fill-tags -Ov -o tagged.vcf reheadered.vcf -- -t INFO/END,INFO/TYPE

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """

    stub:
    """
    touch tagged.vcf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: 1.22
    END_VERSIONS
    """
}
