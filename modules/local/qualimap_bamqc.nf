// Runs qualimap bamqc + comp-counts, then flattens outputs to the work root
// so publishDir can copy them directly to 00_qualimap/ without a nested subdir.

process QUALIMAP_BAMQC {
    tag "$meta.id"
    label 'process_medium'

    conda "${projectDir}/envs/qc_tools.yaml"
    container "quay.io/biocontainers/qualimap:2.3--hdfd78af_0"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple path(ref_fasta), path(ref_gff)

    output:
    tuple val(meta), path("genome_results.txt"),  emit: results
    path "versions.yml",                           emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    """
    qualimap bamqc \\
        -bam ${bam} \\
        -gff ${ref_gff} \\
        -nt ${task.cpus} \\
        ${args} \\
        -outdir bamqc_out

    qualimap comp-counts \\
        -bam ${bam} \\
        -gtf ${ref_gff} \\
        -out bamqc_out/comp-counts.counts

    # Flatten bamqc_out/ contents into the work directory
    cp -r bamqc_out/. .
    rm -rf bamqc_out

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        qualimap: \$(qualimap 2>&1 | grep -oP '(?<=QualiMap )\\S+' | head -1)
    END_VERSIONS
    """

    stub:
    """
    touch genome_results.txt qualimapReport.html comp-counts.counts
    mkdir -p raw_data_qualimapReport
    touch raw_data_qualimapReport/coverage_across_reference.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        qualimap: 2.3
    END_VERSIONS
    """
}
