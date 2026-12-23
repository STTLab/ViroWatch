// Runs qualimap bamqc + comp-counts, then flattens outputs to the work root
// so publishDir can copy them directly to 00_qualimap/ without a nested subdir.

process QUALIMAP_BAMQC {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/../../envs/qc_tools.yaml"
    container "quay.io/biocontainers/qualimap:2.3--hdfd78af_0"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple path(ref_fasta), path(ref_gff)

    output:
    tuple val(meta), path("genome_results.txt"),       emit: results
    // Published to 00_qualimap/ (output contract), not consumed downstream
    path "qualimapReport.html",      optional: true,  emit: html
    path "comp-counts.counts",       optional: true,  emit: counts
    path "css",                      optional: true,  emit: css
    path "images_qualimapReport",    optional: true,  emit: images
    path "raw_data_qualimapReport",  optional: true,  emit: raw_data
    path "versions.yml",                               emit: versions

    script:
    def args   = task.ext.args   ?: ''
    // Qualimap's launcher gives Java 1200 MB unless JAVA_OPTS is set. 80% of the task
    // memory leaves room for what Java uses outside the heap.
    def heap   = task.memory ? (task.memory.toMega() * 0.8) as int : 4096
    """
    export JAVA_OPTS="-Xms32m -Xmx${heap}m"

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
        qualimap: \$(qualimap 2>&1 | sed -n 's/^QualiMap v\\.//p' | head -1)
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
