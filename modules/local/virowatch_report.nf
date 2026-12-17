// Run report (HTML + report_data.json) from a finished, published outdir.
// Used by `--stage report` (Airflow, or re-rendering an older run). The outdir is staged
// read-only as `run/`; the report is built in the work dir and published to <outdir>/report/.
// bin/virowatch_report.py needs only the Python standard library; blastn places contigs on
// HXB2, Bandage (optional, params.report_bandage) draws the assembly graphs.

process VIROWATCH_REPORT {
    tag "report"
    label 'process_low'

    conda "${moduleDir}/../../envs/report.yaml"
    // Multi-tool container: blast 2.16.0 + python 3.12
    container "quay.io/biocontainers/mulled-v2-21537411c4771e4e702855210543bee025cca4e0:7f18dab2b8b128eb9281995d8141c788f2c9dc98-0"

    input:
    path run, stageAs: 'run'
    path hxb2

    output:
    path "report/",      emit: report
    path "versions.yml", emit: versions

    script:
    def bandage = params.report_bandage ? "--bandage ${params.report_bandage}" : ''
    """
    virowatch_report.py \\
        --outdir run \\
        --out report \\
        --hxb2 ${hxb2} \\
        ${bandage}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //')
        blastn: \$(blastn -version 2>&1 | head -1 | sed 's/blastn: //')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p report/samples
    echo '{}' > report/report_data.json
    touch report/index.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.12
        blastn: 2.16.0+
    END_VERSIONS
    """
}
