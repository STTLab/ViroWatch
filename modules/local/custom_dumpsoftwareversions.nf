// Collects all per-process versions.yml files and merges them into:
//   software_versions.yml      — combined YAML for archival
//   software_versions_mqc.yaml — MultiQC custom-content HTML section

process CUSTOM_DUMPSOFTWAREVERSIONS {
    label 'process_single'

    conda "${moduleDir}/../../envs/qc_tools.yaml"
    container "quay.io/biocontainers/multiqc:1.28--pyhdfd78af_0"

    input:
    path(versions_files, stageAs: "?/*")

    output:
    path "software_versions.yml",      emit: yml
    path "software_versions_mqc.yaml", emit: mqc_yml
    path "versions.yml",               emit: versions

    script:
    """
    cat > _dump_versions.py << 'PYEOF'
import sys, yaml, glob

# Files are staged as <index>/versions.yml to avoid basename collisions
combined = {}
for f in sorted(glob.glob("*/versions.yml") + glob.glob("*/versions.yaml")):
    try:
        data = yaml.safe_load(open(f)) or {}
        for proc, tools in data.items():
            if isinstance(tools, dict):
                combined.setdefault(proc, {}).update(tools)
    except Exception as e:
        print("versions not read from {}: {}".format(f, e), file=sys.stderr)

with open("software_versions.yml", "w") as fh:
    yaml.dump(combined, fh, default_flow_style=False, sort_keys=True)

rows = "".join(
    "<dt>{}</dt><dd><samp>{}</samp></dd>".format(tool, ver)
    for proc, tools in sorted(combined.items())
    for tool, ver in sorted(tools.items())
)
mqc = {
    "id": "software_versions",
    "section_name": "Software Versions",
    "plot_type": "html",
    "data": "<dl>" + rows + "</dl>"
}
with open("software_versions_mqc.yaml", "w") as fh:
    yaml.dump(mqc, fh, default_flow_style=False)
PYEOF

    python3 _dump_versions.py

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    touch software_versions.yml software_versions_mqc.yaml

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.x
    END_VERSIONS
    """
}
