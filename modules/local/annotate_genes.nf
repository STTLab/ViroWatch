// Extracts gene names from the SnpEff ANN INFO field and injects them as INFO/GENE.
// Final output is a bgzip-compressed VCF with a .gzi random-access index.

process ANNOTATE_GENES {
    tag "${meta.id}:${meta.ref_id}"
    label 'process_low'

    conda "${projectDir}/envs/variants.yaml"
    container "community.wave.seqera.io/library/bcftools:1.22--1f1ab78f27a34847"

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("medaka.annotated.vcf.gz"),      emit: vcf
    tuple val(meta), path("medaka.annotated.vcf.gz.gzi"),  emit: vcf_index
    path "versions.yml",                                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    # Extract one GENE value per variant from the ANN subfield (field 4, gene name)
    bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/ANN\\n' ${vcf} \\
    | awk -F'\\t' '{
        split(\$5, ann, ",");
        genes = "";
        for (i in ann) {
            split(ann[i], f, "|");
            if (f[4] != "") {
                genes = (genes == "") ? f[4] : genes "," f[4];
            }
        }
        print \$1 "\\t" \$2 "\\t" \$3 "\\t" \$4 "\\t" genes;
    }' > genes.tsv

    bgzip genes.tsv
    tabix -s1 -b2 -e2 genes.tsv.gz

    # Inject the INFO/GENE field
    printf '##INFO=<ID=GENE,Number=.,Type=String,Description="Gene names extracted from SnpEff ANN">\\n' \\
        > gene_header.txt

    bcftools annotate \\
        -a genes.tsv.gz \\
        -c CHROM,POS,REF,ALT,INFO/GENE \\
        -h gene_header.txt \\
        ${vcf} \\
        -Oz -o medaka.annotated.vcf.gz

    # Create random-access index (.gzi) for the already-bgzipped output
    bgzip -r medaka.annotated.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -1 | sed 's/bcftools //')
        htslib: \$(bgzip --version 2>&1 | head -1 | sed 's/bgzip (htslib) //')
    END_VERSIONS
    """

    stub:
    """
    touch medaka.annotated.vcf.gz medaka.annotated.vcf.gz.gzi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: 1.22
        htslib: 1.22
    END_VERSIONS
    """
}
