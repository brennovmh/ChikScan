process GENOTYPE {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "quay.io/biocontainers/python-edlib@sha256:9f7740ffd35fc3e9d8bcf4620318bb2f6acf7dbe233fed409d738a33b772fa2b"

    publishDir "${params.outdir}/${meta.id}/genotyping", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(consensus)
    path references

    output:
    tuple val(meta), path("${meta.id}.genotype.csv"), emit: genotype
    path "versions.yml", emit: versions

    script:
    """
    assign_chikv_genotype.py \
        --sample-id ${meta.id} \
        --consensus "$consensus" \
        --references "$references" \
        --output ${meta.id}.genotype.csv

    cat > versions.yml <<-END_VERSIONS
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
        edlib: 1.3.9.post1
        confidence_rules: C1-v1
    END_VERSIONS
    """
}
