process GENOMAD {
    // TODO: use the nf-core version
    tag "${meta.id}"
    label 'process_medium'

    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/genomad:1.11.1--pyhdfd78af_0'
        : 'biocontainers/genomad:1.11.1--pyhdfd78af_0'}"

    input:
    tuple val(meta), path(assembly_file)
    path(genomad_db)

    output:
    tuple val(meta), path("*_5kb_contigs_virus_summary.tsv"),   emit: genomad_vir
    tuple val(meta), path("*_5kb_contigs_plasmid_summary.tsv"), emit: genomad_plas
    tuple val(meta), path("*_virus.fna"),                       emit: genomad_vir_fasta
    path "versions.yml", emit: versions

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    if [ -s ${assembly_file} ]; then
        genomad end-to-end ${args} \\
            --threads ${task.cpus} \\
            ${assembly_file} \\
            . ${genomad_db}
    else
        mkdir -p ${prefix}_5kb_contigs_summary
        touch ${prefix}_5kb_contigs_summary/${prefix}_5kb_contigs_virus_summary.tsv
        touch ${prefix}_5kb_contigs_summary/${prefix}_5kb_contigs_plasmid_summary.tsv
        touch ${prefix}_5kb_contigs_summary/${prefix}_virus.fna
    fi

    mv ${prefix}_5kb_contigs_summary/* .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        genomad: \$(genomad --version | sed 's/geNomad, version //g')
    END_VERSIONS
    """
}
