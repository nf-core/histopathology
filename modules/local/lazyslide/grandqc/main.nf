process LAZYSLIDE_GRANDQC {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d5/d548d42355e0d2bf348d26eb274fc87e28bca784f7adb5ced1d9714adbc7c2a9/data'
        : 'community.wave.seqera.io/library/pip_python_pytorch-cpu_torchvision_pruned:f73e7431e9863fc5'}"

    input:
    tuple val(meta), path(slide, stageAs: 'source.zarr'), path(tiles, stageAs: 'tiles.zarr')
    val variant

    output:
    tuple val(meta), path("${prefix}.grandqc.zarr"), emit: artifacts
    path "${prefix}.grandqc.png", emit: previews
    path "${prefix}.slide_qc_*_mqc.json", arity: '2', emit: multiqc_files
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    if (!(prefix ==~ /[A-Za-z0-9_][A-Za-z0-9_.-]*/)) {
        error("Unsafe output prefix: ${prefix}")
    }
    if (!(variant in ['5x', '7x', '10x'])) {
        error("Unsupported GrandQC variant: ${variant}")
    }
    template('lazyslide_grandqc.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    if (!(prefix ==~ /[A-Za-z0-9_][A-Za-z0-9_.-]*/)) {
        error("Unsafe output prefix: ${prefix}")
    }
    """
    mkdir '${prefix}.grandqc.zarr'
    touch '${prefix}.grandqc.png'
    touch '${prefix}.slide_qc_areas_mqc.json' '${prefix}.slide_qc_coverage_mqc.json'
    echo '{}' > versions.yml
    """
}
