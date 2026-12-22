process WSIDATA_EXTEND {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/2b/2bacc7afedd39aabce34809c9dc500768099afb82dc345d800eb1400206e703c/data'
        : 'community.wave.seqera.io/library/pip_python_matplotlib_numpy_pruned:f47cf1913b2b3195'}"

    input:
    tuple val(meta), path(slide, stageAs: 'base/original.zarr'), path(fragments, stageAs: 'fragments/*', arity: '0..*')

    output:
    tuple val(meta), path("${prefix}.zarr"), emit: slide
    path "versions.yml", emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: meta.id
    if (!(prefix ==~ /[A-Za-z0-9_][A-Za-z0-9_.-]*/)) {
        error("Unsafe output prefix: ${prefix}")
    }
    template('wsidata_extend.py')

    stub:
    prefix = task.ext.prefix ?: meta.id
    """
    mkdir '${prefix}.zarr'
    echo '{}' > versions.yml
    """
}
