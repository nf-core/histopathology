process LAZYSLIDE_CELLS {
    tag "${meta.id} (${model})"
    label 'process_medium'
    label 'process_gpu'

    conda {
        if (task.accelerator && (workflow.containerEngine || workflow.wave.enabled)) {
            return null
        }
        "${moduleDir}/${task.accelerator ? 'environment.cuda.yml' : 'environment.yml'}"
    }
    container {
        def arm64 = (task.arch ?: System.getProperty('os.arch')) in ['aarch64', 'arm64', 'linux/aarch64', 'linux/arm64', 'linux/arm64/v8']
        if (task.accelerator) {
            return arm64
                ? 'community.wave.seqera.io/library/bioimage-cpp_pip_python_cellpose_pruned:0e0b1d8abab7cb51'
                : 'community.wave.seqera.io/library/bioimage-cpp_pip_python_cellpose_pruned:1e3f473dd7ffcfe0'
        }
        if (workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container) {
            return arm64
                ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/de/de4348a7cecf04fd9c59fb4db22ce85e9122e3dfed5c7b963181ab9c86d44d0f/data'
                : 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d6/d6fcba78bc3cbbb8c485844c567dc3b5bc47324bdc9298ce4dac95fd3a2aca53/data'
        }
        arm64
            ? 'community.wave.seqera.io/library/bioimage-cpp_pip_python_pytorch-cpu_pruned:9a36a7d5c6036dbb'
            : 'community.wave.seqera.io/library/bioimage-cpp_pip_python_pytorch-cpu_pruned:cf0f821cddf36980'
    }

    input:
    tuple val(meta), path(slide, stageAs: 'source.zarr'), path(original, stageAs: 'original.zarr'), path(tiles, stageAs: 'tiles.zarr')
    tuple val(model), val(model_options)

    output:
    tuple val(meta), path("${prefix}.${model}.cells.zarr"), emit: cells
    path "${prefix}.${model}.cells_mqc.json", emit: multiqc_files
    path "${prefix}.${model}.cell_types_mqc.json", optional: true, emit: cell_types_multiqc
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    if (!(prefix ==~ /[A-Za-z0-9_][A-Za-z0-9_.-]*/)) {
        error("Unsafe output prefix: ${prefix}")
    }
    if (!(model in ['instanseg', 'cellpose', 'classpose', 'nulite', 'histoplus', 'pathosam'])) {
        error("Unsupported segmentation model: ${model}")
    }
    template('lazyslide_cells.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    def class_preview = model in ['classpose', 'histoplus', 'nulite']
        ? "touch '${prefix}.${model}.cell_types_mqc.json'"
        : ''
    """
    mkdir '${prefix}.${model}.cells.zarr'
    touch '${prefix}.${model}.cells_mqc.json'
    ${class_preview}
    echo '{}' > versions.yml
    """
}
