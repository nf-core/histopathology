process LAZYSLIDE_ANNOTATE_CELLS {
    tag "${instances.name} (${classifier}: ${tissue})"
    label 'process_medium'
    label 'process_gpu'

    conda {
        if (task.accelerator && (workflow.containerEngine || workflow.wave.enabled)) {
            return null
        }
        "${moduleDir}/${task.accelerator ? 'environment.cuda.yml' : 'environment.yml'}"
    }
    container {
        def arm = (task.arch ?: System.getProperty('os.arch')) in ['aarch64', 'arm64', 'linux/aarch64', 'linux/arm64', 'linux/arm64/v8']
        if (task.accelerator) {
            return arm
                ? 'community.wave.seqera.io/library/pip_python_cellpose_dask_pruned:f924bf2c40654967'
                : 'community.wave.seqera.io/library/pip_python_cellpose_dask_pruned:dc65a3722b63fcd6'
        }
        if (workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container) {
            return arm
                ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/53/53eb38e8da026bed274de8b10a678cfd57d777075c8852cdf4a38a882c690383/data'
                : 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ab/abb7b40f0ada94beb0a638f8e21315d8de6dc78677fd896fbb093cbda17df3b0/data'
        }
        return arm
            ? 'community.wave.seqera.io/library/pip_python_pytorch-cpu_torchvision_pruned:a08570fb835608fd'
            : 'community.wave.seqera.io/library/pip_python_pytorch-cpu_torchvision_pruned:0055a9d337518bda'
    }

    input:
    tuple val(meta), path(instances), path(slide, stageAs: 'original.zarr'), val(classifier), val(tissue), val(method_options)

    output:
    tuple val(meta), path("${prefix}.${classifier}.zarr"), emit: cell_types
    path "${prefix}.${classifier}_mqc.json", emit: multiqc_files
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: instances.name.replaceFirst(/\.cells\.zarr$/, '')
    if (!(prefix ==~ /[A-Za-z0-9_][A-Za-z0-9_.-]*/)) {
        error("Unsafe output prefix: ${prefix}")
    }
    if (!(classifier in ['cytoformer', 'alhena'])) {
        error("Unsupported nucleus classifier: ${classifier}")
    }
    template('lazyslide_annotatecells.py')

    stub:
    prefix = task.ext.prefix ?: instances.name.replaceFirst(/\.cells\.zarr$/, '')
    """
    mkdir '${prefix}.${classifier}.zarr'
    touch '${prefix}.${classifier}_mqc.json'
    echo '{}' > versions.yml
    """
}
