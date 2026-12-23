process LAZYSLIDE_FINDTISSUES {
    tag "${meta.id} (${method})"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d5/d548d42355e0d2bf348d26eb274fc87e28bca784f7adb5ced1d9714adbc7c2a9/data'
        : 'community.wave.seqera.io/library/pip_python_pytorch-cpu_torchvision_pruned:f73e7431e9863fc5'}"

    input:
    tuple val(meta), path(slide, stageAs: 'source.zarr')
    val method

    output:
    tuple val(meta), path("${mask_prefix}.tissue.zarr"), val(method), emit: mask
    tuple val(meta), path("${mask_prefix}.tissue.npz"), emit: qc_mask
    path "${mask_prefix}.tissue.png", emit: previews
    path "${mask_prefix}.tissue_*_mqc.json", arity: '2', emit: multiqc_files
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    if (!(prefix ==~ /[A-Za-z0-9_][A-Za-z0-9_.-]*/)) {
        error("Unsafe output prefix: ${prefix}")
    }
    if (!(method in ['otsu', 'entropy', 'grandqc-tissue', 'hest-tissue-segmentation', 'pathprofiler'])) {
        error("Unsupported tissue segmentation method: ${method}")
    }
    mask_prefix = "${prefix}.${method}"
    template('lazyslide_findtissues.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    if (!(prefix ==~ /[A-Za-z0-9_][A-Za-z0-9_.-]*/)) {
        error("Unsafe output prefix: ${prefix}")
    }
    mask_prefix = "${prefix}.${method}"
    """
    mkdir '${mask_prefix}.tissue.zarr'
    touch '${mask_prefix}.tissue.png' '${mask_prefix}.tissue.npz'
    touch '${mask_prefix}.tissue_metrics_mqc.json' '${mask_prefix}.tissue_coverage_mqc.json'
    echo '{}' > versions.yml
    """
}
