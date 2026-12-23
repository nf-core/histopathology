process NUMPY_TISSUEAGREEMENT {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container {
        def arm64 = (task.arch ?: System.getProperty('os.arch')) in ['aarch64', 'arm64', 'linux/aarch64', 'linux/arm64', 'linux/arm64/v8']
        if (workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container) {
            return arm64
                ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ac/aca34ebea295e0f65f96982264cdfb58661bb6feb54ff31924f906699dea5c47/data'
                : 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/10/10fab86be5866f380cc77ca60100b7708ac0544bc27bfa721161aa57fabb3e60/data'
        }
        arm64
            ? 'community.wave.seqera.io/library/python_numpy:ea3a6496c3ed35cd'
            : 'community.wave.seqera.io/library/python_numpy:828f4b768b768b34'
    }

    input:
    tuple val(meta), path(masks, stageAs: 'masks/*', arity: '2..*')

    output:
    tuple val(meta), path("${prefix}.tissue_agreement_mqc.json"), emit: multiqc_files
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: meta.id
    if (!(prefix ==~ /[A-Za-z0-9_][A-Za-z0-9_.-]*/)) {
        error("Unsafe output prefix: ${prefix}")
    }
    template('numpy_tissueagreement.py')

    stub:
    prefix = task.ext.prefix ?: meta.id
    """
    touch '${prefix}.tissue_agreement_mqc.json'
    echo '{}' > versions.yml
    """
}
