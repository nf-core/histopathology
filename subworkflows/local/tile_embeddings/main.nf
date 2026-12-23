include { LAZYSLIDE_FEATUREEXTRACTION } from '../../../modules/local/lazyslide/featureextraction/main'
include { HUGGINGFACE_DOWNLOAD        } from '../../../modules/nf-core/huggingface/download/main'

def weight_files(source, directory) {
    return source.files.collect { name, size ->
        def asset = directory.resolve(name)
        if (!asset.isFile() || asset.size() != size) {
            error("Missing or incomplete tile encoder file: ${asset} (expected ${size} bytes). Restore this revision or remove its directory and download it again.")
        }
        asset
    }
}

def plan_tile_weights(models, registry, model_dir, offline) {
    // Encoders with different preprocessing can use the same checkpoint.
    def requested = models
        .toUnique()
        .groupBy { model ->
            registry[model] instanceof String ? registry[model] : model
        }
    def available = []
    def downloads = []
    requested
        .keySet()
        .each { id ->
            def source = registry[id]
            if (!source) {
                if (offline) {
                    error("No prepared weights are defined for ${id}. Remove --offline or choose a supported tile encoder.")
                }
                // Keep LazySlide's existing online loaders for models without a pinned source.
                available.add(tuple(id, [:], []))
            }
            else {
                def relative = "${id}/${source.revision}"
                def directory = model_dir ? file("${model_dir}/${relative}", glob: false) : null
                if (directory?.exists()) {
                    available.add(tuple(id, source, weight_files(source, directory)))
                }
                else if (offline) {
                    error("Missing tile encoder weights for ${id} in offline mode. Supply --model_dir containing ${relative}/ or run with --save_model_dir first.")
                }
                else {
                    downloads.add(tuple([id: id] + source, source.repo, []))
                }
            }
        }

    return [requested: requested, available: available, downloads: downloads]
}

workflow TILE_EMBEDDINGS {
    take:
    ch_slides  // channel: [ val(meta), path(slide) ]
    ch_tiles   // channel: [ val(meta), path(tiles), val(model), val(options) ]
    model_plan // value: selected local files, download requests and encoder names
    batch_size // value: inference batch size

    main:
    HUGGINGFACE_DOWNLOAD(channel.fromList(model_plan.downloads))
    def ch_models = HUGGINGFACE_DOWNLOAD.out.output
        .map { meta, directory -> tuple(meta.id, meta, workflow.stubRun ? [] : weight_files(meta, directory)) }
        .mix(channel.fromList(model_plan.available))
        .flatMap { id, source, files ->
            def provenance = source ? [repo: source.repo, revision: source.revision] : [:]
            model_plan.requested[id].collect { model -> tuple(model, provenance, files) }
        }

    def ch_inputs = ch_slides
        .combine(ch_tiles, by: 0)
        .map { meta, slide, tiles, model, options -> tuple(model, meta, slide, tiles, options) }
        .combine(ch_models, by: 0)
        .multiMap { model, meta, slide, tiles, options, source, weights ->
            data: tuple(meta, slide, tiles)
            settings: tuple(model, options, source, weights)
        }
    LAZYSLIDE_FEATUREEXTRACTION(ch_inputs.data, ch_inputs.settings, batch_size)

    emit:
    embeddings = LAZYSLIDE_FEATUREEXTRACTION.out.embeddings // channel: [ val(meta), path(embedding_store), val(model) ]
}
