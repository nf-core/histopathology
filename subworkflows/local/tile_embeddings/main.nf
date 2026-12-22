include { LAZYSLIDE_FEATUREEXTRACTION } from '../../../modules/local/lazyslide/featureextraction/main'

workflow TILE_EMBEDDINGS {
    take:
    ch_slides  // channel: [ val(meta), path(slide) ]
    ch_tiles   // channel: [ val(meta), path(tiles), val(model), val(options) ]
    batch_size // value: inference batch size

    main:
    def ch_inputs = ch_slides
        .combine(ch_tiles, by: 0)
        .multiMap { meta, slide, tiles, model, options ->
            data: tuple(meta, slide, tiles)
            settings: tuple(model, options)
        }
    LAZYSLIDE_FEATUREEXTRACTION(ch_inputs.data, ch_inputs.settings, batch_size)

    emit:
    embeddings = LAZYSLIDE_FEATUREEXTRACTION.out.embeddings // channel: [ val(meta), path(embedding_store), val(model) ]
}
