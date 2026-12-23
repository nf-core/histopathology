include { LAZYSLIDE_CELLS                   } from '../../../modules/local/lazyslide/cells/main'
include { SPATIALDATA_SEGMENTATIONAGREEMENT } from '../../../modules/local/spatialdata/segmentationagreement/main'

workflow SEGMENTATION {
    take:
    ch_slides    // channel: [ val(meta), path(slide) ]
    ch_originals // channel: [ val(meta), path(original) ]
    ch_tiles     // channel: [ val(meta), path(tiles), val(model), val(options) ]
    model_count  // value: number of selected segmentation models

    main:
    def ch_inputs = ch_slides
        .join(ch_originals)
        .combine(ch_tiles, by: 0)
        .multiMap { meta, slide, original, tiles, model, options ->
            data: tuple(meta, slide, original, tiles)
            settings: tuple(model, options)
        }
    // Both process inputs come directly from the same multiMap to preserve task pairing.
    LAZYSLIDE_CELLS(ch_inputs.data, ch_inputs.settings)

    def ch_agreement = channel.empty()
    def ch_multiqc_files = channel.empty()
    if (model_count > 1) {
        def ch_segmentations = LAZYSLIDE_CELLS.out.cells
            .groupTuple(size: model_count)
            .map { meta, stores -> tuple(meta, stores.sort { store -> store.name }) }
        SPATIALDATA_SEGMENTATIONAGREEMENT(ch_segmentations)
        ch_agreement = SPATIALDATA_SEGMENTATIONAGREEMENT.out.agreement
        ch_multiqc_files = SPATIALDATA_SEGMENTATIONAGREEMENT.out.multiqc_files.flatten()
    }

    emit:
    cells         = LAZYSLIDE_CELLS.out.cells              // channel: [ val(meta), path(instances) ]
    agreement     = ch_agreement                           // channel: [ val(meta), path(agreement_csv) ]
    previews      = LAZYSLIDE_CELLS.out.previews.flatten() // channel: [ path(preview) ]
    multiqc_files = ch_multiqc_files                       // channel: [ path(multiqc_file) ]
}
