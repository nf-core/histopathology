include { LAZYSLIDE_TILEQC                                    } from '../../../modules/local/lazyslide/tileqc/main'
include { LAZYSLIDE_TILEQC as LAZYSLIDE_TILEQC_FOCUSLITENN    } from '../../../modules/local/lazyslide/tileqc/main'
include { LAZYSLIDE_TILEQC as LAZYSLIDE_TILEQC_PATHPROFILERQC } from '../../../modules/local/lazyslide/tileqc/main'
include { LAZYSLIDE_GRANDQC                                   } from '../../../modules/local/lazyslide/grandqc/main'

workflow QC {
    take:
    ch_slides        // channel: [ val(meta), path(slide) ]
    ch_tiles         // channel: [ val(meta), path(tiles) ]
    ch_grandqc_tiles // channel: [ val(meta), path(tiles) ]
    grandqc_variant  // value: GrandQC model variant

    main:
    def ch_slides_with_tiles = ch_slides.join(ch_tiles)
    LAZYSLIDE_TILEQC(ch_slides_with_tiles, 'tileqc')
    LAZYSLIDE_TILEQC_FOCUSLITENN(ch_slides_with_tiles, 'focuslitenn')
    LAZYSLIDE_TILEQC_PATHPROFILERQC(ch_slides_with_tiles, 'pathprofilerqc')
    def ch_tile_qc = LAZYSLIDE_TILEQC.out.tiles.mix(
        LAZYSLIDE_TILEQC_FOCUSLITENN.out.tiles,
        LAZYSLIDE_TILEQC_PATHPROFILERQC.out.tiles,
    )

    LAZYSLIDE_GRANDQC(ch_slides.join(ch_grandqc_tiles), grandqc_variant)

    def ch_previews = LAZYSLIDE_TILEQC.out.previews.mix(
        LAZYSLIDE_TILEQC_FOCUSLITENN.out.previews,
        LAZYSLIDE_TILEQC_PATHPROFILERQC.out.previews,
        LAZYSLIDE_GRANDQC.out.previews,
    )

    def ch_multiqc_files = LAZYSLIDE_TILEQC.out.multiqc_files.mix(
        LAZYSLIDE_TILEQC_FOCUSLITENN.out.multiqc_files,
        LAZYSLIDE_TILEQC_PATHPROFILERQC.out.multiqc_files,
        LAZYSLIDE_GRANDQC.out.multiqc_files,
    )

    emit:
    tile_qc       = ch_tile_qc                      // channel: [ val(meta), path(scored_tiles) ]
    slide_qc      = LAZYSLIDE_GRANDQC.out.artifacts // channel: [ val(meta), path(artifacts) ]
    multiqc_files = ch_multiqc_files.flatten()      // channel: [ path(multiqc_file) ]
    previews      = ch_previews                     // channel: [ path(preview) ]
}
