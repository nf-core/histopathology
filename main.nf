#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/histopathology
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/nf-core/histopathology
    Website: https://nf-co.re/histopathology
    Slack  : https://nfcore.slack.com/channels/histopathology
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { plan_tile_grids         } from './workflows/model_requirements'
include { HISTOPATHOLOGY          } from './workflows/histopathology'
include { plan_tile_weights       } from './subworkflows/local/tile_embeddings'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_histopathology_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_histopathology_pipeline'
include { readSamplesheet         } from './subworkflows/local/utils_nfcore_histopathology_pipeline'
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow NFCORE_HISTOPATHOLOGY {

    take:
    samplesheet // channel: samplesheet read in from --input
    grids       // value: resolved tile grids and per-model inference options
    model_plan  // value: local weights and missing tile encoder revisions

    main:

    //
    // WORKFLOW: Run pipeline
    //
    HISTOPATHOLOGY (
        samplesheet,
        params.stain_normalization,
        params.stain_reference?.toString(),
        params.tissue_segmentation_method,
        grids,
        params.grandqc_variant,
        params.cytoformer_organ?.toString(),
        params.classification_options,
        params.annotate_segmentations,
        params.cell_neighborhood_radius_um,
        params.cell_neighborhood_permutations,
        params.cell_niche_radius_um,
        params.cell_niche_resolution,
        params.cell_features,
        params.cell_region_domain_model?.toString(),
        model_plan,
        params.embedding_batch_size,
        params.slide_embedding_options,
        params.tissue_domain_resolution,
        params.export_qupath,
        params.multiqc_config,
        params.multiqc_logo,
        params.multiqc_methods_description,
        params.outdir,
    )
    emit:
    slides            = HISTOPATHOLOGY.out.slides            // channel: [ val(meta), path(slide) ]
    normalized_slides = HISTOPATHOLOGY.out.normalized_slides // channel: [ val(meta), path(slide) ]
    tiles             = HISTOPATHOLOGY.out.tiles             // channel: [ val(meta), path(tiles) ]
    tile_qc           = HISTOPATHOLOGY.out.tile_qc           // channel: [ val(meta), path(scored_tiles) ]
    slide_qc          = HISTOPATHOLOGY.out.slide_qc          // channel: [ val(meta), path(artifacts) ]
    cells             = HISTOPATHOLOGY.out.cells             // channel: [ val(meta), path(instances) ]
    cell_types        = HISTOPATHOLOGY.out.cell_types        // channel: [ val(meta), path(typed_instances) ]
    cell_type_composition = HISTOPATHOLOGY.out.cell_type_composition // channel: [ val(meta), path(composition_csv) ]
    cell_neighborhoods = HISTOPATHOLOGY.out.cell_neighborhoods // channel: [ val(meta), path(neighborhood_csv) ]
    cell_niches       = HISTOPATHOLOGY.out.cell_niches      // channel: [ val(meta), path(niche_store) ]
    cell_features     = HISTOPATHOLOGY.out.cell_features    // channel: [ val(meta), path(feature_store) ]
    region_composition = HISTOPATHOLOGY.out.region_composition // channel: [ val(meta), path(composition_csv) ]
    embeddings        = HISTOPATHOLOGY.out.embeddings        // channel: [ val(meta), path(embedding_store) ]
    slide_embeddings  = HISTOPATHOLOGY.out.slide_embeddings  // channel: [ val(meta), path(slide_embedding) ]
    tissue_domains    = HISTOPATHOLOGY.out.tissue_domains    // channel: [ val(meta), path(domain_store) ]
    tissue_regions    = HISTOPATHOLOGY.out.tissue_regions    // channel: [ val(meta), path(region_store) ]
    qupath_project    = HISTOPATHOLOGY.out.qupath_project  // channel: path(project_directory)
    previews          = HISTOPATHOLOGY.out.previews          // channel: path(preview)
    multiqc_report    = HISTOPATHOLOGY.out.multiqc_report    // channel: /path/to/multiqc_report.html
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:
    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    PIPELINE_INITIALISATION (
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.help,
        params.help_full,
        params.show_hidden,
    )

    def requirements = file("${projectDir}/assets/model_requirements.json", checkIfExists: true)
    def registry = new groovy.json.JsonSlurper().parseText(requirements.text)
    def grids = plan_tile_grids(registry, params)
    def model_plan = plan_tile_weights(grids.tile_encoders.keySet().toList(), registry.tile_weights, params.model_dir, params.offline)
    def slides = readSamplesheet(params.input, params.stain_reference?.toString(), grids.finest_mpp)

    //
    // WORKFLOW: Run main workflow
    //
    NFCORE_HISTOPATHOLOGY (
        channel.fromList(slides),
        grids,
        model_plan,
    )
    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION (
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        NFCORE_HISTOPATHOLOGY.out.multiqc_report
    )

    publish:
    tiles = NFCORE_HISTOPATHOLOGY.out.tiles
    previews = NFCORE_HISTOPATHOLOGY.out.previews
}

output {
    previews {
        path '02_quality_control/previews'
    }

    tiles {
        path '01_preprocessing/tiles'
        enabled params.save_intermediates.toString().toBoolean()
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
