// Normalize numbers so grids from the registry, CLI and params files compare equally.
def grid_number(value) {
    return value.toString().toBigDecimal().stripTrailingZeros()
}

def tile_grid(spec) {
    def pixels = grid_number(spec.tile_px).intValueExact()
    def mpp = spec.mpp == null ? null : grid_number(spec.mpp)
    def overlap = grid_number(spec.overlap)
    def background = grid_number(spec.background_fraction)
    // Keep invalid grids out of the task graph even with --validate_params disabled.
    if (pixels <= 0 || (mpp != null && mpp <= 0) || overlap < 0 || overlap >= 1 || background < 0 || background > 1) {
        error("Invalid tile grid: ${spec}")
    }
    return [tile_px: pixels, mpp: mpp, overlap: overlap, background_fraction: background]
}

def model_settings(defaults, options) {
    def overrides = options?.grid ?: [:]
    if (overrides.keySet() - defaults.keySet() || overrides.containsValue(null)) {
        error("Invalid grid settings: ${overrides}")
    }
    def inference = options?.findAll { key, _value -> key != 'grid' } ?: [:]
    return [grid: tile_grid(defaults + overrides), options: inference]
}

def selected_methods(selection) {
    return (!selection || selection == 'none') ? [] : selection.split(',', -1)*.trim().unique()
}

def check_method_options(parameter, options, methods) {
    def unused = (options?.keySet() ?: []) - methods
    if (unused) {
        error("Unselected methods in --${parameter}: ${unused.join(', ')}.")
    }
}

def plan_tile_grids(registry, settings) {
    def background = [background_fraction: settings.tile_background_fraction]
    def reference = [tile_px: settings.tile_px, mpp: settings.tile_mpp, overlap: settings.tile_overlap]
    def regular = tile_grid(background + reference)
    def grandqc = tile_grid(registry.grandqc[settings.grandqc_variant])

    def segmenters = selected_methods(settings.segmentation_model)
    check_method_options('segmentation_options', settings.segmentation_options, segmenters)
    def resolution = settings.segmentation_mpp == null ? [:] : [mpp: settings.segmentation_mpp]
    def segmentation = segmenters.collectEntries { model ->
        def defaults = background + registry.segmentation[model] + resolution
        [model, model_settings(defaults, settings.segmentation_options?.get(model))]
    }

    // Pooling accepts any encoder. Learned slide models fix both the encoder and its grid.
    def methods = selected_methods(settings.slide_embedding_method)
    check_method_options('slide_embedding_options', settings.slide_embedding_options, methods)
    def required_grids = [:]
    def slide_encoders = methods.collectEntries { method ->
        if (method in ['mean', 'median', 'max']) {
            return [method, null]
        }
        def pair = registry.slide_encoders[method]
        def encoder = pair.tile_encoder
        def grid = tile_grid(background + pair)
        if (required_grids[encoder] && required_grids[encoder] != grid) {
            error("Selected slide encoders require incompatible grids for ${encoder}.")
        }
        required_grids[encoder] = grid
        return [method, encoder]
    }

    def encoders = (selected_methods(settings.embedding_model) + required_grids.keySet()).unique()
    check_method_options('tile_embedding_options', settings.tile_embedding_options, encoders)
    def fallback = background + registry.default_tile_encoder
    def tile_encoders = encoders.collectEntries { model ->
        def fixed = required_grids[model]
        def defaults = fixed ?: fallback + (registry.tile_encoders[model] ?: [:])
        def resolved = model_settings(defaults, settings.tile_embedding_options?.get(model))
        if (fixed && resolved.grid != fixed) {
            error("Grid override for ${model} conflicts with the selected slide encoder. Required grid: ${fixed}.")
        }
        [model, resolved]
    }

    def grids = [regular, grandqc] + segmentation.values()*.grid + tile_encoders.values()*.grid
    return [
        regular: regular,
        grandqc: grandqc,
        additional: grids.unique() - [regular],
        finest_mpp: grids*.mpp.min(),
        segmentation: segmentation,
        tile_encoders: tile_encoders,
        slide_encoders: slide_encoders,
    ]
}
