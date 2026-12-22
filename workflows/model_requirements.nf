// Resolve all consumers before scheduling tiles. Only the four extraction settings
// identify a grid, regardless of which method requested it or how numbers were written.
def grid_number(value, key, owner) {
    if (value == null || !value.toString().isBigDecimal()) {
        error("Invalid ${key} for ${owner}. Expected a number.")
    }
    return value.toString().toBigDecimal().stripTrailingZeros()
}

def tile_grid(spec, owner, native_mpp = false) {
    def pixels = grid_number(spec.tile_px, 'tile_px', owner)
    def mpp = native_mpp ? '' : grid_number(spec.mpp, 'mpp', owner)
    def overlap = grid_number(spec.overlap, 'overlap', owner)
    def background = grid_number(spec.background_fraction, 'background_fraction', owner)
    if (pixels < 1 || pixels > Integer.MAX_VALUE || pixels.scale() > 0) {
        error("Invalid tile_px for ${owner}. Expected a positive integer.")
    }
    if (!native_mpp && mpp <= 0) {
        error("Invalid mpp for ${owner}. Expected a positive number.")
    }
    if (overlap < 0 || overlap >= 1) {
        error("Invalid overlap for ${owner}. Expected a fraction in [0, 1).")
    }
    if (background < 0 || background > 1) {
        error("Invalid background_fraction for ${owner}. Expected a fraction in [0, 1].")
    }
    return [tile_px: pixels.intValue(), mpp: mpp, overlap: overlap, background_fraction: background]
}

def model_settings(name, defaults, options) {
    def overrides = options.containsKey('grid') ? options.grid : [:]
    if (!(overrides instanceof Map)) {
        error("Expected grid for ${name} to be a map of tile settings.")
    }
    def unknown = overrides.keySet() - ['tile_px', 'mpp', 'overlap', 'background_fraction']
    if (unknown) {
        error("Unknown grid settings for ${name}: ${unknown.join(', ')}.")
    }
    def grid = tile_grid(defaults + overrides, name)
    return [grid: grid, options: options.findAll { key, _value -> key != 'grid' }]
}

def selected_methods(selection) {
    return (!selection || selection == 'none') ? [] : selection.split(',', -1).collect { name -> name.trim() }.unique()
}

def check_method_options(parameter, options, methods) {
    if (options != null && (!(options instanceof Map) || options.values().any { value -> !(value instanceof Map) })) {
        error("Expected --${parameter} to contain a map of options for each selected method.")
    }
    def unused = (options?.keySet() ?: []) - methods
    if (unused) {
        error("Unselected methods in --${parameter}: ${unused.join(', ')}.")
    }
}

def plan_tile_grids(registry, settings) {
    def regular = tile_grid(
        [
            tile_px: settings.tile_px,
            mpp: settings.tile_mpp,
            overlap: settings.tile_overlap,
            background_fraction: settings.tile_background_fraction,
        ],
        'tile QC',
        settings.tile_mpp == null,
    )
    def variant = settings.grandqc_variant
    if (!registry.grandqc[variant]) {
        error("Unsupported GrandQC variant: ${variant}.")
    }
    def grandqc = tile_grid(registry.grandqc[variant], 'GrandQC')
    def background = [background_fraction: regular.background_fraction]

    def segmenters = selected_methods(settings.segmentation_model)
    check_method_options('segmentation_options', settings.segmentation_options, segmenters)
    def segmentation = segmenters.collectEntries { model ->
        if (!registry.segmentation[model]) {
            error("Unsupported segmentation model: ${model}.")
        }
        def defaults = background + registry.segmentation[model]
        if (settings.segmentation_mpp != null) {
            defaults.mpp = settings.segmentation_mpp
        }
        [model, model_settings(model, defaults, settings.segmentation_options?.get(model) ?: [:])]
    }

    def methods = selected_methods(settings.slide_embedding_method)
    check_method_options('slide_embedding_options', settings.slide_embedding_options, methods)
    def required = [:]
    def slide_encoders = methods.collectEntries { method ->
        if (method in ['mean', 'median', 'max']) {
            return [method, null]
        }
        def pair = registry.slide_encoders[method]
        if (!pair) {
            error("Unsupported slide embedding method: ${method}.")
        }
        def grid = tile_grid(background + pair, method)
        def encoder = pair.tile_encoder
        if (required[encoder] && required[encoder] != grid) {
            error("Selected slide encoders require incompatible grids for ${encoder}.")
        }
        required[encoder] = grid
        return [method, encoder]
    }

    def encoders = (selected_methods(settings.embedding_model) + required.keySet()).unique()
    check_method_options('tile_embedding_options', settings.tile_embedding_options, encoders)
    def tile_encoders = encoders.collectEntries { model ->
        def defaults = required[model] ?: (background + registry.default_tile_encoder + (registry.tile_encoders[model] ?: [:]))
        def resolved = model_settings(model, defaults, settings.tile_embedding_options?.get(model) ?: [:])
        if (required[model] && resolved.grid != required[model]) {
            error("Grid override for ${model} conflicts with the selected slide encoder. Required grid: ${required[model]}.")
        }
        [model, resolved]
    }
    def grids = [regular, grandqc] + (segmentation.values() + tile_encoders.values()).collect { entry -> entry.grid }
    return [
        regular: regular,
        grandqc: grandqc,
        additional: grids.unique() - [regular],
        finest_mpp: grids.collect { grid -> grid.mpp }.findAll { mpp -> mpp != '' }.min(),
        segmentation: segmentation,
        tile_encoders: tile_encoders,
        slide_encoders: slide_encoders,
    ]
}
