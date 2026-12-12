#' @importFrom grDevices col2rgb
.spe_to_sfe <- function(spe, colGeometries, rowGeometries, annotGeometries,
                        spatialCoordsNames, annotGeometryType, spatialGraphs,
                        spotDiameter, unit, endCapStyle = "ROUND", 
                        add_centroids = FALSE, flip_geometry = FALSE,
                        use_duckdb = FALSE, duckdb_out_path = "points.parquet",
                        centroid_out_path = "centroids.parquet") {
    # It's unlikely that SPE objects have rowGeometries and annotGeometries anyway
    if (!is.null(rowGeometries)) {
        rowGeometries <- .df2sf_list(rowGeometries, spatialCoordsNames,
                                     spotDiameter = NA, geometryType = "MULTIPOINT"
        )
    }
    if (!is.null(annotGeometries)) {
        annotGeometries <- .df2sf_list(annotGeometries, spatialCoordsNames,
                                       spotDiameter = NA,
                                       geometryType = annotGeometryType
        )
    }
    if (nrow(imgData(spe))) {
        # Convert to SpatRaster
        img_data <- imgData(spe)$data
        new_imgs <- lapply(seq_along(img_data), function(i) {
            img <- img_data[[i]]
            is_sfe_img <- class(img)[1] %in% c("SpatRasterImage", "ExtImage", "BioFormatsImage")
            if (is_sfe_img) {
                im_new <- img
            } else if (inherits(img, "LoadedSpatialImage")) {
                im <- imgRaster(img)
                rgb_v <- col2rgb(im)
                nrow <- dim(im)[2]
                ncol <- dim(im)[1]
                r <- t(matrix(rgb_v["red",], nrow = nrow, ncol = ncol))
                g <- t(matrix(rgb_v["green",], nrow = nrow, ncol = ncol))
                b <- t(matrix(rgb_v["blue",], nrow = nrow, ncol = ncol))
                arr <- simplify2array(list(r, g, b))
                im_new <- rast(arr)
                terra::RGB(im_new) <- seq_len(3)
            } else if (inherits(img, "RemoteSpatialImage") || inherits(img, "StoredSpatialImage")) {
                suppressWarnings(im_new <- rast(imgSource(img)))
                if (.terra_flip()) im_new <- terra::flip(im_new)
            } else {
                warning("Don't know how to convert image ", i, " to SpatRaster, ",
                        "dropping image.")
                im_new <- NULL
            }
            # Use scale factor for extent
            if (!is.null(im_new) && !is_sfe_img) {
                ext(im_new) <- as.vector(ext(im_new))/imgData(spe)$scaleFactor[i]
                im_new <- new("SpatRasterImage", im_new)
            }
            im_new
        })
        inds <- !vapply(new_imgs, is.null, FUN.VALUE = logical(1))
        new_imgs <- new_imgs[inds]
        imgData(spe) <- imgData(spe)[inds,]
        if (length(new_imgs)) imgData(spe)$data <- new_imgs
    }
    img_df <- imgData(spe)
    if (!nrow(img_df)) flip_geometry <- FALSE
    if (is.null(colGeometries)) {
        sc <- spatialCoords(spe)
        if (flip_geometry) {
            ind <- which.max(img_df$scaleFactor)
            e <- ext(img_df$data[[ind]])
            sc[,2] <- e["ymax"] - sc[,2]
        }
        cg_name <- if (is.na(spotDiameter)) "centroids" else "spotPoly"
        colGeometries <- list(foo = .sc2cg(sc, spotDiameter, 
                                           endCapStyle = endCapStyle,
                                           use_duckdb = use_duckdb,
                                           out_path = duckdb_out_path))
        names(colGeometries) <- cg_name
        if (add_centroids && cg_name != "centroids") {
            colGeometries$centroids <- .sc2cg(sc, use_duckdb = use_duckdb,
                                              out_path = centroid_out_path)
        }
    }
    sfe <- new("SpatialFeatureExperiment", spe)
    colGeometries(sfe, withDimnames = FALSE) <- colGeometries
    rowGeometries(sfe, withDimnames = FALSE) <- rowGeometries
    annotGeometries(sfe) <- annotGeometries
    spatialGraphs(sfe) <- spatialGraphs
    int_metadata(sfe)$unit <- unit
    int_metadata(sfe)$SFE_version <- packageVersion("SpatialFeatureExperiment")
    return(sfe)
}


#' SpatialFeatureExperiment coercion methods
#'
#' The \code{SpatialFeatureExperiment} class inherits from
#' \code{SpatialExperiment}, which in turn inherits from
#' \code{SingleCellExperiment}. A \code{SpatialExperiment} object with
#' geometries in \code{colGeometries} in the \code{int_colData},
#' \code{rowGeometries} in the \code{int_elementMetadata}, or
#' \code{annotGeometries} in the \code{int_metadata} can be directly converted
#' to \code{SpatialFeatureExperiment} with \code{as(spe,
#' "SpatialFeatureExperiment")}. A \code{SpatialExperiment} object without the
#' geometries can also be converted; the coordinates in the \code{spatialCoords}
#' field will be used to make POINT geometries named "centroids" to add to
#' \code{colGeometries}. The geometries can also be supplied separately when
#' using \code{toSpatialFeatureExperiment}. Images are converted to
#' \code{SpatRaster} (or a \code{SpatRasterImage} in \code{imgData}). When
#' coercing from a Seurat object, images stored in \code{VisiumV1} and
#' \code{VisiumV2} FOVs are transferred to \code{imgData}.
#'
#' @inheritParams SpatialFeatureExperiment
#' @inheritParams SpatialExperiment::toSpatialExperiment
#' @inheritParams readVizgen
#' @param x A \code{SpatialExperiment} or \code{Seurat} object to be coerced to
#'   a \code{SpatialFeatureExperiment} object.
#' @param image_scalefactors A \code{character}, choose between "lowres" or
#'   "hires". Only for 10X Visium, image scaling factors are from
#'   `scalefactors_json.json` file. When coercing from a Seurat object, the
#'   image stored in the Seurat object is transferred, and this argument
#'   selects the matching scale factor from the object.
#' @param unit Default unit is \code{"micron"}. However for Visium one can
#'   choose between \code{"micron"} or \code{"full_res_image_pixel"}. When
#'   coercing from a Seurat object created by \code{toSeurat()}, the unit
#'   recorded in the Seurat object is used when this argument is \code{NULL}.
#' @param BPPARAM Deprecated when coercing from \code{SpatialExperiment}, but is
#'   used when coercing from \code{Seurat} object.
#' @param flip_geometry Logical, whether to flip \code{spatialCoords(x)} to
#'   align with image, because geometries have (0,0) at the bottom left when
#'   coordinate values are positive, while image pixels have (0,0) at the top
#'   left. Ignored if \code{colGeometries} is explicitly supplied or if there
#'   are no images.
#' @return A \code{SpatialFeatureExperiment} object
#' @importFrom S4Vectors make_zero_col_DFrame
#' @importFrom SpatialExperiment spatialCoords toSpatialExperiment
#' @importFrom methods slot<-
#' @importFrom SingleCellExperiment altExp<- reducedDim<-
#' @importFrom SummarizedExperiment assay<-
#' @name SpatialFeatureExperiment-coercion
#' @aliases toSpatialFeatureExperiment
#' @concept SpatialFeatureExperiment class
#' @examples
#' library(VisiumIO)
#' # From examples of TENxVisium()
#' sample_dir <- system.file(
#' file.path("extdata", "10xVisium", "section1"),
#' package = "VisiumIO"
#' )
#' ## using spacerangerOut folder
#' tv <- TENxVisium(
#'     spacerangerOut = file.path(sample_dir, "outs"), processing = "raw", images = "lowres"
#' )
#' spe <- import(tv)
#' # There can't be duplicate barcodes
#' colnames(spe) <- make.unique(colnames(spe), sep = "-")
#' rownames(spatialCoords(spe)) <- colnames(spe)
#' sfe <- toSpatialFeatureExperiment(spe)
#' # For coercing Seurat to SFE see this -> ./vignettes/seurat_sfe_coerce.Rmd
NULL

.sc2cg <- function(coords_use, spotDiameter = NA, use_duckdb = FALSE, 
                   out_path = "points.parquet", ...) {
    if (is.null(colnames(coords_use)))
        colnames(coords_use) <- paste0("V", seq_len(ncol(coords_use)))
    cg_sfc <- df2sf(coords_use, spatialCoordsNames = colnames(coords_use),
                    spotDiameter = spotDiameter,
                    geometryType = "POINT", use_duckdb = use_duckdb,
                    out_path = out_path,
                    ... # this arg goes to `sf::st_buffer`, see `df2sf`
                    )
    if (!use_duckdb) {
        rownames(cg_sfc) <- rownames(coords_use)
    } else if (inherits(cg_sfc, "DuckDBDataFrame") && !is.null(rownames(coords_use))) {
        cg_sfc <- DuckDBDataFrame::DuckDBDataFrame(DuckDBDataFrame::tblconn(cg_sfc),
                                                   datacols = colnames(cg_sfc),
                                                   keycol = list(barcode = rownames(coords_use)))
    }
    cg_sfc
}
setAs(
    from = "SpatialExperiment", to = "SpatialFeatureExperiment",
    function(from) {
        .spe_to_sfe(from, int_colData(from)[["colGeometries"]],
            int_elementMetadata(from)[["rowGeometries"]],
            int_metadata(from)[["annotGeometries"]],
            spatialCoordsNames(from), "POLYGON",
            int_metadata(from)[["spatialGraphs"]],
            spotDiameter = NA,
            int_metadata(from)[["unit"]], flip_geometry = TRUE
        )
    }
)

setAs(from = "SingleCellExperiment", to = "SpatialFeatureExperiment",
      function(from) {
          spe <- as(from, "SpatialExperiment")
          as(spe, "SpatialFeatureExperiment")
      })

#' @rdname SpatialFeatureExperiment-coercion
#' @export
setMethod(
    "toSpatialFeatureExperiment", "SpatialExperiment",
    function(x, colGeometries = NULL, rowGeometries = NULL,
             annotGeometries = NULL, spatialCoordsNames = c("x", "y"),
             annotGeometryType = "POLYGON",
             spatialGraphs = NULL, spotDiameter = NA, unit = NULL,
             flip_geometry = TRUE) {
        if (is.null(colGeometries)) {
            colGeometries <- int_colData(x)$colGeometries
        }
        if (is.null(rowGeometries)) {
            rowGeometries <- int_elementMetadata(x)$rowGeometries
        }
        if (is.null(annotGeometries)) {
            annotGeometries <- int_metadata(x)$annotGeometries
        }
        if (is.null(spatialGraphs)) {
            spatialGraphs <- int_metadata(x)$spatialGraphs
        }
        .spe_to_sfe(
            x, colGeometries, rowGeometries, annotGeometries,
            spatialCoordsNames, annotGeometryType,
            spatialGraphs, spotDiameter, unit, flip_geometry = flip_geometry
        )
    }
)

#' @rdname SpatialFeatureExperiment-coercion
#' @export
setMethod("toSpatialFeatureExperiment", "SingleCellExperiment",
          function(x, sample_id="sample01",
                   spatialCoordsNames = c("x", "y"),
                   spatialCoords=NULL,
                   colGeometries = NULL, rowGeometries = NULL,
                   annotGeometries = NULL,
                   annotGeometryType = "POLYGON",
                   spatialGraphs = NULL, spotDiameter = NA,
                   scaleFactors=1,
                   imageSources=NULL,
                   image_id=NULL,
                   loadImage=TRUE,
                   imgData=NULL,
                   unit = NULL) {
              spe <- toSpatialExperiment(x, sample_id=sample_id,
                                         spatialCoordsNames=spatialCoordsNames,
                                         spatialCoords=spatialCoords,
                                         scaleFactors=scaleFactors,
                                         imageSources=imageSources,
                                         image_id=image_id,
                                         loadImage=loadImage,
                                         imgData=imgData)
              toSpatialFeatureExperiment(spe, colGeometries = colGeometries,
                                         rowGeometries = rowGeometries,
                                         annotGeometries = annotGeometries,
                                         spatialCoordsNames = spatialCoordsNames,
                                         annotGeometryType = annotGeometryType,
                                         spatialGraphs = spatialGraphs,
                                         spotDiameter = spotDiameter,
                                         unit = unit)
          })

#..to get slot or layer names of a selected Assay
.GetSlotNames <- function(object_seu, assay_seu, fov_number) {
    slot_n <-
        Seurat::GetAssay(object_seu, assay_seu)
    if (inherits(slot_n, "Assay")) {
        # Seurat v4 based object
        slot_n <- slotNames(x = slot_n)[1:2]
    } else if (inherits(slot_n, "Assay5")) {
        # Seurat v5 based object
        slot_n <- slot(slot_n, name = slotNames(x = slot_n)[1]) |> names()
    }
    # sanity, check slot names, for cases like:
    #c("counts.1", "counts.2", "data.1", "data.2")
    ok_slots <- any(slot_n %in% c("counts", "data"))
    if (!ok_slots) {
        if (length(slot_n) > 2) {
            slot_n <-
                grep(as.character(fov_number), slot_n, value = TRUE)
        } else if (length(slot_n) == 2) {
            slot_n <- slot_n[fov_number]
        }
    }
    return(list(slot_n = slot_n,
                slots_ok = ok_slots))
}

# internal metadata getter for Seurat and SFE objects
.getMeta <- function(object = NULL) {
    if (inherits(object, "Seurat")) {
        return(slot(object, "meta.data"))
    } else {
        return(colData(object) |>
                   as.data.frame())
    }
}

# Convert the in-memory image of a Seurat spatial object to an imgData row for
# an SFE object. Seurat only stores images as arrays in VisiumV1/VisiumV2
# objects, so large images have already been loaded by Seurat at this point.
.seu_img_to_imgData <- function(fov_seu, sample_id, scale_fct = 1,
                                image_scalefactors = "lowres",
                                flip = c("geometry", "image", "none"),
                                image_id = NULL) {
    flip <- match.arg(flip)
    if (!"image" %in% slotNames(fov_seu)) return(NULL)
    img <- methods::slot(fov_seu, "image")
    if (is.null(img)) return(NULL)

    r <- if (inherits(img, "SpatRaster")) {
        img
    } else if (inherits(img, "ExtImage")) {
        arr <- as.array(img)
        if (length(dim(arr)) == 3L) arr <- aperm(arr, c(2L, 1L, 3L))
        terra::rast(arr)
    } else if (is.character(img) && length(img) == 1L) {
        tryCatch(terra::rast(img), error = function(e) NULL)
    } else if (is.array(img) || is.matrix(img)) {
        terra::rast(img)
    } else {
        NULL
    }
    if (is.null(r)) {
        warning("Cannot convert the image in the Seurat object to a ",
                "SpatRaster; the image was not transferred.", call. = FALSE)
        return(NULL)
    }

    # Image scale factors in Seurat are image pixels per coordinate unit.
    sf <- if ("scale.factors" %in% slotNames(fov_seu)) {
        methods::slot(fov_seu, "scale.factors")
    } else {
        NULL
    }
    sf <- if (is.null(sf)) NULL else unlist(sf)
    scale_img <- NULL
    if (!is.null(sf) && length(sf)) {
        if (image_scalefactors %in% names(sf)) {
            scale_img <- sf[[image_scalefactors]]
        } else {
            nm_use <- if (length(names(sf))) names(sf)[1L] else 1L
            warning("Image scale factor '", image_scalefactors,
                    "' was not found in the Seurat object; using '",
                    nm_use, "'.", call. = FALSE)
            scale_img <- sf[[1L]]
        }
    }
    if (is.null(scale_img) || !is.finite(scale_img) || scale_img <= 0)
        scale_img <- 1
    # Convert from Seurat coordinate units to SFE coordinate units.
    if (!is.numeric(scale_fct) || length(scale_fct) != 1L ||
        !is.finite(scale_fct) || scale_fct <= 0)
        scale_fct <- 1
    scale_img <- scale_img / scale_fct
    if (!is.finite(scale_img) || scale_img <= 0) scale_img <- 1

    misc <- tryCatch(methods::slot(fov_seu, "misc"),
                     error = function(e) NULL)
    if (is.null(image_id)) {
        image_id <- misc$image_id
        if (is.null(image_id) && length(misc$images))
            image_id <- misc$images[1L]
        if (is.null(image_id) && !is.null(sf) &&
            image_scalefactors %in% names(sf))
            image_id <- image_scalefactors
        if (is.null(image_id)) image_id <- "image"
    }
    image_id <- as.character(image_id)[1L]

    if (identical(flip, "image"))
        r <- terra::flip(r, direction = "vertical")

    # With flip = "geometry", coordinates are negated, so the image extent is
    # negative in y. With "image", the image is mirrored and coordinates are
    # left alone. With "none", both are left as they are.
    width <- terra::ncol(r) / scale_img
    height <- terra::nrow(r) / scale_img
    ymax <- if (identical(flip, "geometry")) 0 else height
    ymin <- ymax - height
    terra::ext(r) <- c(0, width, ymin, ymax)

    # Seurat stores coordinates in image pixel space. If the image and the
    # coordinates do not overlap at all (for instance when a thumbnail was
    # saved with scale factors from the full resolution image), the image
    # cannot be aligned and is skipped.
    coords <- NULL
    cd <- tryCatch(methods::slot(fov_seu, "coordinates"),
                   error = function(e) NULL)
    if (!is.null(cd) && all(c("imagerow", "imagecol") %in% colnames(cd))) {
        coords <- cbind(cd$imagecol, cd$imagerow)
    } else {
        cent <- tryCatch(fov_seu[["centroids"]], error = function(e) NULL)
        cc <- if (is.null(cent)) NULL else
            tryCatch(methods::slot(cent, "coords"), error = function(e) NULL)
        if (!is.null(cc) && ncol(cc) >= 2L) coords <- cc[, 1:2, drop = FALSE]
    }
    if (!is.null(coords) && nrow(coords)) {
        coords <- as.matrix(coords)
        if (identical(flip, "geometry")) coords[, 2L] <- -coords[, 2L]
        coords <- coords * scale_fct
        xr <- range(coords[, 1L], na.rm = TRUE)
        yr <- range(coords[, 2L], na.rm = TRUE)
        overlaps <- xr[1L] <= width && xr[2L] >= 0 &&
            yr[1L] <= ymax && yr[2L] >= ymin
        if (!overlaps) {
            warning("The image in the Seurat object does not overlap the ",
                    "spatial coordinates; the image was not transferred.",
                    call. = FALSE)
            return(NULL)
        }
    }

    if (terra::nlyr(r) >= 3L) terra::RGB(r) <- 1:3

    S4Vectors::DataFrame(
        sample_id = as.character(sample_id)[1L],
        image_id = image_id,
        data = I(list(new("SpatRasterImage", r))),
        scaleFactor = as.numeric(scale_img)
    )
}

# Converter function from Seurat (v4 & v5) object to SpatialFeatureExperiment
#' @importFrom SummarizedExperiment assays assayNames
#' @importFrom methods slot slotNames
#' @importFrom SingleCellExperiment SingleCellExperiment mainExpName altExp altExpNames reducedDim
.seu_to_sfe <-
  function(seu_obj = NULL,
           add_molecules = TRUE,
           flip = c("geometry", "image", "none"),
           image_scalefactors = c("lowres", "hires"),
           unit = NULL,
           BPPARAM = SerialParam())
  {
    # issue message for packages that need to be installed a priori
    check_installed(c("dplyr", "tidyr", "Seurat", "SeuratObject"))
    flip <- match.arg(flip)
    image_scalefactors <- match.arg(image_scalefactors)
    # Objects converted by `toSeurat()` record the original unit in `misc$SFE`.
    # Use it so that round trips preserve micron coordinates and image scales.
    if (is.null(unit)) {
        stored_unit <- tryCatch(methods::slot(seu_obj, "misc")$SFE$unit,
                                error = function(e) NULL)
        if (is.character(stored_unit) && length(stored_unit) == 1L)
            unit <- stored_unit
    }
    # checks which Seurat version is present
    seu_version <-
      Biobase::package.version("Seurat") |>
      grep("5", x =_, value = TRUE)

    # Internal getters for Seurat object:
    #..to support LayerData if Seurat is v5
    .GetCounts <-
      ifelse(length(seu_version) != 0,
             SeuratObject::LayerData,
             SeuratObject::GetAssayData)

    #..to get default or main Assay
    .DefaultAssay <- SeuratObject::DefaultAssay

    # Convert from Seurat to SFE ===== ####
    # TODO (optional): support non-spatial Seurat to SFE as well? ----
    if (!is.null(seu_obj)) {
      # use existing Assays
      assays_name <- SeuratObject::Assays(seu_obj)

      # Supports when Seurat has multiple FOVs/tissue sections ----
      fov_names <- SeuratObject::Images(seu_obj)
      if (length(fov_names) > 1) {
        message(">>> ", length(fov_names),
                " spatial FOVs are found, each will be used as `sample_id`: ",
                "\n", paste0(fov_names, "\n"))
      }

      # loop for multiple FOVs/tissue sections ----
      # TODO (enhancement): consider bplapply ----
      #..ie, when looping over FOVs with large number of cells and molecules
      obj_list <-
        lapply(seq(fov_names), function(fov_section) {
          # make sure the correct assay is used as Main assay
          assay_master <-
            if (length(assays_name) == length(fov_names))
              assays_name[fov_section]
            else .DefaultAssay(seu_obj)
          message(">>> Seurat Assays found: ", paste0(assays_name, collapse = ", "), "\n",
                  ">>> ", assay_master, " -> will be used as 'Main Experiment'")
          # Make `sf` df geometries
          # get spatial S4 FOV object
          fov_seu <- seu_obj[[fov_names[fov_section]]]
          # get FOV main names
          fovs <- names(fov_seu)
          if(!is.null(fovs)) {
            geoms <-
              match.arg(fovs, c("centroids", "segmentation", "molecules", "boxes"),
                        several.ok = TRUE)
          } else { geoms <- NULL }

          # Support when Seurat object is Visium
          is_Visium <- grep("Visium",
                            class(fov_seu), value = TRUE)
          # Bin size (microns) and bin diameter (pixels) for Visium HD. These
          # are only available for native Seurat Visium HD objects, so they
          # stay NULL when a VisiumV2 was created by `toSeurat()`.
          bin_um <- NULL
          spot_diameter <- NULL
          # Stop if FOVs or slot "images" are NOT found
          if (is.null(geoms) && length(is_Visium) == 0) {
            stop(">>> Spatial data is not found, ", "neither FOVs nor slot 'images' (for Visium)", "\n",
                 ">>> Check input argument for Seurat object -> `seu_obj` ")
          }
          if (!length(is_Visium) == 0 && is_Visium == "VisiumV1") {
            # get Visium spots coords
            message(">>> Seurat spatial object found: ", is_Visium, "\n",
                    ">>> 'full_res_image_pixel' units will be used ->", "\n",
                    "ie 'imagerow' & 'imagecol' without scaling factors", "\n",
                    ">>> set `unit = 'micron'` to convert spot coordinates to micron space")
            # get image/spots info
            relevant_slots <- grep("coordinates|scale.factors",
                                   slotNames(fov_seu), value = TRUE)
            # sanity, make sure the relevant slots are present
            if (length(relevant_slots) == 2) {
              meta_df_image <- slot(fov_seu, "coordinates")
              # get xy coords in "pixel" space
              # NOTE: Seurat "spot_diameter_fullres" from `scalefactors_json.json`
              # -> https://github.com/satijalab/seurat/blob/develop/R/preprocessing.R#L1175
              spots <-
                # select coords
                meta_df_image[,grep("image", names(meta_df_image))] |>
                as.matrix()
              colnames(spots)[grep("row", colnames(spots))] <- "pxl_row_in_fullres"
              colnames(spots)[grep("col", colnames(spots))] <- "pxl_col_in_fullres"
              # sf uses the first coordinate as x and the second as y. Seurat
              # stores image rows first, so reorder to (col, row) = (x, y).
              spots <- spots[, c("pxl_col_in_fullres", "pxl_row_in_fullres"),
                             drop = FALSE]
              spot_diameter <- slot(fov_seu, "scale.factors")[["spot"]]
              spots <- .sc2cg(spots, spotDiameter = spot_diameter, endCapStyle = "ROUND")
              # keep additional metadata
              meta_df_image <-
                meta_df_image[,grep("tissue|^row|^col", names(meta_df_image))]
              colnames(meta_df_image)[grep("row", colnames(meta_df_image))] <- "array_row"
              colnames(meta_df_image)[grep("col", colnames(meta_df_image))] <- "array_col"
              meta_df_image$in_tissue <- ifelse(meta_df_image$tissue == 1, TRUE, FALSE)
              meta_df_image$tissue <- NULL
              } else { stop(">>> Only ",
                            paste0("'", relevant_slots,"'"),
                            " slot is present in VisiumV1, 'coordinates' and 'scale.factors' are both needed")
              }
            }

          if (!is.null(geoms) && length(is_Visium) == 0)
            message(">>> Seurat spatial FOVs found: ", paste0("\n", geoms))

          message(">>> Generating `sf` geometries")
          # Set cell IDs for each FOV/tissue section
          cell_ids_fov <- SeuratObject::Cells(fov_seu)

          # Get centroids, including VisiumHD
          if (any(geoms == "centroids")) {
            if (!length(is_Visium) == 0 && is_Visium == "VisiumV2") {
              message(">>> Seurat spatial object found: ", is_Visium, " -> VisiumHD", "\n")
              # get image/spots info
              relevant_slots <- grep("boundaries|scale.factors",
                                     slotNames(fov_seu), value = TRUE)
              # sanity, make sure the relevant slots are present
              if (length(relevant_slots) == 2) {
                #meta_df_image <- slot(fov_seu, "coordinates")
                # get xy coords in "pixel" space
                spotsHD <- slot(fov_seu[["centroids"]], "coords")
                rownames(spotsHD) <- cell_ids_fov
                # get spot diameter in pixels
                spot_diameter <- slot(fov_seu, "scale.factors")[["spot"]]
                # get bin size, ie 2, 8 or 16 microns
                bin_um <-
                  sapply(c("2","8","16"), function(i)
                    grep(i, slot(fov_seu, "assay")), USE.NAMES = TRUE) |>
                  unlist() |> names() |> as.integer()
                # converting bins to squre polygons
                message(">>> Making POLYGON geometry for bin size: ", bin_um, " \u03BCm with total of ",
                        length(cell_ids_fov), " cells, this can take some time!", "\n")
                spotsHD <- .sc2cg(spotsHD, spotDiameter = spot_diameter, endCapStyle = "SQUARE")
                cents <- NULL
                } else { stop(">>> Only ",
                            paste0("'", relevant_slots,"'"),
                            " slot is present in VisiumV2, 'coordinates' and 'scale.factors' are both needed")
                }
              } else {
              # centroids will be POINT geometry
              cents <- as(object = fov_seu[["centroids"]], "sf")
              rownames(cents) <- cell_ids_fov
              }
            } else { cents <- NULL }

          # Get cell polygon geometries
          if (any(geoms == "segmentation")) {
            polys <-
              fov_seu[["segmentation"]]
          } else if (!any(geoms == "segmentation") &&
                     any(geoms == "boxes")) {
            # if no segs, use boxes if present
            polys <-
              fov_seu[["boxes"]]
          } else { polys <- NULL }
          if (!is.null(polys)) {
            polys <- as(polys, "sf")
            # add cell ids
            polys$ID <- cell_ids_fov
            rownames(polys) <- cell_ids_fov
          }

          # Get molecules if provided
          if (add_molecules && any(geoms == "molecules")) {
            mols <- fov_seu[["molecules"]]
            mols <-
              bplapply(seq(mols),
                       function(i) {
                         data.table::data.table(ID = names(mols)[i],
                                                slot(mols[[i]], "coords"))
                         }, BPPARAM = BPPARAM) |> rbindlist()
            mols <- df2sf(mols, geometryType = "MULTIPOINT", group_col = "ID")
            } else { mols <- NULL }

          # Get sparse count matrices
          assay_master <-
          if (length(assays_name) == length(fov_names))
            assays_name[fov_section]
          else .DefaultAssay(seu_obj)

          # get slot or layer names
          slot_names <- .GetSlotNames(object_seu = seu_obj,
                                      assay_seu = assay_master,
                                      fov_number = fov_section)
          # prepare assays
          # TODO: this code is a bit clunky, make pretty later
          assays_sfe <-
            list(counts = .GetCounts(seu_obj,
                                     if (!slot_names[["slots_ok"]] &&
                                         length(slot_names[["slot_n"]]) == 1)
                                       slot_names[["slot_n"]]
                                     else if (!slot_names[["slots_ok"]] &&
                                              length(slot_names[["slot_n"]]) == 2)
                                       slot_names[["slot_n"]][1]
                                     else "counts",
                                     assay = assay_master),
                 logcounts = .GetCounts(seu_obj,
                                        if (!slot_names[["slots_ok"]] && length(slot_names[["slot_n"]]) == 2)
                                          slot_names[["slot_n"]][2]
                                        else "data",
                                        assay = assay_master),
                 scaledata = .GetCounts(seu_obj,
                                        "scale.data",
                                        assay = assay_master))
          # remove empty elements, if eg "scale.data" is not present
          assays_sfe <- assays_sfe[lapply(assays_sfe, length) > 0]
          assays_sfe <- lapply(assays_sfe, function(x) x[,cell_ids_fov])

          # remove this afterwards
          #assays_sfe_out <<- assays_sfe

          # Make SFE from Seurat ----
          message("\n", ">>> Creating `SFE` object -> ", fov_names[fov_section])
          sfe <- SpatialFeatureExperiment(assays = assays_sfe,
                                          colData =
                                            if (!length(is_Visium) == 0 && is_Visium == "VisiumV1")
                                              cbind(.getMeta(seu_obj)[cell_ids_fov,],
                                                    meta_df_image)
                                            else .getMeta(seu_obj)[cell_ids_fov,],
                                          sample_id = gsub("_|-|[.]", "_",
                                                           x = fov_names[fov_section]),
                                          colGeometries =
                                            if (!length(is_Visium) == 0) {
                                              if (is_Visium == "VisiumV2")
                                                # square bin POLYGON for VisiumHD
                                                list(spotPoly = spotsHD)
                                              else if (is_Visium == "VisiumV1")
                                                # circle spot POLYGON for Visium
                                                list(spotPoly = spots)
                                              } else if (!is.null(cents)) {
                                                # centroids POINT
                                                list(centroids = cents)},
                                          unit =
                                            if (!is.null(unit) && is.character(unit))
                                              unit
                                            # for Visium
                                            else if (is.null(unit) && !length(is_Visium) == 0)
                                              "full_res_image_pixel" else "micron",
                                          mainExpName = assay_master
                                          )
          # add sample_id to centroids
          colGeometry(sfe, 1)$sample_id <- sampleIDs(sfe)

          # remove this afterwards
          #sfe_out <<- sfe
          if (!is.null(polys)) {
              # sanity on geometries
              # Moved it here because flipping causes weird geos error in sf_remove_holes
              polys <- .check_st_valid(polys)
          }
          # flip geometry both for col & row geoms ----
          if (flip == "geometry") {
            # flip the coordinates
            mat_flip <- matrix(c(1,0,0,-1), ncol = 2)
            if (!is.null(polys))
                st_geometry(polys) <- st_geometry(polys) * mat_flip
            if (!is.null(mols))
              st_geometry(mols) <- st_geometry(mols) * mat_flip
            if (!is.null(cents) && length(is_Visium) == 0)
              st_geometry(colGeometry(sfe , "centroids")) <-
                st_geometry(colGeometry(sfe , "centroids")) * mat_flip
            if (!length(is_Visium) == 0) {
              # Visium spot polygons are not in `cents`, so flip them here too
              cg <- tryCatch(spotPoly(sfe), error = function(e) NULL)
              if (!is.null(cg)) {
                st_geometry(cg) <- st_geometry(cg) * mat_flip
                spotPoly(sfe) <- cg
              }
            }
          }

          # add polygon geometries ----
          if (!is.null(polys)) {
            cellSeg(sfe) <- polys
            cellSeg(sfe)$sample_id <- sampleIDs(sfe)
          }

          # convert pixels to microns (Visium and VisiumHD only) ----
          scale_fct <- 1
          if (unit(sfe) == "micron" && !length(is_Visium) == 0) {
            message(">>> Converting pixels to microns")
            if (is_Visium == "VisiumV2") {
              # set scaling factor -> microns per pixel. For a VisiumV2 made by
              # `toSeurat()`, the bin size is unknown, in which case the
              # coordinates are already in the requested unit.
              if (length(bin_um) == 1L && is.finite(bin_um) &&
                  length(spot_diameter) == 1L && is.finite(spot_diameter) &&
                  spot_diameter > 0) {
                scale_fct <- bin_um / spot_diameter
              } else {
                message(">>> Bin size not available for this VisiumV2 object; ",
                        "coordinates are assumed to already be in microns")
                scale_fct <- 1
              }
            } else {
                df_coords <- as.data.frame(spatialCoords(sfe))
                names(df_coords) <- c("pxl_col_in_fullres", "pxl_row_in_fullres")
                scale_fct <- .pixel2micron(cbind(as.data.frame(colData(sfe)), df_coords))
            }
            cg <- spotPoly(sfe)
            cg$geometry <- cg$geometry * scale_fct
            spotPoly(sfe) <- cg
            spotPoly(sfe)$sample_id <- sampleIDs(sfe)
          }

          # Keep spatialCoords in sync with the final column geometry ----
          cg_name <- intersect(c("centroids", "spotPoly"),
                               colGeometryNames(sfe))
          if (length(cg_name)) {
            cg_coords <- colGeometry(sfe, cg_name[1L])
            if (cg_name[1L] == "spotPoly")
              cg_coords <- suppressWarnings(st_centroid(cg_coords))
            sc <- st_coordinates(cg_coords)
            rownames(sc) <- rownames(cg_coords)
            spatialCoords(sfe) <- sc
          }

          # add images from the Seurat object ----
          img_df <- .seu_img_to_imgData(
            fov_seu, sample_id = sampleIDs(sfe), scale_fct = scale_fct,
            image_scalefactors = image_scalefactors, flip = flip
          )
          if (!is.null(img_df)) {
            message(">>> Adding image from Seurat object: ",
                    img_df$image_id)
            imgData(sfe) <- img_df
          }

          # add transcript coordinates ----
          if (add_molecules && !is.null(mols)) {
            # store molecules in rowGeometries
            message(">>> Storing molecule coordinates in `rowGeometries`")
            # sanity, if number of genes doesn't overlap, subset SFE to genes present in mols
            genes_mols <- unique(mols$ID)
            if (!all(genes_mols %in% rownames(sfe))) {
              gene_indx <-
                which(rownames(sfe) %in% genes_mols)
              # genes/features that are removed
              genes_rm <- rownames(sfe)[-gene_indx]
              warning(">>> Total number of genes in SFE object does NOT overlap with `transcript` coordinates genes", "\n",
                      ">>> Subsetting object and `transcript` coordinates to keep only matching genes", "\n",
                      "Total of ", length(genes_rm), " genes are removed")
              # subset sfe
              sfe <- sfe[gene_indx,]
              # subset transcripts keep on
              mols <- mols[mols$ID %in% rownames(sfe),]
            }
            if (inherits(mols, "sf")) {
              rownames(mols) <- unique(mols$ID)
              txSpots(sfe, withDimnames = TRUE) <- mols
              # add sample id
              txSpots(sfe)$sample_id <- sampleIDs(sfe)
            }
          }

          # add dimensionality reduction if present ----
          dimRed_names <- slot(seu_obj, "reductions") |> names()
          if (!is.null(dimRed_names)) {
            message(">>> Adding Dimensionality Reduction: ", paste0(dimRed_names, collapse = ", "))
            dimRed <- slot(seu_obj, "reductions")
            # sanity, make sure cell ids match between dim. reductions and sfe object
            if (any(!rownames(dimRed[[1]]) %in% colnames(sfe)))
              dimRed <-
                sapply(names(dimRed),
                       function(i) base::subset(dimRed[[i]], colnames(sfe)))
            for (i in seq(dimRed_names))
              reducedDim(x = sfe, type = toupper(dimRed_names[i])) <-
                dimRed[[dimRed_names[i]]] |> slot("cell.embeddings")
            # PCA specifics
            if (grep("PCA", reducedDimNames(sfe)))
              # change naming, eg PC_1 to PC1
              for (i in c("cell.embeddings", "feature.loadings"))
                attr(slot(dimRed[["pca"]], i), "dimnames")[[2]] <-
                  gsub("_", replacement = "", dimnames(dimRed[["pca"]])[[2]])
              # add PC variance
              tot.var <- slot(dimRed[["pca"]], "misc") |> unlist()
              varExplained <- slot(dimRed[["pca"]], "stdev")^2
              percentVar <- (varExplained / tot.var) * 100
              attr(reducedDim(sfe, type = "PCA"), "varExplained") <- varExplained
              attr(reducedDim(sfe, type = "PCA"), "percentVar") <- percentVar
              # add PC loadings
              attr(reducedDim(sfe, type = "PCA"), "rotation") <-
              dimRed[["pca"]] |> slot("feature.loadings")
          }

          # TODO (alternatively): use `MultiAssayExperiment` instead? ----
          # Currently using `altExp` if > 1 Seurat Assays are present ----
          if (length(assays_name) > 1) {
            # keep other assays, minus the default one
            assays_name <- setdiff(assays_name, .DefaultAssay(seu_obj))
            # sanity, if default assay cell ids match those in any other assays
            cells_passed <-
              lapply(assays_name, function(i)
                Seurat::GetAssay(seu_obj, i) |>
                  colnames() |>
                  match(x = _,
                        Seurat::GetAssay(seu_obj, .DefaultAssay(seu_obj)) |>
                          colnames()) |>
                  na.omit() |> any()) |> unlist()
            if (all(cells_passed)) {
              message(">>> Adding Seurat Assay(s) as Alternative Experiment(s): ",
                      paste0("\n", assays_name))
              # loop and add multiple assays
              for (a in seq(assays_name)) {
                # get slot or layer names
                slot_names <- .GetSlotNames(object_seu = seu_obj,
                                            assay_seu = assays_name[a],
                                            fov_number = fov_section)
                # prepare assays
                assays_add <-
                  list(counts = .GetCounts(seu_obj,
                                           if (!slot_names[["slots_ok"]] && length(slot_names) == 1)
                                             slot_names
                                           else if (!slot_names[["slots_ok"]] && length(slot_names[["slot_n"]]) == 2)
                                             slot_names[["slot_n"]][1]
                                           else "counts",
                                           assay = assays_name[a]),
                       logcounts = .GetCounts(seu_obj,
                                              if (!slot_names[["slots_ok"]] && length(slot_names[["slot_n"]]) == 2)
                                                slot_names[2]
                                              else "data",
                                              assay = assays_name[a]),
                       scaledata = .GetCounts(seu_obj,
                                              "scale.data",
                                              assay = assays_name[a]))
                # remove empty elements
                assays_add <- assays_add[lapply(assays_add, length) > 0]
                assays_add <- lapply(assays_add, function(x) x[,cell_ids_fov])
                altExp(sfe, assays_name[a]) <-
                  SingleCellExperiment(assays = assays_add) |>
                  toSpatialExperiment(sample_id = gsub("_|-|[.]", "", x = fov_names[fov_section])) |>
                  toSpatialFeatureExperiment(x = _,
                                             spatialCoordsNames = c("x", "y"),
                                             colGeometries = list(centroids = colGeometry(sfe)),
                                             unit = unit(sfe))
              }
            }
          }
          return(sfe)
        })

      # remove this afterwards
      #obj_list_test <<- obj_list

      if (length(obj_list) > 1) {
        message(">>> Combining ", length(obj_list),
                " SFE object(s) with unique `sample_id`")
        # Sanity on assays:
        # the issue when different number of assays are present
        # see this https://github.com/drisso/SingleCellExperiment/issues/44
        # thus, we keep only identical assays present in all sfe objects
        assays_n <-
          lapply(obj_list, function(i) assayNames(i))
        # check of assays are identical
        ident_assays <- do.call(setdiff, arg = assays_n)
        if (!length(ident_assays) == 0) {
          message(">>> Only following assay(s) are identical and will be kept:",
                  paste0("\n", do.call(intersect, arg = assays_n)))
          obj_list <-
            lapply(obj_list, function(i) {
              assay(i, do.call(setdiff, arg = assays_n)) <- NULL
              # update objects
              updateObject(i)
              return(i) })
          }
        sfe <- do.call(cbind, obj_list)
        return(sfe)
      } else if (length(obj_list) == 1) {
        return(obj_list[[1]])
      }
    } else { stop("No Seurat object in `x` was found") }
    message("\n", ">>> `SFE` object is ready!")
  }

# Set formal method for Seurat to SFE
#' @rdname SpatialFeatureExperiment-coercion
#' @export
setMethod("toSpatialFeatureExperiment", "Seurat",
          definition =
            function(x,
                     add_molecules = TRUE,
                     flip = c("geometry", "image", "none"),
                     image_scalefactors = c("lowres", "hires"),
                     unit = NULL,
                     BPPARAM = SerialParam()) {
              .seu_to_sfe(seu_obj = x,
                          add_molecules = add_molecules,
                          flip = flip,
                          image_scalefactors = image_scalefactors,
                          unit = unit,
                          BPPARAM = BPPARAM)
            })

# Convert SFE to Seurat =======================================================

.sfe_dr_key <- function(embeddings, dr_name) {
    cnames <- colnames(embeddings)
    base <- if (length(cnames)) sub("[0-9]+$", "", cnames[1L]) else dr_name
    base <- gsub("[^A-Za-z0-9]+", "", base)
    if (!nzchar(base)) base <- gsub("[^A-Za-z0-9]+", "", dr_name)
    if (!nzchar(base)) base <- "DR"
    if (!grepl("^[A-Za-z]", base)) base <- paste0("DR", base)
    paste0(base, "_")
}

.sfe_img_key <- function(sample_id, used = character()) {
    key <- tryCatch(
        SeuratObject::Key(sample_id, quiet = TRUE),
        error = function(e) {
            paste0(gsub("[^A-Za-z0-9]+", "", as.character(sample_id)), "_")
        }
    )
    if (is.null(key) || !nzchar(key)) key <- "sample_"
    if (!grepl("_$", key)) key <- paste0(key, "_")
    if (key %in% used) {
        base <- sub("_$", "", key)
        i <- 2L
        while (paste0(base, i, "_") %in% used) i <- i + 1L
        key <- paste0(base, i, "_")
    }
    key
}

.sfe_img_to_array <- function(img, maxcell = 1e7, resolution = 4L,
                              channel = NULL) {
    if (inherits(img, "SpatRasterImage")) {
        # Convert through ExtImage so that large rasters can be downsampled
        # before loading them into memory.
        arr <- as.array(toExtImage(img, maxcell = maxcell, channel = channel))
        arr <- if (length(dim(arr)) == 3L) {
            aperm(arr, c(2L, 1L, 3L))
        } else {
            t(arr)
        }
    } else if (inherits(img, "ExtImage")) {
        # ExtImage is width x height x channel, with row 1 at the top
        arr <- as.array(img)
        arr <- if (length(dim(arr)) == 3L) {
            aperm(arr, c(2L, 1L, 3L))
        } else {
            t(arr)
        }
    } else if (inherits(img, "BioFormatsImage")) {
        arr <- as.array(toExtImage(img, resolution = resolution,
                                   channel = channel))
        arr <- if (length(dim(arr)) == 3L) {
            aperm(arr, c(2L, 1L, 3L))
        } else {
            t(arr)
        }
    } else if (inherits(img, c(
        "LoadedSpatialImage", "StoredSpatialImage", "RemoteSpatialImage"
    ))) {
        r <- SpatialExperiment::imgRaster(img)
        if (is.array(r) && length(dim(r)) == 3L) {
            # EBImage stores images as width x height x channel
            arr <- aperm(r, c(2L, 1L, 3L))
        } else {
            # Stored and remote images are returned as raster matrices with
            # rows and columns in image orientation
            r <- grDevices::as.raster(r)
            rgb_v <- grDevices::col2rgb(r)
            arr <- array(0, dim = c(nrow(r), ncol(r), 3L))
            for (ch in seq_len(3L))
                arr[, , ch] <- matrix(rgb_v[ch, ], nrow = nrow(r),
                                      ncol = ncol(r)) / 255
        }
    } else {
        stop("Cannot convert an image of class ", class(img)[1L], " to a Seurat image.")
    }
    if (length(dim(arr)) == 2L) arr <- array(arr, dim = c(dim(arr), 1L))
    if (length(dim(arr)) != 3L)
        stop("Images must have two or three dimensions.")
    rng <- range(arr, na.rm = TRUE)
    if (all(is.finite(rng)) && rng[2L] > 1) {
        if (rng[2L] <= 255 && rng[1L] >= 0) {
            # 8-bit image
            arr <- arr / 255
        } else {
            # Higher bit depth (e.g. 16-bit Xenium morphology images). Stretch
            # to the full display range so the image is not too dark.
            arr <- (arr - rng[1L]) / (rng[2L] - rng[1L])
        }
    }
    arr[arr < 0] <- 0
    arr[arr > 1] <- 1
    if (dim(arr)[3L] == 1L) {
        arr <- array(rep(arr[, , 1L], 3L), dim = c(dim(arr)[1:2], 3L))
    } else if (dim(arr)[3L] > 3L) {
        arr <- arr[, , 1:3, drop = FALSE]
    }
    arr
}

.sfe_img_extent <- function(img) {
    if (!inherits(img, c("SpatRasterImage", "ExtImage", "BioFormatsImage")))
        return(NULL)
    e <- tryCatch(ext(img), error = function(e) NULL)
    if (is.null(e)) return(NULL)
    e <- as.vector(e)
    if (length(e) < 4L || any(!is.finite(e[1:4]))) return(NULL)
    stats::setNames(e[1:4], c("xmin", "xmax", "ymin", "ymax"))
}

.sfe_img_scale <- function(img, extent, dims = NULL) {
    d <- if (is.null(dims)) tryCatch(dim(img), error = function(e) NULL) else dims
    if (is.null(d) || length(d) < 2L) return(NULL)
    width <- extent[["xmax"]] - extent[["xmin"]]
    height <- extent[["ymax"]] - extent[["ymin"]]
    denom <- max(width, height)
    if (!is.finite(denom) || denom <= 0) return(NULL)
    scale <- max(d[1:2]) / denom
    if (is.finite(scale) && scale > 0) scale else NULL
}

.sfe_spot_diameter <- function(g) {
    if (!inherits(g, "sf") || !nrow(g)) return(NULL)
    geom <- sf::st_geometry(g)
    keep <- !sf::st_is_empty(geom)
    if (!any(keep)) return(NULL)
    geom <- geom[keep]
    areas <- tryCatch(as.numeric(sf::st_area(geom)), error = function(e) NULL)
    if (is.null(areas)) return(NULL)
    areas <- areas[is.finite(areas) & areas > 0]
    if (!length(areas)) return(NULL)
    nverts <- vapply(geom, function(x) {
        nrow(tryCatch(sf::st_coordinates(x), error = function(e) matrix(numeric(), 0, 2)))
    }, integer(1L))
    nverts <- nverts[is.finite(nverts)]
    # Circular spots have many vertices, while square bins have 5
    if (length(nverts) && stats::median(nverts) > 5L) {
        2 * sqrt(stats::median(areas) / pi)
    } else {
        sqrt(stats::median(areas))
    }
}

.sfe_assay_to_seurat <- function(se) {
    mats <- SummarizedExperiment::assays(se)
    nm <- names(mats)
    if (is.null(nm)) nm <- rep("", length(mats))
    nm[!nzchar(nm)] <- paste0("assay", which(!nzchar(nm)))
    pick <- function(candidates) {
        for (cand in candidates) {
            i <- which(nm == cand)
            if (length(i)) return(mats[[i[1L]]])
        }
        NULL
    }
    counts <- pick("counts")
    data <- pick(c("logcounts", "data"))
    scale_data <- pick(c("scaledata", "scale.data"))
    if (!is.null(data) && "logcounts" %in% nm && "data" %in% nm)
        warning("Both 'logcounts' and 'data' are present; using 'logcounts' as ",
                "the Seurat 'data' layer.")
    if (is.null(counts) && is.null(data)) counts <- mats[[1L]]
    if (is.null(counts) && is.null(data))
        stop("The assay has no 'counts' or 'data' layer.")

    seurat_v5 <- utils::packageVersion("SeuratObject") >= "5.0.0"
    if (seurat_v5) {
        args <- list()
        if (!is.null(counts)) args$counts <- counts
        if (!is.null(data)) args$data <- data
        a <- do.call(SeuratObject::CreateAssay5Object, args)
        if (!is.null(scale_data))
            SeuratObject::LayerData(a, layer = "scale.data") <- scale_data
        other <- setdiff(nm, c("counts", "logcounts", "data", "scaledata", "scale.data"))
        for (o in other) SeuratObject::LayerData(a, layer = o) <- mats[[which(nm == o)[1L]]]
    } else {
        a <- SeuratObject::CreateAssayObject(counts = counts %||% data)
        if (!is.null(counts) && !is.null(data))
            a <- SeuratObject::SetAssayData(a, slot = "data", new.data = data)
        if (!is.null(scale_data))
            a <- SeuratObject::SetAssayData(a, slot = "scale.data", new.data = scale_data)
        other <- setdiff(nm, c("counts", "logcounts", "data", "scaledata", "scale.data"))
        if (length(other))
            warning("Only 'counts', 'data' and 'scale.data' can be stored in ",
                    "Seurat v4 assays; dropped: ", paste(other, collapse = ", "))
    }
    rd <- SummarizedExperiment::rowData(se)
    if (ncol(rd))
        a <- SeuratObject::AddMetaData(a, metadata = as.data.frame(rd))
    a
}

.sfe_transform_df <- function(df, bbox_ref, flip) {
    if (is.null(bbox_ref) || !nrow(df)) return(df)
    df$x <- df$x - bbox_ref[["xmin"]]
    df$y <- if (identical(flip, "geometry")) {
        bbox_ref[["ymax"]] - df$y
    } else {
        df$y - bbox_ref[["ymin"]]
    }
    df
}

.sfe_geom_ids <- function(g, cells = NULL) {
    ids <- rownames(g)
    if (is.null(ids) || !length(ids)) ids <- as.character(seq_len(nrow(g)))
    if (!is.null(cells)) {
        if (!any(ids %in% cells) && length(cells) == nrow(g)) ids <- cells
        keep <- ids %in% cells
        g <- g[keep, , drop = FALSE]
        ids <- ids[keep]
    }
    list(g = g, ids = ids)
}

.sfe_centroid_df <- function(g, cells = NULL) {
    if (!inherits(g, "sf") || !nrow(g)) return(NULL)
    tmp <- .sfe_geom_ids(g, cells)
    g <- tmp$g
    ids <- tmp$ids
    if (!nrow(g)) return(NULL)
    geom <- sf::st_geometry(g)
    keep <- !sf::st_is_empty(geom)
    if (!any(keep)) return(NULL)
    g <- g[keep, , drop = FALSE]
    ids <- ids[keep]
    geom <- sf::st_geometry(g)
    cent <- tryCatch(
        suppressWarnings(sf::st_centroid(geom)),
        error = function(e) NULL
    )
    if (is.null(cent)) return(NULL)
    xy <- sf::st_coordinates(cent)
    df <- data.frame(
        x = xy[, 1L], y = xy[, 2L], cell = ids,
        row.names = ids, stringsAsFactors = FALSE
    )
    df[is.finite(df$x) & is.finite(df$y), , drop = FALSE]
}

.sfe_segmentation_df <- function(g, cells = NULL) {
    if (!inherits(g, "sf") || !nrow(g)) return(NULL)
    tmp <- .sfe_geom_ids(g, cells)
    g <- tmp$g
    ids <- tmp$ids
    if (!nrow(g)) return(NULL)
    geom <- sf::st_geometry(g)
    keep <- !sf::st_is_empty(geom)
    if (!any(keep)) return(NULL)
    g <- g[keep, , drop = FALSE]
    ids <- ids[keep]
    g$.sfe_cell <- ids
    g <- tryCatch(
        suppressWarnings(sf::st_cast(g, "POLYGON", warn = FALSE)),
        error = function(e) NULL
    )
    if (is.null(g) || !nrow(g)) return(NULL)
    # Seurat stores one polygon per cell. For multipolygons, keep the largest.
    if (anyDuplicated(g$.sfe_cell)) {
        areas <- tryCatch(as.numeric(sf::st_area(g)), error = function(e) rep(NA_real_, nrow(g)))
        ord <- order(g$.sfe_cell, -areas)
        g <- g[ord, , drop = FALSE]
        g <- g[!duplicated(g$.sfe_cell), , drop = FALSE]
    }
    coords <- sf::st_coordinates(g)
    if (!"L1" %in% colnames(coords)) return(NULL)
    # For POLYGON geometries, L1 indexes rings and the last L column indexes
    # features. Keep the outer ring (L1 == 1) of each feature.
    l_cols <- setdiff(colnames(coords), c("X", "Y"))
    feature_col <- l_cols[length(l_cols)]
    coords <- coords[coords[, "L1"] == 1L, , drop = FALSE]
    data.frame(
        x = coords[, "X"], y = coords[, "Y"],
        cell = g$.sfe_cell[as.integer(coords[, feature_col])],
        stringsAsFactors = FALSE
    )
}

.sfe_molecules_df <- function(g, bbox_ref, flip) {
    if (!inherits(g, "sf") || !nrow(g)) return(NULL)
    gt <- unique(as.character(sf::st_geometry_type(g)))
    if (!all(gt %in% c("POINT", "MULTIPOINT"))) return(NULL)
    ids <- rownames(g)
    if (is.null(ids)) ids <- as.character(seq_len(nrow(g)))
    # Transcript geometries usually have rownames set to the gene, but prefer
    # an explicit gene column when present.
    gene_ids <- ids
    for (col in c("gene", "feature_name", "target")) {
        if (col %in% colnames(g)) {
            gene_ids <- as.character(g[[col]])
            break
        }
    }
    coords <- sf::st_coordinates(g)
    if (!"L1" %in% colnames(coords)) coords <- cbind(coords, L1 = seq_len(nrow(coords)))
    df <- data.frame(
        x = coords[, "X"], y = coords[, "Y"],
        gene = gene_ids[coords[, "L1"]], stringsAsFactors = FALSE
    )
    keep <- is.finite(df$x) & is.finite(df$y) &
        !is.na(df$gene) & nzchar(df$gene)
    df <- df[keep, , drop = FALSE]
    if (!nrow(df)) return(NULL)
    .sfe_transform_df(df, bbox_ref, flip)
}

.sfe_to_seu <- function(x, assay = NULL,
                        project = "SpatialFeatureExperiment",
                        image = TRUE, molecules = TRUE,
                        flip = c("geometry", "none"),
                        image_scalefactors = c("lowres", "hires"),
                        maxcell = 1e7, resolution = 4L,
                        verbose = TRUE) {
    check_installed(c("Seurat", "SeuratObject"))
    requireNamespace("Seurat", quietly = TRUE)
    requireNamespace("SeuratObject", quietly = TRUE)
    flip <- match.arg(flip)
    image_scalefactors <- match.arg(image_scalefactors)

    assay_names <- SummarizedExperiment::assayNames(x)
    if (!length(assay_names)) stop("The SFE object has no assays.")
    main <- assay %||% SingleCellExperiment::mainExpName(x)
    if (is.null(main) || !nzchar(main)) main <- "RNA"
    if (main %in% SingleCellExperiment::altExpNames(x)) {
        warning("The requested assay name '", main, "' is used by an alternative ",
                "experiment; using 'RNA' for the main assay.")
        main <- "RNA"
    }
    if (verbose)
        message(">>> Converting SFE to Seurat; main assay: ", main)

    a_main <- .sfe_assay_to_seurat(x)
    meta <- as.data.frame(SummarizedExperiment::colData(x))
    obj <- SeuratObject::CreateSeuratObject(
        counts = a_main, assay = main, meta.data = meta, project = project
    )

    # Alternative experiments -> additional Seurat assays
    for (an in SingleCellExperiment::altExpNames(x)) {
        if (identical(an, main)) next
        alt <- SingleCellExperiment::altExp(x, an)
        if (!setequal(colnames(alt), colnames(obj))) {
            warning("Cells in alternative experiment '", an, "' do not match the ",
                    "main experiment; skipping.")
            next
        }
        if (!identical(colnames(alt), colnames(obj)))
            alt <- alt[, colnames(obj)]
        if (verbose) message(">>> Adding alternative experiment as assay: ", an)
        obj[[an]] <- .sfe_assay_to_seurat(alt)
    }

    # Reduced dimensions
    for (dr in SingleCellExperiment::reducedDimNames(x)) {
        rdim <- SingleCellExperiment::reducedDim(x, dr)
        attrs <- attributes(rdim)
        emb <- as.matrix(rdim)
        if (is.null(rownames(emb))) rownames(emb) <- colnames(x)
        common <- intersect(colnames(obj), rownames(emb))
        if (!length(common)) {
            warning("Reduced dimension '", dr, "' has no cells in common with the ",
                    "Seurat object; skipping.")
            next
        }
        emb <- emb[common, , drop = FALSE]
        key <- .sfe_dr_key(emb, dr)
        dr_args <- list(
            embeddings = emb, assay = main, key = key
        )
        if (!is.null(attrs$rotation)) {
            loadings <- as.matrix(attrs$rotation)
            if (is.null(rownames(loadings)))
                rownames(loadings) <- rownames(x)
            dr_args$loadings <- loadings
        }
        if (!is.null(attrs$varExplained))
            dr_args$stdev <- sqrt(attrs$varExplained)
        dr_misc <- list()
        for (a in c("varExplained", "percentVar"))
            if (!is.null(attrs[[a]])) dr_misc[[a]] <- attrs[[a]]
        if (length(dr_misc)) dr_args$misc <- dr_misc
        dr_name <- tolower(dr)
        if (verbose) message(">>> Adding reduced dimension: ", dr_name)
        obj[[dr_name]] <- do.call(SeuratObject::CreateDimReducObject, dr_args)
    }

    # Fields of view and images
    samples <- as.character(sampleIDs(x))
    cg_names <- colGeometryNames(x)
    rg_names <- rowGeometryNames(x)
    img_df_all <- SpatialExperiment::imgData(x)
    used_keys <- character()

    for (s in samples) {
        cells_s <- rownames(meta)[as.character(meta$sample_id) == s]
        if (!length(cells_s)) next
        if (verbose) message(">>> Building FOV for sample: ", s)

        geoms <- list()
        for (nm in cg_names) {
            g <- tryCatch(
                colGeometry(x, nm, sample_id = s, withDimnames = TRUE),
                error = function(e) NULL
            )
            if (is.null(g) || !nrow(g)) next
            if (!inherits(g, "sf"))
                g <- tryCatch(sf::st_as_sf(g), error = function(e) NULL)
            if (is.null(g) || !nrow(g)) next
            geoms[[nm]] <- g
        }

        sc <- tryCatch(SpatialExperiment::spatialCoords(x), error = function(e) NULL)
        if (!is.null(sc) && nrow(sc)) {
            if (!is.null(rownames(sc))) {
                sc <- sc[rownames(sc) %in% cells_s, , drop = FALSE]
            } else if (length(cells_s) == nrow(sc)) {
                rownames(sc) <- cells_s
            }
            if (!nrow(sc)) sc <- NULL
        }

        img_arr <- NULL
        img_ext <- NULL
        selected_img <- NULL
        img_df <- img_df_all[as.character(img_df_all$sample_id) == s, , drop = FALSE]
        if (isTRUE(image) && nrow(img_df)) {
            ids <- as.character(img_df$image_id)
            idx <- c(match(image_scalefactors, ids), seq_along(ids))
            idx <- unique(idx[!is.na(idx)])
            for (j in idx) {
                arr <- tryCatch(
                    .sfe_img_to_array(img_df$data[[j]], maxcell = maxcell,
                                      resolution = resolution),
                    error = function(e) NULL
                )
                e <- tryCatch(.sfe_img_extent(img_df$data[[j]]),
                              error = function(e) NULL)
                if (!is.null(arr) && !is.null(e)) {
                    img_arr <- arr
                    img_ext <- e
                    selected_img <- j
                    break
                }
            }
            if (is.null(img_arr) && verbose)
                message(">>> No usable image found for sample ", s,
                        "; creating an FOV without an image.")
        }

        # When there is an image, its extent defines the coordinate system so
        # that the image aligns with the geometries. Otherwise use the
        # combined bounding box of the sample's geometries.
        if (!is.null(img_ext)) {
            bbox_ref <- img_ext
        } else {
            bbox_ref <- tryCatch(
                bbox(x, sample_id = s, include_images = FALSE, include_row = FALSE),
                error = function(e) NULL
            )
            if (is.null(bbox_ref) || any(!is.finite(bbox_ref))) {
                if (!is.null(sc) && nrow(sc)) {
                    bbox_ref <- c(
                        xmin = min(sc[, 1L], na.rm = TRUE),
                        ymin = min(sc[, 2L], na.rm = TRUE),
                        xmax = max(sc[, 1L], na.rm = TRUE),
                        ymax = max(sc[, 2L], na.rm = TRUE)
                    )
                } else {
                    bbox_ref <- NULL
                }
            }
        }
        if (is.null(bbox_ref)) {
            warning("Sample '", s, "' has no geometries or spatial coordinates; ",
                    "skipping it.")
            next
        }

        bounds <- list()
        spot_g <- NULL
        poly_geoms <- list()
        point_geoms <- list()
        for (nm in names(geoms)) {
            gt <- unique(as.character(sf::st_geometry_type(geoms[[nm]])))
            if (any(gt %in% c("POLYGON", "MULTIPOLYGON"))) {
                poly_geoms[[nm]] <- geoms[[nm]]
            } else if (any(gt %in% c("POINT", "MULTIPOINT"))) {
                point_geoms[[nm]] <- geoms[[nm]]
            }
        }

        used_geoms <- character()
        for (nm in names(poly_geoms)) {
            bname <- if (nm %in% c("spotPoly", "cellSeg")) "segmentation" else nm
            if (bname %in% names(bounds)) bname <- nm
            df <- .sfe_segmentation_df(poly_geoms[[nm]], cells_s)
            if (is.null(df) || !nrow(df)) next
            df <- .sfe_transform_df(df, bbox_ref, flip)
            seg <- tryCatch(
                SeuratObject::CreateSegmentation(df, compact = FALSE),
                error = function(e) {
                    warning("Could not convert geometry '", nm,
                            "' to a Seurat segmentation: ", conditionMessage(e))
                    NULL
                }
            )
            if (!is.null(seg)) {
                bounds[[bname]] <- seg
                used_geoms <- c(used_geoms, nm)
                if (nm == "spotPoly" || is.null(spot_g))
                    spot_g <- poly_geoms[[nm]]
            }
        }

        cent_set <- FALSE
        for (nm in names(point_geoms)) {
            bname <- if (nm == "centroids" || !cent_set) "centroids" else nm
            if (bname %in% names(bounds)) bname <- nm
            df <- .sfe_centroid_df(point_geoms[[nm]], cells_s)
            if (is.null(df) || !nrow(df)) next
            df <- .sfe_transform_df(df, bbox_ref, flip)
            cent <- tryCatch(SeuratObject::CreateCentroids(df),
                             error = function(e) NULL)
            if (!is.null(cent)) {
                bounds[[bname]] <- cent
                used_geoms <- c(used_geoms, nm)
                cent_set <- TRUE
            }
        }

        if (!cent_set) {
            pg <- if (!is.null(geoms[["spotPoly"]])) {
                geoms[["spotPoly"]]
            } else if (!is.null(geoms[["cellSeg"]])) {
                geoms[["cellSeg"]]
            } else if (length(poly_geoms)) {
                poly_geoms[[1L]]
            } else NULL
            if (!is.null(pg)) {
                df <- .sfe_centroid_df(pg, cells_s)
                if (!is.null(df) && nrow(df)) {
                    df <- .sfe_transform_df(df, bbox_ref, flip)
                    cent <- tryCatch(SeuratObject::CreateCentroids(df),
                                     error = function(e) NULL)
                    if (!is.null(cent)) bounds[["centroids"]] <- cent
                }
            }
        }

        if (!length(bounds)) {
            if (is.null(sc)) {
                warning("Sample '", s, "' has no usable spatial geometries; skipping.")
                next
            }
            df <- data.frame(
                x = sc[, 1L], y = sc[, 2L], cell = rownames(sc),
                row.names = rownames(sc), stringsAsFactors = FALSE
            )
            df <- .sfe_transform_df(df, bbox_ref, flip)
            bounds <- list(centroids = SeuratObject::CreateCentroids(df))
        }
        if ("centroids" %in% names(bounds)) {
            bounds <- c(
                bounds["centroids"],
                bounds[setdiff(names(bounds), "centroids")]
            )
        }

        mols_df <- NULL
        used_row_geoms <- character()
        if (isTRUE(molecules)) {
            for (nm in rg_names) {
                g <- tryCatch(
                    rowGeometry(x, nm, sample_id = s, withDimnames = TRUE),
                    error = function(e) NULL
                )
                if (is.null(g) || !nrow(g)) next
                df <- .sfe_molecules_df(g, bbox_ref, flip)
                if (!is.null(df) && nrow(df)) {
                    mols_df <- df
                    used_row_geoms <- nm
                    break
                }
            }
        }

        fov_misc <- list()
        unused <- setdiff(names(geoms), used_geoms)
        if (length(unused)) fov_misc$geometries <- geoms[unused]
        if (length(used_row_geoms))
            fov_misc$molecules_from <- used_row_geoms
        if (nrow(img_df))
            fov_misc$images <- as.character(img_df$image_id)
        if (!is.null(img_arr) && !is.null(selected_img))
            fov_misc$image_id <- as.character(img_df$image_id[selected_img])

        key <- .sfe_img_key(s, used_keys)
        used_keys <- c(used_keys, key)

        if (!is.null(img_arr)) {
            spot <- if (!is.null(spot_g)) .sfe_spot_diameter(spot_g) else NULL
            if (is.null(spot) || !is.finite(spot) || spot <= 0) spot <- 1
            lowres <- hires <- NULL
            for (j in seq_len(nrow(img_df))) {
                e <- tryCatch(.sfe_img_extent(img_df$data[[j]]),
                              error = function(e) NULL)
                if (is.null(e)) next
                sc_j <- .sfe_img_scale(img_df$data[[j]], e)
                if (is.null(sc_j)) next
                id <- as.character(img_df$image_id[j])
                if (id == "lowres") lowres <- sc_j
                if (id == "hires") hires <- sc_j
            }
            # The stored image may have been downsampled (SpatRasterImage with
            # maxcell) or read from a lower resolution of an OME-TIFF
            # (BioFormatsImage with resolution). Use the dimensions of the
            # stored array so that scale factors match the image that Seurat
            # actually holds.
            selected_scale <- .sfe_img_scale(
                img_df$data[[selected_img]], img_ext, dims = dim(img_arr)
            )
            selected_id <- as.character(img_df$image_id[selected_img])
            src_scale <- .sfe_img_scale(img_df$data[[selected_img]], img_ext)
            # If the stored array is smaller than the source image, then it was
            # downsampled. Both scale factors must then refer to the stored
            # array, since it is the only image in the Seurat object.
            rescaled <- is.null(src_scale) || is.null(selected_scale) ||
                !isTRUE(all.equal(src_scale, selected_scale))
            if (rescaled) {
                lowres <- hires <- selected_scale
            } else {
                if (identical(selected_id, "lowres")) lowres <- selected_scale
                if (identical(selected_id, "hires")) hires <- selected_scale
                if (is.null(lowres)) lowres <- selected_scale
                if (is.null(hires)) hires <- selected_scale
            }
            if (is.null(lowres)) lowres <- 1
            if (is.null(hires)) hires <- lowres
            sfacs <- Seurat::scalefactors(
                spot = spot, fiducial = 1, hires = hires, lowres = lowres
            )
            mols <- if (!is.null(mols_df)) {
                list(molecules = SeuratObject::CreateMolecules(mols_df))
            } else {
                list()
            }
            fov <- methods::new(
                "VisiumV2",
                image = img_arr,
                scale.factors = sfacs,
                molecules = mols,
                boundaries = bounds,
                coords_x_orientation = "horizontal",
                assay = main,
                key = key,
                misc = fov_misc
            )
        } else {
            fov <- SeuratObject::CreateFOV(
                coords = bounds,
                molecules = mols_df,
                assay = main,
                key = key,
                misc = fov_misc
            )
        }
        obj[[s]] <- fov
    }

    md <- int_metadata(x)
    sfe_misc <- list(
        unit = md$unit,
        version = md$version,
        SFE_version = md$SFE_version,
        samples = samples
    )
    if (!is.null(md$annotGeometries)) sfe_misc$annotGeometries <- md$annotGeometries
    if (!is.null(md$spatialGraphs)) sfe_misc$spatialGraphs <- md$spatialGraphs
    if (is.null(obj@misc)) obj@misc <- list()
    obj@misc[["SFE"]] <- sfe_misc

    obj
}

#' Convert a SpatialFeatureExperiment to a Seurat object
#'
#' Convert a \code{SpatialFeatureExperiment} object to a Seurat v5/v6 object,
#' preserving the spatial information. The main experiment becomes the Seurat
#' object's default assay, alternative experiments become additional assays,
#' column geometries become fields of view (FOVs) with
#' \code{\link[SeuratObject:CreateFOV]{Centroids}} and
#' \code{\link[SeuratObject:CreateFOV]{Segmentation}} boundaries, transcript
#' geometries become molecules, and images are stored in \code{VisiumV2}
#' objects. Reduced dimensions and feature metadata are also transferred.
#' Annotation geometries and spatial graphs are kept in the Seurat object's
#' \code{misc} slot, along with the SFE unit and version information. Unused
#' column geometries are also kept in the \code{misc} slot of their FOV.
#'
#' @param x A \code{SpatialFeatureExperiment} object.
#' @param assay A character scalar giving the name of the Seurat assay. Defaults
#'   to \code{mainExpName(x)}, or \code{"RNA"} if that is not set.
#' @param project Project name for the Seurat object.
#' @param image Logical, whether to add images to the Seurat object. If images
#'   are present, one \code{VisiumV2} object is created per sample. Otherwise a
#'   plain \code{FOV} is used.
#' @param molecules Logical, whether to convert row geometries (such as
#'   \code{txSpots}) to FOV molecules.
#' @param flip Whether to flip the y coordinates. \code{"geometry"} (the
#'   default) flips the y axis so that geometries read with
#'   \code{flip = "geometry"} align with the image, whose origin is at the top
#'   left. Use \code{"none"} if the geometries are already in image
#'   coordinates. Coordinates are always translated so that their bounding box
#'   starts at zero; when images are present, the image extent is used as the
#'   bounding box.
#' @param image_scalefactors Which image to store in the \code{VisiumV2}
#'   object, \code{"lowres"} or \code{"hires"}. Ignored when \code{image = FALSE}.
#' @param maxcell Maximum number of pixels retained when a
#'   \code{SpatRasterImage} is loaded into memory, passed to
#'   \code{\link{toExtImage}}. This downsamples large images before they are
#'   converted to the Seurat image array. Defaults to \code{1e7}. Set to
#'   \code{NULL} to disable downsampling, which will error if the
#'   \code{SpatRasterImage} is not already in memory.
#' @param resolution Integer, which resolution in a \code{BioFormatsImage}
#'   (OME-TIFF) pyramid to read, passed to \code{\link{toExtImage}}. Defaults
#'   to 4, a lower resolution that is more memory efficient. Ignored if only
#'   one resolution is present.
#' @param verbose Logical, whether to print progress messages.
#' @return A \code{Seurat} object.
#' @name toSeurat
#' @aliases toSeurat as.Seurat.SpatialFeatureExperiment
#' @seealso \code{\link{toSpatialFeatureExperiment}}
#' @concept SpatialFeatureExperiment class
#' @examples
#' \donttest{
#' library(SFEData)
#' sfe <- McKellarMuscleData("small")
#' seu <- toSeurat(sfe)
#' }
#' @export
setMethod(
    "toSeurat", "SpatialFeatureExperiment",
    function(x, assay = NULL, project = "SpatialFeatureExperiment",
             image = TRUE, molecules = TRUE, flip = c("geometry", "none"),
             image_scalefactors = c("lowres", "hires"), maxcell = 1e7,
             resolution = 4L, verbose = TRUE) {
        .sfe_to_seu(
            x, assay = assay, project = project, image = image,
            molecules = molecules, flip = flip,
            image_scalefactors = image_scalefactors, maxcell = maxcell,
            resolution = resolution, verbose = verbose
        )
    }
)

#' @rdname toSeurat
#' @exportS3Method SeuratObject::as.Seurat
as.Seurat.SpatialFeatureExperiment <- function(x, ...) toSeurat(x, ...)
