library(SpatialExperiment)
library(SingleCellExperiment)
library(DropletUtils)
library(sf)
library(SFEData)
library(terra)
library(VisiumIO)

if (!dir.exists("ob")) dir.create("ob", recursive = TRUE)
mat_fn <- file.path("ob", "filtered_feature_bc_matrix.h5")
if (!file.exists(mat_fn))
    download.file("https://cf.10xgenomics.com/samples/spatial-exp/2.0.0/Visium_Mouse_Olfactory_Bulb/Visium_Mouse_Olfactory_Bulb_filtered_feature_bc_matrix.h5",
                  destfile = file.path("ob", "filtered_feature_bc_matrix.h5"),
                  mode = "wb")
if (!dir.exists(file.path("ob", "spatial"))) {
    download.file("https://cf.10xgenomics.com/samples/spatial-exp/2.0.0/Visium_Mouse_Olfactory_Bulb/Visium_Mouse_Olfactory_Bulb_spatial.tar.gz",
                  destfile = file.path("ob", "spatial.tar.gz"))
    untar(file.path("ob", "spatial.tar.gz"), exdir = "ob")
}

sce <- read10xCounts(file.path("ob", "filtered_feature_bc_matrix.h5"))
colnames(sce) <- sce$Barcode

# Read in spatial coordinates
coords <- read.csv(file.path("ob", "spatial", "tissue_positions.csv"), row.names = 1)
obs <- intersect(colnames(sce), rownames(coords))
sce <- sce[,obs]
coords <- coords[obs,]
int_colData(sce)$spatialCoords <- as.matrix(coords[,c("pxl_col_in_fullres", "pxl_row_in_fullres")])
spe <- as(sce, "SpatialExperiment")

test_that("Convert SPE and SCE to SFE, no images", {
    sfe1 <- as(spe, "SpatialFeatureExperiment")
    sfe2 <- as(sce, "SpatialFeatureExperiment")
    sfe3 <- toSpatialFeatureExperiment(spe)
    #colData(sce) <- cbind(colData(sce), coords[,c("pxl_col_in_fullres", "pxl_row_in_fullres")])
    sfe4 <- toSpatialFeatureExperiment(sce, spatialCoordsNames = NULL)
    sfe <- read10xVisiumSFE(dirs = "ob", data = "filtered", flip = "image", add_centroids = TRUE)
    centroids_check <- st_geometry(centroids(sfe))

    expect_s4_class(sfe1, "SpatialFeatureExperiment")
    expect_equal(sfe2, sfe1)
    expect_equal(sfe3, sfe1)
    expect_equal(sfe4, sfe1)
    expect_equal(unname(unlist(st_equals(st_geometry(centroids(sfe1)), centroids_check))),
                 seq_len(ncol(sfe1)))
    expect_equal(spatialCoords(sfe1), spatialCoords(sfe), ignore_attr = "dimnames")
})

test_that("Convert SPE to SFE, loaded images", {
    spe <- TENxVisium(spacerangerOut = "ob", processing = "filtered", format = "h5",
                      images = c("lowres"), loadImage = TRUE) |> import()
    sfe <- toSpatialFeatureExperiment(spe)
    img1 <- getImg(spe)
    img2 <- getImg(sfe)
    expect_s4_class(img2, "SpatRasterImage")
    expect_equal(dim(img1), dim(img2)[1:2])
    v1 <- col2rgb(imgRaster(img1))
    v2 <- terra::values(img2)
    v2 <- t(v2)
    dimnames(v1) <- dimnames(v2) <- NULL
    expect_equal(v1, v2)
    
    # Image is properly aligned in the SFE
    v <- terra::extract(terra::mean(img2), centroids(sfe) |> vect())
    nCounts <- Matrix::colSums(counts(sfe))
    expect_true(cor(nCounts, v$mean) < -0.4)
})

test_that("Convert SPE to SFE, stored images", {
    spe <- TENxVisium(spacerangerOut = "ob", processing = "filtered", format = "h5",
                      images = c("lowres")) |> import()
    sfe <- toSpatialFeatureExperiment(spe)
    img1 <- getImg(spe)
    img2 <- getImg(sfe)
    expect_s4_class(img2, "SpatRasterImage")
    expect_equal(dim(img1), dim(img2)[1:2])
    v1 <- col2rgb(imgRaster(img1))
    v2 <- terra::values(img2)
    v2 <- t(v2)
    dimnames(v1) <- dimnames(v2) <- NULL
    expect_equal(v1, v2)

    # Image is properly aligned in the SFE
    v <- terra::extract(terra::mean(img2), centroids(sfe) |> vect())
    nCounts <- Matrix::colSums(counts(sfe))
    expect_true(cor(nCounts, v$mean) < -0.4)
})

test_that("Convert SPE to SFE, with SpatRaster image", {
    spe <- TENxVisium(spacerangerOut = "ob", processing = "filtered", format = "h5",
                      images = c("lowres")) |> import()
    suppressWarnings(Img(spe, image_id = "lowres") <- rast(imgSource(getImg(spe))) |> SpatRasterImage())
    sfe <- toSpatialFeatureExperiment(spe)
    expect_true(is(getImg(sfe), "SpatRaster"))
    expect_equal(getImg(spe), getImg(sfe))
})

test_that("Convert SPE to SFE, when the SPE has BioFormatsImage", {
    skip_if_not_installed("RBioFormats")
    fp <- tempfile()
    xenium <- XeniumOutput("v1")
    sfe <- readXenium(xenium)
    spe <- as(sfe, "SpatialExperiment")
    sfe2 <- toSpatialFeatureExperiment(spe)
    expect_s4_class(getImg(sfe2), "BioFormatsImage")

    # The resolution argument of toSeurat() should read a different level of
    # the OME-TIFF pyramid.
    img <- getImg(sfe2)
    arr_low <- SpatialFeatureExperiment:::.sfe_img_to_array(img, resolution = 4L)
    arr_full <- SpatialFeatureExperiment:::.sfe_img_to_array(img, resolution = 1L)
    expect_gt(max(dim(arr_full)[1:2]), max(dim(arr_low)[1:2]))
})

test_that("Convert SFE to Seurat, FOV without image", {
    skip_if_not_installed("Seurat")
    skip_if_not_installed("SeuratObject")
    sfe <- McKellarMuscleData("small")
    seu <- toSeurat(sfe, verbose = FALSE)

    expect_s4_class(seu, "Seurat")
    expect_equal(colnames(seu), colnames(sfe))
    expect_equal(SeuratObject::DefaultAssay(seu), "RNA")

    images <- SeuratObject::Images(seu)
    expect_length(images, 1L)
    fov <- seu[[images]]
    expect_s4_class(fov, "FOV")
    expect_false(methods::is(fov, "VisiumV2"))
    expect_true(all(c("centroids", "segmentation") %in%
                        SeuratObject::Boundaries(fov)))

    coords <- SeuratObject::GetTissueCoordinates(fov, which = "centroids")
    expect_setequal(coords$cell, colnames(sfe))
    expect_true(all(is.finite(coords$x) & is.finite(coords$y)))

    seg <- SeuratObject::GetTissueCoordinates(fov, which = "segmentation")
    expect_setequal(unique(seg$cell), colnames(sfe))

    expect_equal(seu@misc$SFE$unit, unit(sfe))
    expect_equal(names(seu@misc$SFE$annotGeometries),
                 annotGeometryNames(sfe))
    expect_false(is.null(seu@misc$SFE$spatialGraphs))

    # S3 coercion method
    seu2 <- SeuratObject::as.Seurat(sfe, verbose = FALSE)
    expect_s4_class(seu2, "Seurat")
    expect_equal(colnames(seu2), colnames(seu))
})

test_that("Convert SFE to Seurat, VisiumV2 with image", {
    skip_if_not_installed("Seurat")
    skip_if_not_installed("SeuratObject")
    sfe <- read10xVisiumSFE(dirs = "ob", data = "filtered",
                            images = c("lowres", "hires"), unit = "micron",
                            flip = "geometry", add_centroids = TRUE)
    seu <- toSeurat(sfe, image_scalefactors = "lowres", verbose = FALSE)

    fov <- seu[[SeuratObject::Images(seu)[1]]]
    expect_s4_class(fov, "VisiumV2")
    expect_equal(SeuratObject::Boundaries(fov)[1], "centroids")

    img <- methods::slot(fov, "image")
    expect_equal(dim(img), c(600L, 600L, 3L))
    img_sfe <- terra::as.array(getImg(sfe, image_id = "lowres")) / 255
    expect_equal(unname(img), unname(img_sfe))

    sf <- Seurat::ScaleFactors(fov)
    expect_true(all(c("spot", "fiducial", "lowres", "hires") %in% names(sf)))
    expect_gt(SeuratObject::Radius(fov), 0)

    # Coordinates should be in image pixels after applying the scale factor
    e <- as.vector(ext(getImg(sfe, image_id = "lowres")))
    names(e) <- c("xmin", "xmax", "ymin", "ymax")
    cents <- colGeometry(sfe, "centroids")
    xy <- st_coordinates(cents)
    rownames(xy) <- rownames(cents)
    coords <- SeuratObject::GetTissueCoordinates(
        fov, scale = "lowres", which = "centroids"
    )
    coords <- coords[match(rownames(xy), coords$cell), ]
    expect_equal(unname(coords$x),
                 unname((xy[, 1L] - e[["xmin"]]) * sf[["lowres"]]),
                 tolerance = 1e-8)
    expect_equal(unname(coords$y),
                 unname((e[["ymax"]] - xy[, 2L]) * sf[["lowres"]]),
                 tolerance = 1e-8)
    expect_true(all(coords$x >= 0 & coords$x <= dim(img)[2L]))
    expect_true(all(coords$y >= 0 & coords$y <= dim(img)[1L]))

    # maxcell downsamples a SpatRasterImage before it is loaded into memory.
    # The scale factors must follow the stored, downsampled image.
    seu_small <- toSeurat(sfe, image_scalefactors = "lowres", maxcell = 1e5,
                          verbose = FALSE)
    fov_small <- seu_small[[SeuratObject::Images(seu_small)[1]]]
    img_small <- methods::slot(fov_small, "image")
    expect_lt(max(dim(img_small)[1:2]), max(dim(img)[1:2]))
    coords_small <- SeuratObject::GetTissueCoordinates(
        fov_small, scale = "lowres", which = "centroids"
    )
    expect_true(all(coords_small$x >= 0 & coords_small$x <= dim(img_small)[2L]))
    expect_true(all(coords_small$y >= 0 & coords_small$y <= dim(img_small)[1L]))

    # Images can be omitted, in which case a plain FOV is created
    seu2 <- toSeurat(sfe, image = FALSE, verbose = FALSE)
    expect_s4_class(seu2[[SeuratObject::Images(seu2)[1]]], "FOV")
    expect_false(methods::is(seu2[[SeuratObject::Images(seu2)[1]]],
                             "VisiumV2"))
})

test_that("Convert SFE to Seurat, reduced dimensions and altExps", {
    skip_if_not_installed("Seurat")
    skip_if_not_installed("SeuratObject")
    sfe <- McKellarMuscleData("small")
    emb <- matrix(rnorm(ncol(sfe) * 3L), ncol = 3L,
                  dimnames = list(colnames(sfe), paste0("PC", 1:3)))
    attr(emb, "varExplained") <- c(10, 8, 6)
    reducedDim(sfe, "PCA") <- emb
    altExp(sfe, "spike") <- SingleCellExperiment(
        assays = list(counts = counts(sfe)[1:5, ])
    )
    rowData(sfe)$foo <- seq_len(nrow(sfe))

    seu <- toSeurat(sfe, image = FALSE, verbose = FALSE)
    expect_true("pca" %in% SeuratObject::Reductions(seu))
    expect_equal(colnames(SeuratObject::Embeddings(seu[["pca"]])),
                 c("PC_1", "PC_2", "PC_3"))
    expect_true("spike" %in% SeuratObject::Assays(seu))
    expect_equal(colnames(seu[["spike"]]), colnames(seu))
    expect_true("foo" %in% colnames(seu[[SeuratObject::DefaultAssay(seu)]][[]]))
    expect_equal(slot(seu[["pca"]], "stdev"), sqrt(c(10, 8, 6)))
})
