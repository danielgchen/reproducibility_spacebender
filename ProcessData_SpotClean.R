# load library
library(SpotClean)
library(S4Vectors)
library(Matrix)

## CHIMERIC TISSUES
# define tissues to examine
sup_name <- "/path/to/data/"
tissues <- c("GSM5384657_1_S1_manual/", "GSM5384658_2_S2_manual/", "GSM5384659_3_S3_manual/")
for (tissue in tissues) {
  # load in chimeric data
  d_name <- paste0(sup_name, "data/spatialtx/GSE178221_chimera/", tissue)
  raw_mtx <- read10xRaw(paste0(d_name, "raw_feature_bc_matrix/"))
  slide_info <- read10xSlide(paste0(d_name, "spatial/tissue_positions_list.csv"), 
                             paste0(d_name, "spatial/tissue_lowres_image.png"), 
                             paste0(d_name, "spatial/scalefactors_json.json"))
  obj <- createSlide(count_mat = raw_mtx,  slide_info = slide_info, gene_cutoff = 0)
  # decontaminate raw data
  decont_obj <- spotclean(obj, gene_keep = row.names(obj))
  # write the data
  d_name <- paste0(sup_name, "notebooks/260306_Chimera/SpotClean.", substr(tissue, 1, nchar(tissue)-1))
  writeMM(decont_obj@assays@data$decont, file = paste0(d_name, ".mtx"))
  write.csv(row.names(decont_obj@assays@data$decont), file = paste0(d_name, ".rownames.csv"))
  write.csv(colnames(decont_obj@assays@data$decont), file = paste0(d_name, ".colnames.csv"))
}

## SIMULATION
sup_name <- "/path/to/data/"
tissues <- c("Data_SpotClean_C7_0/","Data_SpotClean_C7_100/","Data_SpotClean_C7_1000/","Data_SpotClean_C7_200/","Data_SpotClean_C7_500/",
             "Data_SpotClean_E15_0/","Data_SpotClean_E15_100/","Data_SpotClean_E15_1000/","Data_SpotClean_E15_200/","Data_SpotClean_E15_500/",
             "Data_SpotClean_F10_0/","Data_SpotClean_F10_100/","Data_SpotClean_F10_1000/","Data_SpotClean_F10_200/","Data_SpotClean_F10_500/",
             "Data_SpotClean_F11_0/","Data_SpotClean_F11_100/","Data_SpotClean_F11_1000/","Data_SpotClean_F11_200/","Data_SpotClean_F11_500/",
             "Data_SpotClean_F13_0/","Data_SpotClean_F13_100/","Data_SpotClean_F13_1000/","Data_SpotClean_F13_200/","Data_SpotClean_F13_500/")
for (tissue in tissues) {
  # load in chimeric data
  d_name <- paste0(sup_name, tissue)
  raw_mtx <- read10xRaw(d_name)
  slide_info <- read10xSlide(paste0(d_name, "tissue_positions_list.csv"))
  row.names(slide_info$slide) <- colnames(raw_mtx)
  slide_info$slide$barcode <- row.names(slide_info$slide)
  obj <- createSlide(count_mat = raw_mtx,  slide_info = slide_info, gene_cutoff = 0)
  # decontaminate raw data
  decont_obj <- spotclean(obj, gene_keep = row.names(obj))
  # write the data
  d_name <- paste0(sup_name, "SpotClean.", substr(tissue, 1, nchar(tissue)-1))
  writeMM(decont_obj@assays@data$decont, file = paste0(d_name, ".mtx"))
  write.csv(row.names(decont_obj@assays@data$decont), file = paste0(d_name, ".rownames.csv"))
  write.csv(colnames(decont_obj@assays@data$decont), file = paste0(d_name, ".colnames.csv"))
}