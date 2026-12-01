
#Code by JALR

###Load potentially relevant packages
library(Seurat, quietly = TRUE)
library(Rcpp, quietly = TRUE)
library(harmony, quietly = TRUE)
library(dplyr, quietly = TRUE)
library(patchwork, quietly = TRUE)
library(ggplot2, quietly = TRUE)
library(BPCells, quietly = TRUE)
library(presto, quietly = TRUE)
#library(glmGamPoi, quietly = TRUE)
library(hdf5r, quietly = TRUE)
library(plotly, quietly = TRUE)
library(plot3D, quietly = TRUE)
library(colorspace, quietly = TRUE)
library(tidyverse, quietly = TRUE)
library(gdata, quietly = TRUE)
library(pheatmap, quietly = TRUE)
library(DESeq2, quietly = TRUE)
library(DoubletFinder, quietly = TRUE)
library(reshape2, quietly = TRUE)
library(topGO, quietly = TRUE)
library(ggrepel, quietly = TRUE)
library(future, quietly = TRUE)
library(vegan, quietly = TRUE)
library(openxlsx, quietly = TRUE)
library(lme4, quietly = TRUE)
library(lmerTest, quietly = TRUE)

#Setting seed
set.seed(777)



###Setting script settings -- Turn on if not on MacOS device
#plan("multicore", workers = 12)


###Specify usage
message("Usage: Rscript SPG_CrossStage.R <output directory (SAME AS IN SPG_Criteria.R)> <SPG_Parameters.yaml file (see README)>")
#Sys.sleep(15) #Pause to allow user to read warning if running live

###Deal arguments
#args = commandArgs(T)

outdir = "../output" #
parameters = "SPG_Parameters.yaml" #

###Loading parameters
handlers = list("bool#no" = function(x){if ( x %in% c("false", "FALSE") ) FALSE else x}, "bool#yes" = function(x){if ( x %in% c("true", "TRUE") ) TRUE else x})
parms = yaml::yaml.load_file(parameters, handlers = handlers)

###Create/define directories for plots made in this document (main directory should already exist from SPG_ProcessingAnnotation.R)
plottingDir = file.path(outdir, "FinalPlots")
if (!dir.exists(plottingDir)) {
  dir.create(plottingDir, recursive = TRUE)}

crossDir = file.path(plottingDir, "CrossStage")
if (!dir.exists(crossDir)) {
  dir.create(crossDir, recursive = TRUE)}

objDir = file.path(outdir, "SeuratOBJs")
if (!dir.exists(objDir)) {
  dir.create(objDir, recursive = TRUE)}


###Load list of spatial patterning genes
spgfile = read.xlsx(parms$SPGlist, sheet = "SPG_Master")
spgs = toupper(spgfile$Catalogue_gene_symbol) #Not all genes are capitalized but chicken genes are, so need to specify toupper


###Load objects of both developmental stages
message("====== Loading within stage tissue-level objects ======")

#Posteriority data
adultpost = readRDS(file.path(objDir, "adult_posteriority.rds"))
embryopost = readRDS(file.path(objDir, "embryo_posteriority.rds"))
#Posteriority deltas
adultdelta = readRDS(file.path(objDir, "adult_deltapost.rds"))
embryodelta = readRDS(file.path(objDir, "embryo_deltapost.rds"))
#Foldchanges from anterior to posterior tissue
adultFC = readRDS(file.path(objDir, "adult_geneFC.rds"))
embryoFC = readRDS(file.path(objDir, "embryo_geneFC.rds"))
#Numerical collinearity metrics
adultcol = readRDS(file.path(objDir, "adult_colnum.rds"))
embryocol = readRDS(file.path(objDir, "embryo_colnum.rds"))

#Combine within stage results
crosspost = bind_rows(adultpost, embryopost)
crossdelta = bind_rows(adultdelta, embryodelta)
crossFC = bind_rows(adultFC, embryoFC)
crosscol = bind_rows(adultcol, embryocol)

#Define characteristics for comparability
crosspost = crosspost %>%
  mutate(
    comparison = case_when(
      tissue %in% c("Bicep", "Thigh", "EmbFore", "EmbHind") ~ "Limb",
      tissue %in% c("Neck", "LowBack", "EmbUpper", "EmbLower") ~ "Skin",
      tissue == "Uropygium" ~ "Uropygium"),
    position = case_when(
      tissue %in% c("Bicep", "EmbFore", "Neck", "EmbUpper") ~ "Anterior",
      tissue %in% c("Thigh", "EmbHind", "LowBack", "EmbLower") ~ "Posterior",
      tissue == "Uropygium" ~ "Posterior reference"))
crosspost$devstage = factor(crosspost$devstage, levels = c("embryo", "adult"))
crosspost$position = factor(crosspost$position, levels = c("Anterior", "Posterior", "Posterior reference"))


###Compare absolute HOX posteriority between stages
plotpost = crosspost %>%
  filter(comparison %in% c("Limb", "Skin")) %>%
  mutate(pair = if_else(
    devstage == "adult", as.character(individual), "Embryo"
  ))

postplot = ggplot(plotpost,
                  aes(x = position, y = posteriority, color = devstage, group = interaction(devstage, pair))) +
  geom_line(
    aes(linetype = devstage)) +
  geom_point(
    size = 3) +
  facet_wrap(
    ~comparison) +
  scale_y_continuous(
    limits = c(1,13),
    breaks = c(1,4,7,10,13)) +
  scale_linetype_manual(
    values = c("embryo" = "dashed", "adult" = "solid")) +
  scale_color_manual(
    values = c("embryo" = "#001158", "adult" = "#AD002A")) +
  labs(
    title = "HOX posteriority",
    x = NULL,
    y = "Weighted HOX posteriority",
    color = "Developmental stage",
    linetype = "Developmental stage"
  ) +
  theme_bw()

ggsave(file.path(crossDir, "absolute_posteriority.pdf"), postplot, width = 7, height = 5)


###Compare delta posteriority
crossdelta$devstage = factor(crossdelta$devstage,levels = c("embryo", "adult"))

deltaplot = ggplot(crossdelta,
                   aes(x = devstage, y = delta, color = devstage)) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey30") +
  geom_point(
    position = position_jitter(width = 0.05, height = 0),
    size = 2.5) +
  facet_wrap(
    ~comparison) +
  scale_color_manual(
    values = c("embryo" = "#001158", "adult" = "#AD002A")) +
  labs(
    title = "Positional HOX shifts",
    x = NULL,
    y = "Posteriority score delta") +
  theme_bw() +
  theme(
    legend.position = "none")
  
ggsave(file.path(crossDir, "delta_posteriority.pdf"), deltaplot, width = 4, height = 5)



###Compare positional HOX expression between stages
HOXgenes = unique(crossFC$gene[grepl("^HOX[ABCD]([1-9]|1[0-3])$", crossFC$gene)])
adulthoxFC = adultFC %>% filter(gene %in% HOXgenes)
embryohoxFC = embryoFC %>% filter(gene %in% HOXgenes)

#Average adult expression since we have 3 adult replicates and a single embryonic replicate
avadult = adulthoxFC %>%
  group_by(gene, comparison) %>%
  summarise(
    adultFC = mean(log2FC),
    adultSD = sd(log2FC),
    nPairs = n(),
    adultDetected = any(CPM.ant > 0 | CPM.post > 0),
    .groups = "drop")

avembryo = embryohoxFC %>%
  transmute(
    gene,
    comparison,
    embryoFC = log2FC,
    embryoDetected = CPM.ant > 0 | CPM.post > 0)
  
crosshox = inner_join(avadult, avembryo, by = c("gene", "comparison"))
crosshoxExp = crosshox %>% filter(adultDetected & embryoDetected)
crosshoxExp$paralog = as.numeric(sub("^HOX[A-D]", "", crosshoxExp$gene))
crosshoxExp$cluster = substr(crosshoxExp$gene, 4, 4)

crosshoxplot = ggplot(crosshoxExp,
                      aes(x = embryoFC, y = adultFC)) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey30") +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey30"
  ) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dotted",
    color = "black") +
  geom_point(
    aes(color = cluster),
    size = 3) +
  geom_text_repel(
    aes(label = gene),
    size = 3,
    max.overlaps = Inf) +
  facet_wrap(
    ~comparison) +
  coord_equal() +
  labs(
    title = "Conservation of positional HOX expression into adulthood",
    x = "Embryonic posterior / anterior log2FC",
    y = "Adult posterior / anterior log2FC",
    color = "Chromosomal HOX cluster") +
  theme_bw()
  
ggsave(file.path(crossDir, "conservation.pdf"), crosshoxplot, width = 18, height = 10)




  