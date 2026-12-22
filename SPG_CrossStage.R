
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
library(RRHO2, quietly = TRUE)

#Setting seed
set.seed(777)



###Setting script settings -- Turn on if not on MacOS device
#plan("multicore", workers = 12)


###Specify usage
message("Usage: Rscript SPG_CrossStage.R <output directory (SAME AS IN SPG_Criteria.R)> <SPG_Parameters.yaml file (see README)>")
#Sys.sleep(15) #Pause to allow user to read warning if running live

###Deal arguments
#args = commandArgs(T)

outdir = "../output" #args[1]
parameters = "SPG_Parameters.yaml" #args[2]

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

hpiDir = file.path(crossDir, "Posteriority")
if (!dir.exists(hpiDir)) {
  dir.create(hpiDir, recursive = TRUE)}

conDir = file.path(crossDir, "Concordance")
if (!dir.exists(conDir)) {
  dir.create(conDir, recursive = TRUE)}

colDir = file.path(crossDir, "Collinearity")
if (!dir.exists(colDir)) {
  dir.create(colDir, recursive = TRUE)}

breDir = file.path(crossDir, "Breadth")
if (!dir.exists(breDir)) {
  dir.create(breDir, recursive = TRUE)}

intDir = file.path(crossDir, "Integrated")
if (!dir.exists(intDir)) {
  dir.create(intDir, recursive = TRUE)}

contriDir = file.path(crossDir, "Contribution")
if (!dir.exists(contriDir)) {
  dir.create(contriDir, recursive = TRUE)}

lopoDir = file.path(crossDir, "LOPO")
if (!dir.exists(lopoDir)) {
  dir.create(lopoDir, recursive = TRUE)}

abunDir = file.path(crossDir, "Abundance")
if (!dir.exists(abunDir)) {
  dir.create(abunDir, recursive = TRUE)}

popintDir = file.path(crossDir, "IntegratedContribution")
if (!dir.exists(popintDir)) {
  dir.create(popintDir, recursive = TRUE)}

hoxcpmDir = file.path(crossDir, "HOX_CPM")
if (!dir.exists(hoxcpmDir)) {
  dir.create(hoxcpmDir, recursive = TRUE)}

matchedDir = file.path(crossDir, "MatchedConcordance")
if (!dir.exists(matchedDir)) {
  dir.create(matchedDir, recursive = TRUE)}

geneplotDir = file.path(conDir, "GenePlots")
if (!dir.exists(geneplotDir)) {
  dir.create(geneplotDir, recursive = TRUE)}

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





#####RRHO2 - first time using this and do not fully grasp the interpretation yet, be careful of mistakes
#Create dir <><><><> MOVE TO START IF WORKS
rrhoDir = file.path(crossDir, "RRHO2")
dir.create(rrhoDir, recursive = TRUE, showWarnings = FALSE)

#Settings
rrhomincpm = 1
rrhomingenes = 50 #Arbitrary threshold 
hoxrhomingenes = 20 #Arbitrary threshold set lower explicitly because the number of HOX genes is limited
concordancemingenes = 20 #Arbitrary minimum numbers of genes for a correlation
rrhominpairs = 2
rrhostep = 1


#Perform for tissue, lineage, broad
concordancelist = list()
generanklist = list()

for(i in c("tissue", "lineage", "broad")) {
  
  resDir = file.path(rrhoDir, i)
  dir.create(resDir, recursive = TRUE, showWarnings = FALSE)
  
  #Define FC to use
  if(i == "tissue") {
    rrhoAdult = adultFC
    rrhoEmbryo = embryoFC
    
    rrhoAdult$population = "Whole tissue"
    rrhoEmbryo$population = "Whole tissue"
    
  } else {
    rrhoAdult = readRDS(file.path(objDir, paste0("adult_geneFC_", i, ".rds")))
    rrhoEmbryo = readRDS(file.path(objDir, paste0("embryo_geneFC_", i, ".rds")))
  }
  shared = intersect(unique(rrhoAdult$population), unique(rrhoEmbryo$population))
  
  #In the shared populations
  for(p in shared) {
    
    safeName = gsub("[^A-Za-z0-9_-]+", "_", p)
    popDir = file.path(resDir, safeName)
    dir.create(popDir, recursive = TRUE, showWarnings = FALSE)
    
    #Compare by type
    for(c in c("Limb", "Skin")) {
      
      adultSub = rrhoAdult %>%
        filter(
          population == p,
          comparison == c,
          gene %in% spgs)
      
      embryoSub = rrhoEmbryo %>%
        filter(
          population == p,
          comparison == c,
          gene %in% spgs)
      
      if(nrow(adultSub) == 0 || nrow(embryoSub) == 0) next
      
      npairs = nrow(distinct(adultSub, sample.ant, sample.post)) #At least two adult paired comparisons
      
      if(npairs < rrhominpairs) next
      
      #Comparing multiple adult samples with single embryo samples, so need to take mean for adult again but not for embryo
      adultrank = adultSub %>%
        group_by(gene) %>%
        summarise(
          adultFC = mean(log2FC),
          adultCPM = max(CPM.ant, CPM.post),
          .groups = "drop")
      
      embryorank = embryoSub %>%
        transmute(
          gene,
          embryoFC = log2FC,
          embryoCPM = pmax(CPM.ant, CPM.post))
      
      #Ensure total set of genes included is the same for both stages
      rrhoGenes = inner_join(adultrank, embryorank, by = "gene") %>%
        filter(
          adultCPM >= rrhomincpm,
          embryoCPM >= rrhomincpm,
          is.finite(adultFC),
          is.finite(embryoFC))
      
      
      #Create RRHOs for all spgs and also once with all spgs but HOX removed
      for(g in c("SPGs", "SPGs_noHOX", "HOX")) {
        
        rankgenes = rrhoGenes
        
        if(g == "SPGs_noHOX") {
          rankgenes = rankgenes %>%
            filter(!grepl("^HOX[ABCD]([1-9]|1[0-3])$", gene))
        } else if(g == "HOX") {
          rankgenes = rankgenes %>%
            filter(grepl("^HOX[ABCD]([1-9]|1[0-3])$", gene))
        }
        
        print(paste(i, p, c, g, nrow(rankgenes), "eligible genes"))
        if(nrow(rankgenes) < concordancemingenes) next 
        
        #Getting additional metrics
        concordance = rankgenes %>%
          summarise(
            resolution = i,
            population = p,
            comparison = c,
            geneset = g,
            nPairs = npairs,
            nGenes = n(),
            rho = cor(embryoFC, adultFC, method = "spearman"),
            pearson = cor(embryoFC, adultFC, method = "pearson"),
            agreement = mean(sign(adultFC) == sign(embryoFC)) * 100,
            adultmagnitude = median(abs(adultFC)),
            embryomagnitude = median(abs(embryoFC)),
            slope = unname(coef(lm(adultFC ~ embryoFC))[2]))
        concordancelist[[length(concordancelist) + 1]] = concordance
        
        generanklist[[length(generanklist) + 1]] = rankgenes %>%
          mutate(
            resolution = i,
            population = p,
            comparison = c,
            geneset = g,
            nPairs = npairs
          )
        
        if(g != "HOX" && nrow(rankgenes) < rrhomingenes) next
        if(g == "HOX" && nrow(rankgenes) < hoxrhomingenes) next
        
        adultlist = rankgenes %>%
          arrange(desc(adultFC), gene) %>%
          dplyr::select(gene, adultFC) %>%
          as.data.frame()
        
        embryolist = rankgenes %>%
          arrange(desc(embryoFC), gene) %>%
          dplyr::select(gene, embryoFC) %>%
          as.data.frame()
        
        #Set requirements
        if(!any(adultlist[,2] > 0) ||
           !any(adultlist[,2] < 0) ||
           !any(embryolist[,2] > 0) ||
           !any(embryolist[,2] < 0)) next
        
        stopifnot(
          !anyDuplicated(adultlist$gene),
          !anyDuplicated(embryolist$gene))
        
        print(paste(i, p, c, g, nrow(rankgenes), "gene;:", npairs, "adult pairs"))
        
        
        #RRHO2 log odds ratio approach to quantify enrichment overlap without requiring statistical significance
        rrho = RRHO2_initialize(
          embryolist,
          adultlist,
          labels = c("Embryo", "Adult"),
          stepsize = rrhostep,
          method = "fisher",
          multipleTesting = "none",
          log10.ind = FALSE,
          boundary = 0.01)
        
        #Save everything
        filepref = paste(g, c, sep = "_")
        saveRDS(rrho, file.path(popDir, paste0(filepref, "RRHO2.rds")))
        write.csv(rankgenes, file.path(popDir, paste0(filepref, "_rankings.csv")), row.names = FALSE)
        pdf(file.path(popDir, paste0(filepref, "_RRHO2.pdf")), width = 8, height = 8)
        RRHO2_heatmap(rrho,
                      minimum = -4,
                      maximum = 4,
                      colorGradient = colorRampPalette(c("#001158", "white", "#AD002A"))(101))
        
        dev.off()
        
        
      }
      
    }
    
  }
  
}

concordance = bind_rows(concordancelist)
saveRDS(concordance, file.path(objDir, "crossstage_concordance.rds"))
write.xlsx(concordance, file.path(conDir, "concordance.xlsx"))

generanks = bind_rows(generanklist)
saveRDS(generanks, file.path(objDir, "crossstage_generanks.rds"))


###More plots

#Settings
genesetcols = c("HOX" = "#AD002A", "SPGs" = "#001158", "SPGs_noHOX" = "#808008")
concordance$geneset = factor(concordance$geneset, levels = c("HOX", "SPGs", "SPGs_noHOX"))
generanks$geneset = factor(generanks$geneset, levels = c("HOX", "SPGs", "SPGs_noHOX"))

#Concordance plots
for(i in c("tissue", "lineage", "broad")) {
  
  data = concordance %>% filter(resolution == i)
  if(nrow(data) == 0) next
  
  for(m in c("rho", "agreement")) {
    
    label = if(m == "rho") {"Spearman correlation"} else {"Directional agreement (%)"}
    limits = if(m == "rho") c(-1,1) else c(0, 100)
    reference = if(m == "rho") 0 else 50
    
    conplot = ggplot(data,
                     aes(x = .data[[m]], y = population, color = geneset)) +
      geom_vline(
        xintercept = reference,
        linetype = "dashed",
        color = "grey30") +
      geom_point(
        position = position_dodge(width = 0.6),
        size = 2.5) +
      facet_wrap(
        ~comparison) +
      scale_color_manual(
        values = genesetcols) +
      scale_x_continuous(
        limits = limits) +
      labs(
        title = paste0(label, " - ", i),
        x = label,
        y = NULL,
        color = "Gene set") +
      theme_bw()
    
    ggsave(file.path(conDir, paste0(i, "_dotplot_", m, ".pdf")), conplot, width = 8, height = 8)
    
  }
  
}

#Concordance heatmap
for(i in c("tissue", "lineage", "broad")) {
  
  data = concordance %>% filter(resolution == i)
  if(nrow(data) == 0) next
  data = data %>%complete(population, comparison, geneset)
  
  for(m in c("rho", "pearson", "agreement", "slope")) {
    
    heatplot = ggplot(data,
                      aes(x = geneset, y = population, fill = .data[[m]])) +
      geom_tile(
        color = "white") +
      geom_text(
        aes(label = ifelse(is.na(data[[m]]), "", round(.data[[m]], 2))),
        size = 2.5) +
      facet_wrap(
        ~comparison) +
      labs(
        title = paste(m, " - ", i),
        x = NULL,
        y = NULL,
        fill = m) +
      theme_bw() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grind = element_blank())
    
    if(m %in% c("rho", "pearson")) {
      heatplot = heatplot +
        scale_fill_gradient2(
          low = "#001158",
          mid = "white",
          high = "#AD002A",
          midpoint = 0,
          limits = c(-1, 1),
          na.value = "grey30")
        
    } else if(m == "agreement") {
      heatplot = heatplot +
        scale_fill_gradient2(
          low = "#001158",
          mid = "white",
          high = "#AD002A",
          midpoint = 50,
          limits = c(0, 100),
          na.value = "grey30")
    } else {
      heatplot = heatplot +
        scale_fill_gradient2(
          low = "#001158",
          mid = "white",
          high = "#AD002A",
          midpoint = 0,
          na.value = "grey30")
    }
    
    ggsave(file.path(conDir, paste0(i, "_heatmap_", m, ".pdf")), heatplot, width = 8, height = 8)
    
  }
  
}


#Magnitude scatterplots
for(i in c("tissue", "lineage", "broad")) {
  
  data = concordance %>% filter(resolution == i)
  if(nrow(data) == 0) next
  
  magplot = ggplot(data,
                   aes(x = embryomagnitude, y = adultmagnitude, color = geneset)) +
    geom_abline(
      intercept = 0, 
      slope = 1, 
      linetype = "dashed",
      color = "grey30") +
    geom_point(
      size = 2.5) +
    geom_text_repel(
      aes(label = population),
      size = 2,
      show_legend = FALSE) +
    facet_grid(
      geneset ~ comparison) +
    scale_color_manual(
      values = genesetcols) +
    expand_limits(
      x = 0,
      y = 0) +
    coord_equal() +
    labs(
      title = paste("Positional effect magnitude - ", i),
      x = "Embryonic median absolute log2FC",
      y = "Adult median absolute log2FC",
      color = "Gene set") +
    theme_bw() +
    theme(
      legend.position = "none")
    
  ggsave(file.path(conDir, paste0("magnitude_", i, ".pdf")), magplot, width = 8, height = 8)
  
  
}



#Correlation vs agreement plots
for(i in c("tissue", "lineage", "broad")) {
  
  data = concordance %>% filter(resolution == i)
  if(nrow(data) == 0) next
  
  agreeplot = ggplot(data,
                     aes(x = rho, y = agreement, color = geneset)) +
    geom_hline(
      yintercept = 50,
      linetype = "dashed",
      color = "grey30",
      alpha = 0.8) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "grey30",
      alpha = 0.8) +
    geom_point(
      aes(size = nGenes),
      alpha = 0.5) +
    geom_text_repel(
      aes(label = population),
      size = 2.5,
      show.legend = FALSE) +
    facet_grid(
      geneset ~ comparison) +
    scale_color_manual(
      values = genesetcols) +
    scale_x_continuous(
      limits = c(-1, 1)) +
    scale_y_continuous(
      limits = c(0, 100)) +
    scale_size_area(
      max_size = 6) +
    labs(
      title = paste("Directional and rank concordance - ", i),
      x = "Spearman correlation",
      y = "Directional agreement (%)",
      size = "Number of genes") +
    guides(
      color = "none") +
    theme_bw()
    
  
  ggsave(file.path(conDir, paste0("agreement_rho_", i, ".pdf")), agreeplot, width = 8, height = 8)
  
}


#Gene FC scatterplots
generanks = generanks %>%
  mutate(
    conserved = sign(adultFC) == sign(embryoFC),
    FCdifference = adultFC - embryoFC,
    FCdistance = abs(adultFC - embryoFC),
    sharedmagnitude = pmin(abs(adultFC), abs(embryoFC)),
    HOX = gene %in% HOXgenes)

for(i in c("tissue", "lineage", "broad")) {
  
  for(g in c("HOX", "SPGs", "SPGs_noHOX")) {
    
    data = generanks %>%
      filter(resolution == i, geneset == g)
    if(nrow(data) == 0) next
    
    #Only want to show all gene labels for HOX, SPGs are too many to all show
    if(g == "HOX") {
      labeldata = data
    } else {
      conservedlabels = data %>%
        filter(conserved, sharedmagnitude > 0) %>%
        group_by(population, comparison) %>%
        slice_max(sharedmagnitude, n = 5, with_ties = FALSE) %>%
        ungroup()
      
      divergelabels = data %>%
        group_by(population, comparison) %>%
        slice_max(FCdistance, n = 5, with_ties = FALSE) %>% 
        ungroup()
      
      labeldata = bind_rows(conservedlabels, divergelabels) %>% distinct(population, comparison, gene, .keep_all = TRUE)
      
    }
    
    geneplot = ggplot(data,
                      aes(x = embryoFC, y = adultFC)) +
      geom_hline(
        yintercept = 0,
        linetype = "dashed",
        color = "grey30") +
      geom_vline(
        xintercept = 0,
        linetype = "dashed",
        color = "grey30") +
      geom_abline(
        intercept = 0,
        slope = 1,
        linetype = "dotted") +
      geom_point(
        aes(color = HOX),
        size = 0.5,
        alpha = 0.5) +
      geom_text_repel(
        data = labeldata,
        aes(label = gene),
        size = 2.5,
        max.overlaps = Inf) +
      facet_wrap(
        ~comparison + population,
        ncol = 4) +
      scale_color_manual(
        values = c("TRUE" = "#AD002A", "FALSE" = "#001158"),
        labels = c("TRUE" = "HOX", "FALSE" = "Non-HOX")) +
      coord_equal() +
      labs(
        title = paste("Positional gene expression conservation - ", i, g),
        x = "Embryonic posterior / anterior log2FC",
        y = "Adult posterior / anterior log2FC",
        color = "Gene type") +
      theme_bw()
    
    ggsave(file.path(geneplotDir, paste0("conservation_", g, "_", i, ".pdf")), geneplot, width = 12, height = 9)
    
  }
  
}

saveRDS(generanks, file.path(objDir, "crossstage_generanks.rds"))
write.xlsx(generanks, file.path(conDir, "gene_concordance.xlsx"))




###########Identifying specific lineage/broad consistent between embryo and adult
hpiminpairs = 2
hpilist = list()

for(i in c("tissue", "lineage", "broad")) {
  
  if(i == "tissue") {
    hpidata = crossdelta
    hpidata$population = "Whole tissue"
  } else {
    adulthpi = readRDS(file.path(objDir, paste0("adult_", i, "_deltapost.rds")))
    embryohpi = readRDS(file.path(objDir, paste0("embryo_", i, "_deltapost.rds")))
    hpidata = bind_rows(adulthpi, embryohpi)
  }
  
  hpidata = hpidata %>%
    mutate(
      resolution = i,
      devstage = factor(devstage, levels = c("embryo", "adult"))) %>%
    filter(
      comparison %in% c("Limb", "Skin"),
      is.finite(p.ant),
      is.finite(p.post),
      is.finite(delta)) %>%
    group_by(
      population, comparison) %>%
    filter(
      sum(devstage == "adult") >= hpiminpairs,
      sum(devstage == "embryo") == 1) %>%
    ungroup()
  
  hpilist[[i]] = hpidata
  
}

crosshpi = bind_rows(hpilist)


#Absolute posteriority plot per l/b
for(i in c("lineage", "broad")) { #No tissue because this already exists
  
  plotdata = crosshpi %>%
    filter(
      resolution == i) %>%
    mutate(
      pair = row_number()) %>%
    pivot_longer(
      cols = c(p.ant, p.post),
      names_to = "position",
      values_to = "posteriority") %>%
    mutate(
      position = factor(position, levels = c("p.ant", "p.post"), labels = c("Anterior", "Posterior")))
  
  if(nrow(plotdata) == 0) next
  
  post = ggplot(plotdata,
                aes(x = position, y = posteriority, color = devstage, group = interaction(devstage, pair)))+
    geom_line(
      aes(linetype = devstage)) +
    geom_point(
      size = 2.5) +
    facet_wrap(
      ~comparison + population,
      ncol = 3) +
    scale_y_continuous(
      limits = c(1,13),
      breaks = c(1, 4, 7, 10, 13)) +
    scale_linetype_manual(
      values = c("embryo" = "dashed", "adult" = "solid")) +
    scale_color_manual(
      values = c("embryo" = "#001158", "adult" = "#AD002A")) +
    labs(
      title = paste0("HOX posteriority - ", i),
      x = NULL,
      y = "HOX Posteriority Index",
      color = "Developmental stage",
      linetype = "Developmental stage") +
    theme_bw()
  
  npanels = nrow(distinct(plotdata, comparison, population))
  
  ggsave(file.path(hpiDir, paste0("absolute_posteriority_", i, ".pdf")), post, width = 4 * min(3, npanels), height = 4 * ceiling(npanels / 3))
  
}

#Delta HPI plots
for( i in c("lineage", "broad")) {
  
  plotdata = crosshpi %>%
    filter(resolution == i)
  
  if(nrow(plotdata) == 0) next
  
  plotdelta = ggplot(plotdata,
                     aes(x = devstage,  y = delta, color = devstage)) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      color = "grey30") +
    geom_point(
      position = position_jitter(width = 0.05, height = 0),
      size = 2.5) +
    facet_wrap(
      ~comparison + population,
      ncol = 3) +
    scale_color_manual(
      values = c("embryo" = "#001158", "adult" = "#AD002A")) +
    labs(
      title = paste0("Positional HOX shifts - ", i),
      x = NULL,
      y = "Posteriority score delta") +
    theme_bw() +
    theme(
      legend.position = "none")
  
  npanels = nrow(distinct(plotdata, comparison, population))
  
  ggsave(file.path(hpiDir, paste0("delta_posteriority_", i, ".pdf")), plotdelta, width = 4 * min(3, npanels), height = 4 * ceiling(npanels / 3))
  
}

#Delta delta HPI calculation and plots
adulthpisum = crosshpi %>%
  filter(
    devstage == "adult") %>%
  group_by(
    resolution, population, comparison) %>%
  summarise(
    adultdel = mean(delta),
    adultsd = sd(delta),
    npairs = n(),
    .groups = "drop")

embryohpisum = crosshpi %>%
  filter(
    devstage == "embryo") %>%
  dplyr::select(
    resolution,
    population,
    comparison,
    embryodel = delta)

deltahpi = inner_join(
  adulthpisum, 
  embryohpisum,
  by = c("resolution", "population", "comparison")) %>%
  mutate(
    deltaDelta = adultdel - embryodel)

print(deltahpi, n = Inf)
saveRDS(deltahpi, file.path(objDir, "crossstage_deltaHPI.rds"))
write.xlsx(deltahpi, file.path(hpiDir, "delta_delta_HPI.xlsx"))



for(i in c("tissue", "lineage", "broad")) {
  
  dddata = deltahpi %>%
    filter(
      resolution == i)
  
  if(nrow(dddata) == 0) next
  
  ddplot = ggplot(dddata,
                  aes(x = deltaDelta, y = population)) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "grey30") +
    geom_point(
      size = 2.5,
      color = "#AD002A") +
    facet_wrap(
      ~comparison,
      scales = "free_y") +
    labs(
      title = paste0("Developmental change in HOX posteriority - ", i),
      x = "Adult mean delta HPI - embryo delta HPI",
      y = NULL) +
    theme_bw()
  
  ggsave(file.path(hpiDir, paste0("delta_delta_posteriority_", i, ".pdf")), ddplot, width = 8, height = 8)
  
}



#Collinearity checks
colminpairs = 2
colmingenes = 10

collist = list()

for(i in c("tissue", "lineage", "broad")) {
  
  if(i == "tissue") {
    coldata = crosscol
    coldata$population = "Whole tissue"
  } else {
      coladult = readRDS(file.path(objDir, paste0("adult_collinearity_", i, ".rds")))
      colembryo = readRDS(file.path(objDir, paste0("embryo_collinearity_", i, ".rds")))
      coldata = bind_rows(coladult, colembryo)
    }
  
  coldata = coldata %>%
    mutate(
      resolution = i,
      devstage = factor(devstage, levels = c("embryo", "adult"))) %>%
    filter(
      comparison %in% c("Limb", "Skin"),
      nGenes >= colmingenes,
      is.finite(rho),
      is.finite(slope)) %>%
    group_by(
      population, comparison) %>%
    filter(
      sum(devstage == "adult") >= colminpairs,
      sum(devstage == "embryo") == 1) %>%
    ungroup()
  
  collist[[i]] = coldata
  
}

colcross = bind_rows(collist)

for(i in c("tissue", "lineage", "broad")) {
  
  data = colcross %>%
    filter(
      resolution == i)
  
  if(nrow(data) == 0) next
  
  for(m in c("rho", "slope")) {
    
    if(m == "rho") {
      xlabel = "Spearman rho"
    } else {
      xlabel = "log2FC slope per HOX paralog"
    }
    
    colplot = ggplot(data,
                     aes(x = .data[[m]], y = population, color = devstage)) +
      geom_vline(
        xintercept = 0,
        linetype = "dashed",
        color = "grey30") +
      geom_point(
        position = position_jitter(width = 0, height = 0.05),
        size = 2.5) +
      facet_wrap(
        ~comparison,
        scales = "free_y") +
      scale_color_manual(
        values = c("embryo" = "#001158", "adult" = "#AD002A")) +
      labs(
        title = paste0("Cross-stage HOX collinearity - ", i),
        x = xlabel,
        y = NULL,
        color = "Developmental stage") +
      theme_bw()
    
    if(m == "rho") {
      colplot = colplot +
        scale_x_continuous(
          limits = c(-1, 1),
          breaks = seq(-1, 1, by = 0.5))
    }
    
    ggsave(file.path(colDir, paste0(i, "_", m, "_collinearity.pdf")), colplot, width = 11, height = 6)
    
  }
  
}

#Summarizing collinearity metrics
adultcolsum = colcross %>%
  filter(
    devstage == "adult") %>%
  group_by(
    resolution, population, comparison) %>%
  summarise(
    adultrho = mean(rho),
    adultrhosd = sd(rho),
    adultslope = mean(slope),
    adultslopsd = sd(slope),
    adultngenes = mean(nGenes),
    nPairs = n(),
    .groups = "drop")

embryocolsum = colcross %>%
  filter(
    devstage == "embryo") %>%
  dplyr::select(
    resolution,
    population,
    comparison,
    embryorho = rho,
    embryoslope = slope,
    embryongenes = nGenes)

colsummary = inner_join(
  adultcolsum,
  embryocolsum,
  by = c("resolution", "population", "comparison")) %>%
  mutate(
    deltarho = adultrho - embryorho,
    deltaslope = adultslope - embryoslope)

saveRDS(colcross, file.path(objDir, "crossstage_collinearity.rds"))
saveRDS(colsummary, file.path(objDir, "crossstage_collinearity_summary.rds"))
write.xlsx(colsummary, file.path(colDir, "collinearity_summary.xlsx"))


#Plot conservation of HOX collinearity
for(i in c("tissue", "lineage", "broad")) {
  
  data = colsummary %>%
    filter(
      resolution == i)
  
  if(nrow(data) == 0) next
  
  for(m in c("rho", "slope")) {
    
    if(m == "rho") {
      metriclabel = "Spearman rho"
    } else {
      metriclabel = "Collinearity slope"
    }
    
    colscatter = ggplot(data,
                        aes(x = .data[[paste0("embryo", m)]], y = .data[[paste0("adult", m)]])) +
      geom_hline(
        yintercept = 0,
        linetype = "dashed",
        color = "grey30") +
      geom_vline(
        xintercept = 0,
        linetype = "dashed",
        color = "grey30") +
      geom_abline(
        intercept = 0,
        slope = 1,
        linetype = "dotted") +
      geom_point(
        size = 2.5,
        color = "#AD002A") +
      geom_text_repel(
        aes(label = population),
        size = 2.5,
        max.overlaps = Inf) +
      facet_wrap(
        ~comparison) +
      coord_equal() +
      labs(
        title = paste0("Conservation of HOX collinearity - ", i),
        x = paste0("Embryonic ", metriclabel),
        y = paste0("Adult ", metriclabel)) +
      theme_bw()
      
      if(m == "rho") {
        colscatter = colscatter +
          scale_x_continuous(limits = c(-1, 1)) +
          scale_y_continuous(limits = c(-1, 1))
        
      }
      
      ggsave(file.path(colDir, paste0("conservation_", i, "_", m, ".pdf")), colscatter, width = 8, height = 8)
    
  }
  
}

#HOX detection breadth
breadthlist = list()

adultref = readRDS(file.path(objDir, "adult_sample_aggregated.rds"))
embryoref = readRDS(file.path(objDir, "embryo_sample_aggregated.rds"))

adultHOXref = grep("^HOX[ABCD]([1-9]|1[0-3])$", rownames(adultref), value = TRUE)
embryoHOXref = grep("^HOX[ABCD]([1-9]|1[0-3])$", rownames(embryoref), value = TRUE)

stopifnot(setequal(adultHOXref, embryoHOXref))
nHOX = length(adultHOXref)
rm(adultref, embryoref)


for(i in c("tissue", "lineage", "broad")) {
  
  if(i == "tissue") {
    breadthdata = crosspost
    breadthdata$population = "Whole tissue"
  } else {
    adultbreadth = readRDS(file.path(objDir, paste0("adult_", i, "_posteriority.rds")))
    embryobreadth = readRDS(file.path(objDir, paste0("embryo_", i, "_posteriority.rds")))
    breadthdata = bind_rows(adultbreadth, embryobreadth)
  }
  
  breadthdata = breadthdata %>%
    mutate(
      resolution = i,
      comparison = case_when(
        tissue %in% c("Bicep", "Thigh", "EmbFore", "EmbHind") ~ "Limb",
        tissue %in% c("Neck", "LowBack", "EmbUpper", "EmbLower") ~ "Skin"),
      position = case_when(
        tissue %in% c("Bicep", "Neck", "EmbFore", "EmbUpper") ~ "Anterior",
        tissue %in% c("Thigh", "LowBack", "EmbHind", "EmbLower") ~ "Posterior"),
      devstage = factor(devstage, levels = c("embryo", "adult")),
      position = factor(position, levels = c("Anterior", "Posterior")),
      breadth = (detectedHOX / nHOX) * 100) %>%
    filter(
      !is.na(comparison),
      !is.na(detectedHOX)) %>%
    group_by(
      population, comparison, position) %>%
    filter(
      sum(devstage == "adult") >= 2,
      sum(devstage == "embryo") == 1) %>%
    ungroup()
  
  breadthlist[[i]] = breadthdata
  
}

crossbreadth = bind_rows(breadthlist)

#Also plot breadth and save breadth summary, plot not as informative but quicker overview than large table
for(i in c("tissue", "lineage", "broad")) {
  
  plotdata = crossbreadth %>%
    filter(
      resolution == i)
  
  if(nrow(plotdata) == 0) next
  
  breadthplot = ggplot(plotdata,
                       aes(x = breadth, y = population, color = devstage)) +
    geom_point(
      position = position_jitter(width = 0, height = 0.05),
      size = 2.5) +
    facet_grid(
      comparison ~ position) +
    scale_x_continuous(
      limits = c(0, 100),
      breaks = seq(0, 100, by = 25)) +
    scale_color_manual(
      values = c("embryo" = "#001158", "adult" = "#AD002A")) +
    labs(
      title = paste0("HOX detection breadth - ", i),
      x = "Detected HOX genes (%)",
      y = NULL,
      color = "Developmental stage") +
    theme_bw()
  
  ggsave(file.path(breDir, paste0("detection_breadth_", i, ".pdf")), breadthplot, width = 8, height = 8)
  
}

adultbreadthsum = crossbreadth %>%
  filter(
    devstage == "adult") %>%
  group_by(
    resolution, population, comparison, position) %>%
  summarise(
    adultDetected = mean(detectedHOX),
    adultBreadth = mean(breadth),
    adultBreadthSD = sd(breadth),
    nSamples = n(),
    .groups = "drop")

embryobreadthsum = crossbreadth %>%
  filter(
    devstage == "embryo") %>%
  dplyr::select(
    resolution,
    population,
    comparison,
    position,
    embryoDetected = detectedHOX,
    embryoBreadth = breadth)

breadthsum = inner_join(
    adultbreadthsum,
    embryobreadthsum,
    by = c("resolution", "population", "comparison", "position")) %>%
  mutate(
    deltaBreadth = adultBreadth - embryoBreadth)

saveRDS(crossbreadth, file.path(objDir, "crossstage_detection_breadth.rds"))
saveRDS(breadthsum, file.path(objDir, "crossstage_detection_breadth_summary.rds"))
write.xlsx(breadthsum, file.path(breDir, "detection_breadth_summary.xlsx"))


###Setting up integrated cross stage analysis
intkeys = c("resolution", "population", "comparison")

#Restructuring all objects containing metrics of interest
intcon = concordance %>%
  pivot_wider(
    id_cols = all_of(intkeys),
    names_from = geneset,
    values_from = c(rho, pearson, agreement, slope, adultmagnitude, embryomagnitude, nPairs, nGenes), 
    names_glue = "{geneset}_{.value}")

inthpi = deltahpi %>%
  dplyr::rename(
    HPI_adultdelta = adultdel,
    HPI_adultsd = adultsd,
    HPI_embryodelta = embryodel,
    HPI_nPairs = npairs,
    HPI_deltadelta = deltaDelta)

intcol = colsummary %>%
  dplyr::rename(
    COL_adultrho = adultrho,
    COL_adultrhosd = adultrhosd,
    COL_adultslope = adultslope,
    COL_adultslopesd = adultslopsd,
    COL_adultngenes = adultngenes,
    COL_embryorho = embryorho,
    COL_embryoslope = embryoslope,
    COL_embryongenes = embryongenes,
    COL_nPairs = nPairs,
    COL_deltarho = deltarho,
    COL_deltaslope = deltaslope)

intbreadth = breadthsum %>%
  pivot_wider(
    id_cols = all_of(intkeys),
    names_from = position,
    values_from = c(adultDetected, adultBreadth, adultBreadthSD, embryoDetected, embryoBreadth, deltaBreadth, nSamples),
    names_glue = "BREADTH_{position}_{.value}")

#Check for duplicated identifiers
for(tab in list(intcon, inthpi, intcol, intbreadth)) {
  
  stopifnot(!anyDuplicated(tab[, intkeys]))
  
}

#Combine metrics, check coverage, save
integrated = intcon %>%
  full_join(inthpi, by = intkeys) %>%
  full_join(intcol, by = intkeys) %>%
  full_join(intbreadth, by = intkeys) %>%
  arrange(resolution, comparison, population)

integrated %>%
  dplyr::count(resolution, comparison)


saveRDS(integrated, file.path(objDir, "crossstage_integrated.rds"))
write.xlsx(list(
  All = integrated, 
  Tissue = integrated %>% filter(resolution == "tissue"),
  Lineage = integrated %>% filter(resolution == "lineage"),
  Broad = integrated %>% filter(resolution == "broad")), 
  file.path(intDir, "integrated_summary.xlsx"))


#Specify metrics for heatmap
intmetrics = list(
  
  Correlation = c(
    HOX_rho = "HOX concordance",
    SPGs_rho = "SPG concordance",
    SPGs_noHOX_rho = "Non-HOX SPG concordance",
    COL_embryorho = "Embryo collinearity",
    COL_adultrho = "Adult collinearity"),
  
  Agreement = c(
    HOX_agreement = "HOX agreement",
    SPGs_agreement = "SPG agreement",
    SPGs_noHOX_agreement = "Non-HOX SPG agreement"),
  
  Magnitude = c(
    HOX_embryomagnitude = "Embryo HOX",
    HOX_adultmagnitude = "Adult HOX",
    SPGs_embryomagnitude = "Embryo SPGs",
    SPGs_adultmagnitude = "Adult SPGs",
    SPGs_noHOX_embryomagnitude = "Embryo non-HOX SPGs",
    SPGs_noHOX_adultmagnitude = "Adult non-HOX SPGs"),
  
  Posteriority = c(
    HPI_embryodelta = "Embryo HPI delta",
    HPI_adultdelta = "Adult HPI delta",
    HPI_deltadelta = "Delta delta HPI"),
  
  Slope = c(
    COL_embryoslope = "Embryo collinearity slope",
    COL_adultslope = "Adult collinearity slope",
    COL_deltaslope = "Change in slope"),
  
  Breadth = c(
    BREADTH_Anterior_embryoBreadth = "Embryo anterior",
    BREADTH_Anterior_adultBreadth = "Adult anterior",
    BREADTH_Posterior_embryoBreadth = "Embryo posterior",
    BREADTH_Posterior_adultBreadth = "Adult posterior")
  
)

#Plotting and saving heatmaps
for(i in c("lineage", "broad")) {
  
  for(c in c("Limb", "Skin")) {
    
    plotdata = integrated %>%
      filter(
        resolution == i,
        comparison == c)
    
    if(nrow(plotdata) == 0) next
    intplots = list()
    
    
    for(m in names(intmetrics)) {
      
      metrics = intmetrics[[m]]
      metrics = metrics[names(metrics) %in% colnames(integrated)]
      if(length(metrics) == 0) next
      
      #Specify data
      heatdata = plotdata %>%
        dplyr::select(
          population, all_of(names(metrics))) %>%
        pivot_longer(
          cols = -population,
          names_to = "metric",
          values_to = "value") %>%
        mutate(
          metric = factor(metric, 
                          levels = rev(names(metrics)), 
                          labels = rev(unname(metrics))),
          population = factor(population,
                              levels = sort(unique(plotdata$population))))
      
      #Plot
      intheat = ggplot(heatdata,
                       aes(x = population, y = metric, fill = value)) +
        geom_tile(
          color = "white") +
        geom_text(
          aes(label = ifelse(is.na(value), "", round(value, 2))),
          size = 2.5) +
        labs(
          title = m,
          x = NULL,
          y = NULL) +
        theme_bw() +
        theme(
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          panel.grid = element_blank(),
          plot.title = element_text(size = 11)
        )
      
      #Customize plot based on metric
      if(m == "Correlation") {
        intheat = intheat +
          scale_fill_gradient2(
            low = "#001158",
            mid = "white",
            high = "#AD002A",
            midpoint = 0,
            limits = c(-1, 1),
            na.value = "grey80",
            name = "Rho"
          )
      } else if(m == "Agreement") {
        intheat = intheat +
          scale_fill_gradient2(
            low = "#001158",
            mid = "white",
            high = "#AD002A",
            midpoint = 50,
            limits = c(0, 100),
            na.value = "grey80",
            name = "%"
            )
      } else if(m == "Breadth") {
        intheat = intheat +
          scale_fill_gradient2(
            low = "#001158",
            mid = "white",
            high = "#AD002A",
            limits = c(0, 100),
            na.value = "grey80",
            name = "%"
          )
      } else {
        maxval = max(abs(unlist(integrated[ , names(metrics)])), na.rm = TRUE)
        if(!is.finite(maxval) || maxval == 0) maxval = 1
        
        if(m == "Magnitude") {
          intheat = intheat +
            scale_fill_gradient2(
              low = "#001158",
              mid = "white",
              high = "#AD002A",
              limits = c(0, maxval),
              na.value = "grey80",
              name = "log2FC"
            )
        } else {
          intheat = intheat +
            scale_fill_gradient2(
              low = "#001158",
              mid = "white",
              high = "#AD002A",
              midpoint = 0,
              limits = c(-maxval, maxval),
              na.value = "grey80",
              name = m
            )
        }
        
      }
      
      intplots[[m]] = intheat
      
    }
    
    if(length(intplots) == 0) next
    
    last = length(intplots)
    intplots[[last]] = intplots[[last]] +
      theme(axis.text.x = element_text(angle = 25, hjust = 1))
    
    #Combine panels
    intplot = wrap_plots(
      intplots,
      ncol = 1,
      heights = sapply(names(intplots), function(m) {
        length(intmetrics[[m]]) + 1
      })
    ) +
      plot_annotation(
        title = paste0("Integrated positional conservation - ", i, " ", c))
    
    ggsave(file.path(intDir, paste0("integrated_", i, "_", c, ".pdf")), intplot, width = max(9, nrow(plotdata) * 1.3 + 4 ), height = 18)
    
  }
  
}





###Analyses to determine potential key cell types in driving adherence to embryonic spatial collinearity
# - Due to previously excluding cell populations with few cells or an Unassigned cell type, contribution cannot reliably be calculated with the present objects, need to calculate separately
contriblist = list()

for(stage in c("embryo", "adult")) {
  
  #Whole tissue posteriority data
  tisdata = readRDS(file.path(objDir, paste0(stage, "_posteriority.rds")))
  
  tisdata = tisdata %>%
    transmute(
      sample,
      tissue,
      individual,
      devstage,
      tissueHOX = totalHOX,
      tissueHPI = posteriority,
      tissueWeighted = ifelse(totalHOX == 0, 0, totalHOX * posteriority))
  
  for( i in c("celltype", "lineage", "broad")) {
    
    #Population specific posteriority data
    popdata = readRDS(file.path(objDir, paste0(stage, "_", i, "_posteriority.rds")))
    
    popdata = popdata %>%
      mutate(
        weightedHOX = ifelse(totalHOX == 0, 0, totalHOX * posteriority))
    
    #Calculate counts excluded from population pseudobulks
    included = popdata %>%
      group_by(
        sample) %>%
      summarise(
        includedHOX = sum(totalHOX),
        includedWeighted = sum(weightedHOX),
        .groups = "drop")
    
    excluded = tisdata %>%
      left_join(
        included, 
        by = "sample") %>%
      mutate(
        includedHOX = replace_na(includedHOX, 0),
        includedWeighted = replace_na(includedWeighted, 0),
        totalHOX = tissueHOX - includedHOX,
        weightedHOX = tissueWeighted - includedWeighted)
    
    #Failsafe
    stopifnot(all(excluded$totalHOX >= -1e-6))
    stopifnot(all(excluded$weightedHOX >= -1e-6))
    
    excluded = excluded %>%
      mutate(
        totalHOX = pmax(totalHOX, 0),
        weightedHOX = pmax(weightedHOX, 0),
        posteriority = ifelse(totalHOX > 0, weightedHOX / totalHOX, NA_real_),
        population = "Excluded / unassigned",
        resolution = i) %>%
      dplyr::select(
        sample, tissue, individual, devstage, resolution, population, totalHOX, weightedHOX, posteriority)
    
    #Combine included and excluded populations
    contribdata = popdata %>%
      dplyr::select(
        sample, tissue, individual, devstage, resolution, population, totalHOX, weightedHOX, posteriority) %>%
      bind_rows(
        excluded) %>%
      left_join(
        tisdata %>% dplyr::select(sample, tissueHOX, tissueHPI),
        by = "sample") %>%
      mutate(
        HOXshare = ifelse(tissueHOX > 0, totalHOX / tissueHOX, NA_real_),
        HOXpct = HOXshare * 100,
        HPIcontrib = ifelse(tissueHOX > 0, weightedHOX / tissueHOX, NA_real_))
    
    contriblist[[paste(stage, i, sep = "_")]] = contribdata
    
  }
  
}

contribution = bind_rows(contriblist)

#Check
contribcheck = contribution %>%
  filter(
    tissueHOX > 0) %>%
  group_by(
    devstage, resolution, sample) %>%
  summarise(
    totalShare = sum(HOXshare),
    reconstructedHPI = sum(HPIcontrib),
    originalHPI = dplyr::first(tissueHPI),
    difference = reconstructedHPI - originalHPI,
    .groups = "drop")

message(contribcheck, n = Inf)
stopifnot(all(abs(contribcheck$totalShare - 1) < 1e-6),
          all(abs(contribcheck$difference) < 1e-6))


#Anatomical comparisons
contribution = contribution %>%
  mutate(
    comparison = case_when(
      tissue %in% c("Bicep", "Thigh", "EmbFore", "EmbHind") ~ "Limb",
      tissue %in% c("Neck", "LowBack", "EmbUpper", "EmbLower") ~ "Skin"),
    position = case_when(
      tissue %in% c("Neck", "Bicep", "EmbUpper", "EmbFore") ~ "Anterior",
      tissue %in% c("LowBack", "Thigh", "EmbLower", "EmbHind") ~ "Posterior"),
    position = factor(position, levels = c("Anterior", "Posterior")),
    devstage = factor(devstage, levels = c("embryo", "adult")))

contribution$populationLabel = as.character(contribution$population)

for(stage in c("adult", "embryo")) {
  
  anno = parms[[paste0(stage, "_annotation")]]
  annLookup = setNames(
    sapply(anno, function(x) x$name),
    sub("^clus", "", names(anno)))
  idx = contribution$devstage == stage &
    contribution$resolution == "celltype" &
    contribution$population %in% names(annLookup)
  contribution$populationLabel[idx] = paste(
    contribution$population[idx], annLookup[as.character(contribution$population[idx])]
  )
  
}

popLabels = unique(contribution$populationLabel)
numericlabels = popLabels[grepl("^[0-9]+ ", popLabels)]
otherlabels = popLabels[!grepl("^[0-9]+ ", popLabels)]
contribution$populationLabel = factor(contribution$populationLabel, levels = c(
  numericlabels[order(as.numeric(sub(" .*", "", numericlabels)))], 
  sort(setdiff(otherlabels, "Excluded / unassigned")), "Excluded / unassigned"
))


for(i in c("celltype", "lineage", "broad")) {
  
  for(c in c("Limb", "Skin")) {
    
    plotdata = contribution %>%
      filter(
        resolution == i,
        comparison == c,
        tissueHOX > 0)
    
    if(nrow(plotdata) == 0) next
    
    contribplot = ggplot(plotdata,
                         aes(x = sample, y = HOXpct, fill = populationLabel)) +
      geom_col(
        width = 0.8) +
      facet_grid(
        . ~ position + devstage,
        scales = "free_x",
        space = "free_x") +
      scale_y_continuous(
        breaks = seq(0, 100, by = 25)) +
      coord_cartesian(
        ylim = c(0,100)) +
      scale_fill_manual(
        values = c(
          "#00468B", "#B8D24D", "#FD0000", "#5B4232",
          "#76C8DC", "#792244", "#FAB158", "#0A7C2E", "#5C298F",
          "#DEB8A1", "#0099B4", "#E67E74", "#5377A7", "#42C1BB",
          "#AD002A", "#EDE447", "#6C6DA4", "#28AA6C", "#FDAF91",
          "#3B81AB", "#AE8691", "#76D1B1", "#925E9F", "#FF7777",
          "#4C4E4E", "#759EDD", "#CE9573", "#0F8074", "#AD556B",
          "#B09F91", "pink", "black", "violet"
        )) +
      labs(
        title = paste0("Relative HOX contribution for ", i, " - ", c),
        x = NULL,
        y = "Contribution to total HOX counts (%)",
        fill = "Population") + 
      theme_bw() +
      theme(
        axis.text.x = element_text(angle = 25, hjust = 1)) 
    
    ggsave(file.path(contriDir, paste0(i, "_", c, "_HOX_contribution.pdf")), contribplot, width = 10, height = 8)
    
    
  }
  
}


#Getting contribution deltas
deltacontriblist = list()

for(stage in c("embryo", "adult")) {
  
  pairs = crossdelta %>%
    filter(
      devstage == stage,
      comparison %in% c("Limb", "Skin"),
      is.finite(delta))
  
  for(i in c("celltype", "lineage", "broad")) {
    
    popdata = contribution %>%
      filter(
        devstage == stage,
        resolution == i)
    
    for(j in seq_len(nrow(pairs))) {
      
      ant = popdata %>%
        filter(
          sample == pairs$sample.ant[j]) %>%
        dplyr::select(
          population,
          populationLabel,
          contrib.ant = HPIcontrib,
          share.ant = HOXshare)
      
      post = popdata %>%
        filter(
          sample == pairs$sample.post[j]) %>%
        dplyr::select(
          population,
          populationLabel,
          contrib.post = HPIcontrib,
          share.post = HOXshare)
      
      if(nrow(ant) == 0 || nrow(post) == 0) next
      if(anyNA(ant$contrib.ant) || anyNA(post$contrib.post)) next
      stopifnot(!anyDuplicated(ant$population), !anyDuplicated(post$population))
      
      deltacontrib = full_join(
          ant,
          post,
          by = c("population", "populationLabel")) %>%
        mutate(
          contrib.ant = replace_na(contrib.ant, 0),
          contrib.post = replace_na(contrib.post, 0),
          share.ant = replace_na(share.ant, 0),
          share.post = replace_na(share.post, 0),
          deltaCont = contrib.post - contrib.ant,
          deltaShare = (share.post - share.ant) * 100,
          devstage = stage,
          resolution = i,
          comparison = pairs$comparison[j],
          sample.ant = pairs$sample.ant[j],
          sample.post = pairs$sample.post[j],
          tissueDelta = pairs$delta[j])
      deltacontriblist[[length(deltacontriblist) + 1]] = deltacontrib
      
      
    }
    
  }
  
}

deltacontribution = bind_rows(deltacontriblist)

#Check that this worked as intended, stop it if not
deltacontribcheck = deltacontribution %>%
  group_by(
    devstage, resolution, comparison, sample.ant, sample.post) %>%
  summarise(
    reconstructedDelta = sum(deltaCont),
    originalDelta = dplyr::first(tissueDelta),
    difference = reconstructedDelta - originalDelta,
    .groups = "drop")
print(deltacontribcheck, n = Inf)
stopifnot(all(abs(deltacontribcheck$difference) < 1e-6))

#Save everything
saveRDS(contribution, file.path(objDir, "crossstage_population_contribution.rds"))
saveRDS(deltacontribution, file.path(objDir, "crossstage_deltaHPI_contribution.rds"))
write.xlsx(list(
  HOX_contribution = contribution,
  DeltaHPI_contribution = deltacontribution,
  HPI_validation = contribcheck,
  DeltaHPI_validation = deltacontribcheck),
  file.path(contriDir, "population_contribution.xlsx"))

#Plot contribution deltas
for(i in c("celltype", "lineage", "broad")) {
  
  plotdata = deltacontribution %>%
    filter(
      resolution == i) %>%
    mutate(
      devstage = factor(devstage, levels = c("embryo", "adult")),
      populationLabel = factor(populationLabel, levels = rev(levels(contribution$populationLabel))))
  
  if(nrow(plotdata) == 0) next
  
  delconplot = ggplot(plotdata,
                      aes(x = deltaCont, y = populationLabel, color = devstage)) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "grey30") +
    geom_point(
      position = position_jitter(width = 0, height = 0.15),
      size = 2.5) +
    scale_color_manual(
      values = c("embryo" = "#001158", "adult" = "#AD002A")) +
    labs(
      title = paste0("Population contributions to positional HPI - ", i),
      x = "Contribution to positional HPI difference",
      y = NULL,
      color = "Developmental stage") +
    theme_bw()
  
  if(i == "celltype") {
    delconplot = delconplot +
      facet_wrap(
        ~devstage + comparison,
        scales = "free_y",
        ncol = 2)
  } else {
    delconplot = delconplot +
      facet_wrap(
        ~comparison,
        scales = "free_y")
  }
  
  ggsave(file.path(contriDir, paste0(i, "_deltaHPI_contribution.pdf")), delconplot, width = 8, height = 8)
  
}



###Leave one population out (LOPO) comparisons
#Calculate LOPO HPIs
tisHPI = contribution %>%
  dplyr::select(
    devstage, sample, tissueHPI) %>%
  distinct()

lopohpi = deltacontribution %>%
  left_join(
    tisHPI %>% dplyr::rename(sample.ant = sample, HPI.ant = tissueHPI),
    by = c("devstage", "sample.ant")) %>%
  left_join(
    tisHPI %>% dplyr::rename(sample.post = sample, HPI.post = tissueHPI),
    by = c("devstage", "sample.post")) %>%
  mutate(
    remaining.ant = 1 - share.ant,
    remaining.post = 1 - share.post,
    HPI.ant.LOPO = ifelse(
      remaining.ant > 1e-10,
      (HPI.ant - contrib.ant) / remaining.ant,
      NA_real_),
    HPI.post.LOPO = ifelse(
      remaining.post > 1e-10,
      (HPI.post - contrib.post) / remaining.post,
      NA_real_),
    delta.LOPO = HPI.post.LOPO - HPI.ant.LOPO,
    LOPOeffect = tissueDelta - delta.LOPO)


#Checks (allowing a 1e-6 margin)
stopifnot(
  all(is.finite(lopohpi$HPI.ant)),
  all(is.finite(lopohpi$HPI.post)),
  all(abs(lopohpi$HPI.post - lopohpi$HPI.ant - lopohpi$tissueDelta) < 1e-6))

for(v in c("HPI.ant.LOPO", "HPI.post.LOPO")) {
  
  vals = lopohpi[[v]]
  vals = vals[is.finite(vals)]
  stopifnot(
    all(vals >= 1 - 1e-6),
    all(vals <= 13 + 1e-6))
  
}

lopohpi %>% #Should return a 0 row tibble
  filter(
    !is.finite(delta.LOPO)) %>%
  dplyr::select(
    devstage, resolution, comparison, populationLabel, sample.ant, sample.post, remaining.ant, remaining.post)


#Plot LOPO effects on HPI
for(i in c("celltype", "lineage", "broad")) {
  
  plotdata = lopohpi %>%
    filter(
      resolution == i,
      is.finite(LOPOeffect)) %>%
    mutate(
      devstage = factor(devstage, levels = c("embryo", "adult")),
      populationLabel = factor(populationLabel, levels = rev(levels(contribution$populationLabel))))
  
  if(nrow(plotdata) == 0) next
  
  lopoplot = ggplot(plotdata,
                      aes(x = LOPOeffect, y = populationLabel, color = devstage)) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "grey30") +
    geom_point(
      position = position_jitter(width = 0, height = 0.15),
      size = 2.5) +
    scale_color_manual(
      values = c("embryo" = "#001158", "adult" = "#AD002A")) +
    labs(
      title = paste0("LOPO positional HPI - ", i),
      x = "Original delta HPI - LOPO delta HPI",
      y = NULL,
      color = "Developmental stage") +
    theme_bw()
  
  if(i == "celltype") {
    lopoplot = lopoplot +
      facet_wrap(
        ~devstage + comparison,
        scales = "free_y",
        ncol = 2)
  } else {
    lopoplot = lopoplot +
      facet_wrap(
        ~comparison,
        scales = "free_y")
  }
  
  ggsave(file.path(lopoDir, paste0(i, "_LOPO_HPI.pdf")), lopoplot, width = 8, height = 8)
  
}

#Saving objects
saveRDS(lopohpi, file.path(objDir, "crossstage_LOPO_HPI.rds"))
write.xlsx(lopohpi, file.path(lopoDir, "LOPO_HPI.xlsx"))


###Further working towards defining cell populations disproportionately contributing to HPI differences between anatomical positions

#Define a more exact sample removing function instead of quickly calculating LOPO HPI shares
removePopulation = function(tisbulk, popbulk, popmeta, samp, pop) {
  
  original = as.numeric(tisbulk[, samp])
  names(original) = rownames(tisbulk)
  
  if(pop == "Excluded / unassigned") {
    groups = popmeta$group[popmeta$sample == samp]
    remaining = Matrix::rowSums(popbulk[, groups, drop = FALSE])
  } else {
    groups = popmeta$group[popmeta$sample == samp & popmeta$population == pop]
    stopifnot(length(groups) <= 1)
    if(length(groups) == 0) {
      remaining = original
    } else {
      remaining = original - as.numeric(popbulk[, groups])
    }
  }
  
  #Ensure no negative counts after subtraction
  stopifnot(
    all(remaining >= -1e-6), 
    all(remaining <= original + 1e-6))
  remaining = pmax(remaining, 0)
  names(remaining) = rownames(tisbulk)
  
  return(remaining)
  
}

#Get population removal fold changes
lopoFClist = list()
lopoCountCheckList = list()

for(stage in c("embryo", "adult")) {
  
  message("LOPO count subtraction: ", stage)
  
  tisbulk = readRDS(file.path(objDir, paste0(stage, "_sample_aggregated.rds"))) #Get original tis level aggregated counts
  hox = rownames(tisbulk)[grepl("^HOX[ABCD]([1-9]|1[0-3])$", rownames(tisbulk))]
  keepgenes = intersect(rownames(tisbulk), union(spgs, hox))
  paralog = as.numeric(sub("^HOX[A-D]", "", hox))
  
  for(i in c("celltype", "lineage", "broad")) {
    
    message(">>> Currently processing ", i)
    
    popbulk = readRDS(file.path(objDir, paste0(stage, "_", i, "_aggregated.rds")))
    popmeta = readRDS(file.path(objDir, paste0(stage, "_", i, "_metadata.rds")))
    
    #Check that tis and pop matrices are aligned
    stopifnot(
      !anyDuplicated(rownames(tisbulk)),
      !anyDuplicated(rownames(popbulk)),
      setequal(rownames(tisbulk), rownames(popbulk)),
      identical(colnames(popbulk), popmeta$group))
    
    popbulk = popbulk[rownames(tisbulk), , drop = FALSE]
    
    #Get comparisons from existing lopohpi
    loposub = lopohpi %>%
      filter(
        devstage == stage,
        resolution == i)
    
    for(j in seq_len(nrow(loposub))) {
      
      ant = loposub$sample.ant[j]
      post = loposub$sample.post[j]
      pop = as.character(loposub$population[j])
      
      stopifnot(
        ant %in% colnames(tisbulk),
        post %in% colnames(tisbulk))
      
      #Remove pops in both locations
      antcounts = removePopulation(tisbulk, popbulk, popmeta, ant, pop)
      postcounts = removePopulation(tisbulk, popbulk, popmeta, post, pop)
      
      #Remaining library/HOX sizes/counts
      antlib = sum(antcounts)
      postlib = sum(postcounts)
      anthox = sum(antcounts[hox])
      posthox = sum(postcounts[hox])
      
      #Calculate HPI separately as validation
      anthpi = if(anthox > 0) {
        sum(antcounts[hox] * paralog) / anthox
      } else {
        NA_real_
      }
      
      posthpi = if(posthox > 0) {
        sum(postcounts[hox] * paralog) / posthox
      } else {
        NA_real_
      }
      
      #Store validation
      lopoCountCheckList[[length(lopoCountCheckList) + 1]] = data.frame(
        devstage = stage,
        resolution = i,
        population = pop,
        populationLabel = loposub$populationLabel[j],
        comparison = loposub$comparison[j],
        sample.ant = ant,
        sample.post = post,
        library.ant = antlib,
        library.post = postlib,
        libraryFraction.ant = antlib / (sum(tisbulk[, ant])),
        libraryFraction.post = postlib / sum(tisbulk[, post]),
        HOX.ant = anthox,
        HOX.post = posthox,
        HPI.ant = anthpi,
        HPI.post = posthpi,
        deltahpi = posthpi - anthpi,
        expectedHPI.ant = loposub$HPI.ant.LOPO[j],
        expectedHPI.post = loposub$HPI.post.LOPO[j],
        expectedDelta = loposub$delta.LOPO[j])
      
      #Skip comparisons with no remaining expression
      if(antlib == 0 || postlib == 0) next
      
      #Recalculate CPM using full remaining library 
      antcpm = antcounts[keepgenes] / antlib * 1e6
      postcpm = postcounts[keepgenes] / postlib * 1e6
      
      #Recalculate CPM for identical genes
      origantcpm = as.numeric(tisbulk[keepgenes, ant]) / sum(tisbulk[, ant]) * 1e6
      origpostcpm = as.numeric(tisbulk[keepgenes, post]) / sum(tisbulk[, post]) * 1e6
      
      #Store original and LOPO FCs
      lopoFClist[[length(lopoFClist) + 1]] = data.frame(
        gene = keepgenes,
        devstage = stage,
        resolution = i,
        population = pop,
        populationLabel = loposub$populationLabel[j],
        comparison = loposub$comparison[j],
        sample.ant = ant,
        sample.post = post,
        CPM.ant.original = origantcpm,
        CPM.post.original = origpostcpm,
        CPM.ant = as.numeric(antcpm),
        CPM.post = as.numeric(postcpm),
        log2FC.original = log2((origpostcpm + 1) / (origantcpm + 1)),
        log2FC = log2((postcpm + 1) / (antcpm + 1)),
        row.names = NULL)
      
    }
    
  }
  
}

lopoFC = bind_rows(lopoFClist)
lopoCountCheck = bind_rows(lopoCountCheckList)


##Validate against previous LOPO HPI
lopoCountCheck = lopoCountCheck %>%
  mutate(
    difference.ant = HPI.ant - expectedHPI.ant,
    difference.post = HPI.post - expectedHPI.post,
    difference.delta = deltahpi - expectedDelta)

#Check that missing values match
stopifnot(
  all(is.na(lopoCountCheck$HPI.ant) == is.na(lopoCountCheck$expectedHPI.ant)),
  all(is.na(lopoCountCheck$HPI.post) == is.na(lopoCountCheck$expectedHPI.post)))

#Check agreement between calculation methods
stopifnot(
  all(abs(lopoCountCheck$difference.ant) < 1e-6, na.rm = TRUE),
  all(abs(lopoCountCheck$difference.post) < 1e-6, na.rm = TRUE),
  all(abs(lopoCountCheck$difference.delta) < 1e-6, na.rm = TRUE))

#Check max difference (ideally close to 0)
lopoCountCheck %>%
  summarise(
    maxDifference.ant = max(abs(difference.ant), na.rm = TRUE),
    maxDifference.post = max(abs(difference.post), na.rm = TRUE),
    maxDifference.delta = max(abs(difference.delta), na.rm = TRUE))

#Check where removal leaves no remaining expression (ideally 0)
lopoCountCheck %>%
  filter(
    library.ant == 0 | library.post == 0 | HOX.ant == 0 | HOX.post == 0)

#Check where a large section of the library was removed (ideally 0)
lopoCountCheck %>%
  filter(
    libraryFraction.ant < 0.1 | libraryFraction.post < 0.1)


#Save everything
saveRDS(lopoFC, file.path(objDir, "crossstage_LOPO_geneFC.rds"))
saveRDS(lopoCountCheck, file.path(objDir, "crossstage_LOPO_countcheck.rds"))
write.xlsx(lopoCountCheck, file.path(lopoDir, "LOPO_count_validation.xlsx"))


#LOPO collinearity assessment
lopocol = lopoFC %>%
  filter(
    grepl("^HOX[ABCD]([1-9]|1[0-3])$", gene),
    CPM.ant.original > 0 | CPM.post.original > 0,
    is.finite(log2FC.original),
    is.finite(log2FC)) %>%
  mutate(
    paralog = as.numeric(sub("^HOX[A-D]", "", gene))) %>%
  group_by(
    devstage, resolution, population, populationLabel, comparison, sample.ant, sample.post) %>%
  filter(
    n() >= colmingenes) %>%
  summarise(
    nGenes = n(),
    nDetected.LOPO = sum(CPM.ant > 0 | CPM.post > 0),
    rho.original = if(n_distinct(paralog) > 1 && n_distinct(log2FC.original) > 1) {
      cor(paralog, log2FC.original, method = "spearman")} else {NA_real_},
    rho.LOPO = if(n_distinct(paralog) > 1 && n_distinct(log2FC) > 1) {
      cor(paralog, log2FC, method = "spearman")} else {NA_real_},
    slope.original = if(n_distinct(paralog) > 1) {
      unname(coef(lm(log2FC.original ~ paralog))[2])} else {NA_real_},
    slope.LOPO = if(n_distinct(paralog) > 1) {
      unname(coef(lm(log2FC ~ paralog))[2])} else {NA_real_},
    .groups = "drop") %>%
  mutate(
    LOPOrho = rho.original - rho.LOPO,
    LOPOslope = slope.original - slope.LOPO,
    lostGenes = nGenes, nDetected.LOPO)

lopocolcheck = lopocol %>% #Check that collinearity values are equal for each comparison
  group_by(
    devstage, comparison, sample.ant, sample.post) %>%
  summarise(
    nRho = n_distinct(rho.original),
    nSlope = n_distinct(slope.original),
    nGenesets = n_distinct(nGenes),
    .groups = "drop")

stopifnot(
  all(lopocolcheck$nRho == 1),
  all(lopocolcheck$nSlope == 1),
  all(lopocolcheck$nGenesets == 1))

lopocol %>% #Ideally this is 0
  filter(
    nDetected.LOPO < colmingenes |
      !is.finite(LOPOrho) |
      !is.finite(LOPOslope)) %>%
      print(n = Inf)

#Plot
for(i in c("celltype", "lineage", "broad")) {
  
  for(m in c("LOPOrho", "LOPOslope")) {
    
    plotdata = lopocol %>%
      filter(
        resolution == i,
        is.finite(.data[[m]])) %>%
      mutate(
        devstage = factor(devstage, levels = c("embryo", "adult")),
        populationLabel = factor(populationLabel, levels = rev(levels(contribution$populationLabel))))
    
    if(nrow(plotdata) == 0) next
    
    metriclabel = if(m == "LOPOrho") {
      "Spearman rho"} else {
        "Collinearity slope"}
    
    lopocolplot = ggplot(plotdata,
                         aes(x = .data[[m]], y = populationLabel, color = devstage)) +
      geom_vline(
        xintercept = 0,
        linetype = "dashed",
        color = "grey30") +
      geom_point(
        position = position_jitter(width = 0, height = 0.1),
        size = 2.5) +
      scale_color_manual(
        values = c("embryo" = "#001158", "adult" = "#AD002A")) +
      labs(
        title = paste0("LOPO collinearity - ", metriclabel, " - ", i),
        x = paste0("Original ", metriclabel, " - LOPO ", metriclabel),
        y = NULL,
        color = "Developmental stage") +
      theme_bw()
    
    if(i == "celltype") {
      lopocolplot = lopocolplot +
        facet_wrap(
          ~devstage + comparison,
          scales = "free_y",
          ncol = 2)} else {
            lopocolplot = lopocolplot +
              facet_wrap(
                ~comparison,
                scales = "free_y")}
    
    ggsave(file.path(lopoDir, paste0(i, "_", m, ".pdf")), lopocolplot, width = 8, height = 8)
    
  }
  
}

#Save it
saveRDS(lopocol, file.path(objDir, "crossstage_LOPO_collinearity.rds"))
write.xlsx(lopocol, file.path(lopoDir, "LOPO_collinearity.xlsx"))



#LOPO concordanxe
lopoconlist = list()

for(i in c("lineage", "broad")) {
  
  for(c in c("Limb", "Skin")) {
    
    message("LOPO concordance: ", i, " - ", c)
    
    subFC = lopoFC %>%
      filter(
        resolution == i,
        comparison == c)
    
    shared = intersect(unique(subFC$population[subFC$devstage == "adult"]), unique(subFC$population[subFC$devstage == "embryo"]))
    
    for(p in shared) {
      
      removalCheck = lopoCountCheck %>%
        filter(
          resolution == i,
          comparison == c,
          population == p)
      
      if(any(removalCheck$library.ant == 0 | removalCheck$library.post == 0)) next
      
      original = crossFC %>% #Whole tis FCs
        filter(
          comparison == c) %>%
        transmute(
          devstage = as.character(devstage),
          sample.ant,
          sample.post,
          gene,
          originalFC = log2FC)
      
      removed = subFC %>% #Recalculated FCs after pop removal
        filter(
          population == p) %>%
        transmute(
          devstage = as.character(devstage),
          sample.ant,
          sample.post,
          gene,
          removedFC = log2FC)
      
      removalpairs = removalCheck %>% #Sample pairs in which removal was done
        transmute(
          devstage = as.character(devstage),
          sample.ant,
          sample.post,
          removalPerformed = TRUE) %>%
        distinct()
        
      #Perform per geneset
      for(g in c("HOX", "SPGs", "SPGs_noHOX")) {
        
        keepgenes = generanks %>%
          filter(
            resolution == "tissue",
            comparison == c,
            geneset == g) %>%
          pull(
            gene) %>%
          unique()
        
        if(length(keepgenes) < concordancemingenes) next
        
        condata = original %>% #Combine original and LOPO expression
          filter(
            gene %in% keepgenes) %>%
          left_join(
            removed,
            by = c("devstage", "sample.ant", "sample.post", "gene")) %>%
          left_join(
            removalpairs,
            by = c("devstage", "sample.ant", "sample.post"))
        
        #Check that removals have corresponding FCs
        stopifnot(!any(is.na(condata$removedFC) & !is.na(condata$removalPerformed)))
        
        condata = condata %>% #Retain original FC if population is absent
          mutate(
            removedFC = coalesce(removedFC, originalFC))
        
        #Take adult averages and keep embryo comparison (3v1 sample)
        condata = condata %>%
          group_by(
            gene, devstage) %>%
          summarise(
            originalFC = mean(originalFC),
            removedFC = mean(removedFC),
            .groups = "drop") %>%
          pivot_wider(
            names_from = devstage,
            values_from = c(originalFC, removedFC))
        
        #Calculate original and LOPO concordance
        lopocon = condata %>%
          summarise(
            resolution = i,
            population = p,
            comparison = c,
            geneset = g,
            nGenes = n(),
            rho.original = cor(originalFC_embryo, originalFC_adult, method = "spearman"),
            rho.LOPO = cor(removedFC_embryo, removedFC_adult, method = "spearman"),
            pearson.original = cor(originalFC_embryo, originalFC_adult, method = "pearson"),
            pearson.LOPO = cor(removedFC_embryo, removedFC_adult, method = "pearson"),
            agreement.original = mean(sign(originalFC_embryo) == sign(originalFC_adult)) * 100,
            agreement.LOPO = mean(sign(removedFC_embryo) == sign(removedFC_adult)) * 100) %>%
          mutate(
            LOPOrho = rho.original - rho.LOPO,
            LOPOpearson = pearson.original - pearson.LOPO,
            LOPOagreement = agreement.original - agreement.LOPO)
          
        lopoconlist[[length(lopoconlist) + 1]] = lopocon
        
      }
      
    }
    
  }
  
}

lopoconcordance = bind_rows(lopoconlist)

#Validate against original concordance by checking that difference is minute
lopoconcheck = lopoconcordance %>%
  left_join(
    concordance %>% 
      filter(
        resolution == "tissue") %>%
      dplyr::select(
        comparison, geneset, rho, pearson, agreement),
    by = c("comparison", "geneset")) %>%
  mutate(
    difference.rho = rho.original - rho,
    difference.pearson = pearson.original - pearson,
    difference.agreement = agreement.original - agreement)

stopifnot(
  all(abs(lopoconcheck$difference.rho) < 1e-6),
  all(abs(lopoconcheck$difference.pearson) < 1e-6),
  all(abs(lopoconcheck$difference.agreement) < 1e-6))

lopoconcordance %>% #Check for undefined, should return 0
  filter(
    !is.finite(LOPOrho) |
    !is.finite(LOPOpearson) |
    !is.finite(LOPOagreement)) %>%
  print(n = Inf)

#Plot LOPO concordance
for(i in c("lineage", "broad")) {
  
  for(m in c("LOPOrho", "LOPOpearson", "LOPOagreement")) {
    
    plotdata = lopoconcordance %>%
      filter(
        resolution == i,
        is.finite(.data[[m]])) %>%
      mutate(
        geneset = factor(geneset, levels = c("HOX", "SPGs", "SPGs_noHOX")))
    
    if(nrow(plotdata) == 0) next
    
    metriclabel = switch(
      m,
      LOPOrho = "Spearman rho",
      LOPOpearson = "Pearson correlation",
      LOPOagreement = "Directional agreement (%)")
    
    lopoconplot = ggplot(plotdata,
                         aes(x = .data[[m]], y = population, color = geneset)) +
      geom_vline(
        xintercept = 0,
        linetype = "dashed",
        color = "grey30") +
      geom_point(
        position = position_dodge(width = 0.6, reverse = TRUE),
        size = 2.5) +
      facet_wrap(
        ~comparison,
        scales = "free_y") +
      scale_color_manual(
        values = genesetcols) +
      labs(
        title = paste0("LOPO concordance - ", i),
        x = paste0("Original - LOPO ", metriclabel),
        y = NULL,
        color = "Gene set") +
      theme_bw()
    
    ggsave(file.path(lopoDir, paste0(i, "_concordance_", m, ".pdf")), lopoconplot, width = 8, height = 8)
    
  }
  
}

#Save results
saveRDS(lopoconcordance, file.path(objDir, "crossstage_LOPO_concordance.rds"))
write.xlsx(lopoconcordance, file.path(lopoDir, "LOPO_concordance.xlsx"))




###Adding abundance analysis to see whether any populations contribute disproportionately to HOX enrichment and/or HPI
abundlist = list()

for(s in c("embryo", "adult")) {
  
  for(i in c("celltype", "lineage", "broad")) {
    
    #Get unfiltered counts
    allcells = read.xlsx(file.path(outdir, "Annotation", paste0(s, "_cellcounts.xlsx")), sheet = i)
    tiscells = allcells %>%
      group_by(
        sample) %>%
      summarise(
        tissueCells = sum(nCells),
        .groups = "drop")
    
    #Get population pseudobulked cells
    popcells = readRDS(file.path(objDir, paste0(s, "_", i, "_metadata.rds"))) %>%
      transmute(
        sample,
        population = as.character(population),
        nCells)
    
    #Included and excluded cells per sample
    includedcells = popcells %>%
      group_by(
        sample) %>%
      summarise(
        includedCells = sum(nCells),
        .groups = "drop")
    
    excludedcells = tiscells %>%
      left_join(
        includedcells,
        by = "sample") %>%
      mutate(
        includedCells = replace_na(includedCells, 0),
        nCells = tissueCells - includedCells,
        population = "Excluded / unassigned") %>%
      dplyr::select(
        sample, population, nCells)
    
    stopifnot(all(excludedcells$nCells >= 0))
    
    #Combine included and excluded populations
    abunddata = bind_rows(popcells, excludedcells) %>%
      left_join(
        tiscells,
        by = "sample") %>%
      mutate(
        devstage = s,
        resolution = i,
        cellShare = nCells / tissueCells,
        cellPct = cellShare * 100)
    
    abundlist[[length(abundlist) + 1]] = abunddata
    
  }
  
}

abundance = bind_rows(abundlist)

#Check that these add up to 100%
abundancecheck = abundance %>%
  group_by(
    devstage, resolution, sample) %>%
  summarise(
    reconstructedCells = sum(nCells),
    originalCells = dplyr::first(tissueCells),
    totalShare = sum(cellShare),
    .groups = "drop")

stopifnot(
  all(abundancecheck$reconstructedCells == abundancecheck$originalCells),
  all(abs(abundancecheck$totalShare - 1) < 1e-6))
print(abundancecheck, n = Inf)

#Combine relative HOX contribution and abundance
abundkeys = c("devstage", "resolution", "sample", "population")

stopifnot(
  !anyDuplicated(abundance[, abundkeys]),
  !anyDuplicated(contribution[, abundkeys]))

hoxenrichment = contribution %>%
  left_join(
    abundance,
    by = abundkeys) %>%
  mutate(
    HOXenrichment = ifelse(cellShare > 0, HOXshare / cellShare, NA_real_),
    HOXexcess = HOXpct - cellPct,
    HOXperCell = ifelse(nCells > 0, totalHOX / nCells, NA_real_))

stopifnot(
  nrow(hoxenrichment) == nrow(contribution),
  !anyNA(hoxenrichment$nCells),
  !anyNA(hoxenrichment$tissueCells),
  all(hoxenrichment$nCells > 0 | abs(hoxenrichment$totalHOX) < 1e-6))

#Plot relative abundance vs HOX contribution
for(i in c("celltype", "lineage", "broad")) {
  
  for(c in c("Limb", "Skin")) {
    
    plotdata = hoxenrichment %>%
      filter(
        resolution == i,
        comparison == c,
        tissueHOX > 0,
        nCells > 0)
    
    if(nrow(plotdata) == 0) next
    
    abundplot = ggplot(plotdata,
                       aes(x = cellPct, y = HOXpct, color = populationLabel)) +
      geom_abline(
        intercept = 0,
        slope = 1,
        linetype = "dashed",
        color = "grey30") +
      geom_point(
        size = 2.5,
        alpha = 0.8) +
      facet_grid(
        devstage ~ position) +
      expand_limits(
        x = 0,
        y = 0) +
      scale_color_manual(
        values = c(
          "#00468B", "#B8D24D", "#FD0000", "#5B4232",
          "#76C8DC", "#792244", "#FAB158", "#0A7C2E", "#5C298F",
          "#DEB8A1", "#0099B4", "#E67E74", "#5377A7", "#42C1BB",
          "#AD002A", "#EDE447", "#6C6DA4", "#28AA6C", "#FDAF91",
          "#3B81AB", "#AE8691", "#76D1B1", "#925E9F", "#FF7777",
          "#4C4E4E", "#759EDD", "#CE9573", "#0F8074", "#AD556B",
          "#B09F91", "pink", "black", "violet")) +
      coord_equal() +
      theme_bw()
    
    if(i == "celltype") {
      abundplot = abundplot +
        labs(
          title = paste0("Relative HOX contribution versus population abundance - ", i, " - ", c),
          x = "Relative cell abundance (%)",
          y = "Relative HOX contribution (%)",
          color = "Population (embryo + adult, check color/number combination)")
    } else {
      abundplot = abundplot +
        labs(
          title = paste0("Relative HOX contribution versus population abundance - ", i, " - ", c),
          x = "Relative cell abundance (%)",
          y = "Relative HOX contribution (%)",
          color = "Population")
    }
    
    if(i == "celltype" | i == "broad") {
      abundplot = abundplot +
        geom_text_repel(
          aes(label = sub(" .*", "", populationLabel)),
          size = 2.5,
          max.overlaps = Inf,
          show.legend = FALSE)
      
    } else {
      abundplot = abundplot +
        geom_text_repel(
          aes(label = populationLabel),
          size = 2.5,
          max.overlaps = Inf,
          show.legend = FALSE)
      
    }
    
    ggsave(file.path(abunDir, paste0(i, "_", c, "_HOX_abundance.pdf")), abundplot, width = 16, height = 16)
    
  }
  
}


#Plot HOX enrichment
for(i in c("celltype", "lineage", "broad")) {
  
  plotdata = hoxenrichment %>%
    filter(
      resolution == i,
      !is.na(comparison),
      is.finite(HOXenrichment)) %>%
    mutate(
      populationLabel = factor(populationLabel, levels = rev(levels(contribution$populationLabel))))
  
  if(nrow(plotdata) == 0) next
  
  enrichplot = ggplot(plotdata,
                      aes(x = HOXenrichment, y = populationLabel, color = devstage)) +
    geom_vline(
      xintercept = 1,
      linetype = "dashed",
      color = "grey30") +
    geom_point(
      position = position_jitter(width = 0, height = 0.1),
      size = 2.5) +
    scale_color_manual(
      values = c("embryo" = "#001158", "adult" = "#AD002A")) +
    labs(
      title = paste0("HOX expression enrichment - ", i),
      x = "HOX contribution / Cell abundance",
      y = NULL,
      color = "Developmental stage") +
    theme_bw()
  
  if(i == "celltype") {
    enrichplot = enrichplot +
      facet_wrap(
        ~devstage + comparison + position,
        scales = "free",
        ncol = 4)
  } else {
    enrichplot = enrichplot +
      facet_wrap(
        ~comparison + position,
        scales = "free",
        ncol = 2)}
  
  ggsave(file.path(abunDir, paste0("HOX_enrichment_", i, ".pdf")), enrichplot, width = 16, height = 8)
  
}

#Save 
saveRDS(abundance, file.path(objDir, "crossstage_population_abundance.rds"))
saveRDS(hoxenrichment, file.path(objDir, "crossstage_HOX_enrichment.rds"))
write.xlsx(list(Abundance = abundance, HOX_enrichment = hoxenrichment, Validation = abundancecheck), file.path(abunDir, "HOX_enrichment.xlsx"))

#Included to inspect excluded cell types since they may show up quite strongly - check whether any look suspicious
#Can # this if not desired anymore, just a check that high enrichment does not necessarily mean high effect on metrics of interest
hoxenrichment %>%
  filter(
    population == "Excluded / unassigned") %>%
  dplyr::select(
    devstage, resolution, sample, nCells, cellPct, HOXpct, HOXenrichment) %>%
  arrange(
    desc(HOXenrichment)) %>%
  print(n = Inf)

lopohpi %>%
  filter(
    population == "Excluded / unassigned") %>%
  dplyr::select(
    devstage, resolution, comparison, sample.ant, sample.post, share.ant, share.post, tissueDelta, delta.LOPO, LOPOeffect) %>%
  arrange(
    desc(abs(LOPOeffect))) %>%
  print(n = Inf)

lopocol %>%
  filter(
    population == "Excluded / unassigned") %>%
  dplyr::select(
    devstage, resolution, comparison, sample.ant, sample.post, LOPOrho, LOPOslope) %>%
  arrange(
    desc(abs(LOPOrho))) %>%
  print(n = Inf)



###Abundance vs positional influence
#Calculating abundance per anatomical position
#<><<><> DISCUSS WITH BO since we want the abundance for every comparison, that means picking 1 abundance for 2 locations
#I now use mean so the comparison is biased towards neither side, not sure if he agrees

pairkeys = c("devstage", "resolution", "population", "comparison", "sample.ant", "sample.post")

#Relative abundance per sample
abundsub = abundance %>%
  dplyr::select(
    devstage, resolution, population, sample, nCells, cellPct)

#Combine anterior and posterior abundances ><><><><> see comment above about discussing with Bo
pairabundance = lopohpi %>%
  mutate(
    devstage = as.character(devstage),
    population = as.character(population)) %>%
  left_join(
    abundsub %>% dplyr::rename(
      sample.ant = sample,
      nCells.ant = nCells,
      cellPct.ant = cellPct),
    by = c("devstage", "resolution", "population", "sample.ant")) %>%
  left_join(
    abundsub %>% dplyr::rename(
      sample.post = sample,
      nCells.post = nCells,
      cellPct.post = cellPct),
    by = c("devstage", "resolution", "population", "sample.post")) %>%
  mutate(
    retained.ant = !is.na(nCells.ant),
    retained.post = !is.na(nCells.post),
    nCells.ant = replace_na(nCells.ant, 0),
    nCells.post = replace_na(nCells.post, 0),
    cellPct.ant = replace_na(cellPct.ant, 0),
    cellPct.post = replace_na(cellPct.post, 0),
    meanCellPct = (cellPct.ant + cellPct.post) / 2,
    deltaCellPct = cellPct.post - cellPct.ant,
    meanHOXpct = ((share.ant + share.post) / 2) * 100,
    meanHOXenrichment = ifelse(meanCellPct > 0, meanHOXpct / meanCellPct, NA_real_))

#Validate that abundance should total at 100
stopifnot(
  nrow(pairabundance) == nrow(lopohpi),
  !anyDuplicated(pairabundance[, pairkeys]),
  all(pairabundance$meanCellPct >= 0),
  all(pairabundance$meanCellPct <= 100))

pairabundcheck = pairabundance %>%
  group_by(
    devstage, resolution, comparison, sample.ant, sample.post) %>%
  summarise(
    anterior = sum(cellPct.ant),
    posterior = sum(cellPct.post),
    meanAbundance = sum(meanCellPct),
    meanHOX = sum(meanHOXpct),
    .groups = "drop")

stopifnot(
  all(abs(pairabundcheck$anterior - 100) < 1e-6),
  all(abs(pairabundcheck$posterior - 100) < 1e-6),
  all(abs(pairabundcheck$meanAbundance - 100) < 1e-6),
  all(abs(pairabundcheck$meanHOX - 100) < 1e-6))

print(pairabundcheck, n = Inf) #Should all be 100


#Load positional metrics generated previously
pophpilist = list()
popcollist = list()

for(s in c("embryo", "adult")) {
  
  for(i in c("celltype", "lineage", "broad")) {
    
    hpiData = readRDS(file.path(objDir, paste0(s, "_", i, "_deltapost.rds")))
    colData = readRDS(file.path(objDir, paste0(s, "_collinearity_", i, ".rds")))
    
    pophpilist[[length(pophpilist) + 1]] = hpiData %>%
      transmute(
        devstage = s,
        resolution = i,
        population = as.character(population),
        comparison,
        sample.ant,
        sample.post,
        popDeltaHPI = delta)
    
    popcollist[[length(popcollist) + 1]] = colData %>%
      transmute(
        devstage = s,
        resolution = i,
        population = as.character(population),
        comparison,
        contrast,
        popNGenes = nGenes,
        popRho = ifelse(nGenes >= colmingenes, rho, NA_real_),
        popSlope = ifelse(nGenes >= colmingenes, slope, NA_real_))
    
  }
  
}

pophpi = bind_rows(pophpilist)
popcol = bind_rows(popcollist)

#Combine metrics and calculated abundances
lopocolsub = lopocol %>%
  transmute(
    devstage = as.character(devstage),
    resolution,
    population = as.character(population),
    comparison,
    sample.ant,
    sample.post,
    LOPOrho,
    LOPOslope)

colkeys = c("devstage", "resolution", "population", "comparison", "contrast")

stopifnot(
  !anyDuplicated(pophpi[, pairkeys]),
  !anyDuplicated(lopocolsub[, pairkeys]),
  !anyDuplicated(popcol[, colkeys]))

pairinfluence = pairabundance %>%
  mutate(
    contrast = paste(sample.ant, sample.post, sep = " -> ")) %>%
  left_join(
    pophpi,
    by = pairkeys) %>%
  left_join(
    popcol,
    by = colkeys) %>%
  left_join(
    lopocolsub,
    by = pairkeys)

stopifnot(
  nrow(pairinfluence) == nrow(pairabundance),
  !anyDuplicated(pairinfluence[, pairkeys]))

print(
  pairinfluence %>% dplyr::select(
    devstage, resolution, comparison, population, meanCellPct, meanHOXpct, popDeltaHPI, popRho, popSlope, deltaCont, LOPOeffect, LOPOrho, LOPOslope),
  n = 30)

#Plot metrics
influencemetrics = c(
  popDeltaHPI = "Population delta HPI",
  popRho = "Population collinearity rho",
  popSlope = "Population collinearity slope",
  LOPOeffect = "LOPO HPI effect",
  LOPOrho = "LOPO collinearity rho",
  LOPOslope = "LOPO collinearity slope")

for(i in c("celltype", "lineage", "broad")) {
  
  for(m in names(influencemetrics)) {
    
    plotdata = pairinfluence %>%
      filter(
        resolution == i,
        is.finite(.data[[m]]),
        meanCellPct > 0) %>%
      group_by(
        devstage, comparison, population, populationLabel) %>%
      summarise(
        abundance = mean(meanCellPct),
        effect = mean(.data[[m]]),
        nPairs = n(),
        .groups = "drop") %>%
      mutate(
        devstage = factor(devstage, levels = c("embryo", "adult")),
        plotlabel = if(i == "celltype") {
          sub(" .*", "", populationLabel)
        } else {
          as.character(populationLabel)})
    
    if(nrow(plotdata) == 0) next
    
    influenceplot = ggplot(plotdata,
                           aes(x = abundance, y = effect, color = devstage)) +
      geom_hline(
        yintercept = 0,
        linetype = "dashed",
        color = "grey30") +
      geom_point(
        size = 2.5) +
      facet_wrap(
        ~devstage + comparison,
        ncol = 2) +
      scale_color_manual(
        values = c("embryo" = "#001158", "adult" = "#AD002A")) +
      expand_limits(
        x = 0,
        y = 0) +
      labs(
        title = paste0("Population abundance vs ", influencemetrics[[m]], " - ", i),
        x = "Mean relative population abundance (%)",
        y = influencemetrics[[m]]) +
      theme_bw() +
      theme(
        legend.position = "none")
    
    if(i == "celltype") {
      influenceplot = influenceplot +
        geom_text_repel(
          aes(label = populationLabel),
          size = 2.5,
          max.overlaps = Inf,
          show.legend = FALSE)
    } else {
      influenceplot = influenceplot +
        geom_text_repel(
          aes(label = plotlabel),
          size = 2.5,
          max.overlaps = Inf,
          show.legend = FALSE)
    }
    
    ggsave(file.path(abunDir, paste0("abundance_", i, "_", m, ".pdf")), influenceplot, width = 12, height = 12)
    
  }
  
}



###Abundance vs concordance
#DISCUSS WITH BO - for this not only do we need to take the mean of the two locations to get 1 abundance, we also take the mean of
#both developmental stages 

#Get and check pairs
totalpairs = crossFC %>%
  mutate(
    devstage = as.character(devstage)) %>%
  distinct(
    devstage, comparison, sample.ant, sample.post) %>%
  dplyr::count(
    devstage, comparison,
    name = "totalpairs")

expectedpairs = tidyr::crossing(
  crossFC %>%
    mutate(
      devstage = as.character(devstage)) %>%
    distinct(
      devstage, comparison, sample.ant, sample.post), resolution = c("celltype", "lineage", "broad"))

stopifnot(
  nrow(anti_join(expectedpairs, pairabundance, by = c("devstage", "resolution", "comparison", "sample.ant", "sample.post"))) == 0)

#Summarise stage specific population abundances
stageabundance = pairabundance %>%
  filter(
    resolution %in% c("lineage", "broad")) %>%
  group_by(
    devstage, resolution, population, comparison) %>%
  summarise(
    summedAbundance = sum(meanCellPct),
    summedHOX = sum(meanHOXpct),
    nPairs = n(),
    .groups = "drop") %>%
  left_join(
    totalpairs,
    by = c("devstage", "comparison")) %>%
  mutate(
    meanCellPct = summedAbundance / totalpairs,
    meanHOXpct = summedHOX / totalpairs)

stopifnot(
  !anyNA(stageabundance$totalpairs),
  all(stageabundance$nPairs <= stageabundance$totalpairs))

#Combine adult and embryonic abundances
crossabundance = stageabundance %>%
  dplyr::select(
    devstage, resolution, population, comparison, meanCellPct, meanHOXpct) %>%
  pivot_wider(
    names_from = devstage,
    values_from = c(meanCellPct, meanHOXpct)) %>%
  mutate(
    meanCellPct = (meanCellPct_adult + meanCellPct_embryo) / 2,
    meanHOXpct = (meanHOXpct_adult + meanHOXpct_embryo) / 2)

#Combine abundance with LOPO concordance
crossinfluence = lopoconcordance %>%
  left_join(
    crossabundance,
    by = c("resolution", "population", "comparison"))

stopifnot(
  nrow(crossinfluence) == nrow(lopoconcordance),
  !anyNA(crossinfluence$meanCellPct))

#Plot
coninfluencemetrics = c(
  LOPOrho = "LOPO Spearman correlation",
  LOPOpearson = "LOPO Pearson correlation",
  LOPOagreement = "LOPO Directional agreement (pp)")

for(i in c("lineage", "broad")) {
  
  for(m in names(coninfluencemetrics)) {
    
    plotdata = crossinfluence %>%
      filter(
        resolution == i,
        is.finite(.data[[m]]),
        meanCellPct > 0) %>%
      mutate(
        geneset = factor(geneset, levels = c("HOX", "SPGs", "SPGs_noHOX")))
    
    if(nrow(plotdata) == 0) next
    
    coninfluenceplot = ggplot(plotdata,
                              aes(x = meanCellPct, y = .data[[m]], color = geneset)) +
      geom_hline(
        yintercept = 0,
        linetype = "dashed",
        color = "grey30") +
      geom_point(
        size = 2.5) +
      geom_text_repel(
        aes(label = population),
        size = 2.5,
        max.overlaps = Inf,
        show.legend = FALSE) +
      facet_grid(
        geneset ~ comparison) +
      scale_color_manual(
        values = genesetcols) +
      expand_limits(
        x = 0,
        y = 0) +
      labs(
        title = paste0("Population abundance vs cross-stage influence - ", i),
        x = "Mean relative population abundance across stages (%)",
        y = coninfluencemetrics[[m]]) +
      theme_bw() +
      theme(
        legend.position = "none")
    
    ggsave(file.path(abunDir, paste0("abundance_concordance_", i, "_", m, ".pdf")), coninfluenceplot, width = 12, height = 12)
    
  }
  
}

#Save
saveRDS(pairinfluence, file.path(objDir, "crossstage_pair_influence.rds"))
saveRDS(crossinfluence, file.path(objDir, "crossstage_concordance_influence.rds"))
write.xlsx(list(Pair_influence = pairinfluence, Cross_influence = crossinfluence, Stage_abundance = stageabundance, Validation = pairabundcheck), 
           file.path(abunDir, "Population_influence.xlsx"))



###Combine population metrics into large informative integrated comparison figures
message("====== Creating integrated panels ======")

#Set identifiers
stagekeys = c("devstage", "resolution", "population", "comparison")
comparisonkeys = c("devstage", "resolution", "comparison")
samplepairkeys = c("devstage", "comparison", "sample.ant", "sample.post")

#Populations represented by stage and comparison
populations7 = pairinfluence %>%
  distinct(
    devstage, resolution, comparison, population, populationLabel)

#Get tissue level collinearity metrics
baselinecol = lopocol %>%
  mutate(
    devstage = as.character(devstage)) %>%
  distinct(
    devstage, comparison, sample.ant, sample.post, rho.original, slope.original) %>%
  dplyr::rename(
    baselineRho = rho.original,
    baselineSlope = slope.original)

stopifnot(
  !anyDuplicated(baselinecol[, samplepairkeys]))

#Check that every population has their original sample pairs
paircomplete = populations7 %>%
  inner_join(
    expectedpairs,
    by = comparisonkeys,
    relationship = "many-to-many") %>%
  left_join(
    pairinfluence %>% dplyr::select(-populationLabel) %>% mutate(observed = TRUE),
    by = pairkeys) %>%
  left_join(
    baselinecol,
    by = samplepairkeys) %>%
  mutate(
    observed = replace_na(observed, FALSE))

#Set contribution to zero if a population was not retained in either location
zerometrics = c("cellPct.ant", "cellPct.post", "meanCellPct", "deltaCellPct", "meanHOXpct", "deltaCont", "LOPOeffect")

paircomplete = paircomplete %>%
  mutate(
    across(all_of(zerometrics), ~if_else(observed, .x, 0)),
    LOPOrho = if_else(!observed & is.finite(baselineRho), 0, LOPOrho),
    LOPOslope = if_else(!observed & is.finite(baselineSlope), 0, LOPOslope))

stopifnot(
  !anyDuplicated(paircomplete[, pairkeys]),
  sum(paircomplete$observed) == nrow(pairinfluence))

#Summarise within stage metrics functions
finiteMean = function(x) { #Mean of valid comparisons
  
  x = x[is.finite(x)]
  if(length(x) == 0) return(NA_real_)
  mean(x)
  
}

completeMean = function(x) { #Require all comparisons to be valid
  
  if(any(!is.finite(x))) return(NA_real_)
  mean(x)
  
}

finiteSD = function(x) { #SD of valid comparisons
  
  x = x[is.finite(x)]
  if(length(x) < 2) return(NA_real_)
  sd(x)
  
}

finiteN = function(x) { #Number of valid comparisons
  
  sum(is.finite(x))

}

intrinsicmetrics = c("popDeltaHPI", "popRho", "popSlope")
contributionmetrics = c("cellPct.ant", "cellPct.post", "meanCellPct", "deltaCellPct", "meanHOXpct",
                        "deltaCont", "LOPOeffect", "LOPOrho", "LOPOslope")

stageSummary = paircomplete %>%
  group_by(
    devstage, resolution, comparison, population, populationLabel) %>%
  summarise(
    totalPairs = n(),
    nPairsRemoved = sum(meanCellPct > 0),
    across(
      all_of(contributionmetrics),
      list(mean = completeMean,
           sd = finiteSD,
           n = finiteN),
      .names = "{.col}_{.fn}"),
    across(
      all_of(intrinsicmetrics),
      list(mean = finiteMean,
           sd = finiteSD,
           n = finiteN),
      .names = "{.col}_{.fn}"),
    .groups = "drop") %>%
  rename_with(
    ~sub("_mean$", "", .x),
    ends_with("_mean")) %>%
  mutate(
    meanHOXenrichment = ifelse(meanCellPct > 0, meanHOXpct / meanCellPct, NA_real_))

#Require minimum of 2 valid adult comparisons
for(m in intrinsicmetrics) {
  
  stageSummary[[m]][stageSummary[[paste0(m, "_n")]] < ifelse(stageSummary$devstage == "adult", 2, 1)] = NA_real_
  
}

stageSummary = stageSummary %>%
  arrange(
    devstage, resolution, comparison, population)

stopifnot(
  !anyDuplicated(stageSummary[, stagekeys]))

#Validate summary
stageSummaryCheck = stageSummary %>%
  group_by(
    devstage, resolution, comparison) %>%
  summarise(
    anterior = sum(cellPct.ant),
    posterior = sum(cellPct.post),
    abundance = sum(meanCellPct),
    HOX = sum(meanHOXpct),
    reconstructedDelta = sum(deltaCont),
    .groups = "drop")

tissueDeltaCheck = pairinfluence %>% #Expected mean tissue level HPI difference
  distinct(
    devstage, comparison, sample.ant, sample.post, tissueDelta) %>%
  group_by(
    devstage, comparison) %>%
  summarise(
    originalDelta = mean(tissueDelta),
    .groups = "drop")

stageSummaryCheck = stageSummaryCheck %>%
  left_join(
    tissueDeltaCheck,
    by = c("devstage", "comparison")) %>%
  mutate(
    difference = reconstructedDelta - originalDelta)

stopifnot(
  all(abs(stageSummaryCheck$anterior - 100) < 1e-6),
  all(abs(stageSummaryCheck$posterior - 100) < 1e-6),
  all(abs(stageSummaryCheck$abundance - 100) < 1e-6),
  all(abs(stageSummaryCheck$HOX - 100) < 1e-6),
  all(abs(stageSummaryCheck$difference) < 1e-6))

print(stageSummaryCheck, n = Inf)
  
stageabundanceCheck = stageabundance %>%
  left_join(
    stageSummary %>% transmute(devstage, resolution, population, comparison, abundance7 = meanCellPct, HOX7 = meanHOXpct),
    by = stagekeys)

stopifnot(
  all(abs(stageabundanceCheck$meanCellPct - stageabundanceCheck$abundance7) < 1e-6),
  all(abs(stageabundanceCheck$meanHOXpct - stageabundanceCheck$HOX7) < 1e-6))


#Restructure within stage metrics
stagecols = setdiff(names(stageSummary), c(intkeys, "devstage", "populationLabel"))
stagewide = stageSummary %>%
  filter(
    resolution %in% c("lineage", "broad")) %>%
  pivot_wider(
    id_cols = all_of(intkeys),
    names_from = devstage,
    values_from = all_of(stagecols),
    names_glue = "{.value}_{devstage}")

#Add instrinsic cross stage concordance
intrinsiccon = concordance %>%
  filter(
    resolution %in% c("lineage", "broad")) %>%
  pivot_wider(
    id_cols = all_of(intkeys),
    names_from = geneset,
    values_from = c(rho, pearson, agreement, nPairs, nGenes),
    names_glue = "intrinsic_{geneset}_{.value}")

#Add LOPO cross stage concordance
lopoconwide = crossinfluence %>%
  pivot_wider(
    id_cols = all_of(intkeys),
    names_from = geneset,
    values_from = c(LOPOrho, LOPOpearson, LOPOagreement, rho.original, rho.LOPO, pearson.original, 
                    pearson.LOPO, agreement.original, agreement.LOPO, nGenes),
    names_glue = "LOPO_{geneset}_{.value}")

#Validate identifiers
for(tab in list(stagewide, intrinsiccon, lopoconwide)) {
  
  stopifnot(!anyDuplicated(tab[, intkeys]))
  
}

#Integrate everything
crossSummary = stagewide %>%
  full_join(
    intrinsiccon,
    by = intkeys) %>%
  full_join(
    lopoconwide,
    by = intkeys) %>%
  arrange(
    resolution, comparison, population)

stopifnot(
  !anyDuplicated(crossSummary[, intkeys]))

print(crossSummary %>% 
        dplyr::select(
          resolution, comparison, population, meanCellPct_adult, meanCellPct_embryo, intrinsic_HOX_rho, LOPO_HOX_LOPOrho), 
      n = Inf)


###Generating heatmaps for integrated panel

#Setting metric groups
stagegroups = list( #Within stage
  
  "Relative abundance and HOX contribution" = c(
    cellPct.ant = "Anterior abundance (%)",
    cellPct.post = "Posterior abundance (%)",
    meanCellPct = "Mean abundance (%)",
    meanHOXpct = "Mean HOX contribution (%)"),
  
  "HOX enrichment" = c(
    meanHOXenrichment = "HOX enrichment (fold)"),
  
  "Intrinsic posteriority" = c(
    popDeltaHPI = "Population Delta HPI"),
  
  "Intrinsic collinearity" = c(
    popRho = "Population collinearity rho"),
  
  "Intrinsic spatial gradient" = c(
    popSlope = "Population collinearity slope"),
  
  "Additive HPI contribution" = c(
    deltaCont = "Delta HPI contribution"),
  
  "LOPO HPI" = c(
    LOPOeffect = "LOPO HPI effect"),
  
  "LOPO collinearity" = c(
    LOPOrho = "LOPO collinearity rho"),
  
  "LOPO spatial gradient" = c(
    LOPOslope = "LOPO collinearity slope"))

crossgroups = list(#Cross stage
  
  "Intrinsic cross-stage correlation" = c(
    intrinsic_HOX_rho = "HOX Spearman",
    intrinsic_HOX_pearson = "HOX Pearson",
    intrinsic_SPGs_rho = "SPG Spearman",
    intrinsic_SPGs_pearson = "SPG Pearson",
    intrinsic_SPGs_noHOX_rho = "Non-HOX SPG Spearman",
    intrinsic_SPGs_noHOX_pearson = "Non-HOX SPG Pearson"),
  
  "Intrinsic directional agreement" = c(
    intrinsic_HOX_agreement = "HOX agreement",
    intrinsic_SPGs_agreement = "SPG agreement",
    intrinsic_SPGs_noHOX_agreement = "Non-HOX SPG agreement"),
  
  "LOPO cross-stage correlation" = c(
    LOPO_HOX_LOPOrho = "HOX LOPO Spearman",
    LOPO_HOX_LOPOpearson = "HOX LOPO Pearson",
    LOPO_SPGs_LOPOrho = "SPG LOPO Spearman",
    LOPO_SPGs_LOPOpearson = "SPG LOPO Pearson",
    LOPO_SPGs_noHOX_LOPOrho = "Non-HOX SPG LOPO Spearman",
    LOPO_SPGs_noHOX_LOPOpearson = "Non-HOX SPG LOPO Pearson"),
  
  "LOPO directional agreement" = c(
    LOPO_HOX_LOPOagreement = "HOX LOPO agreement",
    LOPO_SPGs_LOPOagreement = "SPG LOPO agreement",
    LOPO_SPGs_noHOX_LOPOagreement = "Non-HOX SPG LOPO agreement"))

combinedstagegroups = lapply(stagegroups, function(x) {
  
  setNames(
    as.vector(rbind(paste(unname(x), "- embryo"),
                    paste(unname(x), "- adult"))),
    as.vector(rbind(paste0(names(x), "_embryo"),
                    paste0(names(x), "_adult"))))
  
})

combinedgroups = c(combinedstagegroups, crossgroups)

#Get limits for all groups
getGroupMax = function(data, groups) {
  
  sapply(groups, function(x) {
    
    cols = intersect(names(x), names(data))
    maxval = max(c(0, abs(unlist(data[, cols, drop = FALSE]))), na.rm = TRUE)
    
    if(!is.finite(maxval) || maxval == 0) maxval = 1
    maxval
    
  })
  
}

groupmax = c(
  getGroupMax(stageSummary, stagegroups),
  getGroupMax(crossSummary, crossgroups)
)


#Set up plotting function
plotPopulationIntegrated = function(data, groups, plottitle) {
  
  poplevels = unique(as.character(data$plotPopulation))
  poplevels = poplevels[order(
    poplevels == "Excluded / unassigned",
    suppressWarnings(as.numeric(sub(" .*", "", poplevels))),
    poplevels)]
  
  stopifnot(!anyDuplicated(data$plotPopulation))
  
  popintplots = list()
  plotheights = c()
  
  for(g in names(groups)) {
    
    metrics = groups[[g]]
    
    for(m in setdiff(names(metrics), names(data))) {data[[m]] = NA_real_}
    
    #Get heatmap data
    heatdata = data %>% 
      dplyr::select(
        plotPopulation, all_of(names(metrics))) %>%
      pivot_longer(
        cols = -plotPopulation,
        names_to = "metric",
        values_to = "value") %>%
      mutate(
        value = ifelse(is.finite(value), value, NA_real_),
        metric = factor(metric, levels = rev(names(metrics)), labels = rev(unname(metrics))),
        plotPopulation = factor(plotPopulation, levels = poplevels),
        fillvalue = value,
        label = ifelse(is.na(value), "", formatC(value, digits = 3, format = "fg")))
    
    maxval = groupmax[[g]]
    
    #Specify colors
    if(g == "Relative abundance and HOX contribution") {
      
      fills = scale_fill_gradient(
        low = "white",
        high = "#AD002A",
        limits = c(0,100),
        na.value = "grey30",
        name = "%")
      
      heatdata$strength = heatdata$value / 100
      
    } else if (g == "HOX enrichment") {
      
      heatdata$fillvalue = log2(pmin(pmax(heatdata$value, 1/8), 8)) #Cape colour intensity at 1/8th and 8 fold
      
      fills = scale_fill_gradient2(
        low = "#001158",
        mid = "white",
        high = "#AD002A",
        midpoint = 0,
        limits = c(-3, 3),
        breaks = c(-3, -1, 0, 1, 3),
        labels = c("<=0.125", "0.5", "1", "2", ">=8"),
        na.value = "grey30",
        name = "Fold")
      
      heatdata$strength = abs(heatdata$fillvalue) / 3
      
    } else if (g %in% c("Intrinsic collinearity", "Intrinsic cross-stage correlation")) {
      
      fills = scale_fill_gradient2(
        low = "#001158",
        mid = "white",
        high = "#AD002A",
        midpoint = 0,
        limits = c(-1, 1),
        na.value = "grey30",
        name = "Correlation")
      
      heatdata$strength = abs(heatdata$value)
      
    } else if (g == "Intrinsic directional agreement") {
      
      fills = scale_fill_gradient2(
        low = "#001158",
        mid = "white",
        high = "#AD002A",
        midpoint = 50,
        limits = c(0, 100),
        na.value = "grey30",
        name = "%")
      
      heatdata$strength = abs(heatdata$value - 50) / 50
      
    } else {
      
      fills = scale_fill_gradient2(
        low = "#001158",
        mid = "white",
        high = "#AD002A",
        midpoint = 0,
        limits = c(-maxval, maxval),
        na.value = "grey30",
        name = ifelse(g == "LOPO directional agreement", "pp", "Effect"))
      
      heatdata$strength = abs(heatdata$value) / maxval
      
    }
    
    #Adjust text col for dark tiles
    heatdata$textcolor = ifelse(!is.na(heatdata$strength) & heatdata$strength > 0.65, "white", "black")
    
    #Generate heatmaps
    popintheat = ggplot(heatdata,
                        aes(x = plotPopulation, y = metric, fill = fillvalue)) +
      geom_tile(
        color = "white") +
      geom_text(
        aes(label = label, color = textcolor),
        size = 2.5) +
      scale_color_identity() +
      scale_x_discrete(
        drop = FALSE) +
      fills +
      labs(
        title = g,
        x = NULL,
        y = NULL) +
      theme_bw() +
      theme(
        axis.text.x = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank(),
        plot.title = element_text(size = 11))
    
    popintplots[[g]] = popintheat
    plotheights[g] = length(metrics) + 1.5
    
  }
  
  #Show pop labels on bottom
  last = length(popintplots)
  popintplots[[last]] = popintplots[[last]] + 
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1))
  
  #Combine plots
    wrap_plots(
      popintplots,
      ncol = 1,
      heights = plotheights) +
    plot_annotation(
      title = plottitle,
      caption = paste(
        "Grey = unavailable or undefined.",
        "Positive LOPO effects indicate a reduction",
        "in the corresponding metric after removal"))
  
}

#Generate the celltype figure
for(s in c("embryo", "adult")) {
  
  for(c in c("Limb", "Skin")) {
    
    plotdata = stageSummary %>%
      filter(
        devstage == s,
        resolution == "celltype",
        comparison == c) %>%
      mutate(
        plotPopulation = as.character(populationLabel))
    
    if(nrow(plotdata) == 0) next
    
    popintplot = plotPopulationIntegrated(plotdata, stagegroups, paste0("Integrated population contribution - ", s, " - ", c))
    
    ggsave(file.path(popintDir, paste0("integrated_contribution_celltype_", s, "_", c, ".pdf")), 
           popintplot, width = max(12, nrow(plotdata) * 1.1 + 5), height = 20, limitsize = FALSE)
    
  }
  
}

#Generate lineage and broad figures
for(i in c("lineage", "broad")) {
  
  for(c in c("Limb", "Skin")) {
    
    plotdata = crossSummary %>%
      filter(
        resolution == i,
        comparison == c) %>%
      mutate(
        plotPopulation = as.character(population))
    
    if(nrow(plotdata) == 0) next
    
    popintplot = plotPopulationIntegrated(plotdata, combinedgroups, paste0("Integrated population contribution and conservation - ", i, " - ", c))
    
    ggsave(file.path(popintDir, paste0("integrated_contribution_", i, "_", c, ".pdf")),
           popintplot, width = max(12, nrow(plotdata) * 1.1 + 5), height = 32, limitsize = FALSE)
    
  }
  
}

#Save integrated results
saveRDS(stageSummary, file.path(objDir, "crossstage_integrated_stage_contribution.rds"))
saveRDS(crossSummary, file.path(objDir, "crossstage_integrated_population_contribution.rds"))
write.xlsx(list(
  Within_stage = stageSummary,
  Cross_stage = crossSummary,
  Celltype = stageSummary %>% filter(resolution == "celltype"),
  Lineage = stageSummary %>% filter(resolution == "lineage"),
  Broad = stageSummary %>% filter(resolution == "broad"),
  Pair_level = paircomplete,
  Validation = stageSummaryCheck,
  Abundance_validation = stageabundanceCheck),
  file.path(popintDir, "integrated_population_contribution.xlsx"))




###HOX CPM barcharts per anatomical location for both embryo and adult
#Intended to mimic figure 4 of the manuscript
#I already do something very similar in SPG_Plotting, but opted to do it again here with the desired
#cosmetic parameters to ensure I can more easily find the exact figures and associated code since the 
#stuff in plotting was from quite a while ago.
hoxcpmlist = list()

for(s in c("embryo", "adult")) {
  
  pbulkcpm = readRDS(file.path(objDir, paste0(s, "_sample_aggregated_cpm.rds")))
  sampmeta = readRDS(file.path(objDir, paste0(s, "_posteriority.rds"))) %>%
    dplyr::select(
      sample, tissue, individual) %>%
    distinct()
  
  stopifnot(
    !anyDuplicated(sampmeta$sample),
    setequal(colnames(pbulkcpm), sampmeta$sample))
  
  hoxgenes = grep("^HOX[ABCD]([1-9]|1[0-3])$", rownames(pbulkcpm), value = TRUE)
  
  hoxcpmlist[[s]] = as.data.frame(
    as.matrix(pbulkcpm[hoxgenes, , drop = FALSE])) %>%
    tibble::rownames_to_column("gene") %>%
    pivot_longer(
      cols = -gene,
      names_to = "sample",
      values_to = "CPM") %>%
    left_join(
      sampmeta,
      by = "sample") %>%
    mutate(
      devstage = s)
  
}

hoxcpm = bind_rows(hoxcpmlist)

#Calculate mean CPM per anotomical location (since adult has 3 replicates)
tissuehoxcpm = hoxcpm %>%
  group_by(
    devstage, tissue, gene) %>%
  summarise(
    meanCPM = mean(CPM),
    sdCPM = ifelse(n() > 1, sd(CPM), NA_real_),
    nSamples = n(),
    .groups = "drop") %>%
  group_by(
    devstage, tissue) %>%
  mutate(
    totalHOXCPM = sum(meanCPM),
    relativeCPM = (meanCPM / totalHOXCPM) * 100) %>%
  ungroup()

#Validate
hoxcpmcheck = tissuehoxcpm %>%
  group_by(
    devstage, tissue) %>%
  summarise(
    nSamples = dplyr::first(nSamples),
    nGenes = n(),
    totalCPM = sum(meanCPM),
    relativeTotal = sum(relativeCPM),
    .groups = "drop")

stopifnot(
  all(is.finite(hoxcpm$CPM)),
  all(hoxcpm$CPM >= 0),
  all(hoxcpmcheck$totalCPM > 0),
  all(abs(hoxcpmcheck$relativeTotal - 100) < 1e-6))

print(hoxcpmcheck, n = Inf) #Should all be 100

#Set order and colors
hoxorder = unique(tissuehoxcpm$gene)
hoxorder = hoxorder[order(substr(hoxorder, 4, 4), as.numeric(sub("^HOX[ABCD]", "", hoxorder)))]
tissuehoxcpm$gene = factor(tissuehoxcpm$gene, levels = hoxorder)

indivhoxcols = c(
  setNames(colorRampPalette(c("#E6D8BC", "#AA7A2C"), space = "Lab")(13), paste0("HOXA", 1:13)),
  setNames(colorRampPalette(c("#B6C0D5", "#233672"), space = "Lab")(13), paste0("HOXB", 1:13)),
  setNames(colorRampPalette(c("#BCCDB5", "#315427"), space = "Lab")(13), paste0("HOXC", 1:13)),
  setNames(colorRampPalette(c("#EEB5B5", "#CC2127"), space = "Lab")(13), paste0("HOXD", 1:13))
)

#Generate barplots
for(s in c("embryo", "adult")) {
  
  plotdata = tissuehoxcpm %>%
    filter(
      devstage == s)
  
  if(s == "adult") {
    plotdata$tissue = factor(plotdata$tissue, levels = c("Neck", "Bicep", "LowBack", "Thigh", "Uropygium"))
  } else {
    plotdata$tissue = factor(plotdata$tissue, levels = c("EmbUpper", "EmbFore", "EmbLower", "EmbHind"))
  }
  
  #Get total CPM labels
  cpmlabels = plotdata %>%
    dplyr::select(
      tissue, totalHOXCPM) %>%
    distinct()
  
  #Plot absolute CPM
  cpmbar = ggplot(plotdata,
                  aes(x = tissue, y = meanCPM, fill = gene)) +
    geom_col(
      width = 0.3,
      position = position_stack(reverse = TRUE)) +
    scale_fill_manual(
      values = indivhoxcols,
      limits = hoxorder,
      breaks = hoxorder,
      drop = FALSE) +
    scale_y_continuous(
      expand = expansion(mult = c(0, 0.05))) +
    labs(
      title = paste0("Tissue level HOX expression - ", s),
      x = "Anatomical location",
      y = ifelse(s == "adult", "Mean CPM", "CPM"),
      fill = "HOX gene") +
    guides(
      fill = guide_legend(ncol = 2, nrow = 21)) + 
    theme_bw() +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.minor.y = element_blank())
  
  #Plot relative CPM
  relacpmbar = ggplot(plotdata,
                      aes(x = tissue, y = relativeCPM, fill = gene)) +
    geom_col(
      width = 0.3,
      position = position_stack(reverse = TRUE)) +
    geom_text(
      data = cpmlabels,
      aes(x = tissue, y = 103, label = paste0(scales::comma(totalHOXCPM, accuracy = 0.1), " CPM")),
      inherit.aes = FALSE,
      size = 3,
      fontface = "bold") + 
    scale_fill_manual(
      values = indivhoxcols,
      limits = hoxorder,
      breaks = hoxorder,
      drop = FALSE) +
    scale_y_continuous(
      breaks = seq(0, 100, 25),
      expand = expansion(mult = c(0, 0))) +
    coord_cartesian(
      ylim = c(0, 110)) +
    labs(
      title = paste0("Relative tissue level HOX expression - ", s),
      x = "Anatomical location",
      y = "Relative HOX expression (%)",
      fill = "HOX gene"
    ) +
    guides(
      fill = guide_legend(ncol = 2, nrow = 21)) + 
    theme_bw() +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.minor.y = element_blank())
  
  #Save
  ggsave(file.path(hoxcpmDir, paste0(s, "_HOX_stacked_CPM.pdf")), cpmbar, width = 10, height = 8)
  ggsave(file.path(hoxcpmDir, paste0(s, "_HOX_relative_CPM.pdf")), relacpmbar, width = 10, height = 8)
  
}

#Save underlying data
saveRDS(tissuehoxcpm, file.path(objDir, "crossstage_tissue_HOX_CPM.rds"))
write.xlsx(list(Sample_CPM = hoxcpm, Tissue_mean_CPM = tissuehoxcpm, Validation = hoxcpmcheck),
           file.path(hoxcpmDir, "tissue_HOX_CPM.xlsx"))



###Received instruction to include a robustness check as well to assess whether differences identified in the integrated panels
###Was the result of a biological or technical effect
matchresolutions = c("tissue", "lineage", "broad")
matchkeys = c("resolution", "population", "comparison", "gene")
matchcompkeys = c("resolution", "population", "comparison")

#Get eligible genes
matcheligible = generanks %>%
  filter(
    resolution %in% matchresolutions,
    geneset %in% c("HOX", "SPGs_noHOX")) %>%
  mutate(
    gene = as.character(gene),
    population = as.character(population)) %>%
  dplyr::select(
    resolution, population, comparison, gene, geneset, adultFC, embryoFC)

stopifnot(
  !anyDuplicated(matcheligible[, matchkeys]))

matchfeatureslist = list()

for(s in c("embryo", "adult")) {
  
  message("Working on ", s)
  
  #Load post QC Seurat object
  matchUM = readRDS(file.path(objDir, paste0(s, "_UM.rds")))
  matchUM = JoinLayers(matchUM, assay = "RNA")
  
  #Set annotations
  anno = parms[[paste0(s, "_annotation")]]
  linLookup = setNames(sapply(anno, function(x) x$lineage), sub("^clus", "", names(anno)))
  broadLookup = setNames(sapply(anno, function(x) x$broad_lineage), sub("^clus", "", names(anno)))
  matchUM$lineage = unname(linLookup[as.character(matchUM$seurat_clusters)])
  matchUM$broad = unname(broadLookup[as.character(matchUM$seurat_clusters)])
  
  stopifnot(
    !anyNA(matchUM$lineage),
    !anyNA(matchUM$broad))
  
  cellmeta = matchUM[[]]
  matchcounts = LayerData(matchUM, assay = "RNA", layer = "counts")
  
  for(i in matchresolutions) {
    
   message("Getting matching characteristics for ", s, " - ", i) 
    
    #Load data
    if(i == "tissue") {
      matchFC = readRDS(file.path(objDir, paste0(s, "_geneFC.rds"))) %>%
        mutate(
          population = "Whole tissue",
          group.ant = sample.ant,
          group.post = sample.post)
      
      matchmeta = readRDS(file.path(objDir, paste0(s, "_posteriority.rds"))) %>%
        transmute(
          sample, 
          group = sample,
          population = "Whole tissue") %>%
        left_join(
          cellmeta %>% 
            dplyr::count(sample, name = "nCells"), 
          by = "sample")
      
      matchbulk = readRDS(file.path(objDir, paste0(s, "_sample_aggregated.rds")))
    } else {
      matchFC = readRDS(file.path(objDir, paste0(s, "_geneFC_", i, ".rds")))
      matchmeta = readRDS(file.path(objDir, paste0(s, "_", i, "_metadata.rds")))
      matchbulk = readRDS(file.path(objDir, paste0(s, "_", i, "_aggregated.rds")))
    }
    
    #Filter
    matchFC = matchFC %>%
      mutate(
        resolution = i,
        gene = as.character(gene),
        population = as.character(population)) %>%
      semi_join(
        matcheligible,
        by = matchkeys)
    
    if(nrow(matchFC) == 0) next
    
    matchgenes = unique(as.character(matchFC$gene))
    matchgroups = unique(c(
      as.character(matchFC$group.ant),
      as.character(matchFC$group.post)))
    
    stopifnot( #Check
      all(matchgenes %in% rownames(matchcounts)),
      all(matchgenes %in% rownames(matchbulk)),
      all(matchgroups %in% matchmeta$group),
      all(matchgroups %in% colnames(matchbulk)))
    
    detectlist = list()
    
    for(g in matchgroups) {
      
      groupmeta = matchmeta %>%
        filter(
          group == g)
      
      stopifnot(nrow(groupmeta) == 1)
      
      if(i == "tissue") {
        groupcells = rownames(cellmeta)[cellmeta$sample == groupmeta$sample]
      } else {
        groupcells = rownames(cellmeta)[cellmeta$sample == groupmeta$sample & cellmeta[[i]] == groupmeta$population]
      }
      
      stopifnot( #Check
        length(groupcells) == groupmeta$nCells,
        length(groupcells) > 0)
      
      groupcounts = as(matchcounts[matchgenes, groupcells, drop = FALSE], "dgCMatrix")
      
      stopifnot( #Check vs existing pseudobulk counts
        all(abs(Matrix::rowSums(groupcounts) - matchbulk[matchgenes, g]) < 1e-6))
      
      detectlist[[g]] = data.frame(
        gene = matchgenes,
        group = g,
        detection = Matrix::rowSums(groupcounts > 0) / length(groupcells))
      
    }
    
    detectiondata = bind_rows(detectlist)
    
    #Combine expression and detection characteristics
    matchfeatureslist[[paste0(s, "_", i)]] = matchFC %>%
      left_join(
        detectiondata %>%
          dplyr::rename(
            group.ant = group,
            detect.ant = detection),
        by = c("gene", "group.ant")) %>%
      left_join(
        detectiondata %>%
          dplyr::rename(
            group.post = group,
            detect.post = detection),
        by = c("gene", "group.post")) %>%
      group_by(
        resolution, population, comparison, gene) %>%
      summarise(
        meanCPM = mean((CPM.ant + CPM.post) / 2),
        detection = mean((detect.ant + detect.post) / 2),
        meanFC = mean(log2FC),
        .groups = "drop") %>%
      mutate(
        devstage = s)
    
    rm(matchbulk, groupcounts, detectiondata, detectlist) #Remove to reduce memory strain
    gc()
    
  }
  
  rm(matchUM, matchcounts, cellmeta) #Remove to reduce memory strain
  gc()
  
}

matchfeatures = bind_rows(matchfeatureslist)

