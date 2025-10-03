# Pie
{
  rm(list = ls())
  library(ggplot2)

  output.dir = "PieChart"
  dir.create(output.dir, showWarnings = F)

  sample.colors = c("sub" = "#264653", "ort" = "#E76F51")

  meta.df = read.delim("meta.txt", header = T, as.is = T)
  meta.df$MajorType = meta.df$CellType
  meta.df[which(meta.df$CellType %in% c("Myeloid", "DC")),"MajorType"] = "Myeloid"
  meta.df[which(meta.df$CellType %in% c("Plasma", "B_Cell")),"MajorType"] = "B_Cell"
  meta.df[which(meta.df$CellType %in% c("Epi", "Mesen")),"MajorType"] = "Tumor"

  type.array = unique(meta.df$MajorType)
  for(i in 1:length(type.array)) {
    tmp.type = type.array[i]
    tmp.meta = subset(meta.df, MajorType == tmp.type)
    plot.df = data.frame(table(tmp.meta$sample))
    colnames(plot.df) = c("Cluster", "Count")

    merged.plot = ggplot(plot.df, aes(x = "", y = Count, fill = Cluster)) +
    geom_bar(stat = "identity", width = 1) +
    scale_fill_manual(values = sample.colors) +
    coord_polar(theta = "y") +
    theme_void()

    pdf(paste0(output.dir, "/", tmp.type, ".piechart.pdf"))
    print(merged.plot)
    dev.off()
  }

  color.df = read.delim("CellType.Color.txt", header = T, as.is = T)
  color.array = color.df$Color
  names(color.array) = color.df$CellType

  # Sub
  tmp.meta = subset(meta.df, sample == "sub")
  plot.df = data.frame(table(tmp.meta$CellType))
  colnames(plot.df) = c("Cluster", "Count")

  merged.plot = ggplot(plot.df, aes(x = "", y = Count, fill = Cluster)) +
  geom_bar(stat = "identity", width = 1) +
  scale_fill_manual(values = color.array) +
  coord_polar(theta = "y") +
  theme_void()

  pdf(paste0(output.dir, "/sub.piechart.pdf"))
  print(merged.plot)
  dev.off()

  # Ort
  tmp.meta = subset(meta.df, sample == "ort")
  plot.df = data.frame(table(tmp.meta$CellType))
  colnames(plot.df) = c("Cluster", "Count")

  merged.plot = ggplot(plot.df, aes(x = "", y = Count, fill = Cluster)) +
  geom_bar(stat = "identity", width = 1) +
  scale_fill_manual(values = color.array) +
  coord_polar(theta = "y") +
  theme_void()

  pdf(paste0(output.dir, "/ort.piechart.pdf"))
  print(merged.plot)
  dev.off()
}

# Proportion Barplot
{
  rm(list = ls())

  library(dplyr)
  library(ggplot2)

  output.dir = "Barplot"
  meta.df = read.delim("meta.txt", header = T, as.is = T)
  meta.df = subset(meta.df, sample == "CKP_tumor")
  type.df = read.delim("Type.txt", header = T, as.is = T)
  color.df = read.delim("CellType.Color.txt", header = T, as.is = T)

  meta.df$leiden <- as.character(meta.df$leiden)
  type.df$Cluster <- as.character(type.df$Cluster)

  meta.df <- meta.df %>%
    left_join(type.df, by = c("leiden" = "Cluster"))

  type_ratio <- meta.df %>%
    count(Type) %>%
    mutate(Ratio = n / sum(n))

  type_colors <- setNames(color.df$Color, color.df$CellType)
  type_ratio$Type = factor(type_ratio$Type, levels = color.df$CellType)

  bar.plot = ggplot(type_ratio, aes(x = "", y = Ratio, fill = Type)) +
    geom_bar(stat = "identity", width = 0.5) +
    scale_fill_manual(values = type_colors) +
    coord_flip() +
    theme_minimal() +
    labs(x = NULL, y = "Ratio") +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      legend.title = element_blank()
    )

  pdf(paste0(output.dir, "/CKP.Type.barplot.pdf"), height = 2, width = 5)
  print(bar.plot)
  dev.off()
}

# SCENIC Heatmap - Cell Level
{
  rm(list = ls())
  library(ggplot2)
  library(data.table)
  library(reshape2)
  library(ComplexHeatmap)
  library(colorRamp2)
  library(RColorBrewer)
  
  x.getPalette <- colorRampPalette(brewer.pal(12, "Paired"))
  
  output.dir = "pysceninc"
  dir.create(output.dir, showWarnings = F)
  
  auc.df = as.data.frame(fread('AUC.txt', header = T))
  auc.df[,1] = NULL
  
  meta.df = read.delim('meta.txt', header = T, as.is = T)
  rownames(meta.df) = meta.df[,1]
  
  rownames(auc.df) = rownames(meta.df)
  z.auc.df = as.data.frame(sapply(auc.df, function(x){(x-mean(x))/sd(x)}))
  rownames(z.auc.df) = rownames(auc.df)
  
  t.plot.df = z.auc.df
  plot.df = as.data.frame(t(t.plot.df))

  sample.array = colnames(plot.df)
  sub.cells = rownames(subset(meta.df, sample == "sub"))
  ort.cells = rownames(subset(meta.df, sample == "ort"))
  sample.array[which(sample.array %in% sub.cells)] = "sub"
  sample.array[which(sample.array %in% ort.cells)] = "ort"
  
  col.list = list(Pathology = c(sub = "#264653", ort = "#E76F51"))
  sample.anno = columnAnnotation(Pathology = sample.array, col = col.list)
  
  z.row.ord = hclust(dist(plot.df, method = "manhattan"), method = "ward.D2" )$order
  z.row.ord = c(1:nrow(plot.df))
  z.col.ord = hclust(dist(as.data.frame(t(plot.df)), method = "manhattan"), method = "ward.D2")$order
  
  z.col.index = c(1:ncol(plot.df))
  z.gene.anno = columnAnnotation(foo = anno_mark(at = z.col.index, labels = colnames(plot.df)[z.col.index], side = 'bottom'))
  
  group_colors <- c(sub = "#264653", ort = "#E76F51")
  column_ha <- HeatmapAnnotation(
    group = sample.array,
    col = list(group = group_colors)
  )

  z.heatmap = Heatmap(plot.df, col = colorRamp2(c(as.numeric(quantile(as.matrix(plot.df)))), c("#0049D3", "#B7DFFE", "white", "#FEB7B7", "#FF0000")), row_names_side = "left",
  heatmap_legend_param = list(title = "Z-Score", grid_height = unit(0.1, "cm"), grid_width = unit(3, "mm")), width = unit(70, "cm"), show_column_names = FALSE, show_row_names = FALSE,
  top_annotation = column_ha)
    
  pdf(paste0(output.dir, "/Whole.CellLevel.Heatmap.pdf"), width = 40, height = 20)
  print(z.heatmap)
  dev.off()


  z.heatmap = Heatmap(plot.df, col = colorRamp2(c(as.numeric(quantile(as.matrix(plot.df)))), c("#0049D3", "#B7DFFE", "white", "#FEB7B7", "#FF0000")), row_names_side = "left",
  heatmap_legend_param = list(title = "Z-Score", grid_height = unit(0.1, "cm"), grid_width = unit(3, "mm")), width = unit(70, "cm"), show_column_names = FALSE, show_row_names = FALSE,
  top_annotation = column_ha, column_order = c(sub.cells, ort.cells))
    
  pdf(paste0(output.dir, "/Whole.CellLevel.Heatmap.order.pdf"), width = 40, height = 20)
  print(z.heatmap)
  dev.off()

  # Capping
  plot.mat = as.matrix(plot.df)
  plot.mat[plot.mat>1] = 1
  plot.mat[plot.mat<-1] = -1
  c.plot.df = as.data.frame(plot.mat)
  c.heatmap = Heatmap(c.plot.df, col = colorRamp2(c(-1,-0.5,0,0.5,1), c("#0049D3", "#B7DFFE", "white", "#FEB7B7", "#FF0000")), row_names_side = "left",
  heatmap_legend_param = list(title = "Z-Score", grid_height = unit(0.1, "cm"), grid_width = unit(3, "mm")), width = unit(37, "cm"), show_column_names = FALSE, show_row_names = TRUE,
  top_annotation = column_ha, column_order = c(mcad.cells, nmcad.cells), row_order = rownames(target.df))
    
  pdf(paste0(output.dir, "/TopBot10.CellLevel.Heatmap.order.capping.pdf"), width = 20, height = 6)
  print(c.heatmap)
  dev.off()
}

# SubQ vs Ort DEG volcano
{
  # Volcano Markers
  {
    rm(list = ls())
    library(ggplot2)
    library(ggrepel)
    library(Cairo)
    
    marker.files = Sys.glob("sample.marker.txt")
    for(i in 1:length(marker.files)) {
      marker.file = marker.files[i]
      sub.output.dir = paste0(dirname(marker.file), "/Volcano")
      dir.create(sub.output.dir, showWarnings = F)
      tot.marker.df = read.delim(marker.file, header = T, as.is = T, row.names = 1)
      clusters = unique(paste0(as.character(sapply(colnames(tot.marker.df), function(x){strsplit(x, "_")[[1]][1]}))))
      for(l in 1:length(clusters)) {
        tmp.cluster = clusters[l]
        output.dir = paste0(sub.output.dir, "/", tmp.cluster)
        dir.create(output.dir, showWarnings = F)
        marker.df = data.frame(gene = tot.marker.df[,paste0(tmp.cluster, "_names")], p_val = tot.marker.df[,paste0(tmp.cluster, "_pvals")], logFC = tot.marker.df[,paste0(tmp.cluster, "_logfoldchanges")])
        rownames(marker.df) = marker.df$gene
        
        # Remove RP
        b.index = intersect(which(substr(rownames(marker.df), 0, 2) == "Rp"), grep("-", rownames(marker.df)))
        if(length(b.index) > 0) {
          marker.df = marker.df[-b.index,]
        }
        
        # Remove MT
        b.index = which(substr(rownames(marker.df), 0, 2) == "mt")
        if(length(b.index) > 0) {
          marker.df = marker.df[-b.index,]
        }
        
        marker.df$logP = -log10(marker.df$p_val)
        inf.array = which(marker.df$logP == "Inf")
        if(length(inf.array) > 0) {
          marker.df[inf.array,"logP"] = max(marker.df[-inf.array,"logP"])
        }
        
        sig.marker.df = subset(marker.df, p_val < 0.05 & abs(logFC) >= 0.25)
        sig.marker.df$AUC = abs(sig.marker.df$logFC * sig.marker.df$logP)
        down.sig.df = subset(sig.marker.df, logFC <= 0)
        down.sig.df = down.sig.df[order(down.sig.df$AUC, decreasing = T),]
        up.sig.df = subset(sig.marker.df, logFC >= 0)
        up.sig.df = up.sig.df[order(up.sig.df$AUC, decreasing = T),]
        write.table(rownames(down.sig.df), paste0(output.dir, "/GOBP.DOWN.input.txt"), col.names = F, row.names = F, quote = F,  sep = "\t")
        write.table(rownames(up.sig.df), paste0(output.dir, "/GOBP.UP.input.txt"), col.names = F, row.names = F, quote = F,  sep = "\t")
        
        if(nrow(down.sig.df) < 5) {
          down.gene.df = down.sig.df[1:nrow(down.sig.df),]
        } else {
          down.gene.df = down.sig.df[1:10,]
        }
        
        if(nrow(up.sig.df) < 5) {
          up.gene.df = up.sig.df[1:nrow(up.sig.df),]
        } else {
          up.gene.df = up.sig.df[1:10,]
        }
        
        # Volcano
        vol.plot = ggplot() +
          geom_point(data = marker.df, aes(x = logFC, y = logP), colour = "grey", size = 5) +
          geom_point(data = down.sig.df, aes(x = logFC, y = logP), colour = "blue", size = 5) +
          geom_point(data = up.sig.df, aes(x = logFC, y = logP), colour = "red", size = 5) +
          geom_vline(xintercept = -0.25, linetype = "dashed", size = 2) +
          geom_vline(xintercept = 0.25, linetype = "dashed", size = 2) +
          geom_hline(yintercept = -log10(0.05), linetype = "dashed", size = 2) +
          geom_label_repel(data = down.gene.df, aes(x = logFC, y = logP, label = gene, fill = "blue"), size = 10, colour="white", segment.colour="blue", fontface = 'bold', segment.size = 1) +
          geom_label_repel(data = up.gene.df, aes(x = logFC, y = logP, label = gene, fill = "red"), size = 10, colour="white", segment.colour="red", fontface = 'bold', segment.size = 1) +
          scale_fill_manual(values = c("blue", "red")) +
          xlim(c(-ceiling(max(abs(marker.df$logFC))),ceiling(max(abs(marker.df$logFC))))) +
          ylim(c(0,ceiling(max(marker.df$logP)))) +
          ylab("-log10(pvalue)") +
          xlab("log(FoldChange)") +
          ggtitle(gsub("X", "C", tmp.cluster)) +
          theme_classic(base_size = 50, base_family = 'bold') +
          theme(legend.position = "none", strip.background = element_blank(), panel.background = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.line = element_line(colour = "black", size = 2), axis.title.y = element_text(face = 'bold'), axis.text.y = element_text(face = 'bold'), axis.text.x = element_text(face = 'bold'), axis.title.x = element_text(face = 'bold'), plot.title = element_text(face = 'bold', hjust = 0.5))
        
        out.file = paste0(output.dir, "/Volcano.marker.png")
        CairoPNG(out.file, width = 1000, height = 1000)
        print(vol.plot)
        dev.off()
      }

      # Capping logFC
      for(l in 1:length(clusters)) {
        tmp.cluster = clusters[l]
        output.dir = paste0(sub.output.dir, "/", tmp.cluster)
        dir.create(output.dir, showWarnings = F)
        marker.df = data.frame(gene = tot.marker.df[,paste0(tmp.cluster, "_names")], p_val = tot.marker.df[,paste0(tmp.cluster, "_pvals")], logFC = tot.marker.df[,paste0(tmp.cluster, "_logfoldchanges")])
        rownames(marker.df) = marker.df$gene


        
        # Remove RP
        b.index = intersect(which(substr(rownames(marker.df), 0, 2) == "Rp"), grep("-", rownames(marker.df)))
        if(length(b.index) > 0) {
          marker.df = marker.df[-b.index,]
        }
        
        # Remove MT
        b.index = which(substr(rownames(marker.df), 0, 2) == "mt")
        if(length(b.index) > 0) {
          marker.df = marker.df[-b.index,]
        }
        
        marker.df$logP = -log10(marker.df$p_val)
        inf.array = which(marker.df$logP == "Inf")
        if(length(inf.array) > 0) {
          marker.df[inf.array,"logP"] = max(marker.df[-inf.array,"logP"])
        }

        # Capping logFC
        marker.df[which(marker.df$logFC > 50),"logFC"] = 50
        marker.df[which(marker.df$logFC < -50),"logFC"] = -50
        
        sig.marker.df = subset(marker.df, p_val < 0.05 & abs(logFC) >= 0.25)
        sig.marker.df$AUC = abs(sig.marker.df$logFC * sig.marker.df$logP)
        down.sig.df = subset(sig.marker.df, logFC <= 0)
        down.sig.df = down.sig.df[order(down.sig.df$AUC, decreasing = T),]
        up.sig.df = subset(sig.marker.df, logFC >= 0)
        up.sig.df = up.sig.df[order(up.sig.df$AUC, decreasing = T),]
        write.table(rownames(down.sig.df), paste0(output.dir, "/GOBP.DOWN.input.txt"), col.names = F, row.names = F, quote = F,  sep = "\t")
        write.table(rownames(up.sig.df), paste0(output.dir, "/GOBP.UP.input.txt"), col.names = F, row.names = F, quote = F,  sep = "\t")
        
        if(nrow(down.sig.df) < 5) {
          down.gene.df = down.sig.df[1:nrow(down.sig.df),]
        } else {
          down.gene.df = down.sig.df[1:10,]
        }
        
        if(nrow(up.sig.df) < 5) {
          up.gene.df = up.sig.df[1:nrow(up.sig.df),]
        } else {
          up.gene.df = up.sig.df[1:10,]
        }
        
        # Volcano
        vol.plot = ggplot() +
          geom_point(data = marker.df, aes(x = logFC, y = logP), colour = "grey", size = 5) +
          geom_point(data = down.sig.df, aes(x = logFC, y = logP), colour = "blue", size = 5) +
          geom_point(data = up.sig.df, aes(x = logFC, y = logP), colour = "red", size = 5) +
          geom_vline(xintercept = -0.25, linetype = "dashed", size = 2) +
          geom_vline(xintercept = 0.25, linetype = "dashed", size = 2) +
          geom_hline(yintercept = -log10(0.05), linetype = "dashed", size = 2) +
          geom_label_repel(data = down.gene.df, aes(x = logFC, y = logP, label = gene, fill = "blue"), size = 10, colour="white", segment.colour="blue", fontface = 'bold', segment.size = 1) +
          geom_label_repel(data = up.gene.df, aes(x = logFC, y = logP, label = gene, fill = "red"), size = 10, colour="white", segment.colour="red", fontface = 'bold', segment.size = 1) +
          scale_fill_manual(values = c("blue", "red")) +
          xlim(c(-ceiling(max(abs(marker.df$logFC))),ceiling(max(abs(marker.df$logFC))))) +
          ylim(c(0,ceiling(max(marker.df$logP)))) +
          ylab("-log10(pvalue)") +
          xlab("log(FoldChange)") +
          ggtitle(gsub("X", "C", tmp.cluster)) +
          theme_classic(base_size = 50, base_family = 'bold') +
          theme(legend.position = "none", strip.background = element_blank(), panel.background = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.line = element_line(colour = "black", size = 2), axis.title.y = element_text(face = 'bold'), axis.text.y = element_text(face = 'bold'), axis.text.x = element_text(face = 'bold'), axis.title.x = element_text(face = 'bold'), plot.title = element_text(face = 'bold', hjust = 0.5))
        
        out.file = paste0(output.dir, "/Volcano.marker.cap.png")
        CairoPNG(out.file, width = 1000, height = 1000)
        print(vol.plot)
        dev.off()
      }
    }
  }
}

# SubQ vs Ort FGSEA
{
    rm(list = ls())
    library(fgsea)
    library(msigdbr)
    library(xlsx)
    library(dplyr)
    library(ggplot2)
    marker.files = Sys.glob("sample.marker.txt")
    for(x in 1:length(marker.files)) {
      marker.file = marker.files[x]
      marker.df = read.delim(marker.file, header = T, as.is = T, row.names = 1)
      output.dir = paste0(dirname(marker.file), "/fgsea")
      dir.create(output.dir, showWarnings = F)
      marker.df = marker.df[,grep("ort_", colnames(marker.df))]
      rownames(marker.df) = marker.df$gene
      sig.df = marker.df
      input.array = sig.df[,"ort_scores"]
      names(input.array) = sig.df[,"ort_names"]
      
      # Hallmark
      hm.dir = paste0(output.dir, "/HALLMARK")
      dir.create(hm.dir, showWarnings = F)
      genesets_5 = msigdbr(species = "mouse", category = "H")
      tmp_list = split(x = genesets_5$gene_symbol, f = genesets_5$gs_name)
      fgseaRes <- fgsea(pathways = tmp_list, stats = input.array, minSize = 15, maxSize  = 3000)
      output.mat = as.matrix(fgseaRes)
      write.table(output.mat, paste0(hm.dir, "/HALLMARK.txt"), col.names = T, row.names = F, sep = "\t", quote = F)
      output.df = read.delim(paste0(hm.dir, "/HALLMARK.txt"), header = T, as.is = T)
      #write.xlsx(output.df, paste0(hm.dir, "/HALLMARK.xlsx"), row.names = F, append = T)
      
      fgseaResTidy <- fgseaRes %>%  as_tibble() %>% arrange(desc(NES))
      pdf(paste0(hm.dir, "/HALLMARK.pdf"))
      print(ggplot(fgseaResTidy, aes(reorder(pathway, NES), NES)) +
              geom_col(aes(fill=padj<0.05)) +
              coord_flip() +
              labs(x="Pathway", y="Normalized Enrichment Score",
                  title="HALLMARK Pathway") + 
              theme_minimal())
      dev.off()
      
      sig.fgseaResTidy <- subset(fgseaResTidy, padj < 0.05)
      if(nrow(sig.fgseaResTidy) > 0) {
          pdf(paste0(hm.dir, "/HALLMARK.sig.pdf"))
          print(ggplot(sig.fgseaResTidy, aes(reorder(pathway, NES), NES)) +
          geom_col(aes(fill=padj)) +
          coord_flip() +
          labs(x="Pathway", y="Normalized Enrichment Score",
              title="HALLMARK Pathway") + 
          theme_minimal())
          dev.off()

          path.dir = paste0(hm.dir, "/Pathway")
          dir.create(path.dir, showWarnings = F)
          path.array = subset(fgseaResTidy, padj < 0.05)$pathway
          if(length(path.array) > 0) {
              for(l in 1:length(path.array)) {
              tmp.path = path.array[l]
              tmp.es = as.numeric(subset(fgseaResTidy, pathway == tmp.path)[1,"ES"])
              tmp.pval = round(as.numeric(subset(fgseaResTidy, pathway == tmp.path)[1,"pval"]),digits=6)
              tmp.nes = round(as.numeric(subset(fgseaResTidy, pathway == tmp.path)[1,"NES"]),digits=6)
              pdf(paste0(path.dir, "/", tmp.path, ".pdf"), width = 4, height = 4)
              print(plotEnrichment(tmp_list[[tmp.path]], input.array)
                  + labs(title=tmp.path)
                  + annotate(geom = "text", x = (length(input.array)*(2/3)), y = (tmp.es*(11/12)), hjust = 0, label = paste0("P = ", tmp.pval, "\n", "NES = ", tmp.nes)), hjust = "left")
              dev.off()
              }
          }
      }

      # KEGG
      kegg.dir = paste0(output.dir, "/KEGG")
      dir.create(kegg.dir, showWarnings = F)
      genesets_1 = msigdbr(species = "mouse", category = "C2", subcategory = "CP:KEGG")
      tmp_list = split(x = genesets_1$gene_symbol, f = genesets_1$gs_name)
      fgseaRes <- fgsea(pathways = tmp_list, stats = input.array, minSize = 15, maxSize  = 500)
      output.mat = as.matrix(fgseaRes)
      write.table(output.mat, paste0(kegg.dir, "/KEGG.txt"), col.names = T, row.names = F, sep = "\t", quote = F)
      output.df = read.delim(paste0(kegg.dir, "/KEGG.txt"), header = T, as.is = T)
      #write.xlsx(output.df, paste0(kegg.dir, "/KEGG.xlsx"), row.names = F, append = T)
      
      fgseaResTidy <- fgseaRes %>%  as_tibble() %>% arrange(desc(NES))
      pdf(paste0(kegg.dir, "/KEGG.pdf"))
      print(ggplot(fgseaResTidy, aes(reorder(pathway, NES), NES)) +
      geom_col(aes(fill=padj<0.05)) +
      coord_flip() +
      labs(x="Pathway", y="Normalized Enrichment Score",
          title="KEGG Pathway") + 
      theme_minimal())
      dev.off()

      sig.fgseaResTidy <- subset(fgseaResTidy, padj < 0.05)
      if(nrow(sig.fgseaResTidy) > 0) {
          pdf(paste0(kegg.dir, "/KEGG.sig.pdf"))
          print(ggplot(sig.fgseaResTidy, aes(reorder(pathway, NES), NES)) +
              geom_col(aes(fill=padj)) +
              coord_flip() +
              labs(x="Pathway", y="Normalized Enrichment Score",
                  title="KEGG Pathway") + 
              theme_minimal())
          dev.off()

          path.array = subset(fgseaResTidy, padj < 0.05)$pathway
          path.dir = paste0(kegg.dir, "/Pathway")
          dir.create(path.dir, showWarnings = F)
          if(length(path.array) > 0) {
              for(l in 1:length(path.array)) {
              tmp.path = path.array[l]
              tmp.es = as.numeric(subset(fgseaResTidy, pathway == tmp.path)[1,"ES"])
              tmp.pval = round(as.numeric(subset(fgseaResTidy, pathway == tmp.path)[1,"pval"]),digits=6)
              tmp.nes = round(as.numeric(subset(fgseaResTidy, pathway == tmp.path)[1,"NES"]),digits=6)
              pdf(paste0(path.dir, "/", tmp.path, ".pdf"), width = 4, height = 4)
              print(plotEnrichment(tmp_list[[tmp.path]], input.array)
                      + labs(title=tmp.path)
                      + annotate(geom = "text", x = (length(input.array)*(2/3)), y = (tmp.es*(11/12)), hjust = 0, label = paste0("P = ", tmp.pval, "\n", "NES = ", tmp.nes)), hjust = "left")
              dev.off()
              }
          }
      }
      
      # REACTOME
      reac.dir = paste0(output.dir, "/REACTOME")
      dir.create(reac.dir, showWarnings = F)
      genesets_2 = msigdbr(species = "mouse", category = "C2", subcategory = "CP:REACTOME")
      tmp_list = split(x = genesets_2$gene_symbol, f = genesets_2$gs_name)
      fgseaRes <- fgsea(pathways = tmp_list, stats = input.array, minSize = 15, maxSize  = 500)
      output.mat = as.matrix(fgseaRes)
      write.table(output.mat, paste0(reac.dir, "/REACTOME.txt"), col.names = T, row.names = F, sep = "\t", quote = F)
      output.df = read.delim(paste0(reac.dir, "/REACTOME.txt"), header = T, as.is = T)
      #write.xlsx(output.df, paste0(reac.dir, "/REACTOME.xlsx"), row.names = F, append = T)
      
      fgseaResTidy <- fgseaRes %>%  as_tibble() %>% arrange(desc(NES))
      pdf(paste0(reac.dir, "/REACTOME.pdf"))
      print(ggplot(fgseaResTidy, aes(reorder(pathway, NES), NES)) +
              geom_col(aes(fill=padj<0.05)) +
              coord_flip() +
              labs(x="Pathway", y="Normalized Enrichment Score",
                  title="REACTOME Pathway") + 
              theme_minimal())
      dev.off()
      
      sig.fgseaResTidy <- subset(fgseaResTidy, padj < 0.05)
      if(nrow(sig.fgseaResTidy) > 0) {
          pdf(paste0(reac.dir, "/REACTOME.sig.pdf"))
          print(ggplot(sig.fgseaResTidy, aes(reorder(pathway, NES), NES)) +
              geom_col(aes(fill=padj)) +
              coord_flip() +
              labs(x="Pathway", y="Normalized Enrichment Score",
                  title="REACTOME Pathway") + 
              theme_minimal())
          dev.off()

          path.array = subset(fgseaResTidy, padj < 0.05)$pathway
          path.dir = paste0(reac.dir, "/Pathway")
          dir.create(path.dir, showWarnings = F)
          if(length(path.array) > 0) {
              for(l in 1:length(path.array)) {
              tmp.path = path.array[l]
              tmp.es = as.numeric(subset(fgseaResTidy, pathway == tmp.path)[1,"ES"])
              tmp.pval = round(as.numeric(subset(fgseaResTidy, pathway == tmp.path)[1,"pval"]),digits=6)
              tmp.nes = round(as.numeric(subset(fgseaResTidy, pathway == tmp.path)[1,"NES"]),digits=6)
              pdf(paste0(path.dir, "/", tmp.path, ".pdf"), width = 4, height = 4)
              print(plotEnrichment(tmp_list[[tmp.path]], input.array)
                      + labs(title=tmp.path)
                      + annotate(geom = "text", x = (length(input.array)*(2/3)), y = (tmp.es*(11/12)), hjust = 0, label = paste0("P = ", tmp.pval, "\n", "NES = ", tmp.nes)), hjust = "left")
              dev.off()
              }
          }
      }
      
      # GOBP
      gobp.dir = paste0(output.dir, "/GOBP")
      dir.create(gobp.dir, showWarnings = F)
      genesets_5 = msigdbr(species = "mouse", category = "C5", subcategory = "GO:BP")
      tmp_list = split(x = genesets_5$gene_symbol, f = genesets_5$gs_name)
      fgseaRes <- fgsea(pathways = tmp_list, stats = input.array, minSize = 15, maxSize  = 500)
      output.mat = as.matrix(fgseaRes)
      write.table(output.mat, paste0(gobp.dir, "/GOBP.txt"), col.names = T, row.names = F, sep = "\t", quote = F)
      output.df = read.delim(paste0(gobp.dir, "/GOBP.txt"), header = T, as.is = T)
      #write.xlsx(output.df, paste0(gobp.dir, "/GOBP.xlsx"), row.names = F, append = T)
      
      fgseaResTidy <- fgseaRes %>%  as_tibble() %>% arrange(desc(NES))
      pdf(paste0(gobp.dir, "/GOBP.pdf"))
      print(ggplot(fgseaResTidy, aes(reorder(pathway, NES), NES)) +
              geom_col(aes(fill=padj<0.05)) +
              coord_flip() +
              labs(x="Pathway", y="Normalized Enrichment Score",
                  title="GOBP Pathway") + 
              theme_minimal())
      dev.off()
      
      sig.fgseaResTidy <- subset(fgseaResTidy, padj < 0.05)
      if(nrow(sig.fgseaResTidy) > 0) {
          pdf(paste0(gobp.dir, "/GOBP.sig.pdf"))
          print(ggplot(sig.fgseaResTidy, aes(reorder(pathway, NES), NES)) +
              geom_col(aes(fill=padj)) +
              coord_flip() +
              labs(x="Pathway", y="Normalized Enrichment Score",
                  title="GOBP Pathway") + 
              theme_minimal())
          dev.off()

          path.array = subset(fgseaResTidy, padj < 0.05)$pathway
          path.dir = paste0(gobp.dir, "/Pathway")
          dir.create(path.dir, showWarnings = F)
          if(length(path.array) > 0) {
              for(l in 1:length(path.array)) {
              tmp.path = path.array[l]
              tmp.es = as.numeric(subset(fgseaResTidy, pathway == tmp.path)[1,"ES"])
              tmp.pval = round(as.numeric(subset(fgseaResTidy, pathway == tmp.path)[1,"pval"]),digits=6)
              tmp.nes = round(as.numeric(subset(fgseaResTidy, pathway == tmp.path)[1,"NES"]),digits=6)
              pdf(paste0(path.dir, "/", tmp.path, ".pdf"), width = 4, height = 4)
              print(plotEnrichment(tmp_list[[tmp.path]], input.array)
                      + labs(title=tmp.path)
                      + annotate(geom = "text", x = (length(input.array)*(2/3)), y = (tmp.es*(11/12)), hjust = 0, label = paste0("P = ", tmp.pval, "\n", "NES = ", tmp.nes)), hjust = "left")
              dev.off()
              }
          }
      }
  }
}

# SubQ vs Ort FGSEA volcano
{
  rm(list = ls())
  library(ggplot2)
  library(ggrepel)
  library(Cairo)
  
  gsea.files = Sys.glob("HALLMARK.txt")
  for(i in 1:length(gsea.files)) {
    gsea.file = gsea.files[i]
    tmp.type = basename(dirname(dirname(dirname(gsea.file))))
    sub.output.dir = paste0(dirname(gsea.file), "/Volcano")
    dir.create(sub.output.dir, showWarnings = F)
    gsea.df = read.delim(gsea.file, header = T, as.is = T, row.names = 1)
    gsea.df$Label = gsub("HALLMARK_", "", rownames(gsea.df))
    plot.df = gsea.df[,c("padj", "Label", "NES")]
    b.index = which(is.na(plot.df$padj))
    if(length(b.index) > 0) {
      plot.df = plot.df[-b.index,]
    }
    plot.df$logPadj = -log10(plot.df$padj)

    sig.df = subset(plot.df, padj < 0.05)
    down.sig.df = subset(sig.df, NES <= 0)
    up.sig.df = subset(sig.df, NES >= 0)
    write.table(rownames(down.sig.df), paste0(sub.output.dir, "/DOWN.sig.txt"), col.names = F, row.names = F, quote = F,  sep = "\t")
    write.table(rownames(up.sig.df), paste0(sub.output.dir, "/UP.sig.txt"), col.names = F, row.names = F, quote = F,  sep = "\t")
    
    # Volcano
    vol.plot = ggplot() +
      geom_point(data = plot.df, aes(x = NES, y = logPadj), colour = "grey", size = 5) +
      geom_point(data = down.sig.df, aes(x = NES, y = logPadj), colour = "blue", size = 5) +
      geom_point(data = up.sig.df, aes(x = NES, y = logPadj), colour = "red", size = 5) +
      geom_vline(xintercept = 0, linetype = "dashed", size = 2) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", size = 2) +
      geom_label_repel(data = down.sig.df, aes(x = NES, y = logPadj, label = Label), size = 3, colour="blue") +
      geom_label_repel(data = up.sig.df, aes(x = NES, y = logPadj, label = Label), size = 3, colour="red") +
      scale_fill_manual(values = c("blue", "red")) +
      xlim(c(-ceiling(max(abs(plot.df$NES))),ceiling(max(abs(plot.df$NES))))) +
      ylim(c(0,ceiling(max(plot.df$logPadj)))) +
      ylab("-log10(Padj)") +
      xlab("NES") +
      ggtitle(paste0("Sub vs Ort (", tmp.type, ")")) +
      theme_classic(base_size = 50) +
      theme(legend.position = "none", strip.background = element_blank(), panel.background = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.line = element_line(colour = "black", size = 2), axis.title.y = element_text(face = 'bold'), axis.text.y = element_text(face = 'bold'), axis.text.x = element_text(face = 'bold'), axis.title.x = element_text(face = 'bold'), plot.title = element_text(face = 'bold', hjust = 0.5))
    
    out.file = paste0(sub.output.dir, "/Volcano.HallMark.png")
    CairoPNG(out.file, width = 1000, height = 1000)
    print(vol.plot)
    dev.off()

    out.file = paste0(sub.output.dir, "/Volcano.HallMark.pdf")
    pdf(out.file, width = 10, height = 10)
    print(vol.plot)
    dev.off()
  }
}

# Cellchat
{
  rm(list = ls())
  library(CellChat)
  library(patchwork)
  library(data.table)
  
  output.dir = "CellChat"
  dir.create(output.dir, showWarnings = F)
  input.df = read.delim("Input.txt", header = T, as.is = T)
  sample.array = c("ort", "sub")
  for(i in 1:length(sample.array)) {
    tmp.sample = sample.array[i]
    epi.dir = paste0("Tumor/text/", tmp.sample)
    epi.exp.df = as.data.frame(fread(paste0(epi.dir, "/count.txt")))
    epi.exp.df[,1] = NULL
    epi.exp.df = as.data.frame(t(epi.exp.df[2:nrow(epi.exp.df),]))
    epi.gene.df = read.table(paste0(epi.dir, "/gene.txt"), header = T, as.is = T, sep = "\t")
    epi.meta.df = read.table(paste0(epi.dir, "/meta.txt"), header = T, as.is = T, sep = "\t")
    rownames(epi.meta.df) = paste0(epi.meta.df$sample, "_", epi.meta.df[,1])
    colnames(epi.exp.df) = rownames(epi.meta.df)
    rownames(epi.exp.df) = epi.gene.df[,2]
    epi.exp.mat = as.matrix(epi.exp.df)
    epi.meta.df$Label = epi.meta.df$CellType

    merged.exp.df = epi.exp.df
    merged.meta.df = epi.meta.df

    for(l in 1:nrow(input.df)) {
      tmp.type = input.df[l,"Type"]
      tmp.dir = input.df[l,"Dir"]
      tmp.exp.df = as.data.frame(fread(paste0(tmp.dir, "/", tmp.sample, "/count.txt")))
      tmp.exp.df[,1] = NULL
      tmp.exp.df = as.data.frame(t(tmp.exp.df[2:nrow(tmp.exp.df),]))
      tmp.gene.df = read.table(paste0(tmp.dir, "/", tmp.sample, "/gene.txt"), header = T, as.is = T, sep = "\t")
      tmp.meta.df = read.table(paste0(tmp.dir, "/", tmp.sample, "/meta.txt"), header = T, as.is = T, sep = "\t")
      rownames(tmp.meta.df) = paste0(tmp.meta.df$sample, "_", tmp.meta.df[,1])
      colnames(tmp.exp.df) = rownames(tmp.meta.df)
      rownames(tmp.exp.df) = tmp.gene.df[,2]
      tmp.exp.mat = as.matrix(tmp.exp.df)
      tmp.meta.df$Label = tmp.type

      merged.exp.df = cbind(merged.exp.df, tmp.exp.df)
      merged.meta.df = rbind(merged.meta.df, tmp.meta.df)
    }

    merged.exp.mat = as.matrix(merged.exp.df)
    cellchat <- createCellChat(object = merged.exp.mat, meta = merged.meta.df, group.by = "Label")
    CellChatDB <- CellChatDB.mouse

    cellchat@DB <- CellChatDB
    cellchat <- subsetData(cellchat)
    future::plan("multisession", workers = 1)
    cellchat <- identifyOverExpressedGenes(cellchat)
    cellchat <- identifyOverExpressedInteractions(cellchat)

    cellchat <- computeCommunProb (cellchat, type = "truncatedMean")
    cellchat <- filterCommunication(cellchat, min.cells = 10)
    cellchat <- computeCommunProbPathway(cellchat)
    cellchat <- aggregateNet(cellchat)
    
    sample.dir = paste0(output.dir, "/", tmp.sample)
    dir.create(sample.dir, showWarnings = F)
    saveRDS(cellchat, paste0(sample.dir, "/", tmp.sample, ".cellchat.RDS"))
  }
}

# Cellchat Visualization
{
  rm(list = ls())2
  library(CellChat)
  library(patchwork)
  library(data.table)
  library(ggplot2)
  library(reshape2)
  for(i in 1:length(cc.files)) {
    cc.file = cc.files[i]
    cellchat = readRDS(cc.file)
    sub.output.dir = paste0(dirname(cc.file), "/Figure")
    dir.create(sub.output.dir, showWarnings = F)
    tmp.clusters = levels(cellchat@idents)
    e.clusters = c("Epi", "Mesen")
    t.clusters = setdiff(tmp.clusters, e.clusters)

    t.color.array = c("#1f77b4", "#279e68", "#aa40fc", "#17becf", "#aec7e8", "#ffbb78")
    names(t.color.array) = unique(t.clusters)
    
    e.color.array = c("#d62728", "#b5bd61")
    names(e.color.array) = unique(e.clusters)

    tot.color.array = c(t.color.array, e.color.array)

    ident.array = as.character(unique(cellchat@idents))
    order.array = intersect(names(tot.color.array), ident.array)
    levels(cellchat@idents) = order.array
    color.array = tot.color.array[order.array]

    mat <- cellchat@net$count
    stopifnot(all(order.array %in% rownames(mat)), all(order.array %in% colnames(mat)))
    mat <- mat[order.array, order.array, drop = FALSE]

    groupSize <- as.numeric(table(cellchat@idents))
    pdf(paste0(sub.output.dir, "/Number.pdf"))
    print(netVisual_circle(mat, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions"
    , color.use = color.array))
    dev.off()

    count.df = as.data.frame(mat)
    count.df$CellType = rownames(count.df)
    m.count.df = melt(count.df, id.var = "CellType")
    colnames(m.count.df) = c("Type1", "Type2", "Count")
    write.table(m.count.df, paste0(sub.output.dir, "/count.txt"), row.names = F, col.names = T, sep = "\t", quote = F)

    mat <- cellchat@net$weight
    stopifnot(all(order.array %in% rownames(mat)), all(order.array %in% colnames(mat)))
    mat <- mat[order.array, order.array, drop = FALSE]

    groupSize <- as.numeric(table(cellchat@idents))
    pdf(paste0(sub.output.dir, "/Weight.pdf"))
    print(netVisual_circle(mat, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength"
    , color.use = color.array))
    dev.off()
  }
}

##### T Cell
# Red Blue Heatmap
{
  # Cd8
  {
    rm(list = ls())
    library(ggplot2)
    library(reshape2)
    library(scales)
    library(data.table)
    
    output.dir = "MarkerHeatmap_CD8"
    dir.create(output.dir, showWarnings = F)

    rna.df = as.data.frame(fread("count.txt"))
    rna.df[,1] = NULL
    rna.df = rna.df[2:nrow(rna.df),]

    meta.df = read.delim("meta.txt", header = T, as.is = T)
    rownames(meta.df) = paste0(meta.df$sample, "_", meta.df[,1])

    gene.df = read.delim("gene.txt", as.is = T)
    colnames(rna.df) = gene.df[,2]
    rownames(rna.df) = rownames(meta.df)
    t.rna.df = as.data.frame(t(rna.df))

    cpm.df = sapply(t.rna.df, function(x) {(1000000*x)/sum(x)})
    rownames(cpm.df) = rownames(t.rna.df)

    row.sum.array = rowSums(rna.df)
    b.array = which(row.sum.array == 0)
    if(length(b.array) > 0) {
      cpm.df = cpm.df[-b.array,]
    }

    # Cluster Average
    cluster.array = as.character(unique(meta.df$CellType))
    for(i in 1:length(cluster.array)) {
      tmp.cluster = cluster.array[i]
      tmp.cells = rownames(subset(meta.df, CellType == tmp.cluster))
      tmp.cpm.df = cpm.df[,tmp.cells]
      tmp.bulk.cpm.df = data.frame(rowSums(tmp.cpm.df)/ncol(tmp.cpm.df))
      colnames(tmp.bulk.cpm.df) = tmp.cluster
      if(i == 1) {
        bulk.cpm.df = tmp.bulk.cpm.df
      } else {
        bulk.cpm.df = cbind(bulk.cpm.df, tmp.bulk.cpm.df)
      }
    }

    # Subset Cd8
    bulk.cpm.df = bulk.cpm.df[,rev(c('Cd8_Naive', 'Cd8_Eff', 'Cd8_Exh'))]

    # Define Markers
    markers = c('Il7r', 'Lef1', 'Sell', 'Tcf7', 'Cd8a', 'Pfn1', 'Gzmk', 'Lag3', 'Pdcd1', 'Ctla4', 'Havcr2', 'Tigit')
    
    marker.cpm.df = bulk.cpm.df[intersect(rownames(bulk.cpm.df),markers),]
    marker.cpm.df$Marker = rownames(marker.cpm.df)
    
    plot.df = melt(marker.cpm.df)
    colnames(plot.df) = c("Marker", "Cluster", "CPM")
    plot.df$log2CPM = log2(plot.df$CPM + 1)
    
    # Z normalize
    z.plot.df = data.frame()
    genes.array = unique(plot.df[,1])
    for(k in 1:length(genes.array)) {
      tmp.marker = genes.array[k]
      tmp.plot.df = subset(plot.df, Marker == tmp.marker)
      tmp.plot.df$Z_CPM = (tmp.plot.df$CPM - mean(tmp.plot.df$CPM))/sd(tmp.plot.df$CPM)
      tmp.plot.df$Z_log2CPM = (tmp.plot.df$log2CPM - mean(tmp.plot.df$log2CPM))/sd(tmp.plot.df$log2CPM)
      z.plot.df = rbind(z.plot.df, tmp.plot.df)
    }
    
    clust.df = data.frame()
    z.plot.df$GM = paste0(z.plot.df$Group, ":", z.plot.df$Marker)
    marker.array = unique(z.plot.df$Marker)
    for(i in 1:length(marker.array)) {
      tmp.marker = marker.array[i]
      cpm.array = subset(z.plot.df, Marker == tmp.marker)$Z_log2CPM
      cluster.array = subset(z.plot.df, Marker == tmp.marker)$Cluster
      tmp.clust.df = as.data.frame(t(data.frame(cpm.array)))
      colnames(tmp.clust.df) = cluster.array
      rownames(tmp.clust.df) = tmp.marker
      tmp.clust.df = tmp.clust.df[,order(colnames(tmp.clust.df))]
      b.array = grep("\\.", colnames(tmp.clust.df))
      if(length(b.array) > 0) {
        tmp.clust.df = tmp.clust.df[,-b.array]
      }
      clust.df = rbind(clust.df, tmp.clust.df)
    }
    row.ord = hclust(dist(clust.df, method = "euclidean"), method = "ward.D2" )$order
    col.ord = hclust(dist(as.data.frame(t(clust.df)), method = "euclidean"), method = "ward.D2")$order
    
    z.plot.df$Marker = factor(z.plot.df$Marker, levels = markers)
    #z.plot.df$Marker = factor(z.plot.df$Marker, levels = rownames(clust.df)[row.ord])
    
    z.plot.df$Cluster = factor(z.plot.df$Cluster, levels = c("Cd8_Naive", "Cd8_Eff", "Cd8_Exh"))
    
    tmp.width = 17
    tmp.height = 5
    
    tile.plot = ggplot() +
      geom_tile(data = z.plot.df, aes(x = Marker, y = Cluster, fill = Z_CPM)) +
      scale_fill_gradient2(low = muted("blue"), mid = "white", high = muted("red"), midpoint = 0, limits = c(-1.5, 1.5), breaks = c(-1.5, 0, 1.5)) +
      theme_classic(base_size = 35, base_family = 'sans') +
      theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.title.x = element_blank(), strip.text = element_text(), legend.title = element_blank(), strip.background = element_blank(), plot.title = element_blank(), axis.line = element_line(size = 2)) +
      guides(fill = guide_colourbar(barwidth = 3, barheight = 15)) +
      guides(color = guide_legend(override.aes = list(size = 20)))
    pdf(paste0(output.dir, "/Total.MarkerHeatmap.Z.pdf"), width = tmp.width, height = tmp.height)
    print(tile.plot)
    dev.off()

    tile.plot = ggplot() +
      geom_tile(data = z.plot.df, aes(x = Marker, y = Cluster, fill = log2CPM)) +
      scale_fill_gradient2(low = muted("blue"), mid = "white", high = muted("red"), midpoint = 5.5, limits = c(0, 11), breaks = c(0, 5.5, 11)) +
      theme_classic(base_size = 35, base_family = 'sans') +
      theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.title.x = element_blank(), strip.text = element_text(), legend.title = element_blank(), strip.background = element_blank(), plot.title = element_blank(), axis.line = element_line(size = 2)) +
      guides(fill = guide_colourbar(barwidth = 3, barheight = 15)) +
      guides(color = guide_legend(override.aes = list(size = 20)))
    pdf(paste0(output.dir, "/Total.MarkerHeatmap.log2CPM.pdf"), width = tmp.width, height = tmp.height)
    print(tile.plot)
    dev.off()
  }
}