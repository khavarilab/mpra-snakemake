library(magrittr)
library(tidyverse)
library(ggrepel)
library(cowplot)
library(rlang)
library(ggExtra)
library(ggpointdensity)

activity <- read_csv(snakemake@input$activity)
out_dir <- snakemake@params$out_dir

samples <- read_csv(snakemake@config$samplesheet)

activity_mat <- activity %>%
  as.data.frame() %>%
  set_rownames(.$id) %>%
  select(!id) %>%
  as.matrix()



if (snakemake@wildcards$scale == "linear") {
  activity_mat <- exp(activity_mat)
}

pca <- prcomp(t(activity_mat))

sample_data <-
    left_join(tibble(Sample = colnames(activity_mat)) %>%
                bind_cols(pca$x),
              samples)

var_explained <- tibble(var_explained = pca$sdev/sum(pca$sdev),
       pc = paste0("PC", seq_along(pca$sdev)))

var_gg <- var_explained %>%
    ggplot(aes(x = pc, y = var_explained)) +
    geom_col() +
    labs(y = "Variance explained") +
    scale_y_continuous(labels = scales::label_percent()) +
    theme_cowplot() +
    theme(axis.title.x = element_blank())

ggsave(filename = file.path(out_dir, "var_explained.pdf"), plot = var_gg,
       height = 4, width = 2*sqrt(nrow(var_explained)))


max_pc <- 4

pc_data <- sample_data %>%
    pivot_longer(matches("PC\\d+"), names_to = "PC", values_to = "value") %>%
    mutate(PC_num = as.integer(str_remove(PC, "PC"))) %>%
    filter(PC_num <= max_pc)


pc_join <- full_join(pc_data, pc_data,
          by = setdiff(colnames(pc_data), c("PC", "value", "PC_num"))) %>%
    filter(PC_num.x < PC_num.y)

if (!is.null(snakemake@config[["pca"]])) {
    point_aes <- do.call(aes, map(snakemake@config[["pca"]], sym))
} else {
    point_aes <- aes()
}


ggs <- pc_join %>%
    group_by(PC.x, PC.y, PC_num.x, PC_num.y) %>%
    group_modify(function(.x, .y) {
        gg <- ggplot(.x, aes(x = value.x, y = value.y)) +
            geom_point(mapping = point_aes) +
            geom_text_repel(aes(label = Sample)) +
            coord_equal() +
            labs(x = .y$PC.x, y = .y$PC.y) +
            theme_cowplot()
        tibble(gg = list(gg))
    })


group_walk(ggs,
           ~ ggsave(filename = file.path(out_dir, paste0("pca_", .y$PC.x, "_", .y$PC.y, ".pdf")),
                    plot = .x$gg[[1]], width = 6, height = 6)
           )


gg_rot <- pca$rotation %>%
  as_tibble() %>%
  ggplot(aes(x = PC1, y = PC2)) +
  geom_hline(yintercept = 0, color = "grey70") +
  geom_vline(xintercept = 0, color = "grey70") +
  geom_pointdensity(size = 0.5, adjust = 0.01) +
  coord_equal() +
  scale_color_continuous(trans = "log10") +
  theme_cowplot() +
  theme(legend.position = "bottom", legend.title = element_blank())

pdf(file.path(out_dir, paste0("pca_rotation_PC1_PC2.pdf")),
    width = 6, height = 6)
ggMarginal(gg_rot)
dev.off()

write_rds(pca, snakemake@output$rds)


