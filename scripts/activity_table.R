library(magrittr)
library(tidyverse)


counts <- read_csv(snakemake@input$count)


counts_mat <- counts %>%
  as.data.frame() %>%
  set_rownames(.$id) %>%
  select(!id) %>%
  as.matrix()

count_vst <- 
  DESeq2::vst(counts_mat)

counts_norm <- 
  apply(counts_mat, 2, \(x) log(x+1) - log(sum(x)))

activity_vst <- count_vst %>%
  as_tibble(rownames = "id") %>%
  mutate(pDNA = rowMeans(across(starts_with("pDNA")))) %>%
  mutate(across(!id & !starts_with("pDNA"), ~ . - pDNA)) %>%
  select(id, !starts_with("pDNA"))

activity_norm <- counts_norm %>%
  as_tibble(rownames = "id") %>%
  mutate(pDNA = rowMeans(across(starts_with("pDNA")))) %>%
  mutate(across(!id & !starts_with("pDNA"), ~ . - pDNA)) %>%
  select(id, !starts_with("pDNA"))


write_csv(activity_norm, snakemake@output$activity)
write_csv(activity_vst, snakemake@output$activity_vst)





#
# pdna_counts <- counts %>% select(id, starts_with("pDNA"))
#
# pdna_sum <- pdna_counts %>%
#     transmute(id = id,
#               pdna = rowSums(across(starts_with("pDNA"))))
#
# count_join <- counts %>%
# 	select(id, !starts_with("pDNA")) %>%
# 	pivot_longer(-id, names_to = "sample", values_to = "rna") %>%
# 	left_join(pdna_sum) %>%
# 	filter(pdna > 0)
#
# activity <- count_join %>%
# 	group_by(sample) %>%
# 	mutate(rna_norm = (rna + 1)/sum(rna)*1e6,
# 		   pdna_norm = (pdna + 1)/sum(pdna)*1e6) %>%
# 	mutate(activity = log2( rna_norm / pdna_norm))
#
# activity_wide <- activity %>%
# 	select(id, sample, activity) %>%
# 	pivot_wider(names_from = "sample", values_from = "activity")
#
# write_csv(activity_wide, snakemake@output$activity)
