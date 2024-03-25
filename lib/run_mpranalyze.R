

run_mpranalyze <- function(count_mat,
                           sample_metadata,
                           element_metadata,
                           out_dir,
                           dna_design,
                           rna_design,
                           reduced_design,
                           random_effects = NULL,
                           group,
                           element_variables,
                           sample_id,
                           sample_variables,
                           variable_levels,
                           min_barcodes = 5,
                           force_nested = T,
                           cores = 1,
                           run_fit = T) {

    bp_obj <- BiocParallel::MulticoreParam(workers = cores, progressbar = T)


    if (! group %in% colnames(element_metadata)) {
        stop("Error: element_group, ", group, ", not in column of element metadata.")
    }

    if (! sample_id %in% colnames(sample_metadata)) {
        stop("Error: sample_id, ", sample_id, ", not in column of sample metadata")
    }

    if (! all(names(variable_levels) %in% c(colnames(element_metadata), colnames(sample_metadata)))) {
        stop("Error: variables not in element or sample metadata: ",
            paste(setdiff(names(variable_levels), c(colnames(element_metadata), colnames(sample_metadata)))))
    }

    for (variable_name in names(variable_levels)) {
        if ((!variable_name %in% element_variables) && (!all(variable_levels[[variable_name]] %in% sample_metadata[[variable_name]]))) {
            stop("Error: variable levels not found in sample metadata: ",
                paste(setdiff(variable_levels[[variable_name]], sample_metadata[[variable_name]])))
        }
        if ((variable_name %in% element_variables) && !all(variable_levels[[variable_name]] %in% element_metadata[[variable_name]])) {
            stop("Error: variable levels not found in element metadata: ",
                paste(setdiff(variable_levels[[variable_name]], element_metadata[[variable_name]])))
        }
    }


    if (! "id" %in% names(element_metadata)) {
        stop("Error: id must be a column name in element metadata")
    }

    if (! "barcode" %in% names(element_metadata)) {
        stop("Error: barcode must be a column name in element metadata")
    }

    if (! all(sample_metadata[[sample_id]] %in% colnames(count_mat))) {
        stop("Error: not all samples in sample metadata were found in count matrix.")
    }

    pDNA_names <- sample_metadata[[sample_id]] %>% str_subset("^pDNA") %>% setdiff(c("id"))

    if (length(pDNA_names) < 1) {
        stop("Error: no pDNA samples")
    }


    pDNA_sums <- rowSums(count_mat[,pDNA_names])
    
    count_mat <- count_mat %>%
        mutate(across(!id, ~ ifelse(pDNA_sums == 0, NA, .)))


    # Transform pDNA counts into long-format data frame
    dna_data <-
        count_mat %>%
        select(id, starts_with("pDNA")) %>%
        inner_join(element_metadata) %>%
        pivot_longer(all_of(pDNA_names), names_to = "sample", values_to = "count") %>%
        filter(sample %in% sample_metadata[[sample_id]]) %>%
        mutate(barcode_raw = barcode) %>%
        mutate(barcode = paste(!!!syms(element_variables), barcode, sep = ".")) %>%
        mutate(column = paste(sample, barcode, sep = "."))

    # Ensure that all groups have sufficient non-zero barcode counts
    # summed across all pDNA samples.
    # E.g. if you are comparing ref and alt alleles,
    # both the ref and alt allele must have at least min_barcodes non-zero counts
    sufficient_barcodes <- dna_data %>%
        group_by(across(!sample & !column & !count)) %>%
        summarise(count = sum(count, na.rm = T)) %>%
        group_by(across(all_of(c(group, element_variables)))) %>%
        summarise(non_zeros = sum(count > 0, na.rm = T)) %>%
        group_by(across(all_of(group))) %>%
        filter(all(non_zeros >= min_barcodes)) %>%
        ungroup



    # Convert pDNA counts into matrix/wide-format
    dna_counts <- dna_data %>%
        filter(!!sym(group) %in% sufficient_barcodes[[group]]) %>%
        select(all_of(c(group, "count", "column"))) %>%
        pivot_wider(names_from = "column", values_from = "count") %>%
        as.data.frame() %>%
        set_rownames(.[[group]]) %>%
        select(!all_of(group))

    # Create pDNA annotation data frame
    dna_annot <- dna_data %>%
        distinct(column, sample, barcode) %>%
        as.data.frame() %>%
        set_rownames(.$column) %>%
        select(-column)


    sample_names <- sample_metadata[[sample_id]] %>% str_subset("^pDNA", negate = T) %>% setdiff(c("id"))

    if (length(sample_names) < 1) {
        stop("Error: no RNA samples")
    }

    # Transform RNA counts into long-format data frame
    rna_data <- count_mat %>%
        select(!starts_with("pDNA")) %>%
        inner_join(element_metadata) %>%
        pivot_longer(all_of(sample_names), names_to = "sample", values_to = "count") %>%
        filter(sample %in% sample_metadata[[sample_id]]) %>%
        filter(!!sym(group) %in% rownames(dna_counts)) %>%
        mutate(barcode_raw = barcode) %>%
        mutate(barcode = paste(!!!syms(element_variables), barcode, sep = ".")) %>%
        mutate(column = paste(sample, barcode, sep = "."))

    # Convert RNA counts into matrix/wide-format
    rna_counts <- rna_data %>%
        select(all_of(c(group, "count", "column"))) %>%
        pivot_wider(names_from = "column", values_from = "count") %>%
        as.data.frame() %>%
        set_rownames(.[[group]]) %>%
        select(!all_of(group))

    # Create RNA annotation data frame
    rna_annot <- rna_data %>%
        distinct(sample, column, !!!syms(element_variables), barcode) %>%
        inner_join(sample_metadata, by = c(sample = sample_id)) %>%
        mutate(across(all_of(names(variable_levels)), ~ factor(.x, levels = variable_levels[[cur_column()]]))) %>%
        as.data.frame() %>%
        set_rownames(.$column) %>%
        select(-column)

    # Initialize MPRA object
    mpra_obj <- MpraObject(dnaCounts = as.matrix(dna_counts),
                           rnaCounts = as.matrix(rna_counts),
                           dnaAnnot = dna_annot,
                           rnaAnnot = rna_annot,
                           BPPARAM = bp_obj)

    # Estimate depth for pDNA samples
    mpra_obj <- estimateDepthFactors(mpra_obj, lib.factor = "sample",
                                     which.lib = "dna",
                                     depth.estimator = "uq")
    # Estimate depth for RNA samples
    mpra_obj <- estimateDepthFactors(mpra_obj, lib.factor = "sample",
                                     which.lib = "rna",
                                     depth.estimator = "uq")

    if (!is.null(random_effects)) {
        mpra_obj <- estimateRandomEffectVariance(mpra_obj, lib.factor = "sample", rand.factor = random_effects)
    }


    if (!run_fit) {
      return(mpra_obj)
    }

    cat("running comparative analysis:\n",
        "full design: ", as.character(rna_design), "\n",
        "reduced design: ", as.character(reduced_design), "\n",
        "random effects: ", random_effects, "\n")

    if (force_nested) {
        # Fit MPRA models
        mpra_obj <- analyzeComparative(obj = mpra_obj,
                                       dnaDesign = dna_design,
                                       rnaDesign = rna_design,
                                       reducedDesign = reduced_design,
                                       randomEffect = random_effects,
                                       fit.se = T)
        mpra_lrt <- testLrt(mpra_obj) %>% as_tibble(rownames = "element_group")

        full_params <- getModelParameters_RNA(mpra_obj) %>% colnames %>% setdiff("disp")
        reduced_params <- getModelParameters_RNA(mpra_obj, full = F) %>% colnames %>% setdiff("disp")
        test_params <- setdiff(full_params, reduced_params)

    } else {
        source("lib/lrt_test.R")
        mpra_obj <- analyzeComparative(obj = mpra_obj,
                                       dnaDesign = dna_design,
                                       rnaDesign = rna_design,
                                       randomEffect = random_effects,
                                       fit.se = T)
        mpra_obj_red <- analyzeComparative(obj = mpra_obj,
                                           dnaDesign = dna_design,
                                           rnaDesign = reduced_design,
                                           randomEffect = random_effects,
                                           fit.se = T)
        mpra_lrt <- lrt_test(mpra_obj, mpra_obj_red) %>% as_tibble(rownames = "element_group")

        full_params <- getModelParameters_RNA(mpra_obj) %>% colnames %>% setdiff("disp")
        reduced_params <- getModelParameters_RNA(mpra_obj_red) %>% colnames %>% setdiff("disp")
        test_params <- setdiff(full_params, reduced_params)
    }



    write_rds(mpra_obj, file.path(out_dir, "mpra_obj.rds"))

    # Extract fitted parameters
    mpra_params <- getModelParameters_RNA(mpra_obj) %>%
        as_tibble(rownames = "element_group")
    mpra_se <- mpra_obj@modelFits$r.se %>%
        set_colnames(c("disp", colnames(mpra_obj@designs@rnaFull))) %>%
        as_tibble(rownames = "element_group")

    # Calculate significance of individual model coefficients
    # against null hypothesis that they are drawn from standard normal
    mpra_param_tests <-
        full_join(mpra_params %>%
                      select(!disp) %>%
                      pivot_longer(!element_group, names_to = "parameter", values_to = "estimate"),
                  mpra_se %>%
                      select(!disp) %>%
                      pivot_longer(!element_group, names_to = "parameter", values_to = "se")) %>%
        group_by(parameter) %>%
        mutate(pval = pchisq(q = (estimate/se)^2, df = 1, lower.tail = FALSE)) %>%
        mutate(fdr = p.adjust(pval, method = 'fdr')) %>%
        select(!estimate) %>%
        pivot_wider(id_cols = element_group,
                    names_from = parameter,
                    values_from = c(se, pval, fdr),
                    names_glue = "{parameter}_{.value}")


    param_names <- full_params
    param_test_names <- map(full_params, ~ paste(., c("se", "pval", "fdr"), sep = "_"))

    # Perform LRT on reduced v full model and combine results
    mpra_results <- mpra_lrt %>%
        left_join(mpra_params) %>%
        left_join(mpra_param_tests) %>%
        reduce2(
            .x = param_names,
            .y = param_test_names,
            .f = function(df, x, y) relocate(df, all_of(y), .after = all_of(x)),
            .init = .
        )

    return(mpra_results)

}
