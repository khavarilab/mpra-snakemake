lrt_test <- function (full_obj, reduced_obj)
{
    if (length(full_obj@modelFits) == 0 | length(reduced_obj@modelFits) ==
        0) {
        stop("An LRT analysis must be performed before computing the test")
    }
    message("Performing Likelihood Ratio Test...")
    ll.full <- full_obj@modelFits$ll
    ll.red <- reduced_obj@modelFits$ll
    df.dna <- full_obj@modelFits$d.df
    df.rna.full <- full_obj@modelFits$r.df + full_obj@modelFits$r.ctrl.df +
        length(full_obj@rnaCtrlScale)
    df.rna.red <- reduced_obj@modelFits$r.df + reduced_obj@modelFits$r.ctrl.df +
        length(reduced_obj@rnaCtrlScale)
    df.full <- df.dna + df.rna.full
    df.red <- df.dna + df.rna.red
    lrt <- 2 * (ll.full - ll.red)
    df <- df.full - df.red
    pval <- pchisq(lrt, df = df, lower.tail = FALSE)
    fdr <- p.adjust(pval, "BH")
    res <- data.frame(statistic = lrt, pval = pval, fdr = fdr,
                      df.test = df, df.dna = df.dna, df.rna.full = df.rna.full,
                      df.rna.red = df.rna.red)
    return(res)
}
