# Limitations (written before model training)

**Normalisation leakage.** The original authors normalised all 984 samples
together before depositing the data in GEO, so the training and test folds
used here are not fully independent, and the cross-validated AUCs of all
models may be optimistic. Because the black-box model draws on every CpG on
the array, it likely has more opportunity than the 8-gene panel to exploit
this shared normalisation; a narrow black-box advantage may therefore partly
reflect leakage rather than true biological signal. Conversely, if the 8-gene
panel matches or outperforms the black box, the bias was likely working
against it, which strengthens the conclusion that a knowledge-driven panel
performs at least as well as an all-CpG model.

**No disease stage.** GSE223817 does not provide rASRM stage per sample, so
stage-stratified analysis (e.g. stage III/IV vs controls) was not possible.

**No external validation cohort.** No other public eutopic-endometrium
methylation dataset with cases and controls was released in 2022-2026, so all
performance estimates come from cross-validation within one study.

**Expected weak signal.** The original study reported no genome-wide
case-control methylation difference in eutopic endometrium (Mortlock et al.
2023, doi:10.1038/s42003-023-05070-z).

**Tissue, not a non-invasive sample.** These are endometrial biopsies. Whether
any signal carries over to menstrual effluent or blood is untested here.

**Gene-selection evidence quality.** Most panel genes rest on low or very-low
quality targeted studies (Ducreux et al. 2025, doi:10.1186/s13148-025-01828-w).
The H19 imprinting control region lies upstream of the gene, so a
promoter-based CpG rule may not capture it.
