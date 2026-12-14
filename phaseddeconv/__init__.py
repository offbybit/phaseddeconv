"""PhasedDeconv: Post-Dorado Multi-Modification Deconvolution & Calibration Engine."""

from .core import (
    MOD_CHANNELS,
    MOD_NAMES,
    MOD_CANON,
    MOD_KEY_TO_IDX,
    CalibrationPriors,
    PhasedDeconvConfig,
    exact_binom_upper_tail,
    nested_phased_lrt_pval,
    bimodal_sharpness_pval,
    score_site,
    fisher_exact_2x2_pval,
)
from .metrics import auroc_and_auprc, bh_fdr, pearson_spearman_mae_bias
