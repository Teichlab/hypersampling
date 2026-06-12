# Validation of macrophage enrichment at the non-fibrosa surface of heart valve leaflets by immunofluorescence

## Methods

### Image acquisition and pre-processing

Post-Xenium immunofluorescence (IF) imaging was performed on heart valve tissue sections using a Rarecyte imaging platform.
Full-resolution images were acquired as OME-TIFF pyramidal files with a pixel size of 0.325 x 0.325 um.
A panel of 19 channels was acquired, including Hoechst nuclear stain, CD163 (ArgoFluor580L) as a macrophage marker, and E-cadherin (ArgoFluor730) among others.

Regions of interest (ROIs) were manually annotated in FIJI on a downsampled pyramid level (level 3, 8x downsampled).
For each valve leaflet cross-section, two freehand ROIs were drawn corresponding to the fibrosa and non-fibrosa borders of the leaflet, labelled as paired ROIs (e.g. "1A" and "1B").
Five paired ROIs were annotated across the tissue section.
ROI coordinates were scaled to full resolution and used to extract rectangular crops with 30 um padding around each ROI pair.

### Nuclear segmentation

Nuclear segmentation was performed using Cellpose v3.1.1.1 with the pre-trained "nuclei" model on the Hoechst channel.
A parameter sweep was conducted over nuclear diameter (20, 30, 40 pixels) and normalisation percentile (upper bound: 99.0, 99.9, 99.99), as the default percentile-based normalisation (1st-99th percentile) failed on sparsely cellular crops where the intensity distribution was highly skewed.
Visual inspection of segmentation quality across the parameter grid led to the selection of diameter = 20 pixels (~6.5 um) and upper normalisation percentile = 99.9.
For each segmented nucleus, median fluorescence intensity was computed across all 19 channels by reading the corresponding region from the original full-resolution OME-TIFF pyramid.
Nuclei were assigned to their enclosing ROI polygon (A or B) using point-in-polygon testing on centroids; nuclei outside both ROIs were labelled as unassigned.

### Definition of the fibrosa-to-non-fibrosa axis

To quantify position across the valve leaflet, we defined a local axis for each nucleus based on its relative proximity to the two annotated border ROIs.
For each nucleus, the distances to the nearest nucleus in ROI A and ROI B were computed using KD-trees.
A normalised score was calculated as:

    edge_score = (d_A - d_B) / (d_A + d_B)

where d_A and d_B are the Euclidean distances to the nearest ROI A and ROI B nucleus, respectively.
This score ranges from -1 (coincident with ROI A) to +1 (coincident with ROI B), with 0 indicating equidistance.
This local distance-ratio approach was preferred over a global axis projection because the valve ROIs are thin curved structures that do not align with a single linear axis.

The fibrosa and non-fibrosa identity of each ROI (A or B) was determined by manual inspection of the tissue morphology.
For crops 002, 003, and 005, ROI A corresponded to the non-fibrosa border and ROI B to the fibrosa border; for crop 004 the assignment was reversed.
The edge scores were oriented accordingly to produce a unified fibrosa-to-non-fibrosa score (f2nf_score) ranging from -1 (fibrosa) to +1 (non-fibrosa) across all crops.
Crop 001 was excluded from subsequent analysis as it represented a valve chorda rather than a leaflet.

### Macrophage classification

Nuclei were classified as CD163-positive (macrophage) or CD163-negative using a per-crop intensity threshold defined as the 90th percentile of CD163 fluorescence intensity within each crop.
Per-crop thresholding was used to account for variation in staining intensity across tissue sections arising from differences in sample preservation.
This approach was selected after comparison of multiple thresholding strategies (Otsu, Li minimum cross-entropy, triangle, 2- and 3-component Gaussian mixture models, and fixed percentiles) applied to log-transformed CD163 intensities.

### Statistical analysis

Macrophage enrichment on the non-fibrosa side of the valve was assessed using multiple complementary statistical approaches:

1. **Fisher's exact test**: For each crop, nuclei were divided into fibrosa (f2nf_score < 0) and non-fibrosa (f2nf_score >= 0) halves, and the proportion of CD163+ nuclei was compared using a one-sided Fisher's exact test (alternative: greater enrichment in non-fibrosa).

2. **Cochran-Mantel-Haenszel (CMH) test**: The same 2x2 tables (CD163+/- x fibrosa/non-fibrosa) were combined across crops using the CMH test to assess a common enrichment effect while stratifying by crop.

3. **Logistic regression**: A binomial generalised linear model was fitted with CD163 positivity as the outcome and f2nf_score as a continuous predictor, with and without crop as a fixed-effect covariate.

4. **Cochran-Armitage trend test**: Nuclei within each crop were binned into quintiles of f2nf_score, and the Cochran-Armitage test was applied to assess a monotonic trend in macrophage proportion across bins.

5. **Permutation test**: Within each crop, the observed difference in mean f2nf_score between CD163+ and CD163- nuclei was compared to a null distribution generated by 10,000 random permutations of CD163 labels.

6. **Paired Wilcoxon signed-rank test**: The macrophage fraction in the most fibrosa quartile (bottom 25% of f2nf_score) was compared to the most non-fibrosa quartile (top 25%) across crops, treating each crop as a paired observation.


## Results

### Nuclear segmentation and quantification

Cellpose segmentation with the optimised parameters yielded a total of 16,278 nuclei across all five crops.
After exclusion of crop 001, 14,327 nuclei from four valve leaflet cross-sections were retained for analysis.
Per-crop CD163 thresholds (90th percentile) ranged from 1,920 to 2,081 fluorescence units, yielding 406, 620, 230, and 179 CD163+ nuclei in crops 002-005, respectively.

### Macrophage enrichment at the non-fibrosa surface

Visual inspection of CD163+ nuclei overlaid on the fibrosa-to-non-fibrosa axis revealed a consistent spatial enrichment of macrophages toward the non-fibrosa surface across all four valve leaflet cross-sections.
When nuclei were stratified into quartiles along the f2nf axis, the fraction of CD163+ nuclei increased from the fibrosa to the non-fibrosa side in all crops.

This enrichment was confirmed by multiple statistical tests.
Fisher's exact tests demonstrated significantly higher macrophage proportions on the non-fibrosa side in three of four crops (crop 002: OR = 1.59, p = 0.0006; crop 003: OR = 3.25, p < 0.0001; crop 005: OR = 3.77, p < 0.0001), with crop 004 showing a non-significant trend in the same direction (OR = 1.08, p = 0.31).
The Cochran-Mantel-Haenszel test confirmed a significant common enrichment effect across all crops (chi-squared = 122.87, p < 0.0001).

Logistic regression with crop as a covariate estimated an odds ratio of 1.78 per unit increase in f2nf_score (p = 5.4 x 10^-35), indicating that the probability of a nucleus being CD163+ increases toward the non-fibrosa surface after accounting for inter-crop variability.
A mixed linear model with random intercept for crop yielded a consistent result (coefficient = 0.047, p = 1.8 x 10^-36).

Permutation tests confirmed the enrichment within each crop individually (all p < 0.05), with observed mean f2nf_score differences between CD163+ and CD163- nuclei ranging from 0.088 (crop 002) to 0.393 (crop 003).

When comparing macrophage fractions between the most fibrosa (bottom 25%) and most non-fibrosa (top 25%) quartiles, all four crops showed higher CD163+ fractions on the non-fibrosa side (Wilcoxon signed-rank test, p = 0.062).
The limited number of biological replicates (n = 4 crops) constrains the power of this paired test; however, the consistency of the effect direction across all samples, combined with the highly significant within-crop and pooled tests, provides strong evidence for macrophage enrichment at the non-fibrosa surface.

These immunofluorescence findings validate the spatial transcriptomic observation of macrophage signature enrichment on the non-fibrosa side of heart valve leaflets.
