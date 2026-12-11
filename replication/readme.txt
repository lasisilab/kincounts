REPLICATION PACKAGE
===================

Bridging fertility and sibling distributions: A framework for simulating
the number of relatives

Authors:  Junhui He and Tina Lasisi (Lasisi Lab)  [TODO: confirm order]
Contact:  [TODO: corresponding author email]
Journal:  Demographic Research
Code repository: https://github.com/lasisilab/kincounts
Interactive simulator: https://kincounts.vercel.app/

This readme.txt is submitted as a separate plain-text file alongside the
replication archive (kincounts_replication.zip); a copy is also included
inside the archive.


1. OVERVIEW
-----------

This package reproduces every table and figure in the article from
aggregate summaries of IPUMS USA census data. It contains the processed
(aggregate) data, the analysis code, and the expected outputs.

The raw IPUMS USA microdata are NOT included: the IPUMS terms of use do not
permit redistribution. The processed files in data/processed/ contain only
aggregate counts and distributions (no person-level records) and are
sufficient to reproduce all results. Section 5 explains how to rebuild them
from a fresh IPUMS extract.

The simulations use a fixed random seed, set.seed(12345), and the saved
model parameters in output/fertility_parameters.csv, so the simulated
results in Table 3 are reproduced exactly as printed. Keep that file in
place (see Section 4).


2. FILE DESCRIPTIONS
--------------------

All data files are comma-separated text (.csv) with a header row. All code
is in R, inside Quarto (.qmd) notebooks. "Year" is the census year that a
cohort represents (1950-1990); "cohort" is the derived birth-year span.

Top level
  readme.txt        This file.
  renv-setup.R      R script that installs the required R packages.

Code (analysis/)
  preprocess.qmd          Reads the raw IPUMS extract (only when
                          KINCOUNTS_REBUILD_IPUMS=true; otherwise loads the
                          files in data/processed/), defines the analytic
                          sample, recodes CHBORN, builds cohorts and writes
                          all files in data/processed/. Produces Figures
                          A-1 and B-1 and the sample sizes in Section 4.1.
  fert_model.qmd          Empirical fertility and sibling distributions;
                          fits the Poisson and ZINB models. Produces
                          Table 2 and Figures 1-2.
  simulate_relatives.qmd  Model-fit PMFs and the kin-count simulation
                          (seed 12345, 100,000 individuals per model).
                          Produces Table 3 and Figures 3-5.
  fert_sibling.qmd        Derivation of the fertility-sibling relationship
                          (Sections 2-3 and Table 1). Text and equations
                          only; no computation.

Processed data (data/processed/): aggregate IPUMS USA summaries, no
person-level records. Written by preprocess.qmd.
  ipums_fertility_counts_by_cohort.csv
        Number of women by children ever born (n_child, 0-12, 12 = 12+),
        by Year and cohort. Main input to fert_model.qmd.
  ipums_fertility_counts_by_cohort_weighted.csv
        Same, weighted by the IPUMS person weight PERWT.
  ipums_fertility_pmf_by_cohort.csv
        Same as the counts, expressed as probabilities. Input to
        simulate_relatives.qmd.
  ipums_fertility_pmf_by_cohort_weighted.csv
        Weighted probabilities.
  ipums_cohort_sample_sizes.csv
        Unweighted and weighted number of women per Year (Section 4.1).
  ipums_age_cohort_validation.csv
        Census year, age window and derived birth-year span of each cohort.
  ipums_chborn_universe_by_cohort.csv
        Share of women in each census/age group who were asked CHBORN
        (motivates the 1960 proxy for the 1950 cohort; Appendix A).
  validation_1950_direct_vs_proxy.csv
        Mean children ever born and sample size: direct 1950 sample vs
        1960 proxy (Appendix A).
  validation_1950_direct_vs_proxy_pmf.csv
        Children-ever-born distributions for the same comparison
        (Figure A-1).
  ipums_cohort_fertility_checks.csv
        Mean children ever born per cohort, unweighted and weighted.
  ipums_cohort_universe_summary.csv
        Mean children ever born by decade birth cohort, census year and
        universe (all women vs ever-married women) (Figure B-1).
  ipums_cohort_universe_pmf.csv
        Children-ever-born distributions behind the same comparison.
  ipums_universe_contrast_by_cohort.csv
        Difference in mean fertility between all women and ever-married
        women, by cohort and census (Appendix B).
  ipums_early_cohort_followup.csv
        Follow-up of the two earliest cohorts across later censuses
        (Appendix B).
  ipums_preprocess_metadata.csv
        Processing version, cohort definition and build date.
  fertility_pmf_1950.csv ... fertility_pmf_1990.csv
        Children-ever-born distribution for each Year, in the format used
        by the interactive simulator. Not used for the article's results.

Expected results (output/): written by the code; included so a rerun can
be compared with the article. Rerunning the code overwrites them, except
fertility_parameters.csv, which is kept (see Section 4).
  fertility_parameters.csv    Fitted Poisson and ZINB parameters (mu,
                              size, pi0) by Year. Read by
                              simulate_relatives.qmd.
  fertility_estimation.csv    Empirical and model-implied means and
                              variances of fertility and siblings (Table 2).
  relative_summary_table.csv  Mean and variance of simulated relative
                              counts by model (Table 3).
  pmf_sibling_counts.csv      Simulated sibling-count distributions
                              (supplementary check; not in the article).
  census_fertility_sibling_pmf.pdf         Figure 1
  mean_fertility_sibling_across_years.pdf  Figure 2
  fertility_sibling_model_fit_pmf.pdf      Figure 3
  relative_count_distributions.pdf         Figure 4
  relative_count_pmfs.pdf                  Figure 5
  validation_1950_pmf.pdf                  Figure A-1
  cohort_trajectory.pdf                    Figure B-1
  pmf_sibling_counts.png      Plot of pmf_sibling_counts.csv (not in the
                              article).


3. SOFTWARE REQUIREMENTS
------------------------

Results were reproduced with:

  R        4.6.0
  Quarto   1.8.27
  OS       Windows 11 x64 (build 26300)

R packages and versions:

  dplyr        1.2.1
  tidyr        1.3.2
  readr        2.2.0
  ggplot2      4.0.5
  MASS         7.3-65
  pscl         1.5.9
  knitr        1.52
  purrr        1.2.2
  tibble       3.3.1
  MetBrewer    0.2.0
  viridisLite  0.4.3
  ipumsr       0.10.0   (only used to rebuild from raw IPUMS data)

To install the packages, run from this folder:

  Rscript renv-setup.R

Random numbers: the simulations use R's default generator (Mersenne-
Twister, Inversion, Rejection sampling), which has been unchanged since
R 3.6.0. Any R version >= 3.6.0 gives the same simulated values.


4. HOW TO REPRODUCE THE RESULTS
-------------------------------

Run the notebooks from this folder, in this order. The full run took about
4 to 6 minutes on the Windows 11 computer described in Section 3, most of
it in fert_model.qmd; times vary by computer:

  quarto render analysis/preprocess.qmd
  quarto render analysis/fert_model.qmd
  quarto render analysis/simulate_relatives.qmd

Order matters: simulate_relatives.qmd reads output/fertility_parameters.csv
and output/fertility_estimation.csv, which belong to fert_model.qmd.

preprocess.qmd loads the committed aggregate files by default and does not
need the raw data (see Section 5).

Each render produces an HTML report next to the .qmd file and writes its
tables and figures to output/.

Saved model parameters: the model-fitting step (pscl::zeroinfl) uses a
numerical search, not random numbers, so the seed does not affect it. Its
estimates can differ around the 5th decimal place across computers, which
is enough to shift the most tail-sensitive cell of Table 3 (ZINB variance
of first cousins) in the second decimal. fert_model.qmd therefore refits the
models, checks that the estimates agree with the saved ones in
output/fertility_parameters.csv (within 0.001), and then uses the saved
ones. It stops with an error if they do not agree.

To replace the saved parameters with your own estimates, for example after
changing the data or the model, run:

  KINCOUNTS_UPDATE_PARAMETERS=true quarto render analysis/fert_model.qmd


5. RAW DATA: ACCESS AND REBUILDING (OPTIONAL)
---------------------------------------------

The raw data are not included. They are census microdata from IPUMS USA
(https://usa.ipums.org/usa/), available free of charge to registered users
under the IPUMS USA terms of use, which do not permit redistributing the
microdata. Anyone can obtain the same data by registering with IPUMS and
requesting an extract as described below. The aggregate files in
data/processed/ are sufficient to reproduce every result without the raw
data.

To rebuild data/processed/ from raw data:

1. Register at https://usa.ipums.org/usa/ and request an extract with:
     Samples (IPUMS SAMPLE code in parentheses):
                 1950 1%                 (195001)
                   [TODO: confirm 1950 against the extract codebook]
                 1960 1%                 (196001)
                 1970 Form 1 State (1%)  (197001)
                 1980 5%                 (198001)
                 1990 5%                 (199001)
     Variables:  YEAR, PERWT, SEX, AGE, BIRTHYR, MARST, GQ, CHBORN
     Format:     fixed-width (.dat.gz) with DDI codebook (.xml)
2. Place the .dat.gz and .xml files in data/raw/ (create the folder).
3. Rebuild the aggregates:
     KINCOUNTS_REBUILD_IPUMS=true quarto render analysis/preprocess.qmd
4. Then run the steps in Section 4.

Analytic sample: women aged 50-59 in the 1960, 1970, 1980 and 1990
censuses. The 1950 cohort is represented by women aged 60-69 in the 1960
census, because the 1950 census asked CHBORN of only about 30% of women
(Appendix A). CHBORN codes are converted to child counts (code minus 1,
code 00 = not applicable dropped) and capped at 12+ (Appendix C).

Data citation:
  Steven Ruggles, Sarah Flood, Matthew Sobek, Daniel Backman, Grace Cooper,
  Julia A. Rivera Drew, Stephanie Richards, Renae Rodgers, Jonathan
  Schroeder, and Kari C.W. Williams. IPUMS USA: Version 16.0 [dataset].
  Minneapolis, MN: IPUMS, 2025. https://doi.org/10.18128/D010.V16.0


6. WHERE EACH RESULT COMES FROM
-------------------------------

Article item     Produced by                  Output file
---------------  ---------------------------  ---------------------------------------
Sample sizes     preprocess.qmd               data/processed/ipums_cohort_sample_sizes.csv
 (Sec. 4.1)
Figure 1         fert_model.qmd               output/census_fertility_sibling_pmf.pdf
Figure 2         fert_model.qmd               output/mean_fertility_sibling_across_years.pdf
Table 2          fert_model.qmd               output/fertility_estimation.csv
                                              (fitted parameters:
                                               output/fertility_parameters.csv)
Figure 3         simulate_relatives.qmd       output/fertility_sibling_model_fit_pmf.pdf
Table 3          simulate_relatives.qmd       output/relative_summary_table.csv
Figure 4         simulate_relatives.qmd       output/relative_count_distributions.pdf
Figure 5         simulate_relatives.qmd       output/relative_count_pmfs.pdf
Figure A-1       preprocess.qmd               output/validation_1950_pmf.pdf
Figure B-1       preprocess.qmd               output/cohort_trajectory.pdf
Table 1,         fert_sibling.qmd             (analytical; no computation)
 Sections 2-3

Table 3 uses 100,000 simulated individuals per model, with the generation
mapping focal = 1990, parent = 1970, grandparent = 1950.


7. LICENSE
----------

Code: MIT License.
Processed data: aggregate summaries derived from IPUMS USA, shared under
the IPUMS USA terms of use; users must cite IPUMS USA (Section 5).
[TODO: confirm with co-authors.]
