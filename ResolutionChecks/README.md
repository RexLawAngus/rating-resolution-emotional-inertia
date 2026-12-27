# Rating resolution checks (Supplements S10 and S11)
Local companion to the v1.0.0 archive at https://doi.org/10.5281/zenodo.25674188. This supplement is separate from that release.

## Try the synthetic example
Use Python 3.12 from this directory. No packages are needed for resolution.py.

    python resolution.py example.csv > my_summary.csv

Use a UTF-8 CSV with id,item,day,beep,rating. Supply one study at a time. For a single item use the same item label throughout. Keep integer day and scheduled beep numbers, including gaps. Leave missing ratings blank. Keep rows defining the first and last study days even if ratings are missing. Optional hour is numeric time in hours on one timeline. If present, retain only positive gaps below 24 h. If omitted, use prompt order alone. Inputs must already have a common 0 to 100 scale. The script processes data locally. Do not share participant records.

## Interpret output
The script uses a minimum of 20 adjacent pairs per person-item and 8 per half for chronological splits. It uses Pearson r and treats absolute differences below 1e-10 as ties. It enumerates all pairs within items, so runtime grows quadratically. These descriptive rates have no bootstrap intervals.
- part: full or halves. match: anchor, equal, or all four recodings plus original. rule: raw, nearest anchor or equal interval at five or nine levels. Exact boundaries go up except 100 stays in the highest category.
- records and promptPairs count records and observations paired before variance screening. raw and kept count estimable records per rule, requiring both periods for halves. loss is relative to raw. change and composition are the two full-record mean differences in Table 1, calculated on each rule's own retained records.
- common is the record count on the indicated intersection. before counts participant pairs before tie exclusion. firstTies counts ties by rule before filtering. excluded is the union of disqualifying ties (original only for full, any matched rule for halves).
- pairs is the denominator. ties counts recoded ties for full or second-period ties for halves. flips counts strict reversals. rate is flips/pairs. added and removed compare each cross-period reversal indicator with the original on matched pairs. bin0 to bin3 give reversals/eligible pairs by original absolute gap (first half for halves), cut at .05, .10 and .20, left inclusive. Empty rates are undefined.
- diagnostics.csv gives three dataset totals and individual items. D, F and P denote Dejonckheere, Fisher and Pronizius. Example files are synthetic.

## Reproduce the paper
Extract v1.0.0 and stage the three openESM time series as its README directs. Install its Python requirements. From this folder run the following command with the archive folder as argument. This regenerates diagnostics.csv and verifies the principal counts against expected/ranks.csv.

    python reproduce.py /path/to/extracted/archive

No raw study data are included. Original dataset terms apply. Cite the source studies and the software archive.

## Base R alternative for S10
Run from this folder with R 4.3.3 or compatible. No add-on packages are required for this command.

    Rscript resolution.R example.csv my_summary_R.csv

Both implementations use the same inputs and output columns. Compare against example_output.csv. Counts use a tie tolerance of 1e-10. Pair enumeration requires memory proportional to the number of within-item participant pairs.

## S11 and cross-language verification
Use the staged v1.0.0 directory above. Only the polychoric check needs the R package polycor (tested with 0.8-1 and mvtnorm 1.3-3). Supply the path to Rscript as a second argument to compare.py and validate_tools.py if it is not on PATH.

    python sensitivity.py /path/to/extracted/archive
    python compare.py /path/to/extracted/archive
    python validate_tools.py /path/to/extracted/archive

sensitivity.py verifies the 36 baseline rows before saving cohorts023.csv. Width is the half-range of coefficients, sd is the midpoint of the SD range (plus or minus 20%), n is observations per period, and k=0 indicates original scores. coverage is the share of all participant pairs retained. wrong compares period one with true order, same compares period one with original scores, cross compares periods, and secondTie is the second-period tie rate. These four rates average cohort proportions on common pairs. latentCross and latentWrong use all pairs before clipping. allCorrect counts strict correct orders among all pairs. contrast.csv gives both centers. Multiply delta (five minus nine) and its paired Monte Carlo standard error by 100 for percentage points.

compare.py checks each dataset and grid against expected/ordinal.csv, then writes polycor_check.csv. Boundary denotes absolute Python estimates of at least .9949. Groups overlap. emptyCell indicates at least one zero count after removing unused margins, and floor50 indicates at least half the paired entries in the lowest category. warned counts tables with any R warning. Median, p95 and maximum summarize absolute differences between implementations. over0001 and over001 count differences above .0001 and .001. Both MAEs use the original Pearson value as reference.

validate_tools.py compares the synthetic example and all 264 dataset and item rows against the Python summaries (absolute tolerance 1e-10). Only aggregate results are distributed.

## Tables S11 and S12
    python intervals.py /path/to/extracted/archive
    python alignment.py

intervals.py uses the staged time series and verifies the six matched counts and contrasts against diagnostics.csv. It writes intervals.csv in percentage points using 5,000 participant bootstrap draws within each dataset. Table S12 uses cohorts023.csv from sensitivity.py. alignment.py regenerates the first narrow-range condition at both centers and redraws period-two means using seed 72134. In alignment.csv all proportions use pairs eligible under both designs except coverage, which is relative to all pairs. mcse_change refers to the paired change in reversal rate across the 300 cohorts.
