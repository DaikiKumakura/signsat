# Phosphoproteomics test on a second, independent dataset (written and committed BEFORE any kinase score or hypothesis test was run)

Date written: 2026-11-29. What was inspected before writing this: file structure of the supplementary tables; the sample layout (checked only
by reproducing the authors' published MEKi-vs-DMSO and growth-factor contrasts from the sample columns; maximum difference 1e-14 in all three cell
lines); the median MEKi-vs-DMSO log2 change over all sites (about 0). No kinase score, hypothesis count or null was computed.

Data: van Bentum et al., Nat Commun 2025 (doi 10.1038/s41467-025-59404-y; PRIDE PXD050961), SPIED-DIA global phosphoproteome (12 samples or 11 where
one is missing), colon cancer cell lines HCT116 (Supplementary Data 9... file MOESM12), DLD-1 (MOESM13), Caco2 (MOESM14). Selumetinib (MEKi, 1 uM)
or DMSO for ~3.5 h, then BSA control or a growth-factor cocktail for 30 min. Values are log2 normalised intensities; missing = NaN. Sample layout
(verified): block k of three consecutive sample numbers = [DMSO+BSA, MEKi+BSA, DMSO+GF, MEKi+GF] for k = 0..3 (DLD-1 lacks D7, Caco2 lacks C6).
Site annotation: MOESM15 maps each modified sequence to (gene, residue_position). Kinase-substrate pairs: OmniPath enzyme-substrate; kinase list:
kinase.com; PKN: SIGNOR (all as in protocols 1 and 2).

Known drug action: selumetinib MAP2K1 = MAP2K2 = -1.

Fixed analysis (deviations will be reported):
1. Sites: a row is used if its modified sequence carries exactly one phospho modification and maps to exactly one (gene, residue, position) in
   MOESM15 after converting the notation (UniMod:21 -> Phospho (STY), UniMod:1 -> Acetyl (N-term), trailing charge digit and SILAC label removed).
   Rows (precursors) of the same site are averaged per sample (mean of non-missing values).
2. Units (primary, unstimulated): each MEKi+BSA sample minus the mean of the DMSO+BSA samples of the same cell line (3, 3 and 2 units for HCT116, DLD-1,
   Caco2). Secondary (growth-factor stimulated): each MEKi+GF sample minus the mean of DMSO+GF. Site value change = unit difference of log2 intensities.
3. Sanity gate per cell line: the median change of the quantified MAPK1 (T185, Y187) and MAPK3 (T202, Y204) activation-loop sites in the primary
   units must be negative, with at least 2 of the 4 sites quantified. A cell line failing the gate is excluded and reported. If fewer than 2
   cell lines pass, the dataset is reported as not usable.
4. Kinase score per unit: estimator B (KSEA z-score, protocol 2): (mean substrate change - mean of all quantified site changes in that unit) *
   sqrt(m) / SD of all site changes; m >= 3 quantified substrate sites; only kinase.com protein kinases; a kinase is observed if defined in all
   units of that cell line. Secondary: estimator C (kinase-filtered mean change).
5. Observed kinases: in the SIGNOR PKN, reachable, not a root, not MAP2K1/MAP2K2; the 15 with the largest |t| over the cell line's units;
   state = sign of the unit score.
6. Test: hypothesis MAP2K1 = MAP2K2 = -1 (and the wrong direction +1), path length L = 3 (primary), 2, 4 and unlimited (secondary); statistic =
   observed kinase-states explained summed over the cell line's units; null = 2,000 random node pairs (state -1; >= 2 outgoing edges, not observed,
   not MAP2K1/2) with mean unlimited reach within a factor 2 of MEK's; seed 20261130.
7. Primary criterion per cell line (primary units, estimator B, L = 3): share of random pairs with count >= MEK(-1) is < 0.05 AND the share for
   MEK(+1) is >= 0.05. Cross-cell-line statement requires the criterion in at least 2 of the 3 cell lines (all 3 if one is excluded by the gate
   leaves only 2). Everything else (stimulated units, estimator C, other L) is descriptive. No further estimator or hypothesis is tried on
   these data if the primary statement fails.
8. Limitations stated in advance: same PKN and enzyme-substrate prior knowledge as before (not independent of the MAPK pathway); unmatched
   replicates (control mean is subtracted); 2-3 units per cell line; HCT116 and DLD-1 are KRAS-mutant, where MEK inhibition can be buffered by
   feedback; phosphosite positions come from the authors' table.

## Amendment A1 (2026-11-29; written after the original gate returned "0 sites quantified" in all three lines, and BEFORE any kinase score or hypothesis test was run)

Fact: the MAPK1/MAPK3 activation-loop sites of item 3 are not in the global phosphoproteome tables (checked by sequence search in the three tables
and in the spike-in library); the original gate therefore could not be evaluated, and by item 3 as written the dataset would be reported as not
usable. Since this is a lack of the positive-control sites and not evidence about the drug effect, the gate is replaced by a gate on the drug's
known effect that the data can show: the median, over all quantified ERK substrate sites (OmniPath substrates of MAPK1 or MAPK3, at least 5
quantified), of the mean primary-unit change must be negative. A cell line failing this gate is excluded; if fewer than 2 pass, the dataset is
reported as not usable. Everything else in the protocol is unchanged. The original gate result (0 sites in all three lines) is reported as is.
Also corrected: the wording "Supplementary Data 9... file MOESM12" in the data paragraph means the files MOESM12/13/14 (HCT116/DLD-1/Caco2).
