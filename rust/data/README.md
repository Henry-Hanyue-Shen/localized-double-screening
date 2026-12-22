`archived.csv`: Archived numerical values for the ten Cahn–Hilliard configurations, including reference and root brackets.
The values come from RESULTS_SURROGATE_BNB_PDE.csv, CASE_METRICS.csv and TARGET_SCALES.csv and are used only for verification.

`printed.csv`: Printed targets for Table 2, displayed intervals, numerical prose and the tables of Online Resource 1.
Each row records the comparison rule and printed precision; the enclosure comparison summary follows the archived table rounding.

`hand.csv`: Values for the hand-worked example in Section 3.1 and its full arithmetic in Online Resource 1.
Rows include the level-zero variant and printed percentage; fractions are stored as nearest binary64 values and recomputed with exact rationals.

`known_differences.csv`: The archived and Rust box counts for one additional split and its effect on the table maximum.
Only an exact match to both listed values is DOCUMENTED; any other discrepancy is FAIL.
