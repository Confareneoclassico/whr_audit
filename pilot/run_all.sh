#!/bin/sh
# Re-run the exploratory pilot of 29 November to 1 December 2026 from the repository root,
# after python3 scripts/00_fetch_public.py. Outputs go to pilot/output/.
set -e
X=data/raw/whr/WHR26_Data_Figure_2.1.xlsx
G=data/raw/gfs/gfs_all_countries_wave2.csv
S=pilot/scripts
O=pilot/output
python3 -I $S/pilot.py $X > $O/pilot.txt 2>&1
python3 -I $S/gdp_anchor.py $X > $O/gdp_anchor.txt 2>&1
python3 -I $S/venezuela_check.py $X > $O/venezuela_check.txt 2>&1
python3 -I $S/importance.py $X > $O/importance.txt 2>&1
python3 -I $S/pwt_check.py data/raw/pwt > $O/pwt_check.txt 2>&1
python3 -I -W ignore $S/gfs_vs_whr.py $G $X > $O/gfs_vs_whr.txt 2>&1
python3 -I -W ignore $S/gfs_pilot_hypotheses.py $G $X > $O/gfs_pilot_hypotheses.txt 2>&1
python3 -I $S/tau_calibrated_preview.py $X > $O/tau_calibrated_preview.txt 2>&1
python3 -I $S/tau_thresholds.py $X > $O/tau_thresholds.txt 2>&1
pdftotext -layout data/raw/whr/WHR26_Statistical_Appendix.pdf - 2>/dev/null | grep -B4 "147\. Venezuela" > $O/SA_figure24_excerpt.txt
echo "pilot outputs written to $O"
