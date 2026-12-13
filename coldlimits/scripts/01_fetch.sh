#!/bin/bash
# Step 1: download the public catalogues used by the cold-radiator limits (VizieR mirror at CfA; Mamajek table).
set -e
cd "$(dirname "$0")/../data"
M=https://vizier.cfa.harvard.edu/viz-bin/asu-tsv
get(){ [ -s "$2" ] || curl -sf -m 1800 "$M?-source=$1&-out.max=unlimited&-out.all$3" -o "$2"; echo "$2: $(grep -vc '^#' "$2") lines"; }
get II/298/fis           akari_fis_all.tsv                       # AKARI/FIS Bright Source Catalogue v1 (Yamamura+ 2010)
get II/156A/main         iras_fsc.tsv '&-out.add=_RAJ,_DEJ&-oc.form=d'   # IRAS Faint Source Catalog v2 (|b|>10)
[ -s iras_psc.tsv ] || ln -s ../../data/iras_psc.tsv iras_psc.tsv  # IRAS PSC v2, downloaded in round 1 (02_get_farir.sh)
get J/ApJ/801/143/sample herschel_debris_dunes_fgk.tsv           # Moro-Martin+ 2015: DEBRIS+DUNES FGK, PACS 100um per star
get J/A+A/694/A123/table1 herschel_debris_mdwarfs.tsv            # Lestrade+ 2025: DEBRIS M dwarfs, PACS 100/160um per star
[ -s mamajek.txt ] || curl -sf -m 120 https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt -o mamajek.txt
ls -la

# Debris-disc / IR-excess catalogues used to vet far-IR candidates (CfA VizieR mirror)
[ -s debris_cotten_song2016.tsv ] || curl -s -m 300 -o debris_cotten_song2016.tsv "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/225/15&-out.max=unlimited&-out.add=_RA,_DE"
[ -s debris_chen2014.tsv ] || curl -s -m 300 -o debris_chen2014.tsv "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/211/25&-out.max=unlimited&-out.add=_RA,_DE"
# Logue (2026) archive, for comparison only
mkdir -p logue
for f in akari_hipparcos_crossmatch.csv hppsc_gaia_matches.csv README.md fig3_dunes_constraints.py dunes_Amin_vs_distance.csv dunes_fig4_curve_data.csv hppsc_analysis_results.csv fig5_searchspace_gap.py; do
  [ -s logue/$f ] || curl -s -m 120 -o logue/$f https://zenodo.org/api/records/19475447/files/$f/content; done
