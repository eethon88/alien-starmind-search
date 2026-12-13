#!/bin/bash
# Step 1b: benchmark catalogues from VizieR (CfA mirror; CDS was unavailable on 13 Dec 2026) and reference PDFs from arXiv.
cd "$(dirname "$0")/../data"
V=https://vizier.cfa.harvard.edu/viz-bin/asu-tsv
get() { [ -s "$2" ] || curl -sS -m 300 "$V?-source=$1&-out.max=unlimited&-out.all" -o "$2"; echo "$2 $(grep -vc '^#' $2)"; }
get J/MNRAS/479/5491 eker2018_debs.tsv          # Eker et al. 2018: 509 DEB components (M, R, Teff), basis of their MLR
get J/ApJ/844/102/table1 huber2017_t1.tsv       # Huber et al. 2017: Kepler seismic sample, photometry
get J/ApJ/844/102/table2 huber2017_t2.tsv       # Huber et al. 2017: seismic radii, Teff, extinction
get J/ApJS/276/69/table4 apokasc3_t4.tsv        # Pinsonneault et al. 2025: APOKASC-3 recommended properties
cd ../refs
for id in 1811.06938 1807.02986 0908.2624 1804.08351 1704.01794; do [ -s $id.pdf ] || curl -sS -L -m 120 -o $id.pdf https://arxiv.org/pdf/$id; done
ls -la
