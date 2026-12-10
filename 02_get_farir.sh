#!/bin/bash
# Step 2: download AKARI FIS Bright Source Catalogue (II/298) and IRAS PSC (II/125) from the VizieR mirror at CfA
# (CDS Strasbourg was returning "Page unavailable" on 2026-12-09)
M=https://vizier.cfa.harvard.edu/viz-bin/asu-tsv
curl -s -m 900 "$M?-source=II/298/fis&-out.max=unlimited&-out.all" -o data/akari_fis.tsv
curl -s -m 900 "$M?-source=II/125/main&-out.max=unlimited&-out.all&-out.add=_RAJ,_DEJ&-oc.form=d" -o data/iras_psc.tsv
wc -l data/akari_fis.tsv data/iras_psc.tsv
