# A Null Search for Dyson-Swarm Waste Heat within 100 pc, with Five Stars for Follow-up

**James Jewiss**, Independent researcher, Kent, UK
ORCID: [0009-0004-1723-760X](https://orcid.org/0009-0004-1723-760X) · E-mail: [EMAIL ADDRESS TO BE ADDED]

*Research Notes of the AAS manuscript (plain-text version of `rnaas_starmind.tex`; the LaTeX/PDF is the submission copy).*

## Abstract

I searched all 372,226 Gaia DR3 stars within 100 pc for signatures of a partial Dyson swarm: warm mid-infrared excess in WISE, optical under-luminosity relative to an empirical main sequence, and cold far-infrared excess in AKARI and IRAS. The pipeline flags 806 warm-excess and 3,341 under-luminous stars and recovers known debris discs, but every vetted candidate has a natural or contaminating explanation. A second stage tests whether radiators facing away from the star make the infrared excess peak during transit, so that optical and infrared light curves are anti-correlated. NEOWISE and ZTF light curves of 104 stars show this sign only in a known T Tauri candidate. Gaia DR4 epoch photometry was unavailable. I report no technosignature and list five stars for follow-up.

*Keywords:* Technosignatures (2128) · Search for extraterrestrial intelligence (2127) · Infrared excess (788) · Debris disks (363)

## Introduction
A civilisation that intercepts a fraction f of its star's light must dim it by −2.5 log(1−f) mag and re-radiate that power as infrared heat (Wright 2020). Searches have used IRAS (Carrigan 2009), WISE (Griffith et al. 2015) and Gaia (Zackrisson et al. 2018). Project Hephaistos found seven M-dwarf candidates in Gaia DR3, 2MASS and WISE (Suazo et al. 2024), but background dust-obscured galaxies can explain them (Ren et al. 2024), and JWST resolved two into background galaxies (Zackrisson et al. 2026). As a citizen scientist, I repeated such a search within 100 pc, adding a cold far-infrared branch and a time-domain test.

## Data and Method
I selected Gaia DR3 (Gaia Collaboration et al. 2016; Gaia Collaboration et al. 2023) stars with parallax > 10 mas and parallax/error > 10 (372,226 stars), with 2MASS (Skrutskie et al. 2006) and AllWISE (Wright et al. 2010) counterparts. Empirical loci of M_G, Ks−W3 and Ks−W4 against BP−RP defined “normal”. Branch A flagged clean W3 or W4 photometry (140,678 and 29,625 stars) with excesses of at least 5σ and 0.25 mag (W3) or 0.5 mag (W4). Branch B flagged stars with good photometry and astrometry (RUWE < 1.4) at least 1 mag below the main sequence. Branch C matched AKARI FIS (Kawada et al. 2007) and IRAS (Neugebauer et al. 1984) point sources to stars with Ks < 7 and flagged 60 or 90 µm fluxes more than ten times the photosphere. Shortlisted stars were vetted against SIMBAD (Wenger et al. 2000), NVSS/FIRST radio sources (Condon et al. 1998; Becker et al. 1995) and Gaia neighbours.

For the time-domain stage I used Gaia DR4 summary photometry (Gaia Collaboration et al. 2026) for 345,407 of the stars; the DR4 epoch-photometry service returned HTTP 500 errors on 2026 December 9. I built light curves for 104 stars (candidates, DR3-to-DR4 faders and warm-excess variables) from NEOWISE (Mainzer et al. 2014) and ZTF (Bellm et al. 2019; Masci et al. 2019), correlating optical and W1/W2 magnitudes for NEOWISE visits with ZTF data within ±25 days.

## Results
Branch A flagged 806 stars and Branch B 3,341 (Figure 1a). The under-luminous stars form a band about 1.2 mag below the main sequence, offset by 0.21 mag in G−Ks at fixed BP−RP: metal-poor subdwarfs, not grey screens. The warm-excess stars are mostly faint M dwarfs at 60–100 pc; 57% lie within 10° of the Galactic plane (32% of the sample), and at the hot-DOG density of Ren et al. (2024) about 140 clean-W3 stars should have one within 6″ by chance. The far-infrared branch is dominated by confusion (461 AKARI 90 µm matches; about 210 expected by chance). The pipeline recovered the known discs of HD 15407A, β Pic, 49 Cet, HD 95086 and HD 181327.

Of 98 light-curve stars with enough visits, 39 are saturated in W1 and 11 of the other 59 vary significantly (W2 χ²/ν > 2). Only Gaia DR3 3308700559817832576, a known T Tauri candidate, shows the radiator sign: 0.3 mag optical brightening as the infrared faded, over 2018–2024 (r = −0.79).

## Candidates for Follow-up
These Gaia DR3 sources merit imaging, spectroscopy or TESS photometry:

- 2206430119932071936: the strongest W3 excess shortlisted (2.8 mag, T ≈ 210 K), an unstudied M dwarf at 99 pc with a G = 20.3 neighbour 6.2″ away.
- 2536139400439072384: a W3/W4-excess M dwarf at 91 pc. ZTF caught a 2.5 mag dip on 2019 July 9, two days after NEOWISE found W1 0.4–0.6 mag faint; the infrared then rose 0.3 mag (Figure 1b). Both fell together, opposite to the radiator prediction: probably dust.
- 4936999799344230400: an M dwarf at 90 pc, 1.2 mag over-luminous, with W3 excess and slow 0.77 mag W2 swings.
- 4498941035267186304: a warm-excess M dwarf at 60 pc whose 2021 infrared brightening came with optical brightening.
- 4755745925980823680: an M5 dwarf at 94 pc with W3 excess and 0.40 mag W2 variability.

Caveats: W1/W2 see only radiators hotter than about 600 K, NEOWISE's cadence is six-monthly, and WISE's resolution cannot exclude background galaxies.

**Data availability:** code and results are on GitHub (https://github.com/eethon88/alien-starmind-search) and Zenodo (doi:10.5281/zenodo.25058998).

![Figure 1](paper_figure.png)

**Figure 1.** (a) Colour–magnitude diagram of the sample with flagged stars, the empirical main sequence, the locus for 50% interception (dashed) and the five candidates (first four digits of source IDs). (b) Light curves of Gaia DR3 2536139400439072384; the dashed line marks 2019 July 9.

## Acknowledgements

AI disclosure: under my supervision, an AI agent (Grok Bot) wrote and ran the analysis code, drafted the text and gathered references. I verified all content and take full responsibility for it.
This work has made use of data from the European Space Agency (ESA) mission Gaia (<https://www.cosmos.esa.int/gaia>), processed by the Gaia Data Processing and Analysis Consortium (DPAC, <https://www.cosmos.esa.int/web/gaia/dpac/consortium>). Funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement.
This publication makes use of data products from the Two Micron All Sky Survey, which is a joint project of the University of Massachusetts and the Infrared Processing and Analysis Center/California Institute of Technology, funded by the National Aeronautics and Space Administration and the National Science Foundation; from the Wide-field Infrared Survey Explorer, which is a joint project of the University of California, Los Angeles, and the Jet Propulsion Laboratory/California Institute of Technology, funded by the National Aeronautics and Space Administration; and from the Near-Earth Object Wide-field Infrared Survey Explorer (NEOWISE), which is a joint project of the Jet Propulsion Laboratory/California Institute of Technology and the University of California, Los Angeles. NEOWISE is funded by the National Aeronautics and Space Administration.
Based on observations obtained with the Samuel Oschin Telescope 48-inch and the 60-inch Telescope at the Palomar Observatory as part of the Zwicky Transient Facility project. ZTF is supported by the National Science Foundation under Grants No. AST-1440341 and AST-2034437 and a collaboration including current partners Caltech, IPAC, the Oskar Klein Center at Stockholm University, the University of Maryland, University of California, Berkeley, the University of Wisconsin at Milwaukee, University of Warwick, Ruhr University, Cornell University, Northwestern University and Drexel University. Operations are conducted by COO, IPAC, and UW.
This research has made use of the NASA/IPAC Infrared Science Archive, which is funded by the National Aeronautics and Space Administration and operated by the California Institute of Technology; of observations with AKARI, a JAXA project with the participation of ESA; and of SIMBAD and VizieR (CDS, Strasbourg).

*Facilities:* Gaia, CTIO:2MASS, FLWO:2MASS, WISE, NEOWISE, AKARI, IRAS, PO:1.2m, IRSA

## References

- Becker, R. H., White, R. L., & Helfand, D. J. 1995, ApJ, 450, 559, doi:[10.1086/176166](https://doi.org/10.1086/176166)
- Bellm, E. C., Kulkarni, S. R., Graham, M. J., et al. 2019, PASP, 131, 018002, doi:[10.1088/1538-3873/aaecbe](https://doi.org/10.1088/1538-3873/aaecbe)
- Carrigan, R. A. 2009, ApJ, 698, 2075, doi:[10.1088/0004-637X/698/2/2075](https://doi.org/10.1088/0004-637X/698/2/2075)
- Condon, J. J., Cotton, W. D., Greisen, E. W., et al. 1998, AJ, 115, 1693, doi:[10.1086/300337](https://doi.org/10.1086/300337)
- Gaia Collaboration, Prusti, T., de Bruijne, J. H. J., et al. 2016, A&A, 595, A1, doi:[10.1051/0004-6361/201629272](https://doi.org/10.1051/0004-6361/201629272)
- Gaia Collaboration, Vallenari, A., Brown, A. G. A., et al. 2023, A&A, 674, A1, doi:[10.1051/0004-6361/202243940](https://doi.org/10.1051/0004-6361/202243940)
- Gaia Collaboration, Brown, A. G. A., Vallenari, A., et al. 2026, arXiv:2612.06191
- Griffith, R. L., Wright, J. T., Maldonado, J., et al. 2015, ApJS, 217, 25, doi:[10.1088/0067-0049/217/2/25](https://doi.org/10.1088/0067-0049/217/2/25)
- Kawada, M., Baba, H., Barthel, P. D., et al. 2007, PASJ, 59, S389, doi:[10.1093/pasj/59.sp2.S389](https://doi.org/10.1093/pasj/59.sp2.S389)
- Mainzer, A., Bauer, J., Cutri, R. M., et al. 2014, ApJ, 792, 30, doi:[10.1088/0004-637X/792/1/30](https://doi.org/10.1088/0004-637X/792/1/30)
- Masci, F. J., Laher, R. R., Rusholme, B., et al. 2019, PASP, 131, 018003, doi:[10.1088/1538-3873/aae8ac](https://doi.org/10.1088/1538-3873/aae8ac)
- Neugebauer, G., Habing, H. J., van Duinen, R., et al. 1984, ApJL, 278, L1, doi:[10.1086/184209](https://doi.org/10.1086/184209)
- Ren, T., Garrett, M. A., & Siemion, A. P. V. 2024, RNAAS, 8, 145, doi:[10.3847/2515-5172/ad5017](https://doi.org/10.3847/2515-5172/ad5017)
- Skrutskie, M. F., Cutri, R. M., Stiening, R., et al. 2006, AJ, 131, 1163, doi:[10.1086/498708](https://doi.org/10.1086/498708)
- Suazo, M., Zackrisson, E., Mahto, P. K., et al. 2024, MNRAS, 531, 695, doi:[10.1093/mnras/stae1186](https://doi.org/10.1093/mnras/stae1186)
- Wenger, M., Ochsenbein, F., Egret, D., et al. 2000, A&AS, 143, 9, doi:[10.1051/aas:2000332](https://doi.org/10.1051/aas:2000332)
- Wright, E. L., Eisenhardt, P. R. M., Mainzer, A. K., et al. 2010, AJ, 140, 1868, doi:[10.1088/0004-6256/140/6/1868](https://doi.org/10.1088/0004-6256/140/6/1868)
- Wright, J. T. 2020, SerAJ, 200, 1, doi:[10.2298/SAJ2000001W](https://doi.org/10.2298/SAJ2000001W)
- Zackrisson, E., Korn, A. J., Wehrhahn, A., & Reiter, J. 2018, ApJ, 862, 21, doi:[10.3847/1538-4357/aac386](https://doi.org/10.3847/1538-4357/aac386)
- Zackrisson, E., Bik, A., Ali Asgar, A., et al. 2026, arXiv:2607.09460
