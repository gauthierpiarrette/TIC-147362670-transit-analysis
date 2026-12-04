# References and data sources

The report's measurements are preliminary. Citing software describes the tools used, not independent endorsement of this candidate. Data-provider acknowledgments appear below. [DATA_LICENSE.txt](DATA_LICENSE.txt) distinguishes original material from third-party data.

## Observations and catalogs

- TESS mission: Ricker et al. (2015), JATIS 1, 014003, [mission paper](https://doi.org/10.1117/1.JATIS.1.1.014003). Calibrated full-frame images: [MAST dataset](https://doi.org/10.17909/0cp4-2j79).
- QLP: Huang et al. (2020), RNAAS 4, [204](https://doi.org/10.3847/2515-5172/abca2e) and [206](https://doi.org/10.3847/2515-5172/abca2d). Kunimoto et al. (2021), RNAAS 5, [234](https://doi.org/10.3847/2515-5172/ac2ef0). [Product documentation](https://archive.stsci.edu/hlsp/qlp), [dataset](https://doi.org/10.17909/t9-r086-e880).
- TESS-SPOC: Caldwell et al. (2020), RNAAS 4, [201](https://doi.org/10.3847/2515-5172/abc9b3). [Dataset](https://doi.org/10.17909/t9-wpz1-8s54).
- TESScut: Brasseur et al. (2019), PASP 131, 067001. [MAST TESScut documentation](https://mast.stsci.edu/tesscut/).
- TESS Input Catalog: Stassun et al. (2019), AJ 158, 138. [MAST catalog documentation](https://archive.stsci.edu/hlsp/tic).
- Gaia mission: Gaia Collaboration, Prusti et al. (2016), A&A 595, A1. Gaia DR3: Gaia Collaboration, Vallenari et al. (2023), A&A 674, A1. [ESA DR3 documentation](https://gea.esac.esa.int/archive/documentation/GDR3/).
- Gaia DR4: [dataset DOI](https://doi.org/10.57780/esa-da4c46f), Gaia Collaboration et al. (2026), “Gaia Data Release 4: content and properties,” listed as submitted in the [ESA bibliography](https://gea.esac.esa.int/archive/documentation/GDR4/bib.html). This release does not invent a final journal citation. [DR4 epoch-photometry data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html) and [known issues](https://www.cosmos.esa.int/web/gaia/dr4-known-issues) are the referenced quality-selection documentation. The full epoch arrays and a local copy of all documentation were not retained.
- ZTF: Masci et al. (2019), PASP 131, [018003](https://doi.org/10.1088/1538-3873/aae8ac).
- ExoFOP: [service DOI](https://doi.org/10.26134/ExoFOP5). NASA Exoplanet Archive: Christiansen et al. (2025), PSJ 6, [186](https://doi.org/10.3847/PSJ/ade3c2). Catalog status is dated 2 December 2026 in this record.
- SIMBAD: Wenger et al. (2000), A&AS 143, 9. VizieR: Ochsenbein, Bauer & Marcout (2000), A&AS 143, 23, [service DOI](https://doi.org/10.26093/cds/vizier).

## Methods and software

- LEO-Vetter: Kunimoto et al. (2025), AJ 170, [280](https://doi.org/10.3847/1538-3881/ae070a), [arXiv:2509.10619](https://arxiv.org/abs/2509.10619). The orbit/sector reordering here is adapted to 400 realizations of one target, not the paper's survey-level reliability experiment.
- transit-diffImage: [Steve Bryson's source repository](https://github.com/stevepur/transit-diffImage), commit 2b13199132ce67f437b8cd9bb4eb128bd78e0d81. Used for the archived pixel-level checks.
- Astropy Collaboration, Robitaille et al. (2013), A&A 558, [A33](https://doi.org/10.1051/0004-6361/201322068).
- Astropy Collaboration, Price-Whelan et al. (2018), AJ 156, [123](https://arxiv.org/abs/1801.02634).
- Astropy Collaboration, Price-Whelan et al. (2022), ApJ 935, [167](https://doi.org/10.3847/1538-4357/ac7c74). All three papers are included following the [Astropy citation guidance](https://www.astropy.org/acknowledging.html).
- batman: Kreidberg (2015), PASP 127, [1161](https://doi.org/10.1086/683602).
- emcee: Foreman-Mackey et al. (2013), PASP 125, [306](https://doi.org/10.1086/670067).
- NumPy: Harris et al. (2020), Nature 585, [357–362](https://doi.org/10.1038/s41586-020-2649-2). SciPy: Virtanen et al. (2020), Nature Methods 17, [261–272](https://doi.org/10.1038/s41592-019-0686-2). Matplotlib: Hunter (2007), Computing in Science & Engineering 9(3), [90–95](https://doi.org/10.1109/MCSE.2007.55).
- TRICERATOPS: Giacalone et al. (2021), AJ 161, [24](https://doi.org/10.3847/1538-3881/abc6af). The archived pipeline invoked this software, but its unsupported on-target-only probability outputs are withheld and no validation probability is used in the report.

Exact package versions for the reproduced subset are in VALIDATION.md and validation_results.json. Original code is MIT-licensed. Third-party dependencies are not vendored.

## Data-provider acknowledgments

This paper includes data collected with the TESS mission, obtained from the MAST data archive at the Space Telescope Science Institute (STScI). Funding for US Institutions for the TESS mission is provided by the NASA Explorer Program. STScI is operated by the Association of Universities for Research in Astronomy, Inc., under NASA contract NAS5-26555.

We acknowledge the use of TESS High Level Science Products (HLSP) produced by the Quick-Look Pipeline (QLP) at the TESS Science Office at MIT, which are publicly available from the Mikulski Archive for Space Telescopes (MAST). Funding for the TESS mission is provided by NASA's Science Mission directorate.

Resources supporting the production of the SPOC data products were provided by the NASA High-End Computing Program through the NASA Advanced Supercomputing Division at Ames Research Center.

This work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement.

This research has made use of the Exoplanet Follow-up Observation Program (ExoFOP; DOI: 10.26134/ExoFOP5) website, which is operated by the California Institute of Technology, under contract with the National Aeronautics and Space Administration under the Exoplanet Exploration Program.

This research has made use of the NASA Exoplanet Archive, which is operated by the California Institute of Technology, under contract with the National Aeronautics and Space Administration under the Exoplanet Exploration Program.

This research has made use of the SIMBAD database, operated at CDS, Strasbourg, France. This research has made use of the VizieR catalogue access tool, CDS, Strasbourg, France (DOI: 10.26093/cds/vizier). The original description of the VizieR service is Ochsenbein, Bauer & Marcout (2000), A&AS, 143, 23.

Based on observations obtained with the Samuel Oschin Telescope 48-inch and the 60-inch Telescope at the Palomar Observatory as part of the Zwicky Transient Facility project. ZTF is supported by the National Science Foundation under Grants No. AST-1440341 and AST-2034437 and a collaboration including current partners Caltech, IPAC, the Oskar Klein Center at Stockholm University, the University of Maryland, University of California, Berkeley, the University of Wisconsin at Milwaukee, University of Warwick, Ruhr University, Cornell University, Northwestern University and Drexel University. Operations are conducted by COO, IPAC, and UW.
