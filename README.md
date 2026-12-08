# Osteoblast chromatin contacts and human bone mineral density

Selected source data for Figures 1–2 and Table 4 of *Osteoblast Chromatin Contacts Link Human Bone Mineral Density Variants to Candidate Genes*, by Tingting Tan, Xiaoning Guo, and Zhengxiao Ouyang.

- `figure_data.json`: Figure 1 credible-set membership, osteoblast ATAC overlap and four-fragment Capture-C intervals; Figure 2 analysis counts, corrected significance threshold and raw GEFOS-II P values (femoral neck, then lumbar spine). GRCh37 variant positions are 1-based; Capture-C intervals are 0-based half-open.
- `table_4_displayed.tsv`: Effect/other alleles, reported association estimates and annotations as displayed in Table 4. A slash separates lines within a display cell. This table contains selected variant-level summaries, not participant data.
- `render_figures.py`: Figure rendering code. It reproduces the two displays from the included source data; it does not replay the upstream GWAS, fine-mapping, or sequencing pipeline.

## Regenerate the figures

With Python 3.10+ and NumPy, Matplotlib and Pillow installed, run `python render_figures.py figures`. The command produces PNG, TIFF and SVG files.

## Original inputs

European eBMD: GWAS Catalog GCST006979 and the published credible sets from Conery et al. (Tables S23 and S26); Japanese clinical osteoporosis: BioBank Japan hum0197; Taiwan Biobank: GCST90278620 and GCST90278621; independent DXA: GEFOS-II via NHLBI GRASP; osteoblast accessibility and promoter contacts: E-MTAB-6834 and E-MTAB-6862. Refer to the original providers and publications for source data and their terms. No original cohort files, raw sequencing reads or individual-level records are included.
