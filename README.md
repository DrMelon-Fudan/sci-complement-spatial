# Complement RNA at the spinal lesion border

**C3 and C1q transcripts show divergent changes in lesion border enrichment after spinal cord crush in mice**

[Download the code and processed inputs](https://github.com/DrMelon-Fudan/sci-complement-spatial/releases/download/v1.2.0/S1_Code.zip) · [Download the results](https://github.com/DrMelon-Fudan/sci-complement-spatial/releases/download/v1.2.0/S1_Dataset.zip) · [Browse release v1.2.0](https://github.com/DrMelon-Fudan/sci-complement-spatial/releases/tag/v1.2.0)

This repository accompanies a secondary analysis of public spinal cord injury data. It asks how the distribution of C3 RNA changes between the lesion border and more distant tissue over time, relative to C4b, the three C1q transcripts and myeloid lipid markers. The primary spatial series is GSE234774 (crush). GSE195783 (hemisection) provides a comparison across injury models.

## What changed in v1.2.0

The 239 original workflow outputs are unchanged from [v1.1.0](https://github.com/DrMelon-Fudan/sci-complement-spatial/releases/tag/v1.1.0). The [plotting script](R12_figures.py) and [map extraction script](R12_extract.R) reproduce the 14 revised figures. The new [Table S12b](Plot_values.tsv) records 1,939 plotted values, including 424 omission ranges. Individual maps use spot-level information from the [source index](Figure_sources.tsv). The [crosswalk](Figure_crosswalk.tsv) and [historical index](Archive_figure_sources.tsv) support earlier diagnostic displays. The prior plotting script remains available for provenance.

## What to download

The two named ZIP files under **Releases** contain the complete analysis archive. The automatic GitHub source download contains the launcher, indexes and verification tools. Use the named files to work offline.

| File | Contents |
| --- | --- |
| S1_Code.zip | 362 files including scripts, processed inputs, archived intermediate estimates, environment records and an initial checksum manifest |
| S1_Dataset.zip | 243 tables in 38 families, an inventory, a workflow crosswalk and a reading guide |
| [SHA256SUMS](SHA256SUMS) | SHA-256 hashes of both release files |

Explore the [13 source series](Studies.tsv), [table inventory](Inventory.tsv), [workflow paths](Source_paths.tsv) and [56 figure-source entries](Figure_sources.tsv). These are copies of the indexes inside the dataset. Browse the [gradient calculations](R8_gradients.R), [complement comparisons](R9_complement.R) and [selection analyses](R10_selection.R). These three scripts are exact copies of the corresponding modules in the code archive and rely on its directory structure.

The [workflow guide](WORKFLOW.txt) describes input provenance, optional matrix and image reconstruction, analysis modules and contrast definitions.

## Reproduce all six main figures and eight supplementary figures

The tested environment used R 4.5.3, Python 3.12, Bash, unzip and Poppler (pdftoppm). See [Python requirements](requirements.txt) and the [R reference environment](R_packages.tsv). The R list records the full environment. Core analysis dependencies include data.table, Matrix, edgeR, FNN and Rcpp. Set SCI_FONT_DIR to a directory containing Arial.ttf, Arial Bold.ttf, Arial Italic.ttf and Arial Bold Italic.ttf if the standard macOS Supplemental fonts folder is unavailable. Use an absolute path for the PYTHON environment variable when overriding python3.

With these dependencies available, run the following commands in a terminal.

```bash
git clone --branch v1.2.0 --depth 1 https://github.com/DrMelon-Fudan/sci-complement-spatial.git
cd sci-complement-spatial
bash reproduce.sh
```

The launcher fetches any missing ZIP files, verifies both hashes, extracts to a new replay directory, checks the code manifest and invokes the archived workflow. For offline use put both downloaded ZIP files beside reproduce.sh. An existing output directory is left untouched. Use `bash reproduce.sh replay2` for a second run.

To run manually, extract S1_Code.zip to code/ and S1_Dataset.zip to dataset/ in a new working directory. Copy verify.py into that directory and run the following commands.

```bash
bash code/run_analysis.sh
python3 verify.py
```

Inspect code/paper/Main and code/paper/Supplement for the 14 current vector plots. The code/figures directory preserves all 54 previous displays for audit and code/logs contains the checks. The full analysis starts from the distributed processed inputs. Upstream scripts preserve earlier analyses for inspection. Regenerating original matrices, network estimates or image features may require additional source files as described in the guide. Raw sequencing reads, original tissue photographs and manuscript files are excluded.

## Verification and interpretation

In the reference environment a clean replay reproduced all 240 workflow-mapped tables, including S12b, byte for byte. Three additional tables describe data sources, tissue selection and figure inputs. The verifier also checks 243 inventory entries, hashes and row counts for 56 figure-source records (41 distinct inputs) and PDF headers for 14 current plots. Numerical formatting and font rendering can vary across platforms. A hash mismatch stops the plotting stage for inspection. ChatGPT and Codex assisted with programming and layout. The scripts draw quantitative panels directly from numerical inputs.

Capture areas, sections and spots have different sampling roles. Preserve leading zeros in group IDs. Omission ranges summarize sensitivity to group selection. They are not confidence intervals. The spatial results concern mixed-spot RNA. Protein cleavage, complement activation, cell-specific secretion and receptor dependence require separate evidence. Candidate signaling analyses are exploratory.

## Attribution

Please cite this version using [CITATION.cff](CITATION.cff) and cite the original studies relevant to your use. The release identifies public source accessions and includes the study-specific scripts and derived results. Original data and third-party software retain their respective terms. No additional license is applied in this release.
