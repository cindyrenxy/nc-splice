# Detecting Non-Canonical Splicing Events in RNA-Seq Data
Splicing is a critical post-transcriptional process in metazoans that contributes to proteomic diversity and cellular function. While the majority of splicing events follow the canonical GT-AG motif, non-canonical splicing events have been observed and may carry important biological implications. In this project, I identified non-canonical splice sites present in the MANE annotation and validated a subset of these junctions using RNA-sequencing data from the Geuvadis consortium. I then assessed the species conservation of validated splice sites in _Pan troglodytes_ (chimpanzee) and _Mus musculus_ (mouse), finding strong conservation in chimpanzee but poor conservation in mouse. Taken together, the findings of this project highlight the presence and biological relevance of low-frequency non-canonical splicing events in biological samples. Furthermore, they underscore the need for complementary methods beyond alignment-guided detection to distinguish true non-canonical events from transcriptional and alignment noise.


## Requirements & Dependencies

- **Python** 3.9 or higher
- Python packages:
  - `numpy`
  - `pandas`
  - `biopython`
  - `matplotlib`
  - `seaborn`
- External tools:
  - `HISAT2` (for RNA-seq read alignment)
  - `Tiebrush` and `Tiecov` (for transcript assembly and junction validation)
  - `BLASTN` (from NCBI BLAST+ suite)

You can install the required Python packages using:

```bash
conda install numpy pandas biopython matplotlib seaborn
```



## Usage

### Identification of MANE non-canonical splicing sites
Run 


### Validated splice site in MANE annotation by Geuvadis dataset


### Conservation of non-canonical splicing sites in other species
