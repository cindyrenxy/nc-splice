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
  -  `Samtools` (for sorting alignment files)
  - `Tiebrush` and `Tiecov` (for transcript assembly and junction validation)
  - `BLASTN` (from NCBI BLAST+ suite)

You can install the required Python packages using:

```bash
conda install numpy pandas biopython matplotlib seaborn
```


## Usage

### Identification of Non-Canonical Splice Sites in MANE Annotation

1. **Extract MANE_Select annotation**
   ```bash
   ./extract_mane_exons.sh
   ```

2. **Analyze splice junction donor-acceptor dinucleotide pairs**
   ```bash
   python mane_analysis.py
   ```

---

### Validation of Splice Sites Using Geuvadis RNA-Seq Data

1. **Align RNA-seq reads from 18 Geuvadis samples**  
   Two alignment modes are available:
   - Reference annotation-guided alignment:
     ```bash
     ./alignment.sh
     ```
   - Unguided alignment (no reference):
     ```bash
     ./alignment_no_ref.sh
     ```

2. **Extract splice junction information**
   ```bash
   ./sort.sh
   ./extract_junctions.sh
   ```

3. **Analyze Geuvadis splice site distributions**
   ```bash
   python sample_analysis.py
   ```

4. **Analyze MANE donor-acceptor dinucleotide distribution**
   ```bash
   python non_canonical_type_distribution.py
   ```

5. **Identify validated donor-acceptor dinucleotides in Geuvadis data**
   ```bash
   python mane_validated_junction.py
   ```

---

### Conservation Analysis of Non-Canonical Splice Sites Across Species

1. **Visualize conservation of validated splice sites in chimpanzee and mouse**
   ```bash
   ./conserved_junction_analysis.sh
   python plot_conservation.py
   ```
