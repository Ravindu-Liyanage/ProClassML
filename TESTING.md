# ProClassML: Testing Documentation


## 1. Overview
This document describes how ProClassML was tested. The testing covers three things:
- the full classification pipeline on four data sets (three human, one mouse), with KNN and random forest,
- unit tests of the program's feature calculation, sequence cleaning and data loading,
- an analysis of the outcomes and limitations.


| Section | Test | Data | Model | Status |
|---|---|---|---|---|
| 3.1 | Test 1 | Human, original classes (unbalanced) | KNN | Done |
| 3.2 | Test 2a / 2b | Human, revised classes, 50 per class | KNN / random forest | Done |
| 3.3 | Test 3a / 3b | Human, full dataset (1044 proteins) | KNN / random forest | Done |
| 3.4 | Test 4a / 4b | Mouse, balanced (220 per class) | KNN / random forest | Done |
| 3.5 | Comparison | Tests 2 to 4 | Both | Done |
| 4 | Unit tests | Cleaning, features, data loading | pytest | Done |


## 2. Test environment
- **Date:** December 2026
- **OS:** macOS
- **Python:** 3.14.0
- **Packages:** pytest 9.2.0; [run `python3 -m pip list` and note the pandas, scikit-learn, numpy, matplotlib and seaborn versions]
- **Class labels:** taken from the data file names, so each `.txt` file in the data folder is one class. Human files are named `human_<class>.txt` and the loader removes the `human_` prefix. Mouse files are named `mouse_<class>.txt`, and the prefix is kept, so the mouse classes appear as `mouse_DNA_binding`, `mouse_GPCR` and `mouse_protein_kinase`.
- **GO terms:** the GO term shows how each file was downloaded from UniProt. The program does not read the GO column.


## 3. Data set testing


### 3.1 Test 1: human proteins, original classes
- **Source:** UniProtKB (SwissProt), reviewed entries, *Homo sapiens*, downloaded [October 11, 2026].
- **Classes:** DNA_binding (GO:0003700), oxidoreductase (GO:0016491), protein_kinase (GO:0004672).
- **Split:** 80% training / 20% testing, random seed 42.
- **Model:** KNN, k = 7.
- **Command:**

```bash
python3 ProClassML.py --data-dir Data --model knn --train-size 0.8 --seed 42 --k 7
```

**Sample sizes**

| Set | Proteins |
|---|---|
| Training | 150 |
| Testing | 38 (DNA_binding 6, oxidoreductase 16, protein_kinase 16) |

**Results**

| Class | Precision | Recall | F1 | Support |
|---|---|---|---|---|
| DNA_binding | 0.71 | 0.83 | 0.77 | 6 |
| oxidoreductase | 0.89 | 0.50 | 0.64 | 16 |
| protein_kinase | 0.73 | 1.00 | 0.84 | 16 |

Overall accuracy: **0.763** (29 of 38 test proteins correct).

**Confusion matrix**

|  | Predicted DNA_binding | Predicted oxidoreductase | Predicted protein_kinase |
|---|---|---|---|
| Actual DNA_binding | 5 | 1 | 0 |
| Actual oxidoreductase | 2 | 8 | 6 |
| Actual protein_kinase | 0 | 0 | 16 |


**Reproducibility:** The program was run twice with identical parameters and gave identical results. This is expected because the random seed is fixed.

**Outcome:**
- Protein kinases were all classified correctly (recall 1.00). This is consistent with their conserved catalytic domain.
- DNA-binding proteins were classified well (recall 0.83), but only 6 test proteins were available, so this estimate is uncertain.
- Oxidoreductases were the weakest class (recall 0.50). Six of 16 were predicted as kinases. GO:0016491 covers many unrelated enzyme families, so these proteins share no single composition pattern.
- The classes were unbalanced (the test set had 6, 16 and 16 proteins), which motivated the changes in Test 2.


### 3.2 Test 2: human proteins, revised classes and balanced sample

**Changes from Test 1**
- **Class replaced:** oxidoreductase (GO:0016491) was replaced by GPCR (GO:0004930). Oxidoreductase covers many unrelated enzyme families and was the weakest class in Test 1. GPCRs form one coherent protein family.
- **Balanced classes:** 50 proteins were used per class (150 in total), selected by [method, e.g. first 50 entries or random sample with seed]. In Test 1 the classes were uneven, so the model could favour the larger classes.
- **Test set:** the stratified test set has 10 proteins per class. In Test 1 it had 6, 16 and 16, so the new estimates are less biased and less noisy.
- **Unchanged:** DNA_binding (GO:0003700) and protein_kinase (GO:0004672), the features, the split and the seed.
- **Labelling:** class labels come from the file names (`human_GPCR.txt`, `human_DNA_binding.txt`, `human_protein_kinase.txt`).

**Common setup for 3.2.1 and 3.2.2**
- **Source:** UniProtKB (SwissProt), reviewed entries, *Homo sapiens*, downloaded [DATE].
- **Classes:** DNA_binding (GO:0003700), GPCR (GO:0004930), protein_kinase (GO:0004672).
- **Split:** 80% training / 20% testing, stratified, random seed 42. The same 30 test proteins were used for both models.

| Set | Proteins |
|---|---|
| Training | 120 |
| Testing | 30 (DNA_binding 10, GPCR 10, protein_kinase 10) |


#### 3.2.1 Test 2a: KNN
- **Model:** KNN, k = 7.
- **Command:**

```bash
python3 ProClassML.py --data-dir Data --model knn --train-size 0.8 --seed 42 --k 7
```

**Results**

| Class | Precision | Recall | F1 | Support |
|---|---|---|---|---|
| DNA_binding | 1.00 | 0.60 | 0.75 | 10 |
| GPCR | 1.00 | 0.90 | 0.95 | 10 |
| protein_kinase | 0.67 | 1.00 | 0.80 | 10 |

Overall accuracy: **0.833** (25 of 30 test proteins correct).

**Confusion matrix**

|  | Predicted DNA_binding | Predicted GPCR | Predicted protein_kinase |
|---|---|---|---|
| Actual DNA_binding | 6 | 0 | 4 |
| Actual GPCR | 0 | 9 | 1 |
| Actual protein_kinase | 0 | 0 | 10 |


**Outcome:**
- GPCRs were classified best (recall 0.90, F1 0.95). Their transmembrane helices give them a distinctive hydrophobic composition.
- Protein kinases had perfect recall (1.00) but the lowest precision (0.67). The model over-predicts kinase: 5 of the 15 kinase predictions were wrong (4 DNA-binding, 1 GPCR).
- DNA-binding proteins were the weakest class (recall 0.60). Four of 10 were predicted as kinases. GO:0003700 covers transcription factors from many families, and composition features do not separate them well from kinases.
- Accuracy rose from 0.763 (Test 1) to 0.833. The two tests differ in classes, class sizes and test-set size, so this is not a controlled comparison and the gain should not be attributed to any single change.
- With only 30 test proteins, each protein is worth about 3.3 accuracy points, so the estimates are uncertain.


#### 3.2.2 Test 2b: random forest
**Purpose:** run the same data set with a second classifier, so the two models can be compared on the same proteins. Only the model changed.

- **Model:** random forest, 300 trees, balanced class weights.
- **Command:**

```bash
python3 ProClassML.py --data-dir Data --model random_forest --train-size 0.8 --seed 42 --n-trees 300
```

**Results**

| Class | Precision | Recall | F1 | Support |
|---|---|---|---|---|
| DNA_binding | 1.00 | 0.80 | 0.89 | 10 |
| GPCR | 1.00 | 0.90 | 0.95 | 10 |
| protein_kinase | 0.77 | 1.00 | 0.87 | 10 |

Overall accuracy: **0.900** (27 of 30 test proteins correct).

**Confusion matrix**

|  | Predicted DNA_binding | Predicted GPCR | Predicted protein_kinase |
|---|---|---|---|
| Actual DNA_binding | 8 | 0 | 2 |
| Actual GPCR | 0 | 9 | 1 |
| Actual protein_kinase | 0 | 0 | 10 |


**Comparison with KNN (3.2.1)**

| Metric | KNN | Random forest |
|---|---|---|
| Accuracy | 0.833 (25/30) | 0.900 (27/30) |
| DNA_binding recall | 0.60 | 0.80 |
| GPCR recall | 0.90 | 0.90 |
| protein_kinase recall | 1.00 | 1.00 |
| protein_kinase precision | 0.67 | 0.77 |

**Feature importance (top 5)**

| Rank | Feature | Importance |
|---|---|---|
| 1 | hydrophobic_fraction | 0.148 |
| 2 | freq_E | 0.135 |
| 3 | negative_fraction | 0.095 |
| 4 | freq_C | 0.085 |
| 5 | freq_V | 0.070 |

The full ranking is in `results_test2.2/feature_importance.csv`.

**Outcome:**
- Random forest classified 2 more proteins correctly than KNN (27 vs 25 of 30). Both gains were DNA-binding proteins (Q9HB58 and P17040), which KNN had labelled as kinases.
- The other errors are the same in both models. The GPCR Q96P66 and the DNA-binding proteins Q8IX15 and Q6ZMS7 were predicted as kinases by both. These proteins probably have a composition similar to kinases.
- Kinase recall stayed at 1.00 and GPCR recall at 0.90 in both models. Kinase precision rose from 0.67 to 0.77, because fewer non-kinases were labelled as kinases.
- Hydrophobic fraction was the most important feature. This agrees with GPCRs being separated by their hydrophobic transmembrane regions. Glutamate frequency (freq_E) and negative-residue fraction were next. Together the top 5 features account for about 53% of total importance.
- The gain is 2 proteins out of 30, so it is within the noise for a test set this small. The result suggests random forest does at least as well as KNN, but it does not show that it is better. A different seed could change the ranking.


### 3.3 Test 3: human proteins, full dataset

**Changes from Test 2**
- **Dataset size:** all downloaded reviewed entries were used instead of a 50-protein sample per class. Each file contained 350 entries (1050 in total). After removing duplicate sequences and proteins found in more than one class, 1044 proteins remained.
- **Test set:** the stratified test set has 209 proteins (70 DNA_binding, 69 GPCR, 70 protein_kinase), up from 30 in Test 2. Each protein is now worth about 0.5 accuracy points instead of 3.3, so the estimates are much more stable.
- **Training set:** 835 proteins, up from 120.
- **Unchanged:** the three classes and their GO terms, the features, the 80/20 split, the seed (42) and the model settings (KNN k = 7; random forest 300 trees).
- **Labelling:** class labels still come from the file names (`human_GPCR.txt`, `human_DNA_binding.txt`, `human_protein_kinase.txt`).

**Common setup for 3.3.1 and 3.3.2**
- **Source:** UniProtKB (SwissProt), reviewed entries, *Homo sapiens*, downloaded [DATE].
- **Classes:** DNA_binding (GO:0003700), GPCR (GO:0004930), protein_kinase (GO:0004672).
- **Split:** 80% training / 20% testing, stratified, random seed 42. The same 209 test proteins were used for both models.

| Set | Proteins |
|---|---|
| Training | 835 |
| Testing | 209 (DNA_binding 70, GPCR 69, protein_kinase 70) |


#### 3.3.1 Test 3a: KNN
- **Model:** KNN, k = 7, with standardised features.
- **Command:**

```bash
python3 ProClassML.py --data-dir Data --model knn --train-size 0.8 --seed 42 --k 7
```

**Results**

| Class | Precision | Recall | F1 | Support |
|---|---|---|---|---|
| DNA_binding | 0.98 | 0.74 | 0.85 | 70 |
| GPCR | 1.00 | 0.88 | 0.94 | 69 |
| protein_kinase | 0.74 | 1.00 | 0.85 | 70 |

Overall accuracy: **0.876** (183 of 209 test proteins correct).

**Confusion matrix**

|  | Predicted DNA_binding | Predicted GPCR | Predicted protein_kinase |
|---|---|---|---|
| Actual DNA_binding | 52 | 0 | 18 |
| Actual GPCR | 1 | 61 | 7 |
| Actual protein_kinase | 0 | 0 | 70 |


**Outcome:**
- GPCRs were classified best (precision 1.00, F1 0.94). Their transmembrane helices give them a distinctive hydrophobic composition.
- Protein kinases had perfect recall (1.00) but the lowest precision (0.74). The model over-predicts kinase: 25 of the 95 kinase predictions were wrong (18 DNA-binding, 7 GPCR).
- DNA-binding proteins were the weakest class (recall 0.74). Eighteen of 70 were predicted as kinases. GO:0003700 covers transcription factors from many families, and composition features do not separate them well from kinases.
- With 209 test proteins, the Test 2 pattern (high kinase recall, low kinase precision, weak DNA_binding recall) held up. This suggests the pattern is not an artefact of the small 30-protein test set.
- Accuracy was 0.876 in Test 3a and 0.833 in Test 2a. The two tests differ in training-set size and test-set size, so the difference is suggestive rather than a controlled comparison.


#### 3.3.2 Test 3b: random forest
**Purpose:** run the same data set with a second classifier, so the two models can be compared on the same proteins. Only the model changed.

- **Model:** random forest, 300 trees, balanced class weights.
- **Command:**

```bash
python3 ProClassML.py --data-dir Data --model random_forest --train-size 0.8 --seed 42 --n-trees 300
```

**Results**

| Class | Precision | Recall | F1 | Support |
|---|---|---|---|---|
| DNA_binding | 0.90 | 0.90 | 0.90 | 70 |
| GPCR | 0.98 | 0.91 | 0.95 | 69 |
| protein_kinase | 0.89 | 0.96 | 0.92 | 70 |

Overall accuracy: **0.923** (193 of 209 test proteins correct).

**Confusion matrix**

|  | Predicted DNA_binding | Predicted GPCR | Predicted protein_kinase |
|---|---|---|---|
| Actual DNA_binding | 63 | 0 | 7 |
| Actual GPCR | 5 | 63 | 1 |
| Actual protein_kinase | 2 | 1 | 67 |


**Comparison with KNN (3.3.1)**

| Metric | KNN | Random forest |
|---|---|---|
| Accuracy | 0.876 (183/209) | 0.923 (193/209) |
| Macro F1 | 0.88 | 0.92 |
| DNA_binding recall | 0.74 | 0.90 |
| GPCR recall | 0.88 | 0.91 |
| protein_kinase recall | 1.00 | 0.96 |
| protein_kinase precision | 0.74 | 0.89 |

**Feature importance (top 5)**

| Rank | Feature | Importance |
|---|---|---|
| 1 | hydrophobic_fraction | 0.167 |
| 2 | sequence_length | 0.147 |
| 3 | negative_fraction | 0.072 |
| 4 | freq_E | 0.070 |
| 5 | freq_V | 0.058 |

The full ranking is in `results_test3.2/feature_importance.csv`.

**Outcome:**
- Random forest classified 10 more proteins correctly than KNN (193 vs 183 of 209), cutting errors from 26 to 16.
- The largest gains were for DNA-binding proteins (recall 0.74 to 0.90) and kinase precision (0.74 to 0.89). Random forest labelled far fewer non-kinases as kinases: 8 instead of 25.
- Random forest traded a little kinase recall (1.00 to 0.96) for this precision gain. Its remaining errors are more spread out. The largest group is 7 DNA-binding proteins predicted as kinases, followed by 5 GPCRs predicted as DNA_binding.
- Hydrophobic fraction was the most important feature, which agrees with GPCRs being separated by their hydrophobic transmembrane regions. Sequence length ranked second. The top 5 features account for about 51% of total importance.
- Why KNN struggled is not tested here. A possible reason is that KNN weights all 27 features equally, while random forest can pick out the informative ones (hydrophobicity, length, charge).
- This result is a single split with one seed. The 10-protein gap is much more reliable than the 2-protein gap in Test 2, but repeating the test with other seeds would confirm it.


### 3.4 Test 4: mouse proteins, same classes, balanced sample

**Changes from Test 3**
- **Organism:** human proteins were replaced by mouse proteins (*Mus musculus*). The three classes and their GO terms are the same, so this test checks whether the approach carries over to a second species.
- **Smaller dataset:** mouse GPCR was the limiting class, with about 220 reviewed entries. DNA_binding and protein_kinase were reduced to the same 220 per class, selected by [method, e.g. random sample with seed 42]. After cleaning and deduplication, 659 proteins remained, compared with 1044 in Test 3.
- **Test set:** the stratified test set has 132 proteins (44 per class), compared with 209 in Test 3. Each protein is worth about 0.8 accuracy points.
- **Unchanged:** the features, the 80/20 split, the seed (42) and the model settings (KNN k = 7; random forest 300 trees).
- **Labelling:** class labels come from the file names, so the classes are named `mouse_DNA_binding`, `mouse_GPCR` and `mouse_protein_kinase`.

**Common setup for 3.4.1 and 3.4.2**
- **Source:** UniProtKB (SwissProt), reviewed entries, *Mus musculus*, downloaded [DATE].
- **Classes:** mouse_DNA_binding (GO:0003700), mouse_GPCR (GO:0004930), mouse_protein_kinase (GO:0004672).
- **Split:** 80% training / 20% testing, stratified, random seed 42. The same 132 test proteins were used for both models.
- **Data folder:** the folder passed to `--data-dir` contained only the three mouse files.

| Set | Proteins |
|---|---|
| Training | 527 |
| Testing | 132 (mouse_DNA_binding 44, mouse_GPCR 44, mouse_protein_kinase 44) |


#### 3.4.1 Test 4a: KNN
- **Model:** KNN, k = 7, with standardised features.
- **Command:**

```bash
python3 ProClassML.py --data-dir Data --model knn --train-size 0.8 --seed 42 --k 7
```

**Results**

| Class | Precision | Recall | F1 | Support |
|---|---|---|---|---|
| mouse_DNA_binding | 0.87 | 0.77 | 0.82 | 44 |
| mouse_GPCR | 0.92 | 0.82 | 0.87 | 44 |
| mouse_protein_kinase | 0.69 | 0.84 | 0.76 | 44 |

Overall accuracy: **0.811** (107 of 132 test proteins correct).

**Confusion matrix**

|  | Predicted DNA_binding | Predicted GPCR | Predicted protein_kinase |
|---|---|---|---|
| Actual DNA_binding | 34 | 0 | 10 |
| Actual GPCR | 1 | 36 | 7 |
| Actual protein_kinase | 4 | 3 | 37 |


**Outcome:**
- GPCRs were classified best (precision 0.92, F1 0.87), as in the human tests.
- Protein kinases had the lowest precision (0.69). The model over-predicts kinase: 17 of the 54 kinase predictions were wrong (10 DNA-binding, 7 GPCR).
- DNA-binding proteins had a recall of 0.77, and 10 of 44 were predicted as kinases. This is the same weakness seen in Tests 2 and 3.
- Kinase recall fell from 1.00 (human, Test 3a) to 0.84. In the mouse data, 7 kinases were missed (4 predicted as DNA-binding, 3 as GPCR).
- Accuracy was 0.811, lower than the 0.876 of Test 3a. The tests differ in species and in data size (527 vs 835 training proteins), so the drop cannot be attributed to either one alone.


#### 3.4.2 Test 4b: random forest
**Purpose:** run the same data set with a second classifier, so the two models can be compared on the same proteins. Only the model changed.

- **Model:** random forest, 300 trees, balanced class weights.
- **Command:**

```bash
python3 ProClassML.py --data-dir Data --model random_forest --train-size 0.8 --seed 42 --n-trees 300
```

**Results**

| Class | Precision | Recall | F1 | Support |
|---|---|---|---|---|
| mouse_DNA_binding | 0.80 | 0.89 | 0.84 | 44 |
| mouse_GPCR | 0.93 | 0.89 | 0.91 | 44 |
| mouse_protein_kinase | 0.83 | 0.77 | 0.80 | 44 |

Overall accuracy: **0.848** (112 of 132 test proteins correct).

**Confusion matrix**

|  | Predicted DNA_binding | Predicted GPCR | Predicted protein_kinase |
|---|---|---|---|
| Actual DNA_binding | 39 | 1 | 4 |
| Actual GPCR | 2 | 39 | 3 |
| Actual protein_kinase | 8 | 2 | 34 |


**Comparison with KNN (3.4.1)**

| Metric | KNN | Random forest |
|---|---|---|
| Accuracy | 0.811 (107/132) | 0.848 (112/132) |
| Macro F1 | 0.81 | 0.85 |
| DNA_binding recall | 0.77 | 0.89 |
| GPCR recall | 0.82 | 0.89 |
| protein_kinase recall | 0.84 | 0.77 |
| protein_kinase precision | 0.69 | 0.83 |

**Feature importance (top 5)**

| Rank | Feature | Importance |
|---|---|---|
| 1 | hydrophobic_fraction | 0.163 |
| 2 | negative_fraction | 0.083 |
| 3 | freq_E | 0.079 |
| 4 | freq_V | 0.065 |
| 5 | freq_I | 0.055 |

The full ranking is in `results_test4.2/feature_importance.csv`.

**Outcome:**
- Random forest classified 5 more proteins correctly than KNN (112 vs 107 of 132), cutting errors from 25 to 20.
- Random forest improved DNA_binding recall (0.77 to 0.89), GPCR recall (0.82 to 0.89) and kinase precision (0.69 to 0.83). It over-predicted kinase much less: 7 wrong kinase predictions instead of 17.
- Kinase recall fell from 0.84 to 0.77. The largest single error group is 8 kinases predicted as DNA_binding. In the human data (Test 3b) the kinase class was easier, with a recall of 0.96.
- Hydrophobic fraction was again the most important feature (0.163, almost the same as 0.167 in Test 3b), which agrees with GPCRs being separated by their hydrophobic transmembrane regions. Negative-residue fraction and glutamate frequency (freq_E) followed. The top 5 features account for about 45% of total importance.
- Sequence length ranked 13th (0.034) in mouse, compared with 2nd (0.147) in the human random forest. This suggests that length helped the human model more than the mouse one, but this was not tested directly.
- The gain is 5 proteins out of 132, so random forest does at least as well as KNN here, but one seed and a test set of 132 are not enough to show it is better.


### 3.5 Comparison of data sets
Test 1 is left out of this comparison because its classes and sample sizes differ from the later tests.

| Test | Data | Training / test | KNN accuracy | RF accuracy | DNA_binding recall (KNN / RF) | GPCR recall (KNN / RF) | Kinase recall (KNN / RF) |
|---|---|---|---|---|---|---|---|
| Test 2 | Human, 50 per class | 120 / 30 | 0.833 | 0.900 | 0.60 / 0.80 | 0.90 / 0.90 | 1.00 / 1.00 |
| Test 3 | Human, full | 835 / 209 | 0.876 | 0.923 | 0.74 / 0.90 | 0.88 / 0.91 | 1.00 / 0.96 |
| Test 4 | Mouse, 220 per class | 527 / 132 | 0.811 | 0.848 | 0.77 / 0.89 | 0.82 / 0.89 | 0.84 / 0.77 |

- **Models:** random forest beat KNN in every test where both were run (by 2, 10 and 5 proteins in Tests 2, 3 and 4). The same random forest settings were used throughout, so differences between tests come from the data, not from tuning.
- **Weakest class:** DNA_binding had the lowest recall in five of the six runs. The exception was random forest on mouse data, where kinase recall (0.77) was lowest. A likely reason is that GO:0003700 groups transcription factors from many families, and amino-acid composition does not separate them well from kinases. This was not tested directly.
- **Kinase precision:** KNN had the lowest precision for kinases in all three tests (0.67, 0.74 and 0.69) because it over-predicted that class. Random forest reduced this in all three.
- **Strongest class:** GPCRs were classified best or near best in every test, which fits their distinctive hydrophobic transmembrane composition. Hydrophobic fraction was the top random forest feature in all three tests.
- **Species and data size:** accuracy was lower for mouse than for the full human data set with both models. The mouse set also had fewer training proteins (527 vs 835), so the difference cannot be attributed to species alone.
- **Sample size:** the Test 2 pattern held up with larger test sets, so it is probably not an artefact of the 30-protein test set.


## 4. Unit tests

**Purpose:** check that the individual functions of the program behave correctly, separately from the model results.

- **Test folder:** `tests/` (one test file per module in `proclass/`)
- **Framework:** pytest 9.2.0, Python 3.14.0 (macOS)
- **Configuration:** `pytest.ini` (sets the project root as the import path and `tests/` as the test folder)
- **Command (run from the project's top folder):**

```bash
python3 -m pytest -v | tee test_results/unit_test_results.txt
```

- **Output file:** `test_results/unit_test_results.txt`

| # | Test file | Test | Function | What it checks | Result |
|---|---|---|---|---|---|
| 1 | test_features.py | test_clean_sequence_uppercases_and_removes_invalid_characters | clean_sequence | Letters are uppercased, and spaces, newlines and non-amino-acid characters are removed | Passed |
| 2 | test_features.py | test_sequence_features_known_values | sequence_features | Length, hydrophobic/negative/positive fractions, charge proxy, frequency of A and entropy match values calculated by hand for the sequence "AADE" | Passed |
| 3 | test_features.py | test_sequence_features_empty_sequence_raises_error | sequence_features | A sequence with no valid amino acids raises a ValueError | Passed |
| 4 | test_features.py | test_build_feature_table_shape_and_index | build_feature_table | The table has one row per protein and 27 feature columns, and keeps the original index | Passed |
| 5 | test_data.py | test_load_data_labels_from_filename_and_removes_shared_ids | load_data | Class labels come from file names (the "human_" prefix is stripped), and proteins found in more than one class are removed | Passed |
| 6 | test_data.py | test_load_data_custom_prefix_and_no_prefix | load_data, label_from_filename | A custom prefix (`mouse_`) is stripped, and an empty prefix keeps the full file name | Passed |
| 7 | test_data.py | test_load_data_without_txt_files_raises_error | load_data | A folder without .txt files raises a FileNotFoundError | Passed |
| 8 | test_data.py | test_clean_dataset_removes_empty_and_duplicate_sequences | clean_dataset | Sequences with no valid amino acids and duplicate sequences are removed | Passed |
| 9 | test_models.py | test_build_model_knn_is_scaled_pipeline_with_requested_k | build_model | KNN is a scaled pipeline that uses the requested number of neighbours | Passed |
| 10 | test_models.py | test_build_model_random_forest_settings | build_model | The random forest uses the requested number of trees, seed and balanced class weights | Passed |
| 11 | test_models.py | test_build_model_unknown_name_raises_error | build_model | An unknown model name raises a ValueError | Passed |
| 12 | test_evaluation.py | test_confusion_table_counts_and_labels | confusion_table | Counts and row/column labels are correct | Passed |
| 13 | test_evaluation.py | test_prediction_table_marks_correct_predictions | prediction_table | Correct and incorrect predictions are marked correctly | Passed |
| 14 | test_evaluation.py | test_feature_importance_table_is_sorted_descending | feature_importance_table | Features are ordered from highest to lowest importance | Passed |
| 15 | test_evaluation.py | test_write_metrics_creates_summary_file | write_metrics | The metrics file is created and contains the model, accuracy and confusion matrix | Passed |
| 16 | test_cli.py | test_parse_arguments_defaults | parse_arguments | Default values for model, train size, seed, k, number of trees and prefix are correct | Passed |
| 17 | test_cli.py | test_main_runs_end_to_end_and_writes_results[knn] | main, run | The full KNN pipeline runs on small synthetic data and writes predictions, confusion matrix and metrics files | Passed |
| 18 | test_cli.py | test_main_runs_end_to_end_and_writes_results[random_forest] | main, run | The full random forest pipeline runs and also writes the feature importance file | Passed |
| 19 | test_cli.py | test_main_rejects_invalid_train_size | run | A train size outside 0 to 1 raises a ValueError | Passed |

**Result:** 19 passed, 0 failed (1.95 s).

**Note on test data:** the end-to-end tests (17 and 18) use small synthetic data created in a temporary folder. They check that the pipeline runs and writes its output files. They do not reproduce the model results, which are covered by Tests 1 to 4.


## 5. Limitations
- Features use amino-acid composition only. Motifs, domains and structure are not captured.
- The DNA_binding class (GO:0003700) groups transcription factors from many families, and it was usually the weakest class. The oxidoreductase class used in Test 1 was even more heterogeneous.
- Class labels come from the file names, so the program relies on each downloaded file containing only proteins of that class. Proteins found in more than one file are removed.
- Only one train/test split (seed 42) was used for each test, with no cross-validation, so results may change with a different split. Test 2 in particular has a small test set (30 proteins).
- KNN (k = 7) and the random forest (300 trees) were not tuned.
- Similar proteins (for example paralogs) may appear in both training and test sets, which can inflate accuracy.
- Human and mouse data were tested separately. A model trained on one species was not tested on the other.
- The mouse data was balanced by reducing the larger classes to about 220 proteins each, which also reduced the training data.
- Test 1 and Test 2 differ in classes, class sizes and test-set size, so their accuracies are not directly comparable.


## 6. Conclusion
ProClassML classified human and mouse proteins into three functional classes from sequence composition alone. On the full human data set it reached accuracies of 0.876 (KNN) and 0.923 (random forest), and on the smaller mouse set 0.811 and 0.848. Random forest performed better than KNN in every test where both models were run. GPCRs were the easiest class, and DNA-binding proteins and kinases were most often confused with each other. Hydrophobic fraction was the most important feature in all random forest runs. All 5 unit tests passed. The results come from a single split per test, so they should be read as estimates rather than exact performance.