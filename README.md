# ProClassML

ProClassML is a Python command-line program that classifies proteins into functional classes (for example DNA-binding, GPCR and protein kinase) using only features calculated from the amino-acid sequence. It trains and evaluates either a K-nearest neighbours (KNN) classifier or a random forest on protein data downloaded from UniProt.

The program loads the data, cleans it, calculates sequence features, splits the proteins into training and test sets, trains the chosen model, and saves the predictions, metrics and plots.

## Contents

1. [Requirements and installation](#1-requirements-and-installation)
2. [Project structure](#2-project-structure)
3. [Input data](#3-input-data)
4. [Running the program](#4-running-the-program)
5. [Input parameters](#5-input-parameters)
6. [Output data](#6-output-data)
7. [How it works](#7-how-it-works)
8. [Running the unit tests](#8-running-the-unit-tests)
9. [Further documentation and limitations](#9-further-documentation-and-limitations)

## 1. Requirements and installation

### Requirements

- Python 3.10 or newer (developed and tested with Python 3.14.0 on macOS)
- The external packages below

| Package | Used for |
|---|---|
| pandas | Reading the UniProt files and handling tables |
| numpy | Numerical calculations (for example the composition entropy) |
| scikit-learn | KNN, random forest, scaling, train/test split and metrics |
| matplotlib | Saving the confusion-matrix plot |
| seaborn | Drawing the confusion-matrix heat map |
| pytest | Running the unit tests (only needed for testing) |

### Installation (macOS / Linux)

1. Download or clone the project and open a Terminal in the project's top folder (the folder that contains `ProClassML.py`):

```bash
git clone https://github.com/Ravindu-Liyanage/ProClassML.git
cd ProClassML
```

2. (Recommended) create and activate a virtual environment:

```bash
python3 -m venv .venv
source .venv/bin/activate
```

3. Install the dependencies:

```bash
python3 -m pip install -r requirements.txt
```

4. Check the installation:

```bash
python3 ProClassML.py --help
```

On Windows, activate the environment with `.venv\Scripts\activate` and use `python` instead of `python3`.


## 2. Input data

### Where the data comes from

The input files are tab-separated downloads from [UniProt](https://www.uniprot.org/), one file per functional class. The classes were selected using Gene Ontology (GO) terms.

| Class | GO term | Species | 
|---|---|---|
| DNA_binding | 0003700 | human / mouse |
| GPCR | 0004930 | human / mouse | 
| protein_kinase | 0004672 | human / mouse |

### Required format

- One tab-separated `.txt` file per class, all in the same folder.
- Each file must contain the columns `Entry` (UniProt accession) and `Sequence` (amino-acid sequence). Other columns are allowed and are ignored.
- The class label is the file name without `.txt`. The prefix given by `--strip-prefix` (default `human_`) is removed, so `human_GPCR.txt` becomes the class `GPCR`.
- Every `.txt` file in the data folder is used, so a folder must contain only the files for one run.

Example layout of `human_GPCR.txt` (tab-separated; the sequences shown are shortened placeholders):

```
Entry	Sequence
<accession 1>	MDVLSPGQGNNTTSPPAPFETGG...
<accession 2>	MEEPGAQCAPPPPAGSETWVPQA...
```

### Data cleaning

Before training, the program:

- keeps only the 20 standard amino-acid letters in each sequence (letters are uppercased, other characters removed),
- removes proteins (by `Entry`) that appear in more than one class file,
- removes proteins whose sequence is empty after cleaning,
- removes duplicate sequences.

## 3. Running the program

Always run the program from the project's top folder. The file to run is `ProClassML.py`.

KNN:

```bash
python3 ProClassML.py --data-dir Data/test3_human --model knn --train-size 0.8 --seed 42 --k 7 --output-dir results/test3_human_knn
```

Random forest:

```bash
python3 ProClassML.py --data-dir Data/test3_human --model random_forest --train-size 0.8 --seed 42 --n-trees 300 --output-dir results/test3_human_rf
```

Mouse data (files named `mouse_<class>.txt`):

```bash
python3 ProClassML.py --data-dir Data/test4_mouse --model random_forest --strip-prefix mouse_ --output-dir results/test4_mouse_rf
```

Only the options you want to change need to be given. All options have defaults, so `python3 ProClassML.py` alone runs KNN on the folder `Data`.

## 4. Input parameters

| Option | Type | Default | Description |
|---|---|---|---|
| `--data-dir` | text | `Data` | Folder containing one `.txt` file per class |
| `--model` | `knn` or `random_forest` | `knn` | Classifier to train |
| `--train-size` | number between 0 and 1 | `0.8` | Fraction of proteins used for training; the rest is used for testing |
| `--seed` | integer | `42` | Random seed for the train/test split and the random forest, which makes a run reproducible |
| `--k` | integer | `7` | Number of neighbours (KNN only) |
| `--n-trees` | integer | `300` | Number of trees (random forest only) |
| `--strip-prefix` | text | `human_` | Prefix removed from file names to form class labels. Use `mouse_` for mouse files, or `''` to keep the full file name |
| `--output-dir` | text | `results` | Folder where all result files are saved (created if it does not exist) |

Running with the same data and the same options always gives the same results. A `--train-size` outside 0 to 1, a data folder without `.txt` files, or a class with fewer than two proteins stops the program with an error message.

## 5. Output data

Each run prints a summary to the Terminal and saves the following files in the `--output-dir` folder. Existing files with the same names are overwritten, so use a different `--output-dir` for each run.

| File | Created for | Content |
|---|---|---|
| `metrics.txt` | both models | Model, train size, seed, number of training and testing proteins, accuracy, per-class precision, recall and F1-score, and the confusion matrix |
| `predictions.csv` | both models | One row per test protein with the columns `id`, `actual_class`, `predicted_class` and `correct` (True or False) |
| `confusion_matrix.png` | both models | Heat map of the confusion matrix (rows = actual class, columns = predicted class) |
| `feature_importance.csv` | random forest only | All features with their importance (`feature`, `importance`), sorted from highest to lowest |

The Terminal output also shows the number of proteins loaded per file, how many proteins were removed during cleaning, the number of proteins per class, the accuracy, and for random forest the 10 most important features.

## 6. How it works

1. **Load:** every `.txt` file in the data folder is read, and the class is taken from the file name.
2. **Clean:** sequences are cleaned and ambiguous or duplicate proteins are removed.
3. **Features:** 27 numerical features are calculated for each protein: sequence length, hydrophobic, positive, negative and polar fractions, a charge proxy ((K+R+H) − (D+E)) / length, the frequency of each of the 20 amino acids, and the Shannon entropy of the amino-acid composition.
4. **Split:** the proteins are split into training and test sets, keeping the class proportions equal in both (stratified split).
5. **Train and predict:** KNN uses standardised features (`StandardScaler`); the random forest uses balanced class weights.
6. **Evaluate and save:** accuracy, the classification report and the confusion matrix are calculated on the test set, and the output files are written.

## 7. Running the unit tests

From the project's top folder:

```bash
mkdir -p test_results
python3 -m pytest -v | tee test_results/unit_test_results.txt
```

The tests are in the `tests/` folder (one file per module). Configuration is in `pytest.ini`.

## 8. Further documentation and limitations

`TESTING.md` describes the datasets, the test runs, the results and the unit tests.

Each reported result comes from one seeded train/test split, not from cross-validation, so small differences between models should be interpreted with care.
