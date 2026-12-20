# Reproducing the Muon experiments

From the code directory, run these commands in order. Tested on CPU with Python 3.12.16, NumPy 2.3.5, and Matplotlib 3.10.8. Re-running overwrites the generated tables and figures. The reference directory remains unchanged.

```bash
python -m pip install -r requirements.txt
python exp1.py
python exp2.py
python summaries.py
python check.py
python figures.py
```

## Experiment 1

exp1.py reproduces the setting in Appendix E of https://arxiv.org/pdf/2605.08980v1. It uses 80-digit decimal arithmetic internally and writes the two trajectories to Muon.csv and EF-Muon.csv. For steps 0 through 5000, gap is the objective at the current iterate and avg is the objective at the average of the iterates up to that step, including initialization. The file contains floating-point exports.

## Experiment 2

exp2.py writes runs.csv. For seed 2026, four values of c and 21 feedback fractions give 8400 original runs. At c=0.25 a finer grid includes 0.550 through 0.600 in steps of 0.001. Removing overlapping points adds 4900 runs. Seed 2027 supplies 7000 new runs at c=0.25, for a total of 20300. All parameter pairs under a given seed share 100 initializations indexed by i.

J equals S+D, the sum of the means of c times the absolute coordinate sum and the absolute coordinate difference over the last 500 steps. n_sum counts the sum updates over those steps. first is the first departure from the initial line (zero if none). ties counts zero products of the two compressor input components. flips counts changes in the sign of the coordinate difference at subgradient evaluation over the last 500 updates. s100 records the absolute coordinate sum after step 100. n100 and total count sum updates in the first 100 steps and over all 5000 steps, respectively.

## Statistical checks and figures

summaries.py writes stats.csv. low02, low05 and low10 are fractions with J strictly below 0.02, 0.05 and 0.10. The medians of S and D need not sum to the median of J.
check.py compares the experiment 1 summary and the original 8400 paired records to the supplied reference data. The reconstructed J may differ by rounding because its two terms are accumulated separately.
figures.py generates paths.pdf, coarse.pdf and fine.pdf. These files correspond to Figures 1, 2 and 3 of the English paper.
