# Environment

Historical recorded versions (M09 audit): Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1, NetworkX 3.7, R 4.6.2, DGCA 1.0.3 (commit 075fc79a32df3955e75e262b8269c257d8ffac9c). These are archived observations, not a validated dependency lock. Do not assume they are installable on every platform. `requirements-figure-replay.txt` is an unpinned convenience list for the figure and supplement generators only. Additional historical packages (including WGCNA, limma, Leiden implementations and A-CLA dependencies) need to be established from the original workspace.

Capture from the original virtual environment: `python -m pip freeze > environment/python-original-freeze.txt`; from R: `Rscript -e "sessionInfo()" > environment/R-original-sessionInfo.txt`. Record OS, BLAS/thread settings, source package commits and exact versions before a clean rerun.
