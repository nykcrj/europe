Overview
--------

The code in this replication package conducts the statistical analysis and produces the results presented in the manuscript. The package consists of several scripts written in Python 3 and one script written in R.

Data Availability
----------------------------

All original data are publicly available at no cost.

See the section in the manuscript `Data availability` for more information.

The data for replication will be archived on Zenodo. For the purpose of peer review, data and intermediate results can temporarily be accessed here: [link](https://www.dropbox.com/scl/fo/zbcgkjnx1p22aabdajhb0/AMxn-g9msOCL6UbSJAHCjEw?rlkey=en56zfx6qbeqh3t2iwf5asgnk&st=bwp1w7f8&dl=0).

Computational requirements
---------------------------

### Software Requirements

The scripts have successfully been tested with the following software, but other versions may work too:

- Python 3.10.9
  - `numpy` 1.26.4
  - `pandas` 2.2.3
  - `scipy` 1.14.1
  - `statsmodels` 0.14.4
  - `geopandas` 0.14.4
  - `matplotlib` 3.9.1
  - `seaborn` 0.13.2
  - `PyMuPDF` 1.26.7
  
- R 4.3.3
  - `sandwich` 3.1.1
  - `fixest` 0.12.1
  - `dplyr` 1.1.4
  - `marginaleffects` 0.25.0

The file `requirements.txt` lists these dependencies, please run `pip install -r requirements.txt` as the first step. See [https://pip.readthedocs.io/en/1.1/requirements.html](https://pip.readthedocs.io/en/1.1/requirements.html) for further instructions on using the `requirements.txt` file.

### Memory and Runtime Requirements

Most of the analysis and visualisation of the processed data requires less than 1 hour on a standard (2025) desktop machine.

The following exceptions apply:
- The calculation of marginal effects of the spline model in the script `02_estimation.R` takes about 24 hours on a fast (2025) desktop machine. By default, the corresponding lines of code are commented out. The intermediate file that this script produces can be found in the `intermediate` folder.
- The processing of the climate model projections `03_projections_degreedays.py` takes about 48 hours on a fast desktop machine. The script also requires the raw climate model projections (> 100 GB). By default, this script is commented out in the Makefile. The intermediate files that this script produces can be found in the `intermediate` folder.

Instructions to Replicators
---------------------------

Replication of all figures and tables:
- All data must be placed in the data folder (relative path: `../data/`).
- All intermediate results must be placed in the data folder (relative path: `../intermediate/`).
- The replication is facilitated with a Makefile that runs the scripts in the correct order (`make all`).
- Note that the name of each script also indicates its relative position in the intended order of execution (i.e. `01`, `02`, `03`, ...). Scripts with the same number can be run in any sequence.
- Some of the scripts store results in the folder `../results/`.
- Once all scripts have finished, all figures can be found in the folder `../figures/` and all tables will be in the folder `../tables/`. For convenience, running the command `make paper` copies all figures to another folder `../paper/` with filenames that correspond to the placement in the manuscript and SI.

## List of scripts and figures

Below is a list of the figures produced by each script.

More details about each script can be found in its header.

### 01_plot_maps.py
- Figure A1
- Figure A2
- Figure A4

### 01_plot_histograms.py
- Figure A5
- Figure A6
- Figure A7

### 03_plot_predictions.py
- Figure 1a
- Figure 1b
- Figure 1c
- Figure B1a
- Figure B1b
- Figure B2a
- Figure B2b
- Figure B2c
- Figure B2d
- Figure B3a
- Figure B3b
- Figure B4a
- Figure B4b
- Figure B4c
- Figure B4d
- Figure B4e
- Figure B4f
- Figure B4g
- Figure B4h
- Figure B5a
- Figure B5b

### 03_plot_binned.py
- Figure B2e
- Figure B2f

### 03_explained_variation.py
- Figure 3c
- Figure 3d

### 03_plot_map_heterogeneity.py
- Figure 3a
- Figure 3b
- Figure B6

### 03_cumulative.py
- Figure B7a
- Figure B7b
- Figure B8a
- Figure B8b

### 03_plot_by_industry.py
- Figure 4a
- Figure 4b
- Figure B11a
- Figure B11b
- Figure B12a
- Figure B12b

### 03_plot_binned_bycountry.py
- Figure B10a
- Figure B10b

### 04_plot_scatter_optimal.py
- Figure B10c
- Figure B10d

### 04_plot_costs.py
- Figure 2a
- Figure 2b
- Figure 2c
- Figure 2d
- Figure B9a
- Figure B9b
- Figure B13
- Figure B14a
- Figure B14b
- Figure B14c
- Figure B14d

License for Code and Data
---------------------------

The code in this repository is at the moment provided only for peer-review. All other uses of the code or data are strictly prohibited. At the time of publication, the data and code will be provided with a funder-compatible license.
