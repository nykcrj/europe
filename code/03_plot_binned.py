#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
import os
import copy

import numpy as np
import pandas as pd
import geopandas as gpd

import matplotlib.pyplot as plt
import matplotlib as mpl
import seaborn as sns

## ===================================================================== ##
"""

Purpose
- Plots temperature-bin coefficient profiles from binned regressions (2°C and 4°C bins).

Key inputs (from 02_estimation.R)
- ../results/coeffs_binned_subnational_2deg.csv
- ../results/coeffs_binned_subnational_4deg.csv

Key outputs (written to ../figures/)
- predicted_subnational_binned_2deg.pdf (SI Figure B2)
- predicted_subnational_binned_4deg.pdf (SI Figure B2)

Notes
- These bin panels are used in the SI functional-form comparison figure produced by 03_plot_predictions.py.

"""
## ===================================================================== ##

df_pred = pd.read_csv('../results/coeffs_binned_subnational_4deg.csv')
fig, ax = plt.subplots(figsize=(5,4))
bins = [271.15] + list(np.arange(275.15, 291.15 + 8, 4))
df_pred = df_pred.set_index(df_pred.iloc[:, 0])
for i, b in enumerate(bins[:-1]):
	variable = 'T_mean_b{0:02d}'.format(i)
	if variable in df_pred.index.values:
		y = df_pred.loc[variable].iloc[1]
		se = df_pred.loc[variable].iloc[2]
	else:
		y = 0.
		se = 0.
	print(variable, y)
	ax.errorbar(bins[i] + 2, y, 1.96*se, marker='o', color='k', capsize=5.)
bins = bins[1:-1]
ax.set_xticks(bins)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in bins])
ax.set_xlim([267., 304])
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Predicted effect of year in bin\n relative to bin [14, 18)')
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_subnational_binned_4deg.pdf', bbox_inches='tight', transparent=True)

## ===================================================================== ##

df_pred = pd.read_csv('../results/coeffs_binned_subnational_2deg.csv')
fig, ax = plt.subplots(figsize=(5,4))
bins = [273.15] + list(np.arange(275.15, 291.15 + 4., 2))
df_pred = df_pred.set_index(df_pred.iloc[:, 0])
for i, b in enumerate(bins[:-1]):
	variable = 'T_mean_b{0:02d}'.format(i)
	if variable in df_pred.index.values:
		y = df_pred.loc[variable].iloc[1]
		se = df_pred.loc[variable].iloc[2]
	else:
		y = 0.
		se = 0.
	print(variable, y)
	ax.errorbar(bins[i] + 1., y, 1.96*se, marker='o', color='k', capsize=5.)
bins = bins[1:-1]
ax.set_xticks(bins)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in bins])
ax.set_xlim([267., 304])
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Predicted effect of year in bin\n relative to bin [14, 16)')
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_subnational_binned_2deg.pdf', bbox_inches='tight', transparent=True)
