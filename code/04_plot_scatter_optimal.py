#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
import os
import copy

import numpy as np
import pandas as pd

import statsmodels
import statsmodels.api as sm

import matplotlib.pyplot as plt
import matplotlib as mpl
import seaborn as sns

## =================================================

"""

Purpose
- Creates scatter plots relating country-level “temperature optimal” estimates across methods/specifications
  for degree-day (F4) models.

Key inputs
- ../results/temperature_optimal_F4.csv (created by 03_plot_binned_bycountry.py)

Key outputs (written to ../figures/)
- scatter_t2m_t2moptimal_F4_coeffs.pdf (SI Figure B10)
- scatter_t2m_t2moptimal_F4_splines.pdf (SI Figure B10)

Notes
- These panels are used together with selected country coefficient panels from 03_plot_binned_bycountry.py.

"""

## =================================================

datapath = '../data'
ifile = 'finaldata_subnational.csv'
df = pd.read_csv(os.path.join(datapath, ifile))

datapath = '../results'
ifile = 'temperature_optimal_F4.csv'
df_opt = pd.read_csv(os.path.join(datapath, ifile))

## =================================================

dfg = df.groupby('iso3')['T_mean_clim'].mean().reset_index()
dfg['T_mean_clim'] = dfg['T_mean_clim'] - 273.15

df_opt = df_opt.merge(dfg, left_on='region', right_on='iso3', how='left')

## =================================================

x = df_opt['T_mean_clim'].values 
y = df_opt['T_opt_bin'].values 
countries = df_opt['iso3'].values

fig, ax = plt.subplots(figsize=(6,3))
ax.plot(x, y, 'o', color='none')
for i, label in enumerate(countries):
	ax.annotate(text=label, xy=(x[i], y[i]), xycoords='data', ha='center', va='center') 
ax.set_xlabel('Annual mean temperature (degrees Celsius)')
ax.set_ylabel('Optimal temperature (degrees Celsius)')
ax.set_title('Optimal temperature based on coefficients')
ax.set_xlim(0, 20)
ax.set_ylim(-12, 28)
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/scatter_t2m_t2moptimal_F4_coeffs.pdf', bbox_inches='tight', transparent=True)
fig.savefig('../figures/scatter_t2m_t2moptimal_F4_coeffs.png', bbox_inches='tight', transparent=True, dpi=500)

## =================================================

x = df_opt['T_mean_clim'].values
y = df_opt['T_opt_spline'].values 
countries = df_opt['iso3'].values

fig, ax = plt.subplots(figsize=(6,3))
ax.plot(x, y, 'o', color='none')
for i, label in enumerate(countries):
	ax.annotate(text=label, xy=(x[i], y[i]), xycoords='data', ha='center', va='center') 
ax.set_xlabel('Annual mean temperature (degrees Celsius)')
ax.set_ylabel('Optimal temperature (degrees Celsius)')
ax.set_title('Optimal temperature based on smooth curves')
ax.set_xlim(0, 20)
ax.set_ylim(-12, 28)
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/scatter_t2m_t2moptimal_F4_splines.pdf', bbox_inches='tight', transparent=True)
fig.savefig('../figures/scatter_t2m_t2moptimal_F4_splines.png', bbox_inches='tight', transparent=True, dpi=500)
