#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
import os
import copy

import numpy as np
import pandas as pd
#import geopandas as gpd

import matplotlib.pyplot as plt
import matplotlib as mpl
import seaborn as sns

## ===================================================================== ##
"""

Purpose
- Converts prediction CSVs from 02_estimation.R into publication-quality plots and
  assembles SI multi-panel prediction figures.
- Produces the main-paper Figure 1 histogram panels.

Key inputs (selected)
- ../results/predicted_splines_subnational.csv
- ../results/predicted_splines5_subnational.csv
- ../results/predicted_quadratic_subnational.csv
- ../results/predicted_quadratic_national_EU_gdp.csv
- ../results/predicted_quadratic_national_EU_gva.csv
- ../results/predicted_quadratic_national_BHM_all.csv
- ../results/predicted_quadratic_national_BHM_matchedsample.csv
- ../results/predicted_splines_subnational_{gdp,notrends,sqtrends,balanced,dynamic,l3,l3gdp}.csv
- ../results/predicted_splines_subnational_precipitation.csv
- ../results/predicted_splines_subnational_precipitation-by-unit.csv
- ../figures/nobs_subnational_bins_1deg_knots.pdf
- ../figures/predicted_subnational_binned_2deg.pdf
- ../figures/predicted_subnational_binned_4deg.pdf

Key outputs (written to ../figures/)
- predicted_splines_subnational_large_hist.pdf (Main paper Figure 1a)
- predicted_national_EU_gva_hist.pdf (Main paper Figure 1b)
- predicted_national_BHM_all_hist.pdf (Main paper Figure 1c)

- Assembled SI figures:
	figure_S08.pdf (SI Figure B1)
	figure_S09.pdf (SI Figure B2)
	figure_S10.pdf (SI Figure B3)
	figure_S11.pdf (SI Figure B4)

- Additional component plots (used within SI figures):
	predicted_splines_subnational.pdf
	predicted_splines5_subnational.pdf
	predicted_quadratic_subnational.pdf
	predicted_national_EU_gdp.pdf
	predicted_national_BHM_matchedsample.pdf
	predicted_splines_subnational_{gdp,notrends,sqtrends,balanced,dynamic,l3,l3gdp}.pdf
	predicted_splines_subnational_precipitation.pdf
	predicted_splines_subnational_precipitation-by-unit.pdf
	marginal_splines_subnational_lm.pdf

Notes
- This script focuses on plotting and figure assembly; regressions are estimated in 02_estimation.R.

"""
## ===================================================================== ##
## ===================================================================== ##

# Figure 1a
df_pred = pd.read_csv('../results/predicted_splines_subnational.csv')
df_pred = df_pred.sort_values(by='T_mean', ascending=True)
fig, ax = plt.subplots(figsize=(10,10))
ax.plot(df_pred['T_mean'], df_pred['fit'], 'b-')
ax.fill_between(df_pred['T_mean'], df_pred['fit']+1.96*df_pred['se.fit'], df_pred['fit']-1.96*df_pred['se.fit'], color='b', alpha=0.2)
knots = np.array([277.15, 283.15, 289.15])
ax.plot(knots, df_pred.loc[df_pred['T_mean'].round(1).isin(knots.round(1)), 'fit'], 'bo')
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Growth rate of GVA pc')
ax.plot([267., 304.], [0., 0.], 'k-', lw=0.5)
xticks = [268.15, 273.15, 278.15, 283.15, 288.15, 293.15, 298.15, 303.15]
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([267., 304-9])
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_splines_subnational_large.pdf', bbox_inches='tight', transparent=True)

df_data = pd.read_csv('../data/finaldata_subnational.csv')
df_data = df_data.dropna(subset=['g_gva_pc', 'T_mean'])
ax2 = ax.twinx()
bins = np.arange(266.15, 304.15+1, 1.)
ax2.hist(df_data['T_mean'].values, bins=bins, color='k', alpha=0.4)
ax2.set_yticks([])
ax2.set_ylim(ax2.get_ylim()[0] - 0.2 * (ax2.get_ylim()[1] - ax2.get_ylim()[0]), ax2.get_ylim()[1] * 10)
ax2.tick_params(axis='y', which='both',length=0)
sns.despine(ax=ax2, offset=1., right=True, top=True, left=True, bottom=True)
fig.savefig('../figures/predicted_splines_subnational_large_hist.pdf', bbox_inches='tight', transparent=True)

## ===================================================================== ##

# Figure 1b
df_pred = pd.read_csv('../results/predicted_quadratic_national_EU_gva.csv')
fig, ax = plt.subplots(figsize=(5,4))
ax.plot(df_pred['T_mean'], df_pred['fit'], 'g-')
ax.fill_between(df_pred['T_mean'], df_pred['fit']+1.96*df_pred['se.fit'], df_pred['fit']-1.96*df_pred['se.fit'], color='green', alpha=0.3)
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Growth rate of GVA pc')
ax.plot([267., 304.], [0., 0.], 'k-', lw=0.5)
xticks = [268.15, 273.15, 278.15, 283.15, 288.15, 293.15, 298.15, 303.15]
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([267., 304])
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_national_EU_gva.pdf', bbox_inches='tight', transparent=True)

df_data = pd.read_csv('../data/finaldata_national_EU.csv')
df_data = df_data.dropna(subset=['g_gva_pc', 'T_mean'])
ax2 = ax.twinx()
bins = np.arange(266.15, 304.15+1, 1.)
ax2.hist(df_data['T_mean'].values, bins=bins, color='k', alpha=0.4)
ax2.set_yticks([])
ax2.set_ylim(ax2.get_ylim()[0] - 0.2 * (ax2.get_ylim()[1] - ax2.get_ylim()[0]), ax2.get_ylim()[1] * 10)
ax2.tick_params(axis='y', which='both',length=0)
sns.despine(ax=ax2, offset=1., right=True, top=True, left=True, bottom=True)
fig.savefig('../figures/predicted_national_EU_gva_hist.pdf', bbox_inches='tight', transparent=True)

## ===================================================================== ##

# Figure B3a
df_pred = pd.read_csv('../results/predicted_quadratic_national_EU_gdp.csv')
fig, ax = plt.subplots(figsize=(5,4))
ax.plot(df_pred['T_mean'], df_pred['fit'], 'g-')
ax.fill_between(df_pred['T_mean'], df_pred['fit']+1.96*df_pred['se.fit'], df_pred['fit']-1.96*df_pred['se.fit'], color='green', alpha=0.3)
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Growth rate of GDP pc')
ax.plot([267., 304.], [0., 0.], 'k-', lw=0.5)
xticks = [268.15, 273.15, 278.15, 283.15, 288.15, 293.15, 298.15, 303.15]
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([267., 304])
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_national_EU_gdp.pdf', bbox_inches='tight', transparent=True)

## ===================================================================== ##

# Figure 1c
df_pred = pd.read_csv('../results/predicted_quadratic_national_BHM_all.csv')
fig, ax = plt.subplots(figsize=(5,4))
ax.plot(df_pred['T_mean'], df_pred['fit'], 'r-')
ax.fill_between(df_pred['T_mean'], df_pred['fit']+1.96*df_pred['se.fit'], df_pred['fit']-1.96*df_pred['se.fit'], color='r', alpha=0.3)
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Growth rate of GDP pc')
ax.plot([267., 304.], [0., 0.], 'k-', lw=0.5)
xticks = [268.15, 273.15, 278.15, 283.15, 288.15, 293.15, 298.15, 303.15]
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([267., 304])
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_national_BHM_all.pdf', bbox_inches='tight', transparent=True)

df_data = pd.read_csv('../data/finaldata_national_BHM.csv')
df_data = df_data.dropna(subset=['g_gdp_pc', 'T_mean'])
ax2 = ax.twinx()
bins = np.arange(266.15, 304.15+1, 1.)
ax2.hist(df_data['T_mean'].values, bins=bins, color='k', alpha=0.4)
ax2.set_yticks([])
ax2.set_ylim(ax2.get_ylim()[0] - 0.2 * (ax2.get_ylim()[1] - ax2.get_ylim()[0]), ax2.get_ylim()[1] * 10)
ax2.tick_params(axis='y', which='both',length=0)
sns.despine(ax=ax2, offset=1., right=True, top=True, left=True, bottom=True)
fig.savefig('../figures/predicted_national_BHM_all_hist.pdf', bbox_inches='tight', transparent=True)

## ===================================================================== ##

# Figure B3b
df_pred = pd.read_csv('../results/predicted_quadratic_national_BHM_matchedsample.csv')
fig, ax = plt.subplots(figsize=(5,4))
ax.plot(df_pred['T_mean'], df_pred['fit'], 'g-')
ax.fill_between(df_pred['T_mean'], df_pred['fit']+1.96*df_pred['se.fit'], df_pred['fit']-1.96*df_pred['se.fit'], color='green', alpha=0.3)
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Growth rate of GDP pc')
ax.plot([267., 304.], [0., 0.], 'k-', lw=0.5)
xticks = [268.15, 273.15, 278.15, 283.15, 288.15, 293.15, 298.15, 303.15]
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([267., 304])
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_national_BHM_matchedsample.pdf', bbox_inches='tight', transparent=True)

## ===================================================================== ##

# Figure B1a
# Figure B2a
# Figure B4a
df_pred = pd.read_csv('../results/predicted_splines_subnational.csv')
df_pred = df_pred.sort_values(by='T_mean', ascending=True)
fig, ax = plt.subplots(figsize=(5,4))
ax.plot(df_pred['T_mean'], df_pred['fit'], 'b-')
ax.fill_between(df_pred['T_mean'], df_pred['fit']+1.96*df_pred['se.fit'], df_pred['fit']-1.96*df_pred['se.fit'], color='b', alpha=0.2)
knots = np.array([277.15, 283.15, 289.15])
ax.plot(knots, df_pred.loc[df_pred['T_mean'].round(1).isin(knots.round(1)), 'fit'], 'bo')
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Growth rate of GVA pc')
ax.plot([268., 298], [0., 0.], 'k-', lw=0.5)
xticks = np.arange(-4., 22+2., 2.) + 273.15
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([268., 296])
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_splines_subnational.pdf', bbox_inches='tight', transparent=True)

## ===================================================================== ##

# Figure B1b

"""
df_pred = pd.read_csv('../results/predicted_splines_subnational_lm.csv')
df_pred = df_pred.sort_values(by='T_mean', ascending=True)

const = df_pred.loc[df_pred['T_mean'].round(1) == 283., 'y.fit'].values
df_pred['y.fit'] = df_pred['y.fit'] - const
df_pred['y.lwr'] = df_pred['y.lwr'] - const
df_pred['y.upr'] = df_pred['y.upr'] - const

fig, ax = plt.subplots(figsize=(5,4))
ax.plot(df_pred['T_mean'], df_pred['y.fit'], 'b-')
ax.fill_between(df_pred['T_mean'], df_pred['y.lwr'], df_pred['y.upr'], color='b', alpha=0.2)
knots = np.array([277.15, 283.15, 289.15])
ax.plot(knots, df_pred.loc[df_pred['T_mean'].round(1).isin(knots.round(1)), 'y.fit'], 'bo')
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Growth rate of GVA pc')
ax.plot([268., 298], [0., 0.], 'k-', lw=0.5)
xticks = np.arange(-4., 22+2., 2.) + 273.15
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([268., 296])
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_splines_subnational_lm.pdf', bbox_inches='tight', transparent=True)
"""

df_pred = pd.read_csv('../results/marginals_splines_subnational_lm.csv')
df_pred = df_pred.sort_values(by='T_mean', ascending=True)
fig, ax = plt.subplots(figsize=(5,4))
ax.plot(df_pred['T_mean'], df_pred['estimate'], 'g-')
ax.fill_between(df_pred['T_mean'], df_pred['conf.low'], df_pred['conf.high'], color='g', alpha=0.3)
knots = np.array([277.15, 283.15, 289.15])
#ax.plot(knots, df_pred.loc[df_pred['T_mean'].round(1).isin(knots.round(1)), 'dydx'], 'go')
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Change in growth rate of GVA pc\n per degree Celsius')
ax.plot([268., 298], [0., 0.], 'k-', lw=0.5)
xticks = np.arange(-4., 22+2., 2.) + 273.15
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([268., 296])
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/marginal_splines_subnational_lm.pdf', bbox_inches='tight', transparent=True)

## ===================================================================== ##

# Figure B2b
df_pred = pd.read_csv('../results/predicted_splines5_subnational.csv')
df_pred = df_pred.sort_values(by='T_mean', ascending=True)
fig, ax = plt.subplots(figsize=(5,4))
ax.plot(df_pred['T_mean'], df_pred['fit'], 'b-')
ax.fill_between(x=df_pred['T_mean'].values, y1=df_pred['fit'].values+1.96*df_pred['se.fit'].values, y2=df_pred['fit'].values-1.96*df_pred['se.fit'].values, color='b', alpha=0.3)
knots = np.array([275.15, 279.15, 283.15, 287.15, 291.15])
ax.plot(knots, df_pred.loc[df_pred['T_mean'].round(1).isin(knots.round(1)), 'fit'], 'bo')
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Growth rate of GVA pc')
ax.plot([268., 298], [0., 0.], 'k-', lw=0.5)
xticks = np.arange(-4., 22+2., 2.) + 273.15
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([268., 296])
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_splines5_subnational.pdf', bbox_inches='tight', transparent=True)

## ===================================================================== ##

# Figure B2c
df_pred = pd.read_csv('../results/predicted_quadratic_subnational.csv')
fig, ax = plt.subplots(figsize=(5,4))
ax.plot(df_pred['T_mean'], df_pred['fit'], 'b-')
ax.fill_between(df_pred['T_mean'], df_pred['fit']+1.96*df_pred['se.fit'], df_pred['fit']-1.96*df_pred['se.fit'], color='b', alpha=0.3)
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Growth rate of GVA pc')
ax.plot([268., 298], [0., 0.], 'k-', lw=0.5)
xticks = np.arange(-4., 22+2., 2.) + 273.15
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([268., 296])
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_quadratic_subnational.pdf', bbox_inches='tight', transparent=True)

## ===================================================================== ##

# Figure B2d
df_data = pd.read_csv('../data/finaldata_subnational.csv')
df_data = df_data.dropna(subset=['g_gva_pc', 'T_mean'])

fig, ax = plt.subplots(figsize=(5,4))
bins = np.arange(269.15, 297.15, 1.)
ax.hist(df_data['T_mean'].values, bins=bins, color='k', alpha=0.4)
ax.set_xticks(bins[::2])
ax.set_xticklabels(['{0:2.0f}'.format(i - 273.15) for i in bins[::2]])
ax.set_yticks(np.arange(0., 10000., 2000.))
ax.tick_params(axis=u'both', which=u'both',length=5.)
x = np.array([4., 10., 16.]) + 273.15
ax.plot(x, [3000.] * len(x), 'bo', label='Spline with 3 knots')
x = np.array([2., 6., 10., 14., 18.]) + 273.15
ax.plot(x, [500.] * len(x), 'rs', label='Spline with 5 knots')
ax.vlines(x=np.arange(2., 18.+4., 4.)+273.15, ymin=0., ymax=10000., linestyle='--', color='k', lw=0.5, label='Bins of 4 deg. C')
ax.legend()
ax.set_xlim([268., 296])
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Number of\n observations')
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/nobs_subnational_bins_1deg_knots.pdf', bbox_inches='tight', transparent=True)

## ===================================================================== ##

# Figure B4b
df_pred = pd.read_csv('../results/predicted_splines_subnational_gdp.csv')
df_pred = df_pred.sort_values(by='T_mean', ascending=True)
fig, ax = plt.subplots(figsize=(5,4))
ax.plot(df_pred['T_mean'], df_pred['fit'], 'b-')
ax.fill_between(df_pred['T_mean'], df_pred['fit']+1.96*df_pred['se.fit'], df_pred['fit']-1.96*df_pred['se.fit'], color='b', alpha=0.3)
knots = np.array([277.15, 283.15, 289.15])
ax.plot(knots, df_pred.loc[df_pred['T_mean'].round(1).isin(knots.round(1)), 'fit'], 'bo')
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ylabel = 'Growth rate of GDP pc'
ax.set_ylabel(ylabel)
ax.plot([268., 298], [0., 0.], 'k-', lw=0.5)
xticks = np.arange(-4., 22+2., 2.) + 273.15
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([268., 296])
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_splines_subnational_gdp.pdf', bbox_inches='tight', transparent=True)

## ===================================================================== ##

# Figure B4c
df_pred = pd.read_csv('../results/predicted_splines_subnational_notrends.csv')
df_pred = df_pred.sort_values(by='T_mean', ascending=True)
fig, ax = plt.subplots(figsize=(5,4))
ax.plot(df_pred['T_mean'], df_pred['fit'], 'b-')
ax.fill_between(df_pred['T_mean'], df_pred['fit']+1.96*df_pred['se.fit'], df_pred['fit']-1.96*df_pred['se.fit'], color='b', alpha=0.2)
knots = np.array([277.15, 283.15, 289.15])
ax.plot(knots, df_pred.loc[df_pred['T_mean'].round(1).isin(knots.round(1)), 'fit'], 'bo')
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Growth rate of GVA pc')
ax.plot([268., 298], [0., 0.], 'k-', lw=0.5)
xticks = np.arange(-4., 22+2., 2.) + 273.15
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([268., 296])
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_splines_subnational_notrends.pdf', bbox_inches='tight', transparent=True)

## ===================================================================== ##

# Figure B4d
df_pred = pd.read_csv('../results/predicted_splines_subnational_sqtrends.csv')
df_pred = df_pred.sort_values(by='T_mean', ascending=True)
fig, ax = plt.subplots(figsize=(5,4))
ax.plot(df_pred['T_mean'], df_pred['fit'], 'b-')
ax.fill_between(df_pred['T_mean'], df_pred['fit']+1.96*df_pred['se.fit'], df_pred['fit']-1.96*df_pred['se.fit'], color='b', alpha=0.2)
knots = np.array([277.15, 283.15, 289.15])
ax.plot(knots, df_pred.loc[df_pred['T_mean'].round(1).isin(knots.round(1)), 'fit'], 'bo')
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Growth rate of GVA pc')
ax.plot([268., 298], [0., 0.], 'k-', lw=0.5)
xticks = np.arange(-4., 22+2., 2.) + 273.15
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([268., 296])
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_splines_subnational_sqtrends.pdf', bbox_inches='tight', transparent=True)

## ===================================================================== ##

# Figure B4e
df_pred = pd.read_csv('../results/predicted_splines_subnational_balanced.csv')
fig, ax = plt.subplots(figsize=(5,4))
ax.plot(df_pred['T_mean'], df_pred['fit'], 'b-')
ax.fill_between(df_pred['T_mean'], df_pred['fit']+1.96*df_pred['se.fit'], df_pred['fit']-1.96*df_pred['se.fit'], color='b', alpha=0.3)
knots = np.array([277.15, 283.15, 289.15])
ax.plot(knots, df_pred.loc[df_pred['T_mean'].round(1).isin(knots.round(1)), 'fit'], 'bo')
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Growth rate of GVA pc')
ax.plot([268., 298], [0., 0.], 'k-', lw=0.5)
xticks = [268.15, 273.15, 278.15, 283.15, 288.15, 293.15, 298.15, 303.15]
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([268., 296])
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_splines_subnational_balanced.pdf', bbox_inches='tight', transparent=True)
ax.set_title('Balanced sample')
fig.savefig('../figures/predicted_splines_subnational_balanced.png', bbox_inches='tight', transparent=True, dpi=400)

## ===================================================================== ##

# Figure B5a
df_pred = pd.read_csv('../results/predicted_splines_subnational_precipitation.csv')
df_pred = df_pred.sort_values(by='T_mean', ascending=True)
fig, ax = plt.subplots(figsize=(5,4))
for precip in df_pred['precip'].unique():
	dfs = df_pred.loc[df_pred['precip'] == precip, :]
	ax.plot(dfs['T_mean'], dfs['fit'], '-', color='grey', alpha=0.6, lw=0.1)
	#ax.fill_between(dfs['T_mean'], dfs['fit']+1.96*dfs['se.fit'], dfs['fit']-1.96*dfs['se.fit'], color='b', alpha=0.3)
#knots = np.array([277.15, 283.15, 289.15])
#ax.plot(knots, dfs.loc[dfs['T_mean'].round(1).isin(knots.round(1)), 'fit'], 'bo')
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Growth rate of GVA pc')
ax.plot([268., 298], [0., 0.], 'k-', lw=0.5)
xticks = [268.15, 273.15, 278.15, 283.15, 288.15, 293.15, 298.15, 303.15]
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([268., 296])
ax.annotate(text='Results for 36 rainfall variables \n(linear model of rainfall)', xy=(0.05, 0.99), xycoords='axes fraction', ha='left', va='top', color='k')
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_splines_subnational_precipitation.pdf', bbox_inches='tight', transparent=True)
fig.savefig('../figures/predicted_splines_subnational_precipitation.png', bbox_inches='tight', transparent=True, dpi=500)

## ===================================================================== ##

# Figure B5b
df_pred = pd.read_csv('../results/predicted_splines_subnational_precipitation-by-unit.csv')
df_pred = df_pred.sort_values(by='T_mean', ascending=True)
fig, ax = plt.subplots(figsize=(5,4))
for precip in df_pred['precip'].unique():
	dfs = df_pred.loc[df_pred['precip'] == precip, :]
	ax.plot(dfs['T_mean'], dfs['fit'], '-', color='grey', alpha=0.6, lw=0.1)
	#ax.fill_between(dfs['T_mean'], dfs['fit']+1.96*dfs['se.fit'], dfs['fit']-1.96*dfs['se.fit'], color='b', alpha=0.3)
#knots = np.array([277.15, 283.15, 289.15])
#ax.plot(knots, dfs.loc[dfs['T_mean'].round(1).isin(knots.round(1)), 'fit'], 'bo')
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Growth rate of GVA pc')
ax.plot([268., 298], [0., 0.], 'k-', lw=0.5)
xticks = [268.15, 273.15, 278.15, 283.15, 288.15, 293.15, 298.15, 303.15]
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([268., 296])
ax.annotate(text='Results for 36 rainfall variables \n(linear-by-district model of rainfall)', xy=(0.05, 0.99), xycoords='axes fraction', ha='left', va='top', color='k')
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_splines_subnational_precipitation-by-unit.pdf', bbox_inches='tight', transparent=True)
fig.savefig('../figures/predicted_splines_subnational_precipitation-by-unit.png', bbox_inches='tight', transparent=True, dpi=500)

## ===================================================================== ##

# Figure B4f
df_pred = pd.read_csv('../results/predicted_splines_subnational_dynamic.csv')
df_pred = df_pred.sort_values(by='T_mean', ascending=True)
fig, ax = plt.subplots(figsize=(5,4))
ax.plot(df_pred['T_mean'], df_pred['fit'], 'b-')
ax.fill_between(df_pred['T_mean'], df_pred['fit']+1.96*df_pred['se.fit'], df_pred['fit']-1.96*df_pred['se.fit'], color='b', alpha=0.3)
knots = np.array([277.15, 283.15, 289.15])
ax.plot(knots, df_pred.loc[df_pred['T_mean'].round(1).isin(knots.round(1)), 'fit'], 'bo')
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Growth rate of GDP pc')
ax.plot([268., 298], [0., 0.], 'k-', lw=0.5)
xticks = [268.15, 273.15, 278.15, 283.15, 288.15, 293.15, 298.15, 303.15]
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([268., 296])
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_splines_subnational_dynamic.pdf', bbox_inches='tight', transparent=True)
fig.savefig('../figures/predicted_splines_subnational_dynamic.png', bbox_inches='tight', transparent=True)

## ===================================================================== ##

# Figure B4g
df_pred = pd.read_csv('../results/predicted_splines_subnational_l3.csv')
df_pred = df_pred.sort_values(by='T_mean', ascending=True)
fig, ax = plt.subplots(figsize=(5,4))
ax.plot(df_pred['T_mean'], df_pred['fit'], 'b-')
ax.fill_between(df_pred['T_mean'], df_pred['fit']+1.96*df_pred['se.fit'], df_pred['fit']-1.96*df_pred['se.fit'], color='b', alpha=0.3)
knots = np.array([277.15, 283.15, 289.15])
ax.plot(knots, df_pred.loc[df_pred['T_mean'].round(1).isin(knots.round(1)), 'fit'], 'bo')
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Growth rate of GDP pc')
ax.plot([268., 298], [0., 0.], 'k-', lw=0.5)
xticks = [268.15, 273.15, 278.15, 283.15, 288.15, 293.15, 298.15, 303.15]
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([268., 296])
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_splines_subnational_l3.pdf', bbox_inches='tight', transparent=True)
fig.savefig('../figures/predicted_splines_subnational_l3.png', bbox_inches='tight', transparent=True)

## ===================================================================== ##

# Figure B4h
df_pred = pd.read_csv('../results/predicted_splines_subnational_l3gdp.csv')
df_pred = df_pred.sort_values(by='T_mean', ascending=True)
fig, ax = plt.subplots(figsize=(5,4))
ax.plot(df_pred['T_mean'], df_pred['fit'], 'b-')
ax.fill_between(df_pred['T_mean'], df_pred['fit']+1.96*df_pred['se.fit'], df_pred['fit']-1.96*df_pred['se.fit'], color='b', alpha=0.3)
knots = np.array([277.15, 283.15, 289.15])
ax.plot(knots, df_pred.loc[df_pred['T_mean'].round(1).isin(knots.round(1)), 'fit'], 'bo')
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Growth rate of GDP pc')
ax.plot([268., 298], [0., 0.], 'k-', lw=0.5)
xticks = [268.15, 273.15, 278.15, 283.15, 288.15, 293.15, 298.15, 303.15]
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([268., 296])
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_splines_subnational_l3gdp.pdf', bbox_inches='tight', transparent=True)
fig.savefig('../figures/predicted_splines_subnational_l3gdp.png', bbox_inches='tight', transparent=True)

## ===================================================================== ##

# Figure B5c
df_pred = pd.read_csv('../results/predicted_splines_subnational_Pspline.csv')
df_pred = df_pred.sort_values(by='T_mean', ascending=True)
fig, ax = plt.subplots(figsize=(5,4))
ax.plot(df_pred['T_mean'], df_pred['fit'], 'b-')
ax.fill_between(df_pred['T_mean'], df_pred['fit']+1.96*df_pred['se.fit'], df_pred['fit']-1.96*df_pred['se.fit'], color='b', alpha=0.3)
knots = np.array([277.15, 283.15, 289.15])
ax.plot(knots, df_pred.loc[df_pred['T_mean'].round(1).isin(knots.round(1)), 'fit'], 'bo')
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_ylabel('Growth rate of GDP pc')
ax.plot([268., 298], [0., 0.], 'k-', lw=0.5)
xticks = [268.15, 273.15, 278.15, 283.15, 288.15, 293.15, 298.15, 303.15]
ax.set_xticks(xticks)
ax.set_xticklabels(['{0:2.0f}'.format(s-273.15) for s in xticks])
ax.set_xlim([268., 296])
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/predicted_splines_subnational_Pspline.pdf', bbox_inches='tight', transparent=True)
fig.savefig('../figures/predicted_splines_subnational_Pspline.png', bbox_inches='tight', transparent=True)
