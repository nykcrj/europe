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
- Plots spatial heterogeneity maps of estimated temperature effects (national vs subnational),
  and produces the “surprises” coefficient plot.

Key inputs
- Shapefiles:
	../data/countries.shp
	../data/nuts3_regions.shp
- Regression outputs from 02_estimation.R:
	../results/coeffs_linear-by-country_subnational.csv
	../results/coeffs_linear-by-unit_subnational.csv
	../results/coeffs_linear-by-interval_subnational_surprises.csv

Key outputs (written to ../figures/)
- map_heterogeneity_national.png (Main paper Figure 3a)
- map_heterogeneity_subnational.png (Main paper Figure 3b)
- coeffs_surprises.pdf (SI Figure B6)

Notes
- This script is visualization-only; estimation is done in 02_estimation.R.

"""
## ===================================================================== ##

df_coeffs = pd.read_csv('../results/coeffs_linear-by-unit_subnational.csv')
df_coeffs = df_coeffs.loc[df_coeffs.iloc[:, 0].str.contains('T_mean'), :]
df_coeffs['UNIT_ID'] = df_coeffs.iloc[:, 0].apply(lambda x: x.split('_')[1].split(':')[0][2:])

# use also shapes from a global database (only for plotting)
datapath = "../data/"
datafile = "countries.shp"
gdf_countries = gpd.read_file(os.path.join(datapath, datafile))

datapath = "../data"
datafile = "nuts3_regions.shp"
gdf_regions = gpd.read_file(os.path.join(datapath, datafile))

gdf = gdf_regions.merge(df_coeffs, left_on='NUTS_ID', right_on='UNIT_ID', how='left')
gdf['coeff_sign'] = True
gdf.loc[gdf['p'] > 0.05, 'coeff_sign'] = False

fig, ax = plt.subplots(figsize=(4,5))
cmap = plt.cm.seismic_r
cmaplist = [cmap(i) for i in range(cmap.N)]
cmap = mpl.colors.LinearSegmentedColormap.from_list('Custom cmap', cmaplist, cmap.N)
bounds = np.arange(-0.04, 0.05, 0.01)
norm = mpl.colors.BoundaryNorm(bounds, cmap.N)
ax2 = fig.add_axes([0.95, 0.3, 0.04, 0.4])
cb = mpl.colorbar.ColorbarBase(ax2, cmap=cmap, norm=norm,
				spacing='proportional', ticks=bounds, boundaries=bounds, format='%3.2f', label='Change in growth rate of GVA pc\nper degree Celsius', extend='both')
cb.ax.tick_params(labelsize='x-small')
gdf_countries.plot(ax = ax, alpha = 0.3, facecolor = 'grey', lw = 0., edgecolor = 'k')
gdf.plot(ax = ax, alpha = 0.3, facecolor = 'grey', lw = 0.1, edgecolor = 'w')
gdf.plot(ax=ax, alpha=1.0, column='coef.model_fixest.', lw=0.1, edgecolor='w', cmap=cmap, norm=norm, vmin=bounds[0], vmax=bounds[-1])
gdf.loc[~gdf['coeff_sign'], :].plot(ax=ax, alpha = 1., facecolor = 'w', lw = 0.1, edgecolor = 'k', zorder=10)
gdf_countries.plot(ax = ax, alpha = 0.3, facecolor = 'none', lw = 0.5, edgecolor = 'k')
ax.set_xlim(-12., 46.)
ax.set_ylim(34., 72.5)
ax.set_xticklabels([])
ax.set_yticklabels([])
fig.savefig('../figures/map_heterogeneity_subnational.png', bbox_inches='tight', dpi=400, transparent=True)

ax.set_title('Pooled estimation')
fig.savefig('../figures/map_heterogeneity_subnational_title.png', bbox_inches='tight', dpi=400, transparent=True)

ax2 = fig.add_axes([0.2, 0., 0.6, 0.04])
cb = mpl.colorbar.ColorbarBase(ax2, cmap=cmap, norm=norm,
				spacing='proportional', ticks=bounds, boundaries=bounds, format='%3.2f', orientation='horizontal', label='Change in growth rate of GVA pc\nper degree Celsius', extend='both')
cb.ax.tick_params(labelsize='x-small')
fig.savefig('../figures/map_heterogeneity_subnational_cbar_horizontal.png', bbox_inches='tight', dpi=400, transparent=True)

gdfc = copy.deepcopy(gdf)

## ===================================================================== ##

df_coeffs2 = pd.read_csv('../results/coeffs_linear-by-unit_subnational_multiple.csv')
df_coeffs2 = df_coeffs2.loc[df_coeffs2.iloc[:, 0].str.contains('T_mean'), :]
df_coeffs2 = df_coeffs2.rename(columns={'unit': 'UNIT_ID'})

dfm = df_coeffs.merge(df_coeffs2, on=['UNIT_ID'], how='outer')

print(dfm.loc[:, ['coef.model_fixest._x', 'coef.model_fixest._y']].corr())

## ===================================================================== ##

df_coeffs = pd.read_csv('../results/coeffs_linear-by-country_subnational.csv')
df_coeffs = df_coeffs.loc[df_coeffs.iloc[:, 0].str.contains('T_mean'), :]
df_coeffs['iso3'] = df_coeffs.iloc[:, 0].apply(lambda x: x.split('iso3')[1].split(':')[0])

# use also shapes from a global database (only for plotting)
datapath = "../data/"
datafile = "countries.shp"
gdf_countries = gpd.read_file(os.path.join(datapath, datafile))

gdf = gdf_countries.merge(df_coeffs, left_on='iso3', right_on='iso3', how='left')
gdf['coeff_sign'] = True
gdf.loc[gdf['p'] > 0.05, 'coeff_sign'] = False

fig, ax = plt.subplots(figsize=(4,5))
cmap = plt.cm.seismic_r
cmaplist = [cmap(i) for i in range(cmap.N)]
cmap = mpl.colors.LinearSegmentedColormap.from_list('Custom cmap', cmaplist, cmap.N)
bounds = np.arange(-0.04, 0.05, 0.01)
norm = mpl.colors.BoundaryNorm(bounds, cmap.N)
ax2 = fig.add_axes([0.95, 0.3, 0.04, 0.4])
cb = mpl.colorbar.ColorbarBase(ax2, cmap=cmap, norm=norm,
				spacing='proportional', ticks=bounds, boundaries=bounds, format='%3.2f', label='Change in growth rate of GVA pc\nper degree Celsius', extend='both')
cb.ax.tick_params(labelsize='x-small')
gdf_countries.plot(ax = ax, alpha = 0.3, facecolor = 'grey', lw = 0., edgecolor = 'k')
gdf.plot(ax = ax, alpha = 0.3, facecolor = 'grey', lw = 0.1, edgecolor = 'w')
gdf.plot(ax=ax, alpha=1.0, column='coef.model_fixest.', lw=0.1, edgecolor='w', cmap=cmap, norm=norm, vmin=bounds[0], vmax=bounds[-1])
gdf.loc[~gdf['coeff_sign'], :].plot(ax=ax, alpha = 1., facecolor = 'w', lw = 0.1, edgecolor = 'k', zorder=10)
gdf_countries.plot(ax = ax, alpha = 0.3, facecolor = 'none', lw = 0.5, edgecolor = 'k')
ax.set_xlim(-12., 46.)
ax.set_ylim(34., 72.5)
ax.set_xticklabels([])
ax.set_yticklabels([])
fig.savefig('../figures/map_heterogeneity_national.png', bbox_inches='tight', dpi=400, transparent=True)

## ===================================================================== ##

df_coeffs1 = pd.read_csv('../results/coeffs_linear-by-interval_subnational_surprises_control.csv')
df_coeffs1 = df_coeffs1.loc[df_coeffs1.iloc[:, 0].str.contains('T_mean'), :]
df_coeffs1['b'] = df_coeffs1.iloc[:, 0].apply(lambda x: x.split('b')[1].split(':')[0])

df_coeffs2 = pd.read_csv('../results/coeffs_linear-by-interval_subnational_surprises.csv')
df_coeffs2 = df_coeffs2.loc[df_coeffs2.iloc[:, 0].str.contains('T_surprise'), :]
df_coeffs2['b'] = df_coeffs2.iloc[:, 0].apply(lambda x: x.split('b')[1].split(':')[0])

df_coeffs = df_coeffs1.merge(df_coeffs2, on='b', suffixes=['_1', '_2'], how='outer')

df_coeffs['b'] = df_coeffs['b'].replace('1FALSE', '6TRUE').apply(lambda x: x[0]).astype(float)
df_coeffs = df_coeffs.sort_values(by='b', ascending=True)

fig, ax = plt.subplots(figsize=(6,4))
ax.plot(df_coeffs['b'], df_coeffs['coef.model_fixest._1'], 'bo', label='Temperature as in main specification')
ax.plot(df_coeffs['b'] + 0.2, df_coeffs['coef.model_fixest._2'], 'rs', label='Temperature surprises (as in Nath et al. 2024)')
ax.errorbar(df_coeffs['b'], df_coeffs['coef.model_fixest._1'], yerr=1.96*df_coeffs['se_1'], color='b', capsize=4, lw=0., elinewidth=0.5)
ax.errorbar(df_coeffs['b'] + 0.2, df_coeffs['coef.model_fixest._2'], yerr=1.96*df_coeffs['se_2'], color='r', capsize=4, lw=0., elinewidth=0.5)
ax.set_xlabel('Interval of annual mean temperature (deg C)')
ax.set_ylabel('Change in growth rate of GVA pc\n per 1 deg. C')
ax.plot([0.5, 6.5], [0., 0.], 'k-', lw=0.5)
#ax.set_xlim(-0.06, 0.06)
ax.set_ylim(-0.04, 0.04)
ax.set_xticks([1.1, 2.1, 3.1, 4.1, 5.1, 6.1])
ax.set_xticklabels(['<= 0', '(0, 5]', '(5, 10]', '(10, 15]', '(15, 20]', '> 20'])
sns.despine(ax=ax, offset=1., right=True, top=True)
ax.legend()
fig.savefig('../figures/coeffs_surprises.pdf', bbox_inches='tight', dpi=400, transparent=True)
fig.savefig('../figures/coeffs_surprises.png', bbox_inches='tight', dpi=400, transparent=True)
