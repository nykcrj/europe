#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
import os

import numpy as np
import pandas as pd
import geopandas as gpd

import matplotlib.pyplot as plt
import matplotlib as mpl
import seaborn as sns
from matplotlib.patches import Patch

## =====================================================================================

"""
Purpose
- Produces baseline descriptive maps for the SI (temperature, GDP per capita, and data coverage).

Key inputs
- Shapefiles:
	../data/countries.shp
	../data/nuts3_regions.shp
- Panel data:
	../data/finaldata_subnational.csv

Key outputs (written to ../figures/)
- map_t2m_era-land.png (SI Figure A1)
- map_gdp_pc.png (SI Figure A2)
- map_data.png (SI Figure A4)

Notes
- These descriptive maps are copied/renamed for the paper bundle by the Makefile.
"""

## =====================================================================================

# use also shapes from a global database (only for plotting)
datapath = "../data/"
datafile = "countries.shp"
gdf_countries = gpd.read_file(os.path.join(datapath, datafile))

## load the shapefile as a GeoDataFrame using geopandas
datapath = "../data/"
datafile = "nuts3_regions.shp"
gdf_regions = gpd.read_file(os.path.join(datapath, datafile))

## =====================================================================================
## plot map of T mean
## =====================================================================================

# load the panel data
datapath = '../data'
ifile = 'finaldata_subnational.csv'
df = pd.read_csv(os.path.join(datapath, ifile))
df = df.loc[df['TIME'] >= 2010., :].groupby('UNIT_ID')['T_mean'].mean().reset_index()

gdf_regions = gdf_regions.merge(df, left_on='NUTS_ID', right_on='UNIT_ID')
gdf_regions.loc[gdf_regions['T_mean'].isnull(), :]

variable = 'T_mean'

## plot
fig, ax = plt.subplots(figsize=(5,5))
bounds = np.arange(0., 20. + 2., 2.) + 273.15
extend = 'both'
cmap = plt.cm.rainbow
cmap.set_over('#8a0101')
cmap.set_under('#53018a')
#cmaplist = [cmap(i) for i in range(cmap.N)]
##cmaplist[0] = (.5, .5, .5, 1.0)
#cmap = mpl.colors.LinearSegmentedColormap.from_list('Custom cmap', cmaplist, cmap.N)
norm = mpl.colors.BoundaryNorm(bounds, cmap.N)
ax2 = fig.add_axes([0.95, 0.25, 0.04, 0.5])
cb = mpl.colorbar.ColorbarBase(ax2, cmap=cmap, norm=norm,
				spacing='proportional', ticks=bounds, boundaries=bounds, format='%3.0f', label='Annual mean temperature (degree C)', extend=extend)
cb.set_ticks(bounds)
cb.set_ticklabels(ticklabels=['{0:.0f}'.format(i-273.15) for i in bounds])
gdf_countries.plot(ax = ax, alpha = 0.3, facecolor = 'grey', lw = 0.5, edgecolor = 'k')
gdf_regions.plot(ax=ax, alpha=1.0, column=variable, lw=0.1, edgecolor='k', cmap=cmap, norm=norm, vmin=bounds[0], vmax=bounds[-1])

ax.plot([-12, -12], [34, 72], 'k:', lw=0.5)
ax.plot([46, 46], [34, 72], 'k:', lw=0.5)
ax.plot([-12, 46], [34, 34], 'k:', lw=0.5)
ax.plot([-12, 46], [72, 72], 'k:', lw=0.5)

ax.set_xlim(-14., 48.)
ax.set_ylim(32., 74)
ax.set_xticks([])
ax.set_yticks([])
#ax.set_xticks(np.arange(-150., 180., 30.))
#ax.plot([-180., 180.], [0., 0.], 'k--', lw=0.5)
fig.savefig('../figures/map_t2m_era-land.png', bbox_inches='tight', dpi=400)

## =====================================================================================
## plot map of gdp
## =====================================================================================

# load the panel data
datapath = '../data'
ifile = 'finaldata_subnational.csv'
df = pd.read_csv(os.path.join(datapath, ifile))

df['gdp_pc'] = df['gdp_pc'] * 1000 # now in k EUR 2015
df = df.loc[df['TIME'] >= 2010., :].groupby('UNIT_ID')['gdp_pc'].mean().reset_index()

gdf_regions = gdf_regions.merge(df, left_on='NUTS_ID', right_on='UNIT_ID')

gdf_regions.loc[gdf_regions['gdp_pc'].isnull(), :]
variable = 'gdp_pc'

## plot
fig, ax = plt.subplots(figsize=(5,5))
bounds = np.arange(0., 70., 5.)
extend = 'max'
cmap = plt.cm.rainbow
cmaplist = [cmap(i) for i in range(cmap.N)]
#cmaplist[0] = (.5, .5, .5, 1.0)
cmap = mpl.colors.LinearSegmentedColormap.from_list('Custom cmap', cmaplist, cmap.N)
norm = mpl.colors.BoundaryNorm(bounds, cmap.N)
ax2 = fig.add_axes([0.95, 0.25, 0.04, 0.5])
cb = mpl.colorbar.ColorbarBase(ax2, cmap=cmap, norm=norm,
				spacing='proportional', ticks=bounds, boundaries=bounds, format='%3.0f', label='GDP pc (k EUR 2015)', extend=extend)
gdf_countries.plot(ax = ax, alpha = 0.3, facecolor = 'grey', lw = 0.5, edgecolor = 'k')
gdf_regions.plot(ax=ax, alpha=1.0, column=variable, lw=0.1, edgecolor='k', cmap=cmap, norm=norm, vmin=bounds[0], vmax=bounds[-1])
ax.set_xlim(-14., 48.)
ax.set_ylim(32., 74)
ax.set_xticks([])
ax.set_yticks([])
#ax.set_xticks(np.arange(-150., 180., 30.))
#ax.plot([-180., 180.], [0., 0.], 'k--', lw=0.5)
fig.savefig('../figures/map_gdp_pc.png', bbox_inches='tight', dpi=400)

## =====================================================================================
## plot map of GDP availability
## =====================================================================================

# load the panel data
datapath = '../data'
ifile = 'finaldata_subnational.csv'
df = pd.read_csv(os.path.join(datapath, ifile))

df = (df.loc[df['gdp'].notnull(), :].groupby('UNIT_ID')['gdp'].count()).reset_index()

## ==============================

gdf = gdf_regions.merge(df, left_on='NUTS_ID', right_on='UNIT_ID')

## ==============================

variable = 'gdp'

## plot
fig, ax = plt.subplots(figsize=(4,5))
bounds = np.arange(0., 45., 5.)
extend = 'neither'
cmap = plt.cm.rainbow
cmaplist = [cmap(i) for i in range(cmap.N)]
#cmaplist[0] = (.5, .5, .5, 1.0)
cmap = mpl.colors.LinearSegmentedColormap.from_list('Custom cmap', cmaplist, cmap.N)
norm = mpl.colors.BoundaryNorm(bounds, cmap.N)
ax2 = fig.add_axes([0.95, 0.28, 0.04, 0.44])
cb = mpl.colorbar.ColorbarBase(ax2, cmap=cmap, norm=norm,
				spacing='proportional', ticks=bounds, boundaries=bounds, format='%3.0f', label='Length of time series', extend=extend)
gdf_countries.plot(ax = ax, alpha = 0.3, facecolor = 'grey', lw = 0.5, edgecolor = 'k')
gdf.plot(ax=ax, alpha=1.0, column=variable, lw=0.1, edgecolor='k', cmap=cmap, norm=norm, vmin=bounds[0], vmax=bounds[-1])
ax.set_xlim(-14., 48.)
ax.set_ylim(32., 74)
#ax.set_xticks(np.arange(-150., 180., 30.))
#ax.plot([-180., 180.], [0., 0.], 'k--', lw=0.5)
fig.savefig('../figures/map_data.png', bbox_inches='tight', dpi=400)
