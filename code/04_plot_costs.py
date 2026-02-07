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
- Produces headline cost/projection figures and maps for the main paper and SI, including:
  bar/violin summaries of projected losses and spatial maps of losses and climate-model differences.

Key inputs
- ../results/table_projections_countries.csv
- ../results/table_projections_units.csv
- ../data/climate_model_differences.csv (as referenced in the script)
- Shapefiles:
	../data/countries.shp
	../data/nuts3_regions.shp

Key outputs (written to ../figures/)
- costs_total_bars_CC.pdf (Main paper Figure 2a)
- map_gdp_loss_splines_CC_median-byunit.png (Main paper Figure 2b)
- map_gdp_loss_byunit_CC_median-byunit.png (Main paper Figure 2c)
- map_gdp_loss_BHM_CC_median-byunit.png (Main paper Figure 2d)

- map_tas_diff_median.png (SI Figure B13)
- map_tas_diff_FGOALS-g3.png (SI Figure B14)
- map_tas_diff_MRI-ESM2-0.png (SI Figure B14)
- map_tas_diff_CMCC-CM2-SR5.png (SI Figure B14)
- map_tas_diff_CMCC-ESM2.png (SI Figure B14)

- costs_total_bars_CC_SI.pdf (SI Figure B9)
- costs_total_violins_CC_SI.pdf (SI Figure B9)

Notes
- Some SI panels are combined into labeled multi-panel figures downstream (e.g., in the SI TeX).

"""
## ===================================================================== ##

def reduce_columns_1lvl(df):
	colnames = []
	for c in df.columns:
		if c[1] == '':
			colnames.append(c[0])
		else:
			colnames.append(c[0] + '_' + c[1])
	df.columns = colnames
	return df

def predictions(df, xvariable, yvariable, yvariable_se, xvalues, identifiers):
	df = df.sort_values(by=xvariable, ascending=True)
	df = pd.concat([df, pd.DataFrame({xvariable: xvalues, yvariable: [np.nan] * np.size(xvalues), 'id': identifiers, 'interpolated': True})], axis=0, ignore_index=True)
	df = df.sort_values(by=xvariable, ascending=True)
	df.index = df[xvariable]
	df[yvariable] = df.drop(columns=[xvariable]).interpolate(method='index')[yvariable].values#.reset_index()
	df[yvariable_se] = df.drop(columns=[xvariable]).interpolate(method='index')[yvariable_se].values#.reset_index()
	df = df.loc[df['interpolated'].notnull(), :].reset_index(drop=True)
	df = df.sort_values(by=['id', xvariable], ascending=[True, False]).reset_index()
	df = df.loc[:, ['id', xvariable, yvariable, yvariable_se]]
	return df

def difference_se(df1, df2, yvariable, yvariable_se, idvariable):
	df = df1.merge(df2, on=idvariable, how='inner', suffixes=['_1', '_2'])
	df[yvariable] = df[yvariable + '_2'].values - df[yvariable + '_1'].values
	df[yvariable_se] = np.sqrt((df[yvariable_se + '_2'].values ** 2.) + (df[yvariable_se + '_1'].values **2.))
	df = df.loc[:, [idvariable, yvariable, yvariable_se]]
	return df

## ===================================================================== ##

models_all = ['CESM2', 'CanESM5', 'CNRM-CM6-1', 'CNRM-ESM2-1', 'UKESM1-0-LL', 'CMCC-ESM2', 'GFDL-ESM4', 'CESM2-WACCM',
	'ACCESS-CM2', 'CMCC-CM2-SR5', 'ACCESS-ESM1-5', 'BCC-CSM2-MR', 'EC-Earth3-Veg-LR', 'TaiESM1', 'NorESM2-MM', 'EC-Earth3',
	'GFDL-CM4', 'MRI-ESM2-0', 'NESM3', 'GFDL-CM4_gr2', 'NorESM2-LM', 'FGOALS-g3',
	'IPSL-CM6A-LR', 'KACE-1-0-G', 'INM-CM5-0', 'KIOST-ESM', 'INM-CM4-8', 'MIROC-ES2L', 'IITM-ESM', 'MIROC6', 'HadGEM3-GC31-LL', 'MPI-ESM1-2-HR', 'GISS-E2-1-G', 'MPI-ESM1-2-LR']

models_ecs = ['ACCESS-ESM1-5', 'AWI-CM-1-1-MR', 'BCC-CSM2-MR', 'BCC-ESM1', 'CMCC-CM2-SR5', 'CMCC-ESM2', 'EC-Earth3-AerChem',
			'FGOALS-f3-L', 'FGOALS-g3', 'GFDL-CM4', 'GFDL-ESM4', 'GISS-E2-1-G', 'GISS-E2-1-H', 'IPSL-CM5A2-INCA', 'KIOST-ESM',
			'MCM-UA-1-0', 'MIROC-ES2H', 'MIROC-ES2L', 'MIROC6', 'MPI-ESM-1-2-HAM', 'MPI-ESM1-2-HR', 'MPI-ESM1-2-LR', 'MRI-ESM2-0',
			'NorCPM1', 'NorESM2-LM', 'SAM0-UNICON']

models = [m for m in models_all if m in models_ecs]

file2label = {\
	'splines_subnational': 'splines',
	'splines_subnational_balanced': 'splines_balanced',
	'linear-by-country_subnational': 'bycountry',
	'quadratic-by-country_subnational': 'bycountry_quadratic',
	'linear-by-unit_subnational': 'byunit',
	'quadratic_national_BHM_all': 'BHM',
}

## ===================================================================== ##

## create dataframe of units's GDP and Tmean

df = pd.read_csv('../data/finaldata_subnational.csv')
df = df.loc[~df['iso3'].isin(['SRB', 'CHE']), :]
dfg1 = df.loc[df['TIME'] >= 2010, ['UNIT_ID', 'T_mean']].groupby('UNIT_ID').mean()
dfg2 = df.loc[df['TIME'] == 2019, ['UNIT_ID', 'gdp', 'iso3']].set_index('UNIT_ID')
dfg = dfg1.merge(dfg2, left_index=True, right_index=True)
regions = dfg.index.values

## ==================================================================

## add historical and projected temperatures from climate projections
ifile = '../data/climate_panel_cmip6_yearly.csv'
dfp = pd.read_csv(ifile)

## ==================================================================
## models separately

for model in models:

	dfpp = dfp.loc[dfp['model'] == model, :]

	## =================================

	dfy = dfg.reset_index().loc[:, ['iso3', 'UNIT_ID', 'gdp', 'T_mean']]
	dfy = dfpp.merge(dfy, left_on='unit', right_on='UNIT_ID', how='left').drop(columns=['unit']).dropna(subset=['UNIT_ID'])

	## =================================

	for ifile in file2label.keys():

		if 'linear-by-country' in ifile:

			df = pd.DataFrame()
			for iso3 in dfg['iso3'].unique():
				dfc = dfy.loc[dfy['iso3'] == iso3, :]
				df_pred = pd.read_csv('../results/predicted_{0:s}_{1:s}.csv'.format(ifile, iso3))
				df1 = predictions(df_pred, 'T_mean', 'fit', 'se.fit', dfc.loc[dfc['scenario'] == 'historical', 'tas'].values, dfc.loc[dfc['scenario'] == 'historical', 'UNIT_ID'].values).groupby('id').mean().reset_index()
				df2 = predictions(df_pred, 'T_mean', 'fit', 'se.fit', dfc.loc[dfc['scenario'] == 'ssp245', 'tas'].values, dfc.loc[dfc['scenario'] == 'ssp245', 'UNIT_ID'].values).groupby('id').mean().reset_index()
				dfb = difference_se(df1, df2, 'fit', 'se.fit', 'id') # df2 minus df1
				df = pd.concat([df, dfb], axis=0)
			dfg = dfg.merge(df.set_index('id'), left_index=True, right_index=True, how='left')
			dfg['gdp_loss_{0:s}_CC_{1:s}'.format(file2label[ifile], model)] = dfg['gdp'] * dfg['fit']
			dfg['gdp_loss_var_{0:s}_CC_{1:s}'.format(file2label[ifile], model)] = (dfg['gdp'] * dfg['se.fit'])**2.
			dfg = dfg.drop(columns=['fit', 'se.fit'])

		elif 'linear-by-unit' in ifile:

			df = pd.DataFrame()
			for unit in dfg.index.values:
				dfc = dfy.loc[dfy['UNIT_ID'] == unit, :]
				df_pred = pd.read_csv('../results/predicted_{0:s}_{1:s}.csv'.format(ifile, unit))
				df1 = predictions(df_pred, 'T_mean', 'fit', 'se.fit', dfc.loc[dfc['scenario'] == 'historical', 'tas'].values, dfc.loc[dfc['scenario'] == 'historical', 'UNIT_ID'].values).groupby('id').mean().reset_index()
				df2 = predictions(df_pred, 'T_mean', 'fit', 'se.fit', dfc.loc[dfc['scenario'] == 'ssp245', 'tas'].values, dfc.loc[dfc['scenario'] == 'ssp245', 'UNIT_ID'].values).groupby('id').mean().reset_index()
				dfb = difference_se(df1, df2, 'fit', 'se.fit', 'id') # df2 minus df1
				df = pd.concat([df, dfb], axis=0)
			dfg = dfg.merge(df.set_index('id'), left_index=True, right_index=True, how='left')
			dfg['gdp_loss_{0:s}_CC_{1:s}'.format(file2label[ifile], model)] = dfg['gdp'] * dfg['fit']
			dfg['gdp_loss_var_{0:s}_CC_{1:s}'.format(file2label[ifile], model)] = (dfg['gdp'] * dfg['se.fit'])**2.
			dfg = dfg.drop(columns=['fit', 'se.fit'])

		elif 'quadratic-by-country' in ifile:

			df = pd.DataFrame()
			for iso3 in dfg['iso3'].unique():
				dfc = dfy.loc[dfy['iso3'] == iso3, :]
				df_pred = pd.read_csv('../results/predicted_{0:s}_{1:s}.csv'.format(ifile, iso3))
				df1 = predictions(df_pred, 'T_mean', 'fit', 'se.fit', dfc.loc[dfc['scenario'] == 'historical', 'tas'].values, dfc.loc[dfc['scenario'] == 'historical', 'UNIT_ID'].values).groupby('id').mean().reset_index()
				df2 = predictions(df_pred, 'T_mean', 'fit', 'se.fit', dfc.loc[dfc['scenario'] == 'ssp245', 'tas'].values, dfc.loc[dfc['scenario'] == 'ssp245', 'UNIT_ID'].values).groupby('id').mean().reset_index()
				dfb = difference_se(df1, df2, 'fit', 'se.fit', 'id') # df2 minus df1
				df = pd.concat([df, dfb], axis=0)
			dfg = dfg.merge(df.set_index('id'), left_index=True, right_index=True, how='left')
			dfg['gdp_loss_{0:s}_CC_{1:s}'.format(file2label[ifile], model)] = dfg['gdp'] * dfg['fit']
			dfg['gdp_loss_var_{0:s}_CC_{1:s}'.format(file2label[ifile], model)] = (dfg['gdp'] * dfg['se.fit'])**2.
			dfg = dfg.drop(columns=['fit', 'se.fit'])

		else:
			df_pred = pd.read_csv('../results/predicted_{0:s}.csv'.format(ifile))
			df1 = predictions(df_pred, 'T_mean', 'fit', 'se.fit', dfy.loc[dfy['scenario'] == 'historical', 'tas'].values, dfy.loc[dfy['scenario'] == 'historical', 'UNIT_ID'].values).groupby('id').mean().reset_index()
			df2 = predictions(df_pred, 'T_mean', 'fit', 'se.fit', dfy.loc[dfy['scenario'] == 'ssp245', 'tas'].values, dfy.loc[dfy['scenario'] == 'ssp245', 'UNIT_ID'].values).groupby('id').mean().reset_index()
			df = difference_se(df1, df2, 'fit', 'se.fit', 'id') # df2 minus df1
			dfg = dfg.merge(df.set_index('id'), left_index=True, right_index=True, how='left')
			dfg['gdp_loss_{0:s}_CC_{1:s}'.format(file2label[ifile], model)] = dfg['gdp'] * dfg['fit']
			dfg['gdp_loss_var_{0:s}_CC_{1:s}'.format(file2label[ifile], model)] = (dfg['gdp'] * dfg['se.fit'])**2.
			dfg = dfg.drop(columns=['fit', 'se.fit'])

	## =================================

	dfm = dfpp.pivot_table(index=['unit', 'model'], columns=['scenario'], values=['tas']).reset_index()
	dfm = reduce_columns_1lvl(dfm)
	dfm['tas_diff'] = dfm['tas_ssp245'] - dfm['tas_historical']
	dfm = dfm.drop(columns=['tas_ssp245', 'tas_historical', 'model']).rename(columns={'tas_diff': 'tas_diff_{0:s}'.format(model)}).set_index('unit')
	dfg = dfg.merge(dfm, left_index=True, right_index=True, how='left')

## ==================================================================

for model in models:

	df_coeffs = pd.DataFrame()
	for region in dfg['iso3'].unique():
		try:
			dfs = pd.read_csv('../results/projection_binned_byregion_F4_{0:s}_CC_{1:s}.csv'.format(region, model))
			df_coeffs = pd.concat([df_coeffs, dfs], axis=0, ignore_index=True)
		except:
			pass
	df_coeffs = df_coeffs.rename(columns={'estimate': 'estimate_byregion_iso3_degreedays_F4_CC_{0:s}'.format(model),
											'estimate_se': 'estimate_se_byregion_iso3_degreedays_F4_CC_{0:s}'.format(model)}).set_index('UNIT_ID')
	dfg = dfg.merge(df_coeffs, left_index=True, right_index=True, how='left')
	dfg['gdp_loss_byregion_iso3_degreedays_F4_CC_{0:s}'.format(model)] = dfg['gdp'] * dfg['estimate_byregion_iso3_degreedays_F4_CC_{0:s}'.format(model)]
	dfg['gdp_loss_var_byregion_iso3_degreedays_F4_CC_{0:s}'.format(model)] = (dfg['gdp'] * dfg['estimate_se_byregion_iso3_degreedays_F4_CC_{0:s}'.format(model)]) ** 2.

## ===================================================================== ##
## medians by unit (combination of climate models)

labels = list(file2label.values()) + ['byregion_iso3_degreedays_F4']

for label in labels:
	cols1 = ['gdp_loss_{0:s}_CC_{1:s}'.format(label, m) for m in models]
	cols2 = ['gdp_loss_var_{0:s}_CC_{1:s}'.format(label, m) for m in models]
	dfg['gdp_loss_{0:s}_CC_{1:s}'.format(label, 'median-byunit')] = dfg.loc[:, cols1].quantile(0.5, interpolation='nearest', axis=1)

## ===================================================================== ##

dfs = dfg.sum()

cols_var = [c for c in dfs.index if '_var_' in c]
cols_gdp = [c for c in dfs.index if ('gdp_loss' in c)]

for c in [c for c in cols_gdp if c not in cols_var]:
	index = dfg[c].notnull()
	dfs[c.replace('gdp_loss', 'growth_loss')] = dfg.loc[index, c].sum() / dfg.loc[index, 'gdp'].sum() * 100.

for c in [c for c in cols_gdp if c in cols_var]:
	index = dfg[c].notnull()
	dfs[c.replace('gdp_loss', 'growth_loss')] = dfg.loc[index, c].sum() / (dfg.loc[index & dfg[c.replace('_se_', '_var_')].notnull(), 'gdp'].sum()**2.)

cols_var = [c for c in dfs.index if '_var_' in c]

for c in cols_var:
	dfs[c.replace('_var_', '_se_')] = np.sqrt(dfs[c]) * 100.

## ===================================================================== ##
## median of total cost (one climate model)

labels = list(file2label.values()) + ['byregion_iso3_degreedays_F4']

for label in labels:
	cols1 = ['growth_loss_{0:s}_CC_{1:s}'.format(label, m) for m in models]
	cols2 = ['growth_loss_se_{0:s}_CC_{1:s}'.format(label, m) for m in models]
	dfs.loc['growth_loss_{0:s}_CC_{1:s}'.format(label, 'median')] = dfs.loc[cols1].quantile(0.5, interpolation='nearest', )
	dfs.loc['growth_loss_se_{0:s}_CC_{1:s}'.format(label, 'median')] = dfs.loc[cols2].loc[(dfs.loc[cols1] == dfs.loc[cols1].quantile(0.5, interpolation='nearest', )).values].values[0]
	dfs.loc['growth_loss_{0:s}_CC_{1:s}'.format(label, 'q25')] = dfs.loc[cols1].quantile(0.25, interpolation='nearest', )
	dfs.loc['growth_loss_{0:s}_CC_{1:s}'.format(label, 'q75')] = dfs.loc[cols1].quantile(0.75, interpolation='nearest', )

	dfs.loc['growth_loss_{0:s}_CC_{1:s}'.format(label, 'mean')] = dfs.loc[cols1].mean()

## ===================================================================== ##
## climate change - table

df_table = pd.DataFrame()
for model in models:
	df_row = pd.DataFrame({'Model': model,
							'Warming': dfs['tas_diff_{0:s}'.format(model)] / dfg.shape[0],
							'Splines': dfs['growth_loss_splines_CC_{0:s}'.format(model)],
							'Splines (balanced)': dfs['growth_loss_splines_balanced_CC_{0:s}'.format(model)],
							'Linear-by-district': dfs['growth_loss_byunit_CC_{0:s}'.format(model)],
							'Linear-by-country': dfs['growth_loss_bycountry_CC_{0:s}'.format(model)],
							'Quadratic-by-country': dfs['growth_loss_bycountry_quadratic_CC_{0:s}'.format(model)],
							'DD-by-country': dfs['growth_loss_byregion_iso3_degreedays_F4_CC_{0:s}'.format(model)],
							'BHM 2015': dfs['growth_loss_BHM_CC_{0:s}'.format(model)],
							}, index=[0])
	df_table = pd.concat([df_table, df_row], axis=0, ignore_index=True)

df_table = df_table.sort_values(by=['Warming'], ascending=True)

df_median = df_table.set_index('Model').quantile(0.5, axis=0, interpolation='nearest').to_frame().T
df_median['Model'] = 'Median'
df_mean = df_table.set_index('Model').mean(axis=0).to_frame().T
df_mean['Model'] = 'Mean'
df_table = pd.concat([df_table, df_mean], axis=0, ignore_index=True)
df_table = pd.concat([df_table, df_median], axis=0, ignore_index=True)

tablepath = '../tables'
tablefile = 'table_projections.tex'
df_table.to_latex(buf=os.path.join(tablepath, tablefile), index=False, encoding='utf-8', float_format="%.2f", escape=True, column_format='l'+'r'*(df_table.shape[1]-1), na_rep='')
df_table.to_csv(os.path.join(tablepath, tablefile.replace('.tex', '.csv')), index=False)

## ===================================================================== ##
## climate change - figures

fig, ax = plt.subplots(figsize=(6,4))
x = 0.
ax.bar(x=x, height=dfs['growth_loss_splines_CC_median'], width=0.8, color='k')
ax.annotate(text='{0:3.2f}$\pm${1:3.2f}'.format(dfs['growth_loss_splines_CC_median'], 1.96 * dfs['growth_loss_se_splines_CC_median']), xy=(x, dfs['growth_loss_splines_CC_median'] - 1.96 * dfs['growth_loss_se_splines_CC_median'] - 0.2), xycoords='data', ha='center', va='center')
ax.errorbar(x=x, y=dfs['growth_loss_splines_CC_median'], yerr=1.96 * dfs['growth_loss_se_splines_CC_median'], capsize=10., color='grey', linestyle='-'); x += 1
ax.bar(x=x, height=dfs['growth_loss_byunit_CC_median'], width=0.8, color='k')
ax.annotate(text='{0:3.2f}$\pm${1:3.2f}'.format(dfs['growth_loss_byunit_CC_median'], 1.96 * dfs['growth_loss_se_byunit_CC_median']), xy=(x, dfs['growth_loss_byunit_CC_median'] - 1.96 * dfs['growth_loss_se_byunit_CC_median'] - 0.2), xycoords='data', ha='center', va='center')
ax.errorbar(x=x, y=dfs['growth_loss_byunit_CC_median'], yerr=1.96 * dfs['growth_loss_se_byunit_CC_median'], capsize=10., color='grey', linestyle='-'); x += 1
x += 0.7
ax.bar(x=x, height=dfs['growth_loss_BHM_CC_median'], width=0.8, color='k')
ax.annotate(text='{0:3.2f}$\pm${1:3.2f}'.format(dfs['growth_loss_BHM_CC_median'], 1.96 * dfs['growth_loss_se_BHM_CC_median']), xy=(x, dfs['growth_loss_BHM_CC_median'] + 1.96 * dfs['growth_loss_se_BHM_CC_median'] + 0.2), xycoords='data', ha='center', va='center')
ax.errorbar(x=x, y=dfs['growth_loss_BHM_CC_median'], yerr=1.96 * dfs['growth_loss_se_BHM_CC_median'], capsize=10., color='grey', linestyle='-')
ax.plot([x - 0.85, x - 0.85], [-1.4, 1.4], 'k--', lw=0.5)
ax.set_ylim([-1.2, 1.2])
#ax.set_yticks(np.arange(-0.01, 0.015, 0.005))
ax.set_xticks([0., 1., 2.75])
#ax.set_xticklabels(['Splines', 'Linear-\nby-district', 'Linear-\nby-country', 'BHM2015'])
ax.set_xticklabels(['Splines', 'Linear-\nby-district', 'BHM2015'])
ax.set_ylabel('Change in growth rate of GVA pc\n(percentage points)')
ax.set_xlim([-0.7, x + 0.8])
ax.plot([-1., x + 1.], [0., 0.], 'k-', lw=0.5)
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/costs_total_bars_CC.pdf', bbox_inches='tight', transparent=True)

## ===========
## climate change - for the SI

fig, ax = plt.subplots(figsize=(10,4))
x = 0.
ax.bar(x=x, height=dfs['growth_loss_splines_CC_median'], width=0.8, color='k')
ax.annotate(text='{0:3.2f}$\pm${1:3.2f}'.format(dfs['growth_loss_splines_CC_median'], 1.96 * dfs['growth_loss_se_splines_CC_median']), xy=(x, dfs['growth_loss_splines_CC_median'] - 1.96 * dfs['growth_loss_se_splines_CC_median'] - 0.2), xycoords='data', ha='center', va='center')
ax.errorbar(x=x, y=dfs['growth_loss_splines_CC_median'], yerr=1.96 * dfs['growth_loss_se_splines_CC_median'], capsize=10., color='grey', linestyle='-')
ax.errorbar(x=x, y=dfs['growth_loss_splines_CC_mean'], marker='o', markersize=5, color='r'); x += 1

ax.bar(x=x, height=dfs['growth_loss_splines_balanced_CC_median'], width=0.8, color='k')
ax.annotate(text='{0:3.2f}$\pm${1:3.2f}'.format(dfs['growth_loss_splines_balanced_CC_median'], 1.96 * dfs['growth_loss_se_splines_balanced_CC_median']), xy=(x, dfs['growth_loss_splines_balanced_CC_median'] - 1.96 * dfs['growth_loss_se_splines_balanced_CC_median'] - 0.2), xycoords='data', ha='center', va='center')
ax.errorbar(x=x, y=dfs['growth_loss_splines_balanced_CC_median'], yerr=1.96 * dfs['growth_loss_se_splines_balanced_CC_median'], capsize=10., color='grey', linestyle='-')
ax.errorbar(x=x, y=dfs['growth_loss_splines_balanced_CC_mean'], marker='o', markersize=5, color='r'); x += 1

ax.bar(x=x, height=dfs['growth_loss_byunit_CC_median'], width=0.8, color='k')
ax.annotate(text='{0:3.2f}$\pm${1:3.2f}'.format(dfs['growth_loss_byunit_CC_median'], 1.96 * dfs['growth_loss_se_byunit_CC_median']), xy=(x, dfs['growth_loss_byunit_CC_median'] - 1.96 * dfs['growth_loss_se_byunit_CC_median'] - 0.2), xycoords='data', ha='center', va='center')
ax.errorbar(x=x, y=dfs['growth_loss_byunit_CC_median'], yerr=1.96 * dfs['growth_loss_se_byunit_CC_median'], capsize=10., color='grey', linestyle='-')
ax.errorbar(x=x, y=dfs['growth_loss_byunit_CC_mean'], marker='o', markersize=5, color='r'); x += 1

ax.bar(x=x, height=dfs['growth_loss_bycountry_CC_median'], width=0.8, color='k')
ax.annotate(text='{0:3.2f}$\pm${1:3.2f}'.format(dfs['growth_loss_bycountry_CC_median'], 1.96 * dfs['growth_loss_se_bycountry_CC_median']), xy=(x, dfs['growth_loss_bycountry_CC_median'] - 1.96 * dfs['growth_loss_se_bycountry_CC_median'] - 0.2), xycoords='data', ha='center', va='center')
ax.errorbar(x=x, y=dfs['growth_loss_bycountry_CC_median'], yerr=1.96 * dfs['growth_loss_se_bycountry_CC_median'], capsize=10., color='grey', linestyle='-')
ax.errorbar(x=x, y=dfs['growth_loss_bycountry_CC_mean'], marker='o', markersize=5, color='r'); x += 1

ax.bar(x=x, height=dfs['growth_loss_bycountry_quadratic_CC_median'], width=0.8, color='k')
ax.annotate(text='{0:3.2f}$\pm${1:3.2f}'.format(dfs['growth_loss_bycountry_quadratic_CC_median'], 1.96 * dfs['growth_loss_se_bycountry_quadratic_CC_median']), xy=(x, dfs['growth_loss_bycountry_quadratic_CC_median'] - 1.96 * dfs['growth_loss_se_bycountry_quadratic_CC_median'] - 0.2), xycoords='data', ha='center', va='center')
ax.errorbar(x=x, y=dfs['growth_loss_bycountry_quadratic_CC_median'], yerr=1.96 * dfs['growth_loss_se_bycountry_quadratic_CC_median'], capsize=10., color='grey', linestyle='-')
ax.errorbar(x=x, y=dfs['growth_loss_bycountry_quadratic_CC_mean'], marker='o', markersize=5, color='r'); x += 1

ax.bar(x=x, height=dfs['growth_loss_byregion_iso3_degreedays_F4_CC_median'], width=0.8, color='k')
ax.annotate(text='{0:3.2f}$\pm${1:3.2f}'.format(dfs['growth_loss_byregion_iso3_degreedays_F4_CC_median'], 1.96 * dfs['growth_loss_se_byregion_iso3_degreedays_F4_CC_median']), xy=(x, dfs['growth_loss_byregion_iso3_degreedays_F4_CC_median'] - 1.96 * dfs['growth_loss_se_byregion_iso3_degreedays_F4_CC_median'] - 0.2), xycoords='data', ha='center', va='center')
ax.errorbar(x=x, y=dfs['growth_loss_byregion_iso3_degreedays_F4_CC_median'], yerr=1.96 * dfs['growth_loss_se_byregion_iso3_degreedays_F4_CC_median'], capsize=10., color='grey', linestyle='-')
ax.errorbar(x=x, y=dfs['growth_loss_byregion_iso3_degreedays_F4_CC_mean'], marker='o', markersize=5, color='r'); x += 1

ax.bar(x=x, height=dfs['growth_loss_BHM_CC_median'], width=0.8, color='k', label='Median of climate models')
ax.annotate(text='{0:3.2f}$\pm${1:3.2f}'.format(dfs['growth_loss_BHM_CC_median'], 1.96 * dfs['growth_loss_se_BHM_CC_median']), xy=(x, dfs['growth_loss_BHM_CC_median'] + 1.96 * dfs['growth_loss_se_BHM_CC_median'] + 0.2), xycoords='data', ha='center', va='center')
ax.errorbar(x=x, y=dfs['growth_loss_BHM_CC_median'], yerr=1.96 * dfs['growth_loss_se_BHM_CC_median'], capsize=10., color='grey', linestyle='', label='95 % confidence interval of median')
ax.errorbar(x=x, y=dfs['growth_loss_BHM_CC_mean'], marker='o', markersize=5, color='r', linestyle='', label='Mean of climate models')

ax.plot([5.5, 5.5], [-1.9, 1.9], 'k--', lw=0.5)
ax.set_ylim([-2.2, 2.])
ax.set_xticks([0., 1., 2., 3., 4., 5., 6.])
ax.set_xticklabels(['Splines', 'Splines\n(bal. sample)', 'Linear-\nby-district', 'Linear-\nby-country', 'Quadratic-\nby-country', 'Degree-days', 'BHM2015'])
ax.set_ylabel('Change in growth rate of GVA pc\n(percentage points)')
ax.set_xlim([-0.7, x + 0.8])
ax.plot([-1., x + 1.], [0., 0.], 'k-', lw=0.5)
sns.despine(ax=ax, offset=1., right=True, top=True)
ax.legend(loc='upper left')
fig.savefig('../figures/costs_total_bars_CC_SI.pdf', bbox_inches='tight', transparent=True)

## ===========
## climate change - for the SI, violins

dfv = dfs.reset_index()
dfv = dfv.loc[dfv['index'].str.contains('growth_loss'), :]
dfv['specification'] = dfv['index'].apply(lambda x: x.split('growth_loss_')[1].split('_CC')[0])
dfv['model'] = dfv['index'].apply(lambda x: x.split('growth_loss_')[1].split('_CC_')[1])
dfv = dfv.loc[~dfv['model'].isin(['mean', 'median', 'median-byunit', 'q25', 'q75']), :]
dfv = dfv.rename(columns={0: 'value'})
specifications = ['splines', 'splines_balanced', 'byunit', 'bycountry', 'bycountry_quadratic', 'byregion_iso3_degreedays_F4', 'BHM']
dfv = dfv.loc[dfv['specification'].isin(specifications), :]
dfv['specification'] = pd.Categorical(
	dfv['specification'],
	categories=specifications,
	ordered=True
)
dfv = dfv.sort_values(by='specification')

ymeans = [dfs['growth_loss_splines_CC_mean'],
	dfs['growth_loss_splines_balanced_CC_mean'],
	dfs['growth_loss_byunit_CC_mean'],
	dfs['growth_loss_bycountry_CC_mean'],
	dfs['growth_loss_bycountry_quadratic_CC_mean'],
	dfs['growth_loss_byregion_iso3_degreedays_F4_CC_mean'],
	dfs['growth_loss_BHM_CC_mean']]

from matplotlib.patches import Patch
dist_patch = Patch(facecolor='grey', alpha=0.5, label='Distribution')

fig, ax = plt.subplots(figsize=(10,4))
sns.violinplot(ax=ax, data=dfv, x='specification', y='value', color='grey', cut=0, linewidth=0.5, inner=None, width=1., alpha=0.5)
ax.plot([0., 1., 2., 3., 4., 5., 6.], ymeans, marker='o', markersize=5, color='r', linestyle='', label='Mean of climate models')
ax.plot([5.5, 5.5], [-3.5, 3.5], 'k--', lw=0.5)
ax.set_ylim([-4., 3.])
ax.set_xticks([0., 1., 2., 3., 4., 5., 6.])
ax.set_xticklabels(['Splines', 'Splines\n(bal. sample)', 'Linear-\nby-district', 'Linear-\nby-country', 'Quadratic-\nby-country', 'Degree-days', 'BHM2015'])
ax.set_ylabel('Change in growth rate of GVA pc\n(percentage points)')
ax.set_xlim([-0.5, 6.5])
ax.plot(ax.get_xlim(), [0., 0.], 'k-', lw=0.5)
ax.set_xlim([-0.5, 6.5])
sns.despine(ax=ax, offset=1., right=True, top=True)
handles, labels = ax.get_legend_handles_labels()
handles.insert(0, dist_patch)
labels.insert(0, 'Distribution of climate models')
ax.legend(handles=handles, labels=labels, loc='upper left')
ax.set_xlabel('')
fig.savefig('../figures/costs_total_violins_CC_SI.pdf', bbox_inches='tight', transparent=True)

## =============================================================================

dfc = dfg.groupby('iso3').sum().reset_index()

datapath = "../data/"
datafile = "countries.shp"
gdf_countries = gpd.read_file(os.path.join(datapath, datafile))

gdf = gdf_countries.merge(dfc, left_on='iso3', right_on='iso3', how='left')

variables = [\
	'gdp_loss_BHM_CC_median-byunit',
	'gdp_loss_splines_CC_median-byunit',
	'gdp_loss_byunit_CC_median-byunit',
]

for variable in variables:

	gdf['temp'] = gdf[variable] / gdf['gdp'] * 100.

	fig, ax = plt.subplots(figsize=(5,5))
	cmap = plt.cm.seismic_r
	cmaplist = [cmap(i) for i in range(cmap.N)]
	cmap = mpl.colors.LinearSegmentedColormap.from_list('Custom cmap', cmaplist, cmap.N)
	bounds = np.arange(-1., 1.2, 0.2)
	norm = mpl.colors.BoundaryNorm(bounds, cmap.N)
	gdf_countries.plot(ax = ax, alpha = 0.3, facecolor = 'grey', lw = 0., edgecolor = 'k')
	gdf.plot(ax=ax, alpha=1.0, column='temp', lw=0.1, edgecolor='w', cmap=cmap, norm=norm, vmin=bounds[0], vmax=bounds[-1])
	ax2 = fig.add_axes([0.95, 0.3, 0.04, 0.4])
	cb = mpl.colorbar.ColorbarBase(ax2, cmap=cmap, norm=norm,
					spacing='proportional', ticks=bounds, boundaries=bounds, format='%2.1f', label='Change in growth rate of GVA pc\n(percentage points)', extend='both')
	cb.ax.tick_params(labelsize='x-small')
	ax.set_xlim(-12., 46.)
	ax.set_ylim(34., 72.5)
	ax.set_xticklabels([])
	ax.set_yticklabels([])
	fig.savefig('../figures/map_{0:s}.png'.format(variable), bbox_inches='tight', dpi=400, transparent=True)

## ===========

variables = [\
	'gdp_loss_BHM_CC_median-byunit',
	'gdp_loss_splines_CC_median-byunit',
	'gdp_loss_byunit_CC_median-byunit',
]

for variable in variables:

	gdf['temp'] = gdf[variable] / gdf['gdp'] * 100.

	fig, ax = plt.subplots(figsize=(5,5))
	cmap = plt.cm.seismic_r
	cmaplist = [cmap(i) for i in range(cmap.N)]
	cmap = mpl.colors.LinearSegmentedColormap.from_list('Custom cmap', cmaplist, cmap.N)
	bounds = np.arange(-3., 3.5, 0.5)
	norm = mpl.colors.BoundaryNorm(bounds, cmap.N)
	gdf_countries.plot(ax = ax, alpha = 0.3, facecolor = 'grey', lw = 0., edgecolor = 'k')
	gdf.plot(ax=ax, alpha=1.0, column='temp', lw=0.1, edgecolor='w', cmap=cmap, norm=norm, vmin=bounds[0], vmax=bounds[-1])
	ax.set_xlim(-12., 46.)
	ax.set_ylim(34., 72.5)
	ax.set_xticklabels([])
	ax.set_yticklabels([])
	fig.savefig('../figures/map_{0:s}.png'.format(variable), bbox_inches='tight', dpi=400, transparent=True)

fig, ax = plt.subplots(figsize=(6,6))
ax2 = fig.add_axes([0.95, 0.3, 0.04, 0.4])
cb = mpl.colorbar.ColorbarBase(ax2, cmap=cmap, norm=norm,
				spacing='proportional', ticks=bounds, boundaries=bounds, format='%2.1f', label='Change in growth rate of GVA pc\n(percentage points)', extend='both')
cb.ax.tick_params(labelsize='x-small')
ax.remove()
fig.savefig('../figures/map_colorbar.png', bbox_inches='tight', dpi=400, transparent=True)

## ===========
## median warming in Europe

datapath = "../data/"
datafile = "nuts3_regions.shp"
gdf_regions = gpd.read_file(os.path.join(datapath, datafile))

gdf = gdf_regions.merge(dfg, left_on='NUTS_ID', right_on='UNIT_ID', how='left')
cols = [c for c in gdf.columns if 'tas_diff' in c]
gdf['tas_diff_median'] = gdf.loc[:, cols].quantile(0.5, axis=1, interpolation='nearest')

datapath = "../data/"
datafile = "countries.shp"
gdf_countries = gpd.read_file(os.path.join(datapath, datafile))

fig, ax = plt.subplots(figsize=(5,5))
cmap = plt.cm.Reds
cmaplist = [cmap(i) for i in range(cmap.N)]
cmap = mpl.colors.LinearSegmentedColormap.from_list('Custom cmap', cmaplist, cmap.N)
bounds = np.arange(1., 4.5, 0.5)
norm = mpl.colors.BoundaryNorm(bounds, cmap.N)
gdf_countries.plot(ax = ax, alpha = 0.3, facecolor = 'grey', lw = 0., edgecolor = 'k')
gdf.plot(ax=ax, alpha=1.0, column='tas_diff_median', lw=0.1, edgecolor='w', cmap=cmap, norm=norm, vmin=bounds[0], vmax=bounds[-1])
ax2 = fig.add_axes([0.95, 0.3, 0.04, 0.4])
cb = mpl.colorbar.ColorbarBase(ax2, cmap=cmap, norm=norm,
				spacing='proportional', ticks=bounds, boundaries=bounds, format='%2.1f', label='Change in annual mean temperature\n(degree Celsius)', extend='both')
cb.ax.tick_params(labelsize='x-small')
ax.set_xlim(-12., 46.)
ax.set_ylim(34., 72.5)
ax.set_xticklabels([])
ax.set_yticklabels([])
ax.set_title('Median of climate model ensemble\n(2070-2099 minus 1985-2014)')
fig.savefig('../figures/map_{0:s}.png'.format('tas_diff_median'), bbox_inches='tight', dpi=400, transparent=True)

## ===========

for climate_model in ['CMCC-CM2-SR5', 'CMCC-ESM2']:

	fig, ax = plt.subplots(figsize=(5,5))
	cmap = plt.cm.Reds
	cmaplist = [cmap(i) for i in range(cmap.N)]
	cmap = mpl.colors.LinearSegmentedColormap.from_list('Custom cmap', cmaplist, cmap.N)
	bounds = np.arange(2., 5.5, 0.5)
	norm = mpl.colors.BoundaryNorm(bounds, cmap.N)
	gdf_countries.plot(ax = ax, alpha = 0.3, facecolor = 'grey', lw = 0., edgecolor = 'k')
	gdf.plot(ax=ax, alpha=1.0, column='tas_diff_{0:s}'.format(climate_model), lw=0.1, edgecolor='w', cmap=cmap, norm=norm, vmin=bounds[0], vmax=bounds[-1])
	ax2 = fig.add_axes([0.95, 0.3, 0.04, 0.4])
	cb = mpl.colorbar.ColorbarBase(ax2, cmap=cmap, norm=norm,
					spacing='proportional', ticks=bounds, boundaries=bounds, format='%2.1f', label='Change in annual mean temperature\n(degree Celsius)', extend='both')
	cb.ax.tick_params(labelsize='x-small')
	ax.set_xlim(-12., 46.)
	ax.set_ylim(34., 72.5)
	ax.set_xticklabels([])
	ax.set_yticklabels([])
	ax.set_title('Climate model: {0:s}\n(2070-2099 minus 1985-2014)'.format(climate_model))
	fig.savefig('../figures/map_{0:s}.png'.format('tas_diff_{0:s}'.format(climate_model)), bbox_inches='tight', dpi=400, transparent=True)

## ===========

for climate_model in ['FGOALS-g3', 'MRI-ESM2-0']:

	fig, ax = plt.subplots(figsize=(5,5))
	cmap = plt.cm.Reds
	cmaplist = [cmap(i) for i in range(cmap.N)]
	cmap = mpl.colors.LinearSegmentedColormap.from_list('Custom cmap', cmaplist, cmap.N)
	bounds = np.arange(0., 3.5, 0.5)
	norm = mpl.colors.BoundaryNorm(bounds, cmap.N)
	gdf_countries.plot(ax = ax, alpha = 0.3, facecolor = 'grey', lw = 0., edgecolor = 'k')
	gdf.plot(ax=ax, alpha=1.0, column='tas_diff_{0:s}'.format(climate_model), lw=0.1, edgecolor='w', cmap=cmap, norm=norm, vmin=bounds[0], vmax=bounds[-1])
	ax2 = fig.add_axes([0.95, 0.3, 0.04, 0.4])
	cb = mpl.colorbar.ColorbarBase(ax2, cmap=cmap, norm=norm,
					spacing='proportional', ticks=bounds, boundaries=bounds, format='%2.1f', label='Change in annual mean temperature\n(degree Celsius)', extend='both')
	cb.ax.tick_params(labelsize='x-small')
	ax.set_xlim(-12., 46.)
	ax.set_ylim(34., 72.5)
	ax.set_xticklabels([])
	ax.set_yticklabels([])
	ax.set_title('Climate model: {0:s}\n(2070-2099 minus 1985-2014)'.format(climate_model))
	fig.savefig('../figures/map_{0:s}.png'.format('tas_diff_{0:s}'.format(climate_model)), bbox_inches='tight', dpi=400, transparent=True)
