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

## ============================================================================================================================
"""

Purpose
- Script to compute degree-day based projections using daily temperature bins.

Key inputs
- ../data/finaldata_subnational_daily_F4_<ISO3>.csv
- ../results/coeffs_binned_subnational_F4_<ISO3>.csv
- CMIP6 model projections with daily bins; set directory variable DATAPATH_PROJECTIONS to location of files

Key outputs
- Projection tables written to ../results/ (CSV files; names depend on enabled blocks).

Notes
- Downstream cost and map figures are created by 04_plot_costs.py based on projection tables.

"""
## ============================================================================================================================

DATAPATH_PROJECTIONS = '/media/manuel/manuel-external2/replication_12'

## ============================================================================================================================
# read in data

datapath = '../data'
ifile = 'finaldata_subnational.csv'
df = pd.read_csv(os.path.join(datapath, ifile))

## ============================================================================================================================

datapath = '../data'
ifile1 = 'climate_panel_era5land_daily_t2m_alldays.csv'
df_era5 = pd.read_csv(os.path.join(datapath, ifile1))
df_era5 = df_era5.rename(columns={'unit': 'UNIT_ID', 'year': 'TIME'})
df_era5 = df_era5.loc[df_era5['UNIT_ID'].isin(df['UNIT_ID'].unique()), :]
df_era5 = df_era5.loc[df_era5['day'] <= 364, :]
df_era5['t2m'] = df_era5['t2m'] - 273.15

## ============================================================================================================================

models_all = ['CESM2', 'CanESM5', 'CNRM-CM6-1', 'CNRM-ESM2-1', 'UKESM1-0-LL', 'CMCC-ESM2', 'GFDL-ESM4', 'CESM2-WACCM',
	'ACCESS-CM2', 'CMCC-CM2-SR5', 'ACCESS-ESM1-5', 'BCC-CSM2-MR', 'EC-Earth3-Veg-LR', 'TaiESM1', 'NorESM2-MM', 'EC-Earth3',
	'GFDL-CM4', 'MRI-ESM2-0', 'NESM3', 'GFDL-CM4_gr2', 'NorESM2-LM', 'FGOALS-g3',
	'IPSL-CM6A-LR', 'KACE-1-0-G', 'INM-CM5-0', 'KIOST-ESM', 'INM-CM4-8', 'MIROC-ES2L', 'IITM-ESM', 'MIROC6', 'HadGEM3-GC31-LL', 'MPI-ESM1-2-HR', 'GISS-E2-1-G', 'MPI-ESM1-2-LR']

models_ecs = ['ACCESS-ESM1-5', 'AWI-CM-1-1-MR', 'BCC-CSM2-MR', 'BCC-ESM1', 'CMCC-CM2-SR5', 'CMCC-ESM2', 'EC-Earth3-AerChem',
			'FGOALS-f3-L', 'FGOALS-g3', 'GFDL-CM4', 'GFDL-ESM4', 'GISS-E2-1-G', 'GISS-E2-1-H', 'IPSL-CM5A2-INCA', 'KIOST-ESM',
			'MCM-UA-1-0', 'MIROC-ES2H', 'MIROC-ES2L', 'MIROC6', 'MPI-ESM-1-2-HAM', 'MPI-ESM1-2-HR', 'MPI-ESM1-2-LR', 'MRI-ESM2-0',
			'NorCPM1', 'NorESM2-LM', 'SAM0-UNICON']

models = [m for m in models_all if m in models_ecs]

## ============================================================================================================================

for model in models:
	
	print(model)

	ifile4 = 'climate_panel_cmip6_{0:s}.csv'.format(model)
	df_cmip6 = pd.read_csv(os.path.join(DATAPATH_PROJECTIONS, ifile4))
	df_cmip6['tas'] = df_cmip6['tas'] - 273.15
	df_cmip6['year'] = df_cmip6['time'].apply(lambda x: x[:4])

	## ============================================================================================================================

	df_optimals = pd.DataFrame()

	regions = list(df['iso3'].unique())

	## =================================================

	for region in regions:

		print(region)

		dfr = df.loc[df['iso3'] == region, :]
		nuts3_list = dfr['UNIT_ID'].unique()

		dfr = dfr.loc[dfr['g_gva_pc'].notnull(), :]

		nunits = dfr['UNIT_ID'].unique().size
		if nunits < 3:
			print('Country too small: ', region)
			continue

		## =================================================

		coeffsfile = '../results/coeffs_binned_subnational_F4_{0:s}.csv'.format(region)

		if os.path.exists(coeffsfile):

			## =================================================

			dx = pd.read_csv(coeffsfile)
			dx = dx.set_index(dx.iloc[:, 0])

			df_limits = pd.read_csv(os.path.join('../data/', 'bins.csv'), sep=',')
			df_limits = df_limits.set_index('Name')

			dx = dx.loc[dx.index.isin(df_limits.index.values), :].rename(columns={'Unnamed: 0': 'bin'})
			dx = dx.rename(columns={'coef.model_fixest.': 'coeff'})
			dx['var'] = dx['se'] ** 2.

			## =================================================

			dfb = df_limits.loc[dx['bin'].values, ['Lower bound', 'Upper bound']].rename(columns={'Lower bound': 'lower', 'Upper bound': 'upper'}).astype(float)
			dfb['upper'] = dfb['lower'] + 4.
			dfb.iloc[0, 0] = -np.inf
			dfb.iloc[-1, 1] = np.inf

			## =================================================

			dfd_CC = df_cmip6.loc[df_cmip6['unit'].isin(nuts3_list), ['unit', 'year', 'tas', 'scenario']]
			for ibin in dfb.index.values:
				dfd_CC.loc[dfd_CC['tas'].between(dfb.loc[ibin, 'lower'], dfb.loc[ibin, 'upper'], inclusive='right'), 'bin'] = ibin
			dfd_CC = dfd_CC.merge(dx.loc[:, ['bin', 'coeff', 'var']], on='bin', how='left')
			dfg = dfd_CC.groupby(['unit', 'scenario', 'year'])['coeff'].sum().reset_index().groupby(['unit', 'scenario'])['coeff'].mean().reset_index().pivot_table(index=['unit'], columns='scenario', values=['coeff']).reset_index()
			dfg.columns = dfg.columns.droplevel(level=0)
			dfg = dfg.rename(columns={'': 'UNIT_ID'})
			dfg['estimate'] = dfg['ssp245'] - dfg['historical']
			dfg1 = dfg.loc[:, ['UNIT_ID', 'estimate']]

			dfg = dfd_CC.groupby(['unit', 'scenario', 'year'])['var'].sum().reset_index().groupby(['unit', 'scenario'])['var'].mean().reset_index().pivot_table(index=['unit'], columns='scenario', values=['var']).reset_index()
			dfg.columns = dfg.columns.droplevel(level=0)
			dfg = dfg.rename(columns={'': 'UNIT_ID'})
			dfg['estimate_se'] = np.sqrt(dfg['ssp245'] + dfg['historical'])
			dfg2 = dfg.loc[:, ['UNIT_ID', 'estimate_se']]

			dfg = dfg1.merge(dfg2, on='UNIT_ID')
			dfg.to_csv('../results/projection_binned_byregion_F4_{0:s}_CC_{1:s}.csv'.format(region, model), index=False)
