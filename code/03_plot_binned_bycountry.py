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
- Produces country-specific degree-day binned coefficient plots and compiles
  temperature-optimal summaries across countries.

Key inputs
- ../data/finaldata_subnational_daily_F4_<ISO3>.csv
- ../results/coeffs_binned_subnational_F4_<ISO3>.csv (from 02_estimation.R)

Key outputs
- Figures (../figures/):
	coefficients_model_F4_<ISO3>.pdf and .png (many countries)
- Table (../results/):
	temperature_optimal_F4.csv

Notes
- Selected country panels are used in the SI degree-day figure together with scatter panels
  from 04_plot_scatter_optimal.py.

"""
## ============================================================================================================================

def aggregate_bins(df, bins, first_bin_index=None, last_bin_index=None, factor=1):
	factor = int(factor)
	if first_bin_index != None:
		df[bins[first_bin_index]] = df.loc[:, bins[:first_bin_index+1]].sum(axis=1)
	if last_bin_index != None:
		df[bins[last_bin_index]] = df.loc[:, bins[last_bin_index:]].sum(axis=1)
	if first_bin_index != None:
		df = df.drop(columns=bins[:first_bin_index])
	if last_bin_index != None:
		df = df.drop(columns=bins[last_bin_index+1:])
	bins = bins[first_bin_index:last_bin_index+1]
	if factor != 1:
		for c in range(0, len(bins), factor):
			#print(bins[c], bins[c:c+factor])
			df.loc[:, bins[c]] = df.loc[:, bins[c:c+factor]].sum(axis=1)
		columns_drop = [b for b in bins if b not in bins[::factor]]
		df = df.drop(columns=columns_drop)
	return df

def extract_errorbar(dx, variable, col_coeff='Coef.', col_se='Std.Err.'):
	if variable in dx.index.values:
		y = dx.loc[variable, col_coeff]
		y_error = 1.96*dx.loc[variable, col_se]
	else:
		y = 0.
		y_error = 0.
	return y, y_error

def linear_fit(dataframe, variable_y, variables_x):
	formula = '{0:s} ~ {1:s}'.format(variable_y, ' + '.join(variables_x))
	res = sm.OLS.from_formula(formula=formula, data=dataframe).fit(missing='drop').get_robustcov_results()
	return res

def linear_fit_weighted(dataframe, variable_y, variables_x, variable_w):
	formula = '{0:s} ~ {1:s}'.format(variable_y, ' + '.join(variables_x))
	res = sm.WLS.from_formula(formula=formula, data=dataframe, weights=dataframe[variable_w].values).fit(missing='drop').get_robustcov_results()
	return res

def linear_fit_predictions(dataframe, variable_y, variables_x):
	formula = '{0:s} ~ {1:s}'.format(variable_y, ' + '.join(variables_x))
	res = sm.OLS.from_formula(formula=formula, data=dataframe).fit(missing='drop').get_robustcov_results()
	pred = res.get_prediction(dataframe).summary_frame(alpha=0.05)
	pred.loc[:, variables_x] = dataframe.loc[:, variables_x].values
	dx = res.summary2(float_format="%.5f").tables[1].iloc[:, [0, 1, 3]]
	return pred, dx

def linear_fit_predictions_weighted(dataframe, variable_y, variables_x, variable_w):
	formula = '{0:s} ~ {1:s}'.format(variable_y, ' + '.join(variables_x))
	res = sm.WLS.from_formula(formula=formula, data=dataframe, weights=dataframe[variable_w].values).fit(missing='drop').get_robustcov_results()
	pred = res.get_prediction(dataframe).summary_frame(alpha=0.05)
	pred.loc[:, variables_x] = dataframe.loc[:, variables_x].values
	dx = res.summary2(float_format="%.5f").tables[1].iloc[:, [0, 1, 3]]
	return pred, dx

def spline_sm(dataframe, variable_y, variable_x, df, degree, knots=None):
	x = dataframe[variable_x].values
	sp = statsmodels.gam.smooth_basis.BSplines(x, df=df, degree=degree, knot_kwds=knots)
	newx = sp.transform(x)
	dataframe.loc[:, ['b{0:d}'.format(b) for b in range(newx.shape[1])]] = newx
	return dataframe, sp

def spline_convenience(dataframe, variable_y, variable_x, df, degree, variable_w=None, knots=None):
	dataframe, sp = spline_sm(dataframe, variable_y, variable_x, df, degree, knots=knots)
	variables = [c for c in dataframe.columns if ((len(c) == 2) & (c[0] == 'b'))]
	if variable_w == None:
		res = linear_fit(dataframe, variable_y, variables)
	else:
		res = linear_fit_weighted(dataframe, variable_y, variables, variable_w)
	x = np.linspace(dataframe[variable_x].min(), dataframe[variable_x].max(), 1000)
	newx = sp.transform(x)
	newdf = pd.DataFrame(newx, columns=variables)
	pred = res.get_prediction(newdf).summary_frame(alpha=0.05)
	pred['x'] = x
	return pred

def highest_unique_n(series, n):
	return sorted(series.unique(), reverse=True)[n]

def highest_n(series, n):
	return sorted(series, reverse=True)[n]

def lowest_n(series, n):
	return sorted(series, reverse=False)[n]

## ============================================================================================================================
# read in data

datapath = '../data'
ifile = 'finaldata_subnational.csv'
df1 = pd.read_csv(os.path.join(datapath, ifile))

datapath = '../data'
ifile = 'climate_panel_era5land_daily.csv'
df2 = pd.read_csv(os.path.join(datapath, ifile))
df2 = df2.rename(columns={'unit': 'UNIT_ID', 'year': 'TIME'})

df = df1.merge(df2, on=['UNIT_ID', 'TIME'], how='left')

## ============================================================================================================================

df_optimals = pd.DataFrame()

regions = list(df['iso3'].unique())
regions_final = []
df_all = pd.DataFrame()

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
	else:
		regions_final.append(region)

	## =================================================

	datafile = '../data/finaldata_subnational_daily_F4_{0:s}.csv'.format(region)
	dfx = pd.read_csv(datafile)

	coeffsfile = '../results/coeffs_binned_subnational_F4_{0:s}.csv'.format(region)

	if os.path.exists(coeffsfile):

		## =================================================

		dx = pd.read_csv(coeffsfile)
		dx = dx.set_index(dx.iloc[:, 0])

		df_limits = pd.read_csv(os.path.join('../data/', 'bins.csv'), sep=',')
		df_limits = df_limits.set_index('Name')

		dx = dx.loc[dx.index.isin(df_limits.index.values), :].rename(columns={'Unnamed: 0': 'bin'})
		dx = dx.rename(columns={'coef.model_fixest.': 'coeff'})

		## =================================================
		## visualise the degree day model

		missing_bin = 'bin{0:02.0f}'.format(float(dx['bin'].apply(lambda x: int(x[-2:])).diff().idxmax()[-2:]) - dx['bin'].apply(lambda x: int(x[-2:])).diff().mode().values[0])
		dx = pd.concat([dx, pd.DataFrame({'coeff': 0., 'se': 0., 'bin': missing_bin}, index=[missing_bin])], axis=0)

		dx['lower_bound'] = dx['bin'].apply(lambda x: df_limits.loc[x, 'Lower bound']).astype(float)
		dx['upper_bound'] = dx['lower_bound'] + 4
		dx['T'] = 0.5 * (dx['lower_bound'] + dx['upper_bound'])
		dx['T_sq'] = dx['T'] ** 2.
		dx['weight'] = 1. / dx['se'].values
		dx.loc[missing_bin, 'weight'] = 1. / dx['se'].nsmallest(2).values[1]

		variables = [c for c in dx.index if 'bin' in c]
		variables.sort()

		pred = spline_convenience(dx, 'coeff', 'T', df=6, degree=3, variable_w='weight', knots=[{'knots': dx['T'].quantile([0.33, 0.66]).values}])
		pred['x_adj'] = (pred['x'] - pred['x'].min()) / (pred['x'].max() - pred['x'].min()) * (len(variables) - 1)

		fig, axes = plt.subplots(nrows=2, height_ratios=[4,1], sharex=True)
		ax = axes[0]
	
		for x, v in enumerate(variables):
			y, yerror = extract_errorbar(dx, v, col_coeff='coeff', col_se='se')
			ax.errorbar(x, y, yerror, capsize=4., elinewidth=2., marker='o', color='b')
		ax.plot([-1.5, len(variables) + 0.5], [0., 0.], 'k-', lw=0.5)
		xticks = np.arange(0., len(variables) - 1., 1.) + 0.5
		ax.set_xticks(xticks)
		xticklabels = ['{0:.0f}'.format(x) for x in df_limits.loc[variables[1:], 'Lower bound'].astype(float)]
		ax.set_xticklabels(xticklabels, fontsize='medium', rotation=90.)
		ax.set_xlim([-1.5, len(variables) + 0.5])
		ax.set_ylabel('Daily mean temperature')
		ax.set_ylabel('Change in growth rate\n from one additional day in bin \nrelative to a day in bin (8, 12]')
		ax.plot(pred['x_adj'], pred['mean'], 'm--')
		ax.plot(pred.loc[pred['mean'].idxmax(), 'x_adj'], pred['mean'].max(), 'mx', markersize=10)
		ax.annotate(text=region, xy=(0.05, 0.99), xycoords='axes fraction', ha='left', va='top', color='k')
		ax = axes[1]
		dfx['one'] = 1.
		y = (dfx.loc[dfx['g_gva_pc'].notnull(), variables].multiply(dfx.loc[dfx['g_gva_pc'].notnull(), 'one'].values, axis=0)).sum(axis=0)
		ax.bar([xticks[0]-0.5] + list(xticks+0.5), y, width=1., color='grey')
		ax.set_ylabel('N')
		ax.set_xticklabels(xticklabels, fontsize='medium', rotation=90.)
		fig.savefig('../figures/coefficients_model_F4_{0:s}.pdf'.format(region), bbox_inches='tight', transparent=True)
		fig.savefig('../figures/coefficients_model_F4_{0:s}.png'.format(region), bbox_inches='tight', transparent=True, dpi=300)
		
		## =================================================
		## for further evaluation, save optimal temperatures

		df_opt = pd.DataFrame({'region': region, 'opt_bin': dx.loc[dx['coeff'].idxmax(), 'bin'], 'T_opt_bin': dx.loc[dx['coeff'].idxmax(), 'T'], 'T_opt_spline': pred.loc[pred['mean'].idxmax(), 'x']}, index=[0])
		df_optimals = pd.concat([df_optimals, df_opt], axis=0, ignore_index=True)

		## =================================================
		## for further evaluation, save coefficients

		dfi = y.to_frame('ndays')
		dfi = dfi.merge(dx.loc[:, ['coeff', 'se']], left_index=True, right_index=True).reset_index().rename(columns={'index': 'bin'})
		dfi['region'] = region
		df_all = pd.concat([df_all, dfi], axis=0, ignore_index=True)

## ============================================================================================================================

df_optimals.to_csv('../results/temperature_optimal_F4.csv', index=False)

## ============================================================================================================================

