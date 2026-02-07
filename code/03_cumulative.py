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
- Computes and visualizes cumulative marginal effects over lag structures using
  coefficient and variance-covariance matrices from 02_estimation.R.
- Writes a LaTeX table summarizing cumulative effects at selected temperatures.

Key inputs
- ../results/coeffs_quadratic_subnational_{0,2,5}lags.csv
- ../results/vcov_quadratic_subnational_{0,2,5}lags.csv
- ../results/coeffs_quadratic_subnational_{0,2,5}lags_dyn.csv
- ../results/vcov_quadratic_subnational_{0,2,5}lags_dyn.csv
- ../results/coeffs_linear-by-interval_subnational_Tmean_{0,2,5}lags_dynamic.csv
- ../results/vcov_linear-by-interval_subnational_Tmean_{2,5}lags_dynamic.csv

Key outputs
- Table (../tables/):
	table_cumulative.tex (SI Table B1)
- Figures (../figures/):
	cumulative.pdf and cumulative.png (SI Figure B7)
	cumulative_dynamic.pdf and cumulative_dynamic.png (SI Figure B8)
	coeffs_intervals_cum_Tmean.pdf (SI Figure B7)
	coeffs_intervals_cum_Tmean_dynamic.pdf (SI Figure B8)

Notes
- This script produces component panels that are used in the SI.

"""
## ===================================================================== ##

def marginals_cumulative_p2(df_coeffs, df_vcov, variables, coordinates, nlags=2):
	marginal = coordinates * 0.
	marginal_var = coordinates * 0.
	for lag in range(0, nlags+1, 1):
		if lag > 0:
			var1 = variables[0].replace('.T_mean', '.l.T_mean..{0:d}.'.format(lag))
			var2 = variables[1].replace('.T_mean_2', '.l.T_mean_2..{0:d}.'.format(lag))
		else:
			var1 = copy.deepcopy(variables[0])
			var2 = copy.deepcopy(variables[1])
		marginal += df_coeffs.loc[var1].iloc[0] + 2. * df_coeffs.loc[var2].iloc[0] * coordinates
		marginal_var += df_vcov.loc[var1, var1] + 4. * (coordinates**2.) * df_vcov.loc[var2, var2] +\
						4. * coordinates * df_vcov.loc[var1, var2]
		for other_lag in range(lag+1, nlags+1, 1):
			var_other1 = variables[0].replace('.T_mean', '.l.T_mean..{0:d}.'.format(other_lag))
			var_other2 = variables[1].replace('.T_mean_2', '.l.T_mean_2..{0:d}.'.format(other_lag))
			marginal_var += 2. * df_vcov.loc[var1, var_other1] + 8. * (coordinates ** 2.) * df_vcov.loc[var2, var_other2] +\
							4. * coordinates * df_vcov.loc[var1, var_other2] + \
							4. * coordinates * df_vcov.loc[var2, var_other1]
	marginal_se = np.sqrt(marginal_var)
	return marginal, marginal_se

def read_lags(n, coordinates, dynamic=False):
	if dynamic != False:
		df_coeffs = pd.read_csv('../results/coeffs_quadratic_subnational_{0:d}lags_dyn.csv'.format(n))
		df_vcov = pd.read_csv('../results/vcov_quadratic_subnational_{0:d}lags_dyn.csv'.format(n))
	else:
		df_coeffs = pd.read_csv('../results/coeffs_quadratic_subnational_{0:d}lags.csv'.format(n))
		df_vcov = pd.read_csv('../results/vcov_quadratic_subnational_{0:d}lags.csv'.format(n))
	df_vcov.iloc[:, 0] = df_vcov.iloc[:, 0].apply(lambda x: x.replace('(', '.')\
		.replace(')', '.').replace(':', '.').replace(' ', '.').replace(',', '.'))
	df_coeffs.iloc[:, 0] = df_coeffs.iloc[:, 0].apply(lambda x: x.replace('(', '.')\
		.replace(')', '.').replace(':', '.').replace(' ', '.').replace(',', '.'))
	df_coeffs = df_coeffs.set_index(df_coeffs.iloc[:, 0]).iloc[:, 1:]
	df_vcov = df_vcov.set_index(df_vcov.iloc[:, 0])
	marginal, marginal_se = marginals_cumulative_p2(df_coeffs, df_vcov, ['T_mean', 'T_mean_2'], coordinates, nlags=n)
	return marginal, marginal_se

from scipy.stats import norm, t

def get_stars(coef, se, mode=1, df=None):
	"""
	Return significance stars for a coefficient given its standard error.
	If df is provided, use Student’s t; otherwise, assume normal.
	Mode 0: *** p<0.001, ** p<0.01, * p<0.05
	Mode 1: *** p<0.01, ** p<0.05, * p<0.1
	"""
	# compute test statistic
	t_stat = coef / se
	# two‐sided p‐value
	if df is not None:
		p = 2 * (1 - t.cdf(abs(t_stat), df))
	else:
		p = 2 * (1 - norm.cdf(abs(t_stat)))
	# assign stars
	if mode == 0:
		if p < 0.001:
			return '$^{***}$'
		elif p < 0.01:
			return '$^{**}$'
		elif p < 0.05:
			return '$^{*}$'
		else:
			return ''
	else:
		if p < 0.01:
			return '$^{***}$'
		elif p < 0.05:
			return '$^{**}$'
		elif p < 0.1:
			return '$^{*}$'
		else:
			return ''

## ===================================================================== ##

coordinates = np.array([273.15, 278.15, 283.15, 288.15, 293.15])

lags = [0, 2, 5]
df_results = pd.DataFrame(index=[str(int(c-273.15)) for c in coordinates], columns=lags)
for i, n in enumerate(lags):
	marginal, marginal_se = read_lags(n, coordinates)
	df_results.iloc[:, i] = ['{0:s} {1:4.3f} ({2:4.3f})'.format(get_stars(marginal[j], marginal_se[j], df=33950), marginal[j], marginal_se[j]) for j in range(np.size(marginal))]

tablepath = '../tables'
tablefile = 'table_cumulative.tex'
with pd.option_context("max_colwidth", 1000):
	df_results.to_latex(buf=os.path.join(tablepath, tablefile), index=True, encoding='utf-8', escape=False, column_format='l'+'r'*(df_results.shape[1]), na_rep='')


## ===================================================================== ##

coordinates = np.array([273.15, 278.15, 283.15, 288.15, 293.15])
coordinates_c = [int(c-273.15) for c in coordinates]

lags = [0, 2, 5]
df_results = pd.DataFrame()
for i, n in enumerate(lags):
	marginal, marginal_se = read_lags(n, coordinates)
	df_results = pd.concat([df_results, pd.DataFrame({'marginal': marginal, 'marginal_se': marginal_se, 'temperature': coordinates_c, 'lags': n})])

df_plot = df_results.set_index(['temperature', 'lags'])

colors = ['b', 'g', 'm']

fig, ax = plt.subplots()
for i, t in enumerate(coordinates_c):
	for j, l in enumerate(lags):
		x = i * 3 + j * 0.5
		y = df_plot.loc[(t, l), 'marginal']
		yerr = 1.96 * df_plot.loc[(t, l), 'marginal_se']
		if i == 0:
			if j == 0:
				label = 'Contemporaneous effect'
			else:
				label = "Cumulative effect ({0:d} lags)".format(l)
			ax.errorbar(x, y, yerr=yerr, color=colors[j], marker='o', capsize=2., label=label)
		else:
			ax.errorbar(x, y, yerr=yerr, color=colors[j], marker='o', capsize=2.)
ax.plot([-1., 14.], [0., 0.], 'k-', lw=0.5)
ax.set_xticks([0.5, 3.5, 6.5, 9.5, 12.5])
ax.set_xticklabels(['0', '5', '10', '15', '20'])
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.legend()
ax.set_ylim(-0.13, 0.06)
ax.set_ylabel('(Cumulative) Change in growth rate of GVA pc\n per degree C')
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/cumulative.pdf', bbox_inches='tight', transparent=True)
fig.savefig('../figures/cumulative.png', bbox_inches='tight', transparent=True)


## ===================================================================== ##

coordinates = np.array([273.15, 278.15, 283.15, 288.15, 293.15])
coordinates_c = [int(c-273.15) for c in coordinates]

lags = [0, 2, 5]
df_results = pd.DataFrame()
for i, n in enumerate(lags):
	marginal, marginal_se = read_lags(n, coordinates, dynamic=True)
	df_results = pd.concat([df_results, pd.DataFrame({'marginal': marginal, 'marginal_se': marginal_se, 'temperature': coordinates_c, 'lags': n})])

df_plot = df_results.set_index(['temperature', 'lags'])

df_coeffs = pd.read_csv('../results/coeffs_quadratic_subnational_{0:d}lags_dyn.csv'.format(5))

colors = ['b', 'g', 'm']

fig, ax = plt.subplots()
for i, t in enumerate(coordinates_c):
	for j, l in enumerate(lags):

		if j == 0:
			rho = 0  # contemporaneous effect, not cumulative effect
		else:
			rho = df_coeffs.set_index(df_coeffs.iloc[:, 0]).loc['dependent_l1', 'coef.model_fixest.']

		x = i * 3 + j * 0.5
		y = df_plot.loc[(t, l), 'marginal'] / (1-rho)
		yerr = 1.96 * df_plot.loc[(t, l), 'marginal_se']
		if i == 0:
			if j == 0:
				label = 'Contemporaneous effect'
			else:
				label = "Cumulative effect ({0:d} lags)".format(l)
			ax.errorbar(x, y, yerr=yerr, color=colors[j], marker='o', capsize=2., label=label)
		else:
			ax.errorbar(x, y, yerr=yerr, color=colors[j], marker='o', capsize=2.)
ax.plot([-1., 14.], [0., 0.], 'k-', lw=0.5)
ax.set_xticks([0.5, 3.5, 6.5, 9.5, 12.5])
ax.set_xticklabels(['0', '5', '10', '15', '20'])
ax.set_xlabel('Annual mean temperature (degree Celsius)')
ax.set_title("Dynamic specification")
ax.legend()
ax.set_ylim(-0.13, 0.06)
ax.set_ylabel('(Cumulative) Change in growth rate of GVA pc\n per degree C')
sns.despine(ax=ax, offset=1., right=True, top=True)
fig.savefig('../figures/cumulative_dynamic.pdf', bbox_inches='tight', transparent=True)
fig.savefig('../figures/cumulative_dynamic.png', bbox_inches='tight', transparent=True)


## ===================================================================== ##

def variable2bin(v):
	z = v.split(':')
	for zx in z:
		if 'b' in zx:
			return zx
	return np.nan

def variable2binlag(v):
	l = 0
	if ':' in v:
		z = v.split(':')
		for zx in z:
			if 'b' in zx:
				b = zx
				break
		for zx in z:
			if 'l' in zx:
				l = zx[-2]
				break
		if b == 'b1FALSE':
			b = 'b6TRUE'
		return '({0:d}, {1:d})'.format(int(b[1]), int(l))
	else:
		z = v.split('.')
		for zx in z:
			if 'b' in zx:
				b = zx
				break
		if '..' in v:
			l = v.split('..')[1][0]
		if b == 'b1FALSE':
			b = 'b6TRUE'
		return '({0:d}, {1:d})'.format(int(b[1]), int(l))

# ==========================

for label in ['', '_dynamic']:

	## === 0 lags ===

	fig, ax = plt.subplots()

	df_coeffs = pd.read_csv('../results/coeffs_linear-by-interval_subnational_Tmean_0lags{0:s}.csv'.format(label))
	if label == "_dynamic":
		rho = 0 #df_coeffs.set_index(df_coeffs.iloc[:, 0]).loc['dependent_l1', 'coef.model_fixest.']  # contemporaneous effect, not cumulative effect
	else:
		rho = 0
	df_coeffs = df_coeffs.loc[df_coeffs.iloc[:, 0].str.contains('T_mean'), :]
	df_coeffs['b'] = df_coeffs.iloc[:, 0].apply(lambda x: variable2bin(x))
	df_coeffs['b'] = df_coeffs['b'].replace('b1FALSE', 'b6TRUE')
	df_coeffs = df_coeffs.sort_values(by='b', ascending=True)
	df_coeffs['b']= df_coeffs['b'].apply(lambda x: int(x[1]))

	y = df_coeffs['coef.model_fixest.'] / (1 - rho)
	ax.plot(df_coeffs['b'], y, 'bo', label='Contemporaneous effect')
	ax.errorbar(df_coeffs['b'], y, yerr=1.96*df_coeffs['se'], color='b', capsize=4, lw=0., elinewidth=0.5)

	## === 2 lags ===
	## point estimates

	df_coeffs = pd.read_csv('../results/coeffs_linear-by-interval_subnational_Tmean_2lags{0:s}.csv'.format(label))
	if label == "_dynamic":
		rho = df_coeffs.set_index(df_coeffs.iloc[:, 0]).loc['dependent_l1', 'coef.model_fixest.']
	else:
		rho = 0
	df_coeffs = df_coeffs.loc[df_coeffs.iloc[:, 0].str.contains('T_mean'), :]
	df_coeffs['b'] = df_coeffs.iloc[:, 0].apply(lambda x: variable2bin(x))
	df_coeffs['b'] = df_coeffs['b'].replace('b1FALSE', 'b6TRUE')
	df_coeffs = df_coeffs.groupby('b').sum().reset_index()
	df_coeffs = df_coeffs.sort_values(by='b', ascending=True)
	df_coeffs['b']= df_coeffs['b'].apply(lambda x: int(x[1]))

	## se

	df_vcov2 = pd.read_csv('../results/vcov_linear-by-interval_subnational_Tmean_2lags{0:s}.csv'.format(label))
	df_vcov2 = df_vcov2.loc[df_vcov2.iloc[:, 0].str.contains('T_mean'), :]
	df_vcov2s = df_vcov2.loc[:, [c for c in df_vcov2.columns if 'T_mean' in c]]
	df_vcov2 = df_vcov2s.set_index(df_vcov2.iloc[:, 0].values)
	df_vcov2.columns = [variable2binlag(c) for c in df_vcov2.columns]
	df_vcov2.index = [variable2binlag(c) for c in df_vcov2.index]

	nbins = 6
	nlags = 2
	df_se = pd.DataFrame({'b': range(1, nbins+1, 1), 'se_cum': [np.nan] * 6})
	for ibin in range(1, nbins+1, 1):
		marginal_var = 0.
		for lag in range(0, nlags+1, 1):
			var = '({0:d}, {1:d})'.format(int(ibin), int(lag))
			marginal_var += df_vcov2.loc[var, var]
			for other_lag in range(lag+1, nlags+1, 1):
				var_other = '({0:d}, {1:d})'.format(int(ibin), int(other_lag))
				marginal_var += 2. * df_vcov2.loc[var, var_other]
		marginal_se = np.sqrt(marginal_var)
		df_se.loc[df_se['b'] == ibin, 'se_cum'] = marginal_se

	df_coeffs = df_coeffs.merge(df_se, on='b', how='outer')

	y = df_coeffs['coef.model_fixest.'] / (1 - rho)
	ax.plot(df_coeffs['b'] + 0.2, y, 'go', label='Cumulative effect (2 lags)')
	ax.errorbar(df_coeffs['b'] + 0.2, y, yerr=1.96*df_coeffs['se_cum'], color='g', capsize=4, lw=0., elinewidth=0.5)


	## === 5 lags ===
	## point estimates

	df_coeffs = pd.read_csv('../results/coeffs_linear-by-interval_subnational_Tmean_5lags{0:s}.csv'.format(label))
	if label == "_dynamic":
		rho = df_coeffs.set_index(df_coeffs.iloc[:, 0]).loc['dependent_l1', 'coef.model_fixest.']
	else:
		rho = 0
	df_coeffs = df_coeffs.loc[df_coeffs.iloc[:, 0].str.contains('T_mean'), :]
	df_coeffs['b'] = df_coeffs.iloc[:, 0].apply(lambda x: variable2bin(x))
	df_coeffs['b'] = df_coeffs['b'].replace('b1FALSE', 'b6TRUE')
	df_coeffs = df_coeffs.groupby('b').sum().reset_index()
	df_coeffs = df_coeffs.sort_values(by='b', ascending=True)
	df_coeffs['b']= df_coeffs['b'].apply(lambda x: int(x[1]))

	## se

	df_vcov2 = pd.read_csv('../results/vcov_linear-by-interval_subnational_Tmean_5lags{0:s}.csv'.format(label))
	df_vcov2 = df_vcov2.loc[df_vcov2.iloc[:, 0].str.contains('T_mean'), :]
	df_vcov2s = df_vcov2.loc[:, [c for c in df_vcov2.columns if 'T_mean' in c]]
	df_vcov2 = df_vcov2s.set_index(df_vcov2.iloc[:, 0].values)
	df_vcov2.columns = [variable2binlag(c) for c in df_vcov2.columns]
	df_vcov2.index = [variable2binlag(c) for c in df_vcov2.index]

	nbins = 6
	nlags = 5
	df_se = pd.DataFrame({'b': range(1, nbins+1, 1), 'se_cum': [np.nan] * 6})
	for ibin in range(1, nbins+1, 1):
		marginal_var = 0.
		for lag in range(0, nlags+1, 1):
			var = '({0:d}, {1:d})'.format(int(ibin), int(lag))
			marginal_var += df_vcov2.loc[var, var]
			for other_lag in range(lag+1, nlags+1, 1):
				var_other = '({0:d}, {1:d})'.format(int(ibin), int(other_lag))
				marginal_var += 2. * df_vcov2.loc[var, var_other]
		marginal_se = np.sqrt(marginal_var)
		df_se.loc[df_se['b'] == ibin, 'se_cum'] = marginal_se

	df_coeffs = df_coeffs.merge(df_se, on='b', how='outer')

	y = df_coeffs['coef.model_fixest.'] / (1 - rho)
	ax.plot(df_coeffs['b'] + 0.4, y, 'mo', label='Cumulative effect (5 lags)')
	ax.errorbar(df_coeffs['b'] + 0.4, y, yerr=1.96*df_coeffs['se_cum'], color='m', capsize=4, lw=0., elinewidth=0.5)

	ax.set_xlabel('Interval of annual mean temperature (deg C)')
	ax.set_ylabel('(Cumulative) Change in growth rate of GVA pc\n per degree C')
	ax.plot([0.5, 6.5], [0., 0.], 'k-', lw=0.5)
	#ax.set_xlim(-0.06, 0.06)
	ax.set_ylim(-0.09, 0.09)
	ax.set_xticks([1.1, 2.1, 3.1, 4.1, 5.1, 6.1])
	ax.set_xticklabels(['<= 0', '(0, 5]', '(5, 10]', '(10, 15]', '(15, 20]', '> 20'])
	sns.despine(ax=ax, offset=1., right=True, top=True)
	ax.legend()
	if label == "_dynamic":
		ax.set_title("Dynamic specification")
	fig.savefig('../figures/coeffs_intervals_cum_Tmean{0:s}.pdf'.format(label), bbox_inches='tight', dpi=400, transparent=True)
