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

from mpl_toolkits.axes_grid1.inset_locator import inset_axes

## ===================================================================== ##

"""

Purpose
- Plots heterogeneity of temperature effects by industry and country (static + dynamic),
  and produces seasonal variants.

Key inputs (from 02_estimation.R)
- ../results/coeffs_linear-by-country_subnational_<industry>.csv
- ../results/coeffs_linear-by-country_subnational_<industry>_dynamic.csv
- ../results/coeffs_linear-by-country_subnational_<industry>_SEAS.csv

Key outputs (written to ../figures/)
- marginal_bycountry_byindustry_violins.pdf (Main paper Figure 4a)
- marginal_bycountry.pdf (Main paper Figure 4b)
- marginal_bycountry_byindustry_violins_dynamic.pdf (SI Figure B11)
- marginal_bycountry_dynamic.pdf (SI Figure B11)
- marginal_bycountry_DJF.pdf (SI Figure B12)
- marginal_bycountry_JJA.pdf (SI Figure B12)

Notes
- This script visualizes heterogeneous coefficients estimated in 02_estimation.R.

"""
## ===================================================================== ##

for label in ['', '_dynamic']:

	df = pd.read_csv('../data/finaldata_national_EU.csv')
	df = df.loc[~df['iso3'].isin(['GBR']), :] # UK uses a different sectoral disaggregation
	for sector in ['a', 'b-e', 'f', 'g-j', 'k-n', 'o-u']:
		df['share_' + sector] = df['gva_' + sector] / df['gva']
	columns = df.select_dtypes(include='number').columns.tolist()
	dfg = df.loc[df['TIME'] >= 2010, :].groupby('iso3')[columns].mean()
	dfg['share_total'] = 1.

	marginals_all = pd.DataFrame()
	rhos_all = pd.DataFrame()

	industries = ['a', 'b-e', 'f', 'g-j', 'k-n', 'o-u']
	for industry in ['total'] + industries:
		df_marginals = pd.read_csv('../results/coeffs_linear-by-country_subnational_{0:s}{1:s}.csv'.format(industry.replace('-', '.'), label), index_col=0)

		if label == "_dynamic":
			rho = 0 #df_marginals.loc['dependent_l1', 'coef.model_fixest.'] # contemporaneous effect, not cumulative effect
		else:
			rho = 0

		df_marginals.columns = ['marginal', 'marginal_se', 'marginal_p']
		df_marginals['iso'] = df_marginals.apply(lambda x: x.name[4:7], axis=1)
		df_marginals = df_marginals.loc[df_marginals.index.str.contains('T_mean'), :] # drop precipitation
		df_marginals['industry'] = industry
		marginals_all = pd.concat([marginals_all, df_marginals.reset_index()], axis=0, ignore_index=True)
		rhos_all = pd.concat([rhos_all, pd.DataFrame({'industry': [industry], 'rho':[rho]}, index=[0])], axis=0, ignore_index=True)

	marginals_all = marginals_all.loc[~marginals_all['iso'].isin(['GBR']), :]
	marginals_all['share'] = marginals_all.apply(lambda x: dfg.loc[x['iso'], 'share_' + x['industry']], axis=1)
	marginals_all['significant'] = marginals_all['marginal_p'] < 0.05
	marginals_all.loc[~marginals_all['significant'], 'marginal'] = np.nan
	marginals_all['marginal'] = marginals_all['marginal'] * marginals_all['share']

	marginals_all = marginals_all.merge(rhos_all, on='industry', how='outer')
	marginals_all['marginal'] = marginals_all['marginal'] / (1. - marginals_all['rho'])

	cmap = mpl.cm.seismic_r
	norm = mpl.colors.Normalize(vmin=-0.04, vmax=0.04)

	countries = dfg.sort_values(by='T_mean', ascending=True).index.values

	fig, ax = plt.subplots()
	ymax = len(industries) + 1
	for i, industry in enumerate(['total'] + industries):
		ax.annotate(industry.upper(), xy=(-4., ymax - i + 0.5), xycoords='data', annotation_clip=False, va='center', ha='left')
		for c, iso in enumerate(countries):
			value = marginals_all.loc[(marginals_all['iso'] == iso) \
									& (marginals_all['industry'] == industry), 'marginal']
			ax.fill_between([c, c+1], [ymax - i, ymax - i], [ymax - i+1, ymax - i+1], color=cmap(norm(value)))
	ax.set_xticks(np.arange(len(countries)) + 0.5)
	ax.set_xticklabels([])
	ax.set_xticklabels(countries)
	ax.set_xlim(0., len(countries))
	sns.despine(ax=ax, offset=1., right=False, left=False, top=False, bottom=False)
	plt.xticks(rotation = 90)
	ax.set_yticks(np.arange(len(industries) + 2) + 1. - 0.5)
	#ax.set_yticklabels(np.repeat(['total'] + industries, 2)[::-1])
	ax.set_yticklabels([])
	if label == "_dynamic":
		ax.set_title("Dynamic specification")
	fig.savefig('../figures/marginal_bycountry{0:s}.pdf'.format(label), bbox_inches='tight', transparent=True)

## ============================================== ##

seas2title = {\
	'DJF': 'Winter (DJF)',
	'JJA': 'Summer (JJA)',
	'MAM': 'Spring (MAM)',
	'SON': 'Fall (SON)',
}

df_all = pd.DataFrame()

for season in ['DJF', 'JJA', 'MAM', 'SON']:

	df = pd.read_csv('../data/finaldata_national_EU.csv')
	df = df.loc[~df['iso3'].isin(['GBR']), :]
	for sector in ['a', 'b-e', 'f', 'g-j', 'k-n', 'o-u']:
		df['share_' + sector] = df['gva_' + sector] / df['gva']
	columns = df.select_dtypes(include='number').columns.tolist()
	dfg = df.loc[df['TIME'] >= 2010, list(df.select_dtypes(include=['number']).columns) + ['iso3']].groupby('iso3')[columns].mean()
	dfg['share_total'] = 1.

	marginals_all = pd.DataFrame()
	industries = ['a', 'b-e', 'f', 'g-j', 'k-n', 'o-u']
	for industry in ['total'] + industries:
		df_marginals = pd.read_csv('../results/coeffs_linear-by-country_subnational_{0:s}_SEAS.csv'.format(industry.replace('-', '.')), index_col=0)
		df_marginals.columns = ['marginal', 'marginal_se', 'marginal_p']

		df_marginals = df_marginals.loc[df_marginals.apply(lambda x: season in x.name, axis=1), :]

		df_marginals['iso'] = df_marginals.apply(lambda x: x.name[4:7], axis=1)
		df_marginals = df_marginals.loc[~df_marginals['iso'].isin(['GBR']), :]
		df_marginals = df_marginals.iloc[2:, :] # drop precipitation
		df_marginals['industry'] = industry
		marginals_all = pd.concat([marginals_all, df_marginals.reset_index()], axis=0, ignore_index=True)

	marginals_all['share'] = marginals_all.apply(lambda x: dfg.loc[x['iso'], 'share_' + x['industry']], axis=1)
	marginals_all['significant'] = marginals_all['marginal_p'] < 0.05
	marginals_all['marginal'] = marginals_all['marginal'] * marginals_all['share']

	df_all = pd.concat([df_all, marginals_all], axis=0)

	marginals_all['marginal_plot'] = marginals_all['marginal']
	marginals_all.loc[~marginals_all['significant'], 'marginal_plot'] = np.nan

	cmap = mpl.cm.seismic_r
	norm = mpl.colors.Normalize(vmin=-0.04, vmax=0.04)

	countries = dfg.sort_values(by='T_mean', ascending=True).index.values

	fig, ax = plt.subplots()
	ymax = len(industries) + 1
	for i, industry in enumerate(['total'] + industries):
		ax.annotate(industry.upper(), xy=(-4., ymax - i + 0.5), xycoords='data', annotation_clip=False, va='center', ha='left')
		for c, iso in enumerate(countries):
			value = marginals_all.loc[(marginals_all['iso'] == iso) \
									& (marginals_all['industry'] == industry), 'marginal_plot']
			ax.fill_between([c, c+1], [ymax - i, ymax - i], [ymax - i+1, ymax - i+1], color=cmap(norm(value)))
	ax.set_xticks(np.arange(len(countries)) + 0.5)
	ax.set_xticklabels([])
	ax.set_xticklabels(countries)
	ax.set_xlim(0., len(countries))
	sns.despine(ax=ax, offset=1., right=False, left=False, top=False, bottom=False)
	plt.xticks(rotation = 90)
	ax.set_yticks(np.arange(len(industries) + 2) + 1. - 0.5)
	#ax.set_yticklabels(np.repeat(['total'] + industries, 2)[::-1])
	ax.set_yticklabels([])
	ax.set_title(seas2title[season])
	fig.savefig('../figures/marginal_bycountry_{0:s}.pdf'.format(season), bbox_inches='tight', transparent=True)
	fig.savefig('../figures/marginal_bycountry_{0:s}.png'.format(season), bbox_inches='tight', transparent=True)

## ============================================== ##

for label in ['', '_dynamic']:

	df = pd.read_csv('../data/finaldata_national_EU.csv')
	df = df.loc[~df['iso3'].isin(['GBR']), :]
	for sector in ['a', 'b-e', 'f', 'g-j', 'k-n', 'o-u']:
		df['share_' + sector] = df['gva_' + sector] / df['gva']
	columns = df.select_dtypes(include='number').columns.tolist()
	dfg = df.loc[df['TIME'] >= 2010, :].groupby('iso3')[columns].mean()
	dfg['share_total'] = 1.

	marginals_all = pd.DataFrame()
	rhos_all = pd.DataFrame()

	industries = ['a', 'b-e', 'f', 'g-j', 'k-n', 'o-u']
	for industry in ['total'] + industries:
		df_marginals = pd.read_csv('../results/coeffs_linear-by-country_subnational_{0:s}{1:s}.csv'.format(industry.replace('-', '.'), label), index_col=0)

		if label == "_dynamic":
			rho = 0 #df_marginals.loc['dependent_l1', 'coef.model_fixest.'] # contemporaneous effect, not cumulative effect
		else:
			rho = 0

		df_marginals.columns = ['marginal', 'marginal_se', 'marginal_p']
		df_marginals['iso'] = df_marginals.apply(lambda x: x.name[4:7], axis=1)
		df_marginals = df_marginals.loc[~df_marginals['iso'].isin(['GBR']), :]
		df_marginals = df_marginals.loc[df_marginals.index.str.contains('T_mean'), :] # drop precipitation
		df_marginals['industry'] = industry
		marginals_all = pd.concat([marginals_all, df_marginals.reset_index()], axis=0, ignore_index=True)
		rhos_all = pd.concat([rhos_all, pd.DataFrame({'industry': [industry], 'rho':[rho]}, index=[0])], axis=0, ignore_index=True)

	marginals_all['share'] = marginals_all.apply(lambda x: dfg.loc[x['iso'], 'share_' + x['industry']], axis=1)
	marginals_all['significant'] = marginals_all['marginal_p'] < 0.05
	marginals_all.loc[~marginals_all['significant'], 'marginal'] = np.nan
	#marginals_all['marginal'] = marginals_all['marginal'] * marginals_all['share']
	marginals_all['negative'] = marginals_all.groupby('iso')['marginal'].transform(lambda x: x.iloc[0] < 0.)
	marginals_all = marginals_all.loc[marginals_all['marginal'].notnull(), :]

	marginals_all = marginals_all.merge(rhos_all, on='industry', how='outer')
	marginals_all['marginal'] = marginals_all['marginal'] / (1. - marginals_all['rho'])

	colors = ['#000000'] + ['#EE7733', '#33BBEE', '#EE3377', '#009988', '#BBBBBB', '#0077BB'] #https://personal.sron.nl/~pault/#sec:qualitative ,'#CC3311',
	palette =dict(zip(['total'] + industries, colors))

	fig, ax = plt.subplots()
	ymax = (len(industries) + 1) * 2
	sns.boxplot(ax=ax, x="industry", y="marginal", data=marginals_all, showfliers=False, showbox=False, whis=[0., 100.], linewidth=0.5)
	sns.violinplot(ax=ax, x="industry", y="marginal", data=marginals_all, palette=palette, cut=0, linewidth=0.5, inner='box', width=0.8)

	ax.set_xticks(range(0, len(industries) + 1, 1))
	ax.set_xticklabels([c.upper() for c in ['total'] + industries])
	ax.set_xlabel('')
	ax.set_ylabel('Change in growth rate of GVA pc per degree C')
	#ax.legend(handles=legend_elements, loc='upper left')
	ax.set_ylim(-0.32, 0.32)
	sns.despine(ax=ax, offset=1., right=True, top=True)
	ax.plot([-0.3, len(industries) + 0.4], [0., 0.], 'k-', lw=0.5)
	if label == "_dynamic":
		ax.set_title("Dynamic specification")
	fig.savefig('../figures/marginal_bycountry_byindustry_violins{0:s}.pdf'.format(label), bbox_inches='tight', transparent=True)
