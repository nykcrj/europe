#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
import os
import copy

import numpy as np
import pandas as pd

import matplotlib.pyplot as plt
import matplotlib as mpl
import seaborn as sns

import statsmodels.formula.api as sm_f
import statsmodels.api as sm

from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA

### ==========================================
"""

Purpose
- Computes “explained variation” decompositions (between vs within) from model outputs
  and produces the corresponding paper panels.

Key inputs
- ../data/finaldata_subnational.csv
- ../results/predicted_linear-by-unit_subnational_*.csv and related heterogeneity outputs (from 02_estimation.R)

Key outputs (written to ../figures/)
- explained_variation_between.pdf (Main paper Figure 3c)
- explained_variation_within.pdf (Main paper Figure 3d)

Notes
- Core regression estimation happens in 02_estimation.R; this script focuses on aggregation/visualization.

"""
### ==========================================
## within countries

df_coeffs = pd.read_csv('../results/coeffs_linear-by-unit_subnational.csv')
df_coeffs = df_coeffs.loc[df_coeffs.iloc[:, 0].str.contains('T_mean'), :]
df_coeffs['UNIT_ID'] = df_coeffs.iloc[:, 0].apply(lambda x: x.split('_')[1].split(':')[0][2:])

df_data = pd.read_csv('../data/finaldata_subnational.csv')
df_data = df_data.loc[df_data['TIME']>= 2010, :]
columns = df_data.select_dtypes(include='number').columns.tolist()
dfg = df_data.groupby('UNIT_ID')[columns].mean()
dfg['iso3'] = df_data.groupby('UNIT_ID')['iso3'].first()

industries = [\
	'a',
	'b-e',
	'f',
	'g-j',
	'k-n',
	'o-u',
]

dfg = dfg.rename(columns=dict(zip(['gva_'+str(i) for i in industries], [('gva_'+str(i)).replace('-', '_') for i in industries])))

industries = [\
	'a',
	'b_e',
	'f',
	'g_j',
	'k_n',
	'o_u',
]

for i in industries:
	dfg['share_'+str(i)] = dfg['gva_'+str(i)] / dfg['gva']
dfg = dfg.loc[:, [c for c in dfg.columns if (('share' in c) or (c in ['UNIT_ID', 'iso3', 'T_mean', 'gdp_pc']))]]

cols = ['share_' +str(i) for i in industries]
indices_missing = dfg.loc[:, cols].isnull().sum(axis=1) > 0.
x = dfg.loc[~indices_missing, cols].values
x = StandardScaler().fit_transform(x) # normalizing the features
pca_func = PCA(n_components=3)
principalComponents = pca_func.fit_transform(x)

dfg.loc[~indices_missing, 'industry_pca1'] = principalComponents[:, 0]
dfg.loc[~indices_missing, 'industry_pca2'] = principalComponents[:, 1]
dfg.loc[~indices_missing, 'industry_pca3'] = principalComponents[:, 2]

pca_func.explained_variance_ratio_

df = df_coeffs.merge(dfg, on='UNIT_ID', how='left')
df = df.rename(columns={'coef.model_fixest.': 'coef'})

### ==========================================

dfz = df.dropna()
formula = 'coef ~ 1 + iso3 + T_mean + gdp_pc + industry_pca1'
res = sm.OLS.from_formula(formula, dfz).fit(missing='drop').get_robustcov_results()
dx = res.summary2(float_format="%.5f").tables[1].iloc[:, [0, 1, 2, 3]]
rsq0 = res.rsquared
sse_full0 = np.sum((res.fittedvalues - dfz['coef'])**2)

dfz = df.dropna()
formula = 'coef ~ 1 + iso3 + gdp_pc + industry_pca1'
res = sm.OLS.from_formula(formula, dfz).fit(missing='drop').get_robustcov_results()
dx = res.summary2(float_format="%.5f").tables[1].iloc[:, [0, 1, 2, 3]]
rsq1b = res.rsquared
sse_reduced1b = np.sum((res.fittedvalues - dfz['coef'])**2)

dfz = df.dropna()
formula = 'coef ~ 1 + iso3 + T_mean + industry_pca1'
res = sm.OLS.from_formula(formula, dfz).fit(missing='drop').get_robustcov_results()
dx = res.summary2(float_format="%.5f").tables[1].iloc[:, [0, 1, 2, 3]]
rsq2b = res.rsquared
sse_reduced2b = np.sum((res.fittedvalues - dfz['coef'])**2)

dfz = df.dropna()
formula = 'coef ~ 1 + iso3 + T_mean + gdp_pc'
res = sm.OLS.from_formula(formula, dfz).fit(missing='drop').get_robustcov_results()
dx = res.summary2(float_format="%.5f").tables[1].iloc[:, [0, 1, 2, 3]]
rsq3b = res.rsquared
sse_reduced3b = np.sum((res.fittedvalues - dfz['coef'])**2)

prsq1b = (sse_reduced1b - sse_full0) / sse_reduced1b
prsq2b = (sse_reduced2b - sse_full0) / sse_reduced2b
prsq3b = (sse_reduced3b - sse_full0) / sse_reduced3b

fig, ax = plt.subplots(figsize=(5,3))
ax.bar(1., height=prsq1b*100, bottom=0., color='b', alpha=1., width=0.6)
ax.bar(2., height=prsq2b*100, bottom=0., color='r', alpha=1., width=0.6)
ax.bar(3., height=prsq3b*100, bottom=0., color='g', alpha=1., width=0.6)
ax.set_xticks(range(1, 4, 1))
ax.set_xticklabels(['Temperature', 'GDP pc', 'Sectoral composition'])
ax.set_ylabel('Explained variation\n(partial R squared * 100)')
sns.despine(ax=ax, offset=1., left=True, top=True, right=False)
ax.yaxis.tick_right()
ax.yaxis.set_label_position("right")
fig.savefig('../figures/explained_variation_within.pdf', bbox_inches='tight', transparent=True)

### ==========================================
## between countries

df_coeffs = pd.read_csv('../results/coeffs_linear-by-country_subnational.csv')
df_coeffs = df_coeffs.loc[df_coeffs.iloc[:, 0].str.contains('T_mean'), :]
df_coeffs['iso3'] = df_coeffs.iloc[:, 0].apply(lambda x: x.split('iso3')[1].split(':')[0])

df_data = pd.read_csv('../data/finaldata_national_EU.csv')
df_data = df_data.loc[df_data['TIME']>= 2010, :]
columns = df_data.select_dtypes(include='number').columns.tolist()
dfg = df_data.groupby('iso3')[columns].mean()

industries = [\
	'a',
	'b-e',
	'f',
	'g-j',
	'k-n',
	'o-u',
]
dfg = dfg.rename(columns=dict(zip(['gva_'+str(i) for i in industries], [('gva_'+str(i)).replace('-', '_') for i in industries])))

industries = [\
	'a',
	'b_e',
	'f',
	'g_j',
	'k_n',
	'o_u',
]

for i in industries:
	dfg['share_'+str(i)] = dfg['gva_'+str(i)] / dfg['gva']
dfg = dfg.loc[:, [c for c in dfg.columns if (('share' in c) or (c in ['UNIT_ID', 'iso3', 'T_mean', 'gdp_pc']))]]

cols = ['share_' +str(i) for i in industries]
indices_missing = dfg.loc[:, cols].isnull().sum(axis=1) > 0.
x = dfg.loc[~indices_missing, cols].values
x = StandardScaler().fit_transform(x) # normalizing the features
pca_func = PCA(n_components=3)
principalComponents = pca_func.fit_transform(x)

dfg.loc[~indices_missing, 'industry_pca1'] = principalComponents[:, 0]
dfg.loc[~indices_missing, 'industry_pca2'] = principalComponents[:, 1]
dfg.loc[~indices_missing, 'industry_pca3'] = principalComponents[:, 2]

pca_func.explained_variance_ratio_

df = df_coeffs.merge(dfg, on='iso3', how='left')
df = df.rename(columns={'coef.model_fixest.': 'coef'})

### ==========================================

dfz = df.dropna()
formula = 'coef ~ 1 + T_mean + gdp_pc + industry_pca1'
res = sm.OLS.from_formula(formula, dfz).fit(missing='drop').get_robustcov_results()
dx = res.summary2(float_format="%.5f").tables[1].iloc[:, [0, 1, 2, 3]]
rsq0 = res.rsquared
sse_full0 = np.sum((res.fittedvalues - dfz['coef'])**2)

dfz = df.dropna()
formula = 'coef ~ 1 + gdp_pc + industry_pca1'
res = sm.OLS.from_formula(formula, dfz).fit(missing='drop').get_robustcov_results()
dx = res.summary2(float_format="%.5f").tables[1].iloc[:, [0, 1, 2, 3]]
rsq1b = res.rsquared
sse_reduced1b = np.sum((res.fittedvalues - dfz['coef'])**2)

dfz = df.dropna()
formula = 'coef ~ 1 + T_mean + industry_pca1'
res = sm.OLS.from_formula(formula, dfz).fit(missing='drop').get_robustcov_results()
dx = res.summary2(float_format="%.5f").tables[1].iloc[:, [0, 1, 2, 3]]
rsq2b = res.rsquared
sse_reduced2b = np.sum((res.fittedvalues - dfz['coef'])**2)

dfz = df.dropna()
formula = 'coef ~ 1 + T_mean + gdp_pc'
res = sm.OLS.from_formula(formula, dfz).fit(missing='drop').get_robustcov_results()
dx = res.summary2(float_format="%.5f").tables[1].iloc[:, [0, 1, 2, 3]]
rsq3b = res.rsquared
sse_reduced3b = np.sum((res.fittedvalues - dfz['coef'])**2)

prsq1b = (sse_reduced1b - sse_full0) / sse_reduced1b
prsq2b = (sse_reduced2b - sse_full0) / sse_reduced2b
prsq3b = (sse_reduced3b - sse_full0) / sse_reduced3b

fig, ax = plt.subplots(figsize=(5,3))
ax.bar(1., height=prsq1b, bottom=0., color='b', alpha=1., width=0.6)
ax.bar(2., height=prsq2b, bottom=0., color='r', alpha=1., width=0.6)
ax.bar(3., height=prsq3b, bottom=0., color='g', alpha=1., width=0.6)
ax.set_xticks(range(1, 4, 1))
ax.set_xticklabels(['Temperature', 'GDP pc', 'Sectoral composition'])
ax.set_ylabel('Explained variation\n(partial R squared)')
sns.despine(ax=ax, offset=1., right=True, top=True)
#plt.xticks(rotation = 30)
fig.savefig('../figures/explained_variation_between.pdf', bbox_inches='tight', transparent=True)
