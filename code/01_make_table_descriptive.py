#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
import os

import numpy as np
import pandas as pd

## ================= some parameters and functions ================= ##

var2name = {\
			'population': 'Population (k)',
			'gdp_pc': 'GDP per capita (k 2015 EUR)',
			'T_mean': 'Annual mean temperature (deg C)',
			'T_DJF': 'Seasonal mean temperature DJF (deg C)',
			'T_MAM': 'Seasonal mean temperature MAM (deg C)',
			'T_JJA': 'Seasonal mean temperature JJA (deg C)',
			'T_SON': 'Seasonal mean temperature SON (deg C)',
			'P_mean': 'Annual total precipitation (m)',
}

def varname_dict(var2name):
	new_dict = {}
	for key in var2name.keys():
		new_dict[key] = var2name[key].split('(')[0].strip()
	return new_dict

def units_dict(var2name):
	new_dict = {}
	for key in var2name.keys():
		new_dict[key] = var2name[key].split('(')[1].split(')')[0].strip()
	return new_dict

## ================= country and sector infos ================= ##

# specify path and file
datapath = "../data"
datafile = "finaldata_subnational.csv"
df = pd.read_csv(os.path.join(datapath, datafile))

## ================= descriptive statistics ================= ##

# descriptive statistics

variables = var2name.keys()
df['gdp_pc'] = df['gdp_pc'] * 1000.
df['population'] = df['population'] / 1000.
df['T_mean'] = df['T_mean'] - 273.15
df['T_DJF'] = df['T_DJF'] - 273.15
df['T_MAM'] = df['T_MAM'] - 273.15
df['T_JJA'] = df['T_JJA'] - 273.15
df['T_SON'] = df['T_SON'] - 273.15
df['P_mean'] = df['P_mean']

df_stats = pd.DataFrame(index=variables)
for var in variables:
	df_red = df.loc[(~pd.isnull(df[var])) & (df[var] < np.inf), :]
	df_stats.loc[var, 'Unit'] = units_dict(var2name)[var]
	df_stats.loc[var, 'Mean'] = '{0:3.2f}'.format(df_red[var].mean())
	df_stats.loc[var, 'Std.'] = '{0:3.2f}'.format(df_red[var].std())
	df_stats.loc[var, 'Min.'] = '{0:3.2f}'.format(df_red[var].min())
	df_stats.loc[var, 'Max.'] = '{0:3.2f}'.format(df_red[var].max())
	df_stats.loc[var, 'No. obs.'] = '{0:3d}'.format(df_red[var].count())

df_stats = df_stats.reset_index().rename(columns={'index': 'Variable'})
df_stats = df_stats.replace(varname_dict(var2name))

tablepath = '../tables'
tablefile = 'table_descriptives.tex'
df_stats.to_latex(buf=os.path.join(tablepath, tablefile), index=False, encoding='utf-8', float_format="%.0f", escape=True, column_format='l'+'r'*(df_stats.shape[1]-1), na_rep='')


