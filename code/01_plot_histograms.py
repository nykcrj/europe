#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
import os
import copy

import numpy as np
import pandas as pd

import fitz  # PyMuPDF

import statsmodels
import statsmodels.api as sm

import matplotlib.pyplot as plt
import matplotlib as mpl
import seaborn as sns

## ============================================================================================================================

"""
Purpose
- Builds country-level histograms of daily mean temperature (t2m) and assembles multi-panel PDF pages.

Key inputs
- ../data/finaldata_subnational.csv
- ../data/climate_panel_era5land_daily.csv
- ../data/climate_panel_era5land_daily_t2m_alldays.csv (or cached derived file below)
- ../data/climate_panel_era5land_daily_t2m_alldays_extreme10.csv (created if missing)

Key outputs (written to ../figures/)
- histogram_t2m_iso3_<ISO3>.pdf and .png (one per country; intermediate)
- panel_histograms1.pdf (SI Figure A5)
- panel_histograms2.pdf (SI Figure A6)
- panel_histograms3.pdf (SI Figure A7)

Notes
- Panel assembly prepends a legend page expected at:
	../figures_paper/histograms_legend_large.pdf
"""

## ============================================================================================================================

def create_panel_of_figures(pdf_files, rows, columns, size, dpi=200, spacing=0., output_file='panel_output.pdf'):
	fig, axs = plt.subplots(rows, columns, figsize=(columns*size[0], rows*size[1]))
	axs = axs.flatten()  # Flatten the array of axes for easy iteration

	for ax, pdf_file in zip(axs, pdf_files):
		doc = fitz.open(pdf_file)
		page = doc.load_page(0)  # Only the first page
		zoom_x = dpi / 72  # 72 is the default dpi for PDFs in PyMuPDF
		zoom_y = dpi / 72
		mat = fitz.Matrix(zoom_x, zoom_y)
		pix = page.get_pixmap(matrix=mat)  # Render page to an image
		#pix = page.get_pixmap()
		img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, 3)
		ax.imshow(img)
		ax.axis('off')  # Hide axes
		doc.close()

	plt.tight_layout(pad=spacing, h_pad=spacing, w_pad=spacing, rect=[0, 0, 1, 1])
	if output_file.endswith('.pdf'):
		plt.savefig(output_file, format='pdf', dpi=dpi)
	else:
		plt.savefig(output_file, format='png', dpi=dpi)
	plt.close()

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

datapath = '../data'
ifile1 = 'climate_panel_era5land_daily_t2m_alldays_extreme10.csv'
if not os.path.exists(os.path.join(datapath, ifile1)):
	ifile2 = 'climate_panel_era5land_daily_t2m_alldays.csv'
	df3 = pd.read_csv(os.path.join(datapath, ifile2))
	df3 = df3.rename(columns={'unit': 'UNIT_ID', 'year': 'TIME'})
	df3 = df3.loc[df3['UNIT_ID'].isin(df1['UNIT_ID'].unique()), :]
	df3 = df3.loc[df3['day'] <= 364, :]
	df3['T_mean'] = df3.groupby(['UNIT_ID', 'TIME'])['t2m'].transform(lambda x: x.mean())
	dft = df3.groupby(['UNIT_ID', 'TIME']).first().reset_index().groupby('UNIT_ID')['T_mean'].apply(lambda x: highest_n(x, 9))
	df3['warmest10'] = df3['T_mean'] >= df3['UNIT_ID'].apply(lambda x: dft.loc[x])
	dft = df3.groupby(['UNIT_ID', 'TIME']).first().reset_index().groupby('UNIT_ID')['T_mean'].apply(lambda x: lowest_n(x, 9))
	df3['coldest10'] = df3['T_mean'] <= df3['UNIT_ID'].apply(lambda x: dft.loc[x])
	df3 = df3.drop(columns=['T_mean'])
	df3['t2m'] = df3['t2m'] - 273.15
	df3.to_csv(os.path.join(datapath, ifile1), index=False)
else:
	df3 = pd.read_csv(os.path.join(datapath, ifile1))

## ============================================================================================================================

df_countrymeans = pd.DataFrame()

regions = list(df['iso3'].unique())

## =================================================

for region in regions:

	print(region)

	dfr = df.loc[df['iso3'] == region, :]

	nuts3_list = dfr['UNIT_ID'].unique()

	dfr = dfr.loc[dfr['g_gva_pc'].notnull(), :]

	## =================================================

	dfd = df3.loc[df3['UNIT_ID'].isin(nuts3_list), ['UNIT_ID', 'TIME', 't2m', 'coldest10', 'warmest10']]

	## =================================================
	## visualise distribution of daily temperature for a few countries

	dfs = dfd.copy()

	y_coldest = dfs.loc[dfs['coldest10'] == True, 't2m'].values
	y_warmest = dfs.loc[dfs['warmest10'] == True, 't2m'].values
	y_other = dfs.loc[(dfs['coldest10'] == False) & (dfs['warmest10'] == False), 't2m'].values
	bins = np.arange(-40, 40.+1, 1.)

	fig, ax = plt.subplots(figsize=(4, 3))
	ax.hist(y_coldest, bins=bins, density=True, alpha=0.7, histtype='step', color='b', label='Coldest 10 years')
	ax.hist(y_warmest, bins=bins, density=True, alpha=0.7, histtype='step', color='r', label='Warmest 10 years')
	ax.hist(y_other, bins=bins, density=True, alpha=0.7, histtype='step', color='k', label='All other years')
	sns.despine(ax=ax, offset=1., right=True, top=True)
	#ax.annotate(text='{0:s}: {1:s}'.format(region, median_unit), xy=(0.05, 0.99), xycoords='axes fraction', ha='left', va='top')
	ax.annotate(text='{0:s} ({1:.1f} deg. C)'.format(region, dfs['t2m'].mean()), xy=(0.05, 0.99), xycoords='axes fraction', ha='left', va='top')
	ax.set_xlabel('Daily mean temperature (degrees Celsius)')
	ax.set_ylabel('Number of days (share)')
	ax.set_ylim(-0.01, 0.1)
	fig.savefig('../figures/histogram_t2m_{0:s}_{1:s}.pdf'.format('iso3', region), bbox_inches='tight', transparent=True)
	fig.savefig('../figures/histogram_t2m_{0:s}_{1:s}.png'.format('iso3', region), bbox_inches='tight', transparent=True, dpi=500)

	df_countrymeans = pd.concat([df_countrymeans, pd.DataFrame({'T_mean': dfs['t2m'].mean(), 'iso3': region}, index=[0])], axis=0)

## ============================================================================================================================

### multiple countries in one plot

pdf_files = []
for iso in regions[:14]:
	ifile = '../figures/histogram_t2m_iso3_{0:s}.pdf'.format(iso)
	if os.path.exists(ifile):
		pdf_files.append(ifile)
	else:
		print('File not found: ', ifile)
pdf_files = ['../figures/histograms_legend_large.pdf'] + pdf_files
columns = 3  # Specify the number of columns
rows = int(len(pdf_files) / columns) + int(len(pdf_files) % columns)  # Specify the number of rows
create_panel_of_figures(pdf_files, rows, columns, (4,3), dpi=400., spacing=0., output_file='../figures/panel_histograms1.pdf')  # or 'output_panel.png' for PNG output

pdf_files = []
for iso in regions[14:28]:
	ifile = '../figures/histogram_t2m_iso3_{0:s}.pdf'.format(iso)
	if os.path.exists(ifile):
		pdf_files.append(ifile)
	else:
		print('File not found: ', ifile)
pdf_files = ['../figures/histograms_legend_large.pdf'] + pdf_files
columns = 3  # Specify the number of columns
rows = int(len(pdf_files) / columns) + int(len(pdf_files) % columns)  # Specify the number of rows
create_panel_of_figures(pdf_files, rows, columns, (4,3), dpi=400., spacing=0., output_file='../figures/panel_histograms2.pdf')  # or 'output_panel.png' for PNG output

pdf_files = []
for iso in regions[28:]:
	ifile = '../figures/histogram_t2m_iso3_{0:s}.pdf'.format(iso)
	if os.path.exists(ifile):
		pdf_files.append(ifile)
	else:
		print('File not found: ', ifile)
pdf_files = ['../figures/histograms_legend_large.pdf'] + pdf_files
columns = 3  # Specify the number of columns
rows = int(len(pdf_files) / columns) + int(len(pdf_files) % columns)  # Specify the number of rows
create_panel_of_figures(pdf_files, rows, columns, (4,3), dpi=400., spacing=0., output_file='../figures/panel_histograms3.pdf')  # or 'output_panel.png' for PNG output

