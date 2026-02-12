PY ?= python3
R  ?= Rscript

KEEP1 ?= figure_A03.pdf
KEEP2 ?= histograms_legend_large.pdf

.PHONY: all dirs clean restore run paper

all: clean restore run paper

dirs:
	mkdir -p ../results ../figures ../tables ../paper

clean: dirs
	rm -f ../results/* ../tables/* ../paper/*
	find ../figures -maxdepth 1 -mindepth 1 -type f \
		! -name '$(KEEP1)' \
		! -name '$(KEEP2)' \
		-delete

restore: dirs
	# restore shipped outputs (ignore if intermediate/ is empty/missing)
	[ -d ../intermediate ] && cp -f ../intermediate/* ../results/ 2>/dev/null || true

run: dirs
	$(PY) 01_make_table_descriptive.py
	$(PY) 01_plot_histograms.py
	$(PY) 01_plot_maps.py

	$(R)  02_estimation.R

	$(PY) 03_explained_variation.py
	$(PY) 03_cumulative.py
	$(PY) 03_plot_binned.py
	$(PY) 03_plot_binned_bycountry.py
	$(PY) 03_plot_by_industry.py
	$(PY) 03_plot_map_heterogeneity.py
	$(PY) 03_plot_predictions.py
	# $(PY) 03_projections_degreedays.py

	$(PY) 04_plot_scatter_optimal.py
	$(PY) 04_plot_costs.py

paper: restore dirs
	cp ../figures/predicted_splines_subnational_large_hist.pdf ../paper/figure_01a.pdf
	cp ../figures/predicted_national_EU_gva_hist.pdf ../paper/figure_01b.pdf
	cp ../figures/predicted_national_BHM_all_hist.pdf ../paper/figure_01c.pdf

	cp ../figures/costs_total_bars_CC.pdf ../paper/figure_02a.pdf
	cp ../figures/map_gdp_loss_splines_CC_median-byunit.png ../paper/figure_02b.png
	cp ../figures/map_gdp_loss_byunit_CC_median-byunit.png ../paper/figure_02c.png
	cp ../figures/map_gdp_loss_BHM_CC_median-byunit.png ../paper/figure_02d.png

	cp ../figures/map_heterogeneity_national.png ../paper/figure_03a.png
	cp ../figures/map_heterogeneity_subnational.png ../paper/figure_03b.png
	cp ../figures/explained_variation_between.pdf ../paper/figure_03c.pdf
	cp ../figures/explained_variation_within.pdf ../paper/figure_03d.pdf

	cp ../figures/marginal_bycountry_byindustry_violins.pdf ../paper/figure_04a.pdf
	cp ../figures/marginal_bycountry.pdf ../paper/figure_04b.pdf

	cp ../figures/map_t2m_era-land.png ../paper/figure_A01.png
	cp ../figures/map_gdp_pc.png ../paper/figure_A02.png
	cp ../figures/figure_A03.png ../paper/figure_A03.png
	cp ../figures/map_data.png ../paper/figure_A04.png

	cp ../figures/panel_histograms1.pdf ../paper/figure_A05.pdf
	cp ../figures/panel_histograms2.pdf ../paper/figure_A06.pdf
	cp ../figures/panel_histograms3.pdf ../paper/figure_A07.pdf

	cp ../figures/predicted_splines_subnational.pdf ../paper/figure_B01a.pdf
	cp ../figures/marginal_splines_subnational_lm.pdf ../paper/figure_B01b.pdf

	cp ../figures/predicted_splines_subnational.pdf ../paper/figure_B02a.pdf
	cp ../figures/predicted_splines5_subnational.pdf ../paper/figure_B02b.pdf
	cp ../figures/predicted_quadratic_subnational.pdf ../paper/figure_B02c.pdf 
	cp ../figures/nobs_subnational_bins_1deg_knots.pdf ../paper/figure_B02d.pdf 
	cp ../figures/predicted_subnational_binned_2deg.pdf ../paper/figure_B02e.pdf 
	cp ../figures/predicted_subnational_binned_4deg.pdf ../paper/figure_B02f.pdf 

	cp ../figures/predicted_national_EU_gdp.pdf ../paper/figure_B03a.pdf
	cp ../figures/predicted_national_BHM_matchedsample.pdf ../paper/figure_B03b.pdf

	cp ../figures/predicted_splines_subnational.pdf ../paper/figure_B04a.pdf
	cp ../figures/predicted_splines_subnational_gdp.pdf ../paper/figure_B04b.pdf
	cp ../figures/predicted_splines_subnational_notrends.pdf ../paper/figure_B04c.pdf
	cp ../figures/predicted_splines_subnational_sqtrends.pdf ../paper/figure_B04d.pdf
	cp ../figures/predicted_splines_subnational_balanced.pdf ../paper/figure_B04e.pdf
	cp ../figures/predicted_splines_subnational_dynamic.pdf ../paper/figure_B04f.pdf
	cp ../figures/predicted_splines_subnational_l3.pdf ../paper/figure_B04g.pdf
	cp ../figures/predicted_splines_subnational_l3gdp.pdf ../paper/figure_B04h.pdf

	cp ../figures/predicted_splines_subnational_precipitation-by-unit.pdf ../paper/figure_B05a.pdf
	cp ../figures/predicted_splines_subnational_precipitation.pdf ../paper/figure_B05b.pdf

	cp ../figures/coeffs_surprises.pdf ../paper/figure_B06.pdf

	cp ../figures/cumulative.pdf ../paper/figure_B07a.pdf
	cp ../figures/coeffs_intervals_cum_Tmean.pdf ../paper/figure_B07b.pdf

	cp ../figures/cumulative_dynamic.pdf ../paper/figure_B08a.pdf
	cp ../figures/coeffs_intervals_cum_Tmean_dynamic.pdf ../paper/figure_B08b.pdf

	cp ../figures/costs_total_bars_CC_SI.pdf ../paper/figure_B09a.pdf
	cp ../figures/costs_total_violins_CC_SI.pdf ../paper/figure_B09b.pdf

	cp ../figures/coefficients_model_F4_CZE.pdf ../paper/figure_B10a.pdf
	cp ../figures/coefficients_model_F4_DNK.pdf ../paper/figure_B10b.pdf
	cp ../figures/scatter_t2m_t2moptimal_F4_coeffs.pdf ../paper/figure_B10c.pdf
	cp ../figures/scatter_t2m_t2moptimal_F4_splines.pdf ../paper/figure_B10d.pdf

	cp ../figures/marginal_bycountry_byindustry_violins_dynamic.pdf ../paper/figure_B11a.pdf
	cp ../figures/marginal_bycountry_dynamic.pdf ../paper/figure_B11b.pdf
	
	cp ../figures/marginal_bycountry_DJF.pdf ../paper/figure_B12a.pdf
	cp ../figures/marginal_bycountry_JJA.pdf ../paper/figure_B12b.pdf

	cp ../figures/map_tas_diff_median.png ../paper/figure_B13.png

	cp ../figures/map_tas_diff_FGOALS-g3.png ../paper/figure_B14a.png
	cp ../figures/map_tas_diff_MRI-ESM2-0.png ../paper/figure_B14b.png
	cp ../figures/map_tas_diff_CMCC-CM2-SR5.png ../paper/figure_B14c.png
	cp ../figures/map_tas_diff_CMCC-ESM2.png ../paper/figure_B14d.png
