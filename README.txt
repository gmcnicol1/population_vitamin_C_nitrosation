Not all doses are equal: mechanistic phenotyping reveals determinants of vitamin C supplementation response in gastric nitrosation

Gordon R. McNicol, Nandita B. Basu, and Anita T. Layton

This repository contains the MATLAB code used to simulate gastric nitrosation in a virtual population of 10,000 individuals, both in the
absence of vitamin C supplementation and under different supplementation regimens. Code is also provided for the mechanistic phenotype analysis, global sensitivity analysis, and the investigation of physiological, exposure, and biochemical kinetic heterogeneity in supplementation response.

Requirements
------------
The simulations were performed using MATLAB R2019b. The Statistics and Machine Learning Toolbox is required for parameter sampling and statistical analysis. The population simulations use parfor (Parallel Computing Toolbox for parallel execution).

Running the simulations
-----------------------
Place all MATLAB files in the same directory and set this as the current
folder in MATLAB. Run the following in order:

    population_simulation_baseline
    population_simulation_supplementation
    plot_figures_manuscript
    run_heterogeneity_grouped
    plot_grouped_heterogeneity

1. population_simulation_baseline.m

Generates a virtual population of 10,000 individuals and simulates gastric nitrosation in the absence of supplementation. The individual
parameter sets, nitrosation rates, cumulative NOC formation and daily dietary intakes are saved in population_baseline.mat.

2. population_simulation_supplementation.m

Uses the parameter sets stored in population_baseline.mat to simulate supplementation at total daily doses of 0, 1, 2, 3, 4, 5 and 10 mmol. Two dosing regimens are considered: a single dose at 19:30 and three equal doses at 09:00, 13:00 and 19:30. Results are saved separately for each dose and regimen as population_supp_m<dose>_1dose.mat and population_supp_m<dose>_3third.mat, respectively.

3. plot_figures_manuscript.m

Loads the baseline and supplementation results and generates plots of gastric nitrosation dynamics and dose-response behaviour (Figure 2),
single-dose and split-dose supplementation response (Figure 3), mechanistic responder phenotypes (Figure 4) and partial rank correlation
coefficients (Figure 6). The PRCC analysis uses 1,000 bootstrap resamples to calculate 95% confidence intervals. Summary statistics are printed in the MATLAB Command Window. Figures are displayed in MATLAB.

4. run_heterogeneity_grouped.m

Uses the original fully heterogeneous population and the corresponding baseline and 5 mmol supplementation results to construct and simulate four additional virtual populations:
       (i)   physiological parameters varied;
       (ii)  exposure parameters varied;
       (iii) biochemical kinetic parameters varied;
       (iv)  physiological and exposure parameters varied jointly.
For each population, the selected parameters retain their original sampled values, whilst the remaining parameters are fixed at their
reference values. Mass-dependent food and drinking fluxes are retained with the physiological parameters. Each population is simulated without supplementation and with the single-dose and split-dose 5 mmol regimens.

Simulations are performed in batches of 200 individuals and intermediate results are saved so that an interrupted run can be resumed. For the full population size, the outputs are stored in heterogeneity_sweep_n10000:
       grouped_heterogeneity_results.mat
       grouped_heterogeneity_individuals.csv
       grouped_heterogeneity_summary.csv
       grouped_heterogeneity_comparison.fig
       grouped_heterogeneity_comparison.png
The directory also contains the individual population checkpoints. If the model, input population or simulation settings are changed,
remove or archive the old checkpoints before running the sweep again.

5. plot_grouped_heterogeneity.m
Loads grouped_heterogeneity_results.mat from heterogeneity_sweep_n10000 and produces the quantile interval plots in Figure 5. The open circles indicate medians, the thick horizontal lines indicate interquartile ranges and the thin horizontal lines indicate 5th-95th percentile ranges. No simulations are repeated by this script.

The figure is saved in the same directory as the results in MATLAB figure, PNG and vector PDF formats, with the filename stem
grouped_heterogeneity_quantile_latex.

Numerical simulations
---------------------
All simulations are performed over 48 h using ode15s with a mass matrix, relative tolerance of 1e-6 and absolute tolerance of 1e-9. The first 24 h are excluded as a spin-up period. The baseline and supplementation simulations use 100 and 1,000 integration intervals, respectively. Time is expressed in minutes. The main population simulations interpolate the second-day nitrosation rates and cumulative NOC formation onto a common time grid of 300 points. The restricted-heterogeneity simulations retain the daily cumulative NOC formation only.

Reproducing the analysis
------------------------
The original virtual population is sampled randomly. To reproduce results for the same individuals as in the manuscript, retain the original population_baseline.mat and corresponding supplementation output files. A newly sampled population may yield slightly different summary statistics. Running the main simulation functions again will overwrite the corresponding output files in the current directory.

If the original simulation outputs are available, plot_figures_manuscript can be run directly. Similarly, plot_grouped_heterogeneity can be run without repeating the restricted-heterogeneity simulations if the grouped results file is available.

The supplementary analysis of baseline NOC burden and supplementation response is described in the supplementary material; a separate plotting script for this analysis is not included. The model schematic (Figure 1) is not generated by the MATLAB scripts.

Model functions
---------------
nitrate_differential_equations.m - Governing equations for the compartment model of nitrate/nitrite metabolism and gastric nitrosation.
mass_matrix.m                    - Mass matrix for the system of ODEs.
sample_parameters.m              - Sampling of individual parameter sets.
plausibility_check.m             - Parameter screening function (no additional rejection criteria are currently applied).
meals.m                          - Time-dependent food intake.
drinks.m                         - Time-dependent water intake.
tablet_singular.m                - Vitamin C input from a single dose.
tablet_multiple.m                - Vitamin C input from multiple equal doses.

Contact
-------
Gordon R. McNicol (gordon.mcnicol@uwaterloo.ca)