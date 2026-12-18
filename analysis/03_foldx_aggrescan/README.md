# 03_foldx_aggrescan/

The collaborator's analysis: FoldX ddG on the 6N8C tetramer and on the single
chain, AGGRESCAN aggregation propensity, the tensor-product smooths fitted to
nucleation across that plane, and the weighted correlations against polyQ
length.

The two notebooks are the analysis as it was run. Their output is the
`htt_results_medianref/` folder in `data_required/`, which the figure scripts
read directly: the surfaces arrive already fitted and masked, and nothing is
refitted in R.

| Notebook | Dataset |
|---|---|
| `fig_generator_pointmutations.ipynb` | single substitutions — Figure 5 |
| `fig_generator_last4mutations.ipynb` | the four-position NNK library — Figure 6 |
