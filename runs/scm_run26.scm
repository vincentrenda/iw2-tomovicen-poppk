model=scm_base26.mod
directory=scm_run26
search_direction=both
gof=ofv
p_forward=0.05
p_backward=0.01
continuous_covariates=BW,AGE,EGFR

[test_relations]
CLR=EGFR,AGE
V=BW
CLM=BW,AGE
VM=BW

[valid_states]
continuous = 1,5
