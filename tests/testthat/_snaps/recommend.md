# plan prints

    Code
      print(plan)
    Message
      
      -- Imputation plan -------------------------------------------------------------
      * m = # (White rule: #% of rows incomplete).
      * maxit = # (heuristic: # when a variable is over #% missing, otherwise #;
        check convergence with `mi_check()`).
      * Predictor matrix: all (# candidate predictors (<= #), so all are used).
      
      -- Methods --
      
      * id (nominal, #% missing): not imputed; identifier; kept in the data, not
        used.
      * x_cont (continuous, #% missing): pmm; continuous; pmm keeps observed
        values, robust to skew.
      * x_bin# (binary, #% missing): pmm; #/# stored as a number; pmm keeps
        values in {#, #}.
      * x_binf (binary, #% missing): logreg; binary factor.
      * x_nom (nominal, #% missing): polyreg; unordered factor, #+ levels.
      * x_ord (ordinal, #% missing): polr; ordered factor, #+ levels.
      * trt (binary, #% missing): not imputed; treatment; complete, used as
        predictor.
      * time (continuous, #% missing): not imputed; follow-up time; not imputed,
        not a predictor.
      * event (binary, #% missing): not imputed; event indicator; complete, used as
        predictor.
      * .nelson_aalen (continuous, #% missing): not imputed; helper: Nelson-Aalen
        cumulative hazard, predictor only.
      * Complete, used as predictors: x_full.
      

