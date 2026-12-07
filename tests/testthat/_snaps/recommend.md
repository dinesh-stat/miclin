# plan prints

    Code
      print(plan)
    Message
      
      -- Imputation plan -------------------------------------------------------------
      * m = 54 (White rule: 54.0% of rows incomplete).
      * maxit = 10.
      
      -- Methods --
      
      * id (nominal, 0.0% missing): not imputed; identifier; kept in the data, not
        used.
      * x_cont (continuous, 15.0% missing): pmm; continuous; pmm keeps observed
        values, robust to skew.
      * x_bin01 (binary, 15.0% missing): pmm; 0/1 stored as a number; pmm keeps
        values in {0, 1}.
      * x_binf (binary, 15.0% missing): logreg; binary factor.
      * x_nom (nominal, 15.0% missing): polyreg; unordered factor, 3+ levels.
      * x_ord (ordinal, 15.0% missing): polr; ordered factor, 3+ levels.
      * trt (binary, 0.0% missing): not imputed; treatment; complete, used as
        predictor.
      * time (continuous, 0.0% missing): not imputed; follow-up time; not imputed,
        not a predictor.
      * event (binary, 0.0% missing): not imputed; event indicator; complete, used as
        predictor.
      * .nelson_aalen (continuous, 0.0% missing): not imputed; helper: Nelson-Aalen
        cumulative hazard, predictor only.
      * Complete, used as predictors: x_full.
      

