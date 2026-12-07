# mi_diagnose prints

    Code
      print(mi_diagnose(make_toy(), id = "id"))
    Message
      
      -- Missing data diagnosis ------------------------------------------------------
      * 200 rows, 9 variables.
      * 92 complete cases; 54.0% of rows have a missing value.
      * 8.3% of cells are missing.
      * 5 variables with missing values.
      
    Output
       variable       type n_missing pct_missing
         x_cont continuous        30       15.0%
        x_bin01     binary        30       15.0%
         x_binf     binary        30       15.0%
          x_nom    nominal        30       15.0%
          x_ord    ordinal        30       15.0%

