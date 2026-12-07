# mi_diagnose prints

    Code
      print(mi_diagnose(make_toy(), id = "id"))
    Message
      
      -- Missing data diagnosis ------------------------------------------------------
      * # rows, # variables.
      * # complete cases; #% of rows have a missing value.
      * #% of cells are missing.
      * # variables with missing values.
      
    Output
       variable       type n_missing pct_missing
         x_cont continuous        #       #%
        x_bin#     binary        #       #%
         x_binf     binary        #       #%
          x_nom    nominal        #       #%
          x_ord    ordinal        #       #%

