# mi_balance and tbl_balance give one row per covariate

    Code
      gtsummary::as_kable(tb)
    Output
      
      
      |**Covariate**   | **SMD before** | **SMD after** | **Variance ratio after** | **Balanced** |
      |:---------------|:--------------:|:-------------:|:------------------------:|:------------:|
      |age             |     -0.173     |    -0.013     |           0.99           |     Yes      |
      |sex_Male        |     0.012      |    -0.009     |                          |     Yes      |
      |bmi             |     0.014      |     0.010     |           1.16           |     Yes      |
      |diabetes_Yes    |     -0.131     |    -0.008     |                          |     Yes      |
      |stage_I         |     -0.283     |    -0.003     |                          |     Yes      |
      |stage_II        |     -0.154     |     0.002     |                          |     Yes      |
      |stage_III       |     0.293      |    -0.002     |                          |     Yes      |
      |stage_IV        |     0.195      |     0.004     |                          |     Yes      |
      |smoking_Never   |     0.014      |     0.000     |                          |     Yes      |
      |smoking_Former  |     0.105      |     0.001     |                          |     Yes      |
      |smoking_Current |     -0.143     |    -0.001     |                          |     Yes      |
      |egfr            |     0.007      |    -0.004     |           0.95           |     Yes      |
      |crp             |     0.064      |    -0.004     |           0.97           |     Yes      |

