# tbl_km shows survival at the requested times and a p-value

    Code
      gtsummary::as_kable(tb)
    Output
      
      
      |**Characteristic** |   **Time 1**   |   **Time 3**   |   **Time 5**   | **Median (95% CI)** | **p-value** |
      |:------------------|:--------------:|:--------------:|:--------------:|:-------------------:|:-----------:|
      |treated            |                |                |                |                     |    0.083    |
      |0                  | 85% (80%, 89%) | 63% (58%, 69%) | 48% (41%, 54%) |   4.7 (3.9, 5.4)    |             |
      |1                  | 92% (88%, 95%) | 70% (64%, 75%) | 52% (45%, 59%) |   5.2 (4.6, 6.0)    |             |

