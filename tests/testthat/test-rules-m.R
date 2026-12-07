test_that("White rule is 100 x share of incomplete rows, bounded", {
  expect_equal(m_rule_white(0.30), 30L)
  expect_equal(m_rule_white(0.01), 5L)
  expect_equal(m_rule_white(0.01, m_min = 1), 1L)
  expect_equal(m_rule_white(0.95, m_max = 50), 50L)
  expect_error(m_rule_white(1.5), "between 0 and 1")
})

test_that("von Hippel rule matches the published formula", {
  # Without the conservative bound: m = 1 + 0.5 * (fmi / cv)^2
  expect_equal(m_rule_von_hippel(0.2, pilot_m = 20, conservative = FALSE), 9L)
  expect_equal(m_rule_von_hippel(0.5, pilot_m = 20, target_cv = 0.05,
                                 conservative = FALSE), 51L)
  # The conservative bound never gives fewer imputations.
  expect_gte(m_rule_von_hippel(0.2, pilot_m = 20),
             m_rule_von_hippel(0.2, pilot_m = 20, conservative = FALSE))
  expect_equal(m_rule_von_hippel(0.9, pilot_m = 5), 100L)
  expect_error(m_rule_von_hippel(0.2, pilot_m = 1), "at least 2")
  expect_error(m_rule_von_hippel(0.2, pilot_m = 20, target_cv = 0), "positive")
})

test_that("fmi_upper widens on the logit scale", {
  u <- fmi_upper(0.2, 20)
  expect_gt(u, 0.2)
  expect_lt(u, 1)
  expect_gt(fmi_upper(0.2, 5), u)
})
