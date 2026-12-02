# Package index

## Supported DDML Estimators

- [`ddml_plm()`](https://thomaswiemann.com/ddml/dev/reference/ddml_plm.md)
  : Estimator for the Partially Linear Regression Coefficient
- [`ddml_pliv()`](https://thomaswiemann.com/ddml/dev/reference/ddml_pliv.md)
  : Estimator for the Partially Linear IV Coefficient
- [`ddml_fpliv()`](https://thomaswiemann.com/ddml/dev/reference/ddml_fpliv.md)
  : Estimator for the Flexible Partially Linear IV Coefficient
- [`ddml_ate()`](https://thomaswiemann.com/ddml/dev/reference/ddml_ate.md)
  [`ddml_att()`](https://thomaswiemann.com/ddml/dev/reference/ddml_ate.md)
  : Estimator for the Average Treatment Effect
- [`ddml_late()`](https://thomaswiemann.com/ddml/dev/reference/ddml_late.md)
  : Estimator for the Local Average Treatment Effect
- [`ddml_apo()`](https://thomaswiemann.com/ddml/dev/reference/ddml_apo.md)
  : Estimator for the Average Potential Outcome
- [`ddml_policy()`](https://thomaswiemann.com/ddml/dev/reference/ddml_policy.md)
  : Estimator for the Multi-Action Policy Value
- [`ddml_attgt()`](https://thomaswiemann.com/ddml/dev/reference/ddml_attgt.md)
  : Estimator for Group-Time Average Treatment Effects

## Repeated Resampling

- [`ddml_replicate()`](https://thomaswiemann.com/ddml/dev/reference/ddml_replicate.md)
  : Replicate a DDML Estimator Across Multiple Resamples

## Linear Combinations and Aggregation

- [`lincom()`](https://thomaswiemann.com/ddml/dev/reference/lincom.md)
  [`print(`*`<lincom>`*`)`](https://thomaswiemann.com/ddml/dev/reference/lincom.md)
  [`print(`*`<lincom_rep>`*`)`](https://thomaswiemann.com/ddml/dev/reference/lincom.md)
  : Linear Combinations of DDML Coefficients
- [`lincom_weights_did()`](https://thomaswiemann.com/ddml/dev/reference/lincom_weights_did.md)
  : Difference-in-Differences Aggregation Weights for lincom

## Wrappers for Common (Machine) Learners

- [`ols()`](https://thomaswiemann.com/ddml/dev/reference/ols.md)
  [`predict(`*`<ols>`*`)`](https://thomaswiemann.com/ddml/dev/reference/ols.md)
  : Ordinary Least Squares
- [`mdl_glm()`](https://thomaswiemann.com/ddml/dev/reference/mdl_glm.md)
  [`predict(`*`<mdl_glm>`*`)`](https://thomaswiemann.com/ddml/dev/reference/mdl_glm.md)
  : Wrapper for stats::glm()
- [`mdl_glmnet()`](https://thomaswiemann.com/ddml/dev/reference/mdl_glmnet.md)
  [`predict(`*`<mdl_glmnet>`*`)`](https://thomaswiemann.com/ddml/dev/reference/mdl_glmnet.md)
  : Wrapper for glmnet::glmnet()
- [`mdl_ranger()`](https://thomaswiemann.com/ddml/dev/reference/mdl_ranger.md)
  [`predict(`*`<mdl_ranger>`*`)`](https://thomaswiemann.com/ddml/dev/reference/mdl_ranger.md)
  : Wrapper for ranger::ranger()
- [`mdl_xgboost()`](https://thomaswiemann.com/ddml/dev/reference/mdl_xgboost.md)
  [`predict(`*`<mdl_xgboost>`*`)`](https://thomaswiemann.com/ddml/dev/reference/mdl_xgboost.md)
  : Wrapper for xgboost::xgboost()
- [`mdl_bigGlm()`](https://thomaswiemann.com/ddml/dev/reference/mdl_bigGlm.md)
  [`predict(`*`<mdl_bigGlm>`*`)`](https://thomaswiemann.com/ddml/dev/reference/mdl_bigGlm.md)
  : Wrapper for glmnet::bigGlm()

## Utilities

- [`crossval()`](https://thomaswiemann.com/ddml/dev/reference/crossval.md)
  : Cross-Validation for Base Learners
- [`crosspred()`](https://thomaswiemann.com/ddml/dev/reference/crosspred.md)
  : Cross-Fitted Predictions Using Stacking
- [`shortstacking()`](https://thomaswiemann.com/ddml/dev/reference/shortstacking.md)
  : Predictions using Short-Stacking
- [`ensemble()`](https://thomaswiemann.com/ddml/dev/reference/ensemble.md)
  : Stacking Estimator Using Combinations of Base Learners
- [`stack_loss()`](https://thomaswiemann.com/ddml/dev/reference/stack_loss.md)
  [`stack_loss_mse()`](https://thomaswiemann.com/ddml/dev/reference/stack_loss.md)
  : Specify a Stacking Loss
- [`diagnostics()`](https://thomaswiemann.com/ddml/dev/reference/diagnostics.md)
  : Stacking Diagnostics for DDML Estimators

## Dataset

- [`AE98`](https://thomaswiemann.com/ddml/dev/reference/AE98.md) :
  Random Subsample from the Data of Angrist & Evans (1998)
