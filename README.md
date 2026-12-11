# distlearn

Distributional learning: predict the whole probability distribution of a
response from its predictors, not only its mean. Predictions are distribution
objects that work with the [probaverse](https://probaverse.com), so they can
be evaluated, grafted and mixed like any other distribution.

The package grew out of the rain-on-snow flood project at the C2E Lab,
Politecnico di Milano ([C2E-Lab/rainonsnow](https://github.com/C2E-Lab/rainonsnow)),
co-funded by the European Space Agency. It is research software: the
interface may still change.

## Install

```r
# install.packages("remotes")
remotes::install_github("C2E-Lab/distlearn")
```

## A learned distribution per row

```r
library(distlearn)

model <- dl_rqforest(mtcars, yname = "hp", xnames = c("wt", "drat", "gear"))
d <- predict(model)[[1]]                       # a distionary distribution
distionary::eval_quantile(d, at = c(0.1, 0.5, 0.9))
```

Learners, listed by `dl_model_registry()`:

- `dl_rqforest()`: quantile regression forest, any number of predictors.
- `dl_llqr()`: local linear quantile regression, one predictor.

A learned distribution stops where the data stop. `fit_and_graft_gp()` and
`dl_apply_tail()` give it a generalised Pareto tail.

## Joint models that answer the same questions

A joint model describes a response and its drivers as
`f(drivers) × f(response | drivers)`. Two approaches are built in, and both
answer the same generics, so everything downstream works for either:

```r
set.seed(1)
df <- data.frame(rain = rgamma(300, 2))
df$runoff <- df$rain + rexp(300)

dl   <- fit_joint(df, list(type = "dl", conditional = list(type = "llqr")), yname = "runoff", xnames = "rain")
vine <- fit_joint(df, list(type = "vine"), yname = "runoff", xnames = "rain")

newdata <- data.frame(rain = c(1, 4))
joint_cond_survival(dl, at = c(2, 5), newdata = newdata)     # P(runoff > y | rain)
joint_cond_survival(vine, at = c(2, 5), newdata = newdata)
```

| `type` | Response given drivers | Marginal of the response |
|---|---|---|
| `dl` | learned by a distributional learning model | derived: the mixture of the predictions over the observed drivers |
| `vine` | derived from the marginal and pair copulas, with the response at a leaf of the vine | fitted directly |

- **Generics:** `joint_cond_survival()`, `joint_cond_quantile()`, `joint_pit()`,
  `joint_return_level()`, `joint_drivers_density()`.
- **Queries:** `query_event_probability()`, `query_trigger()`,
  `query_likeliest()` over a grid from `query_grid()`.
- **Evaluation:** `eval_calibration()`, `eval_quantile_skill()`,
  `eval_support()`, and `eval_vs_truth()` against a known process such as
  `joint_truth_two_process(two_process_dgp())`.

## Licence

MIT. See `LICENSE.md`.
