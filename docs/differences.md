# Differences from metafor

metafopy follows metafor, and for nearly every function it gives the same numbers, to the digits metafor prints. This page shows
where it does not. Each difference has a short summary, the same call in R and in Python with the output of both, and the reason.
The R code and the Python code of an example do the same thing, so any difference in the two outputs is the difference.

Everything that is too small or too specific for an example here is in the [detailed notes](differences-notes.md), grouped by
topic. [Coming from R](from-r.md) lists the rules of the translation.

The outputs below were captured on 2026-10-21 with R 4.3.3, metafor 5.2-1, emmeans 2.0.4 and lme4 2.0.6, and with metafopy at the
commit of the same day. They are a record of that run, not a promise; the tests in `src/tests` and `bin/metafor-audit.sh` are what
keeps the two in line. The audit's R oracle is pinned to R 4.6.2 and lme4 2.1-0 (`src/audit/data/r-versions.json`); the known
differences of the audit were brought up to that pin on 2026-11-03, and an example here that the pinned R no longer shows has been
removed.

## By design

Differences that follow from Python, not from a gap in the port.

### Names and 0-based indices

R's `.` in a name becomes `_`, and every index counts from 0. The study index `ids` and the position that `which.max` returns
differ by one for that reason; the studies are the same.

*Why:* Python counts from 0 and has no `.` in names. Printed `escalc` frames still number their rows from 1, as R's do.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
res <- rma(yi, vi, data=dat)
res$ids[1:3]
which.max(abs(rstudent(res)$z))
```

```text
[1] 1 2 3
[1] 4
```

</div>
<div markdown>

**Python, metafopy**

```python
import numpy

from metafopy import datasets, escalc, rma, rstudent

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
res = rma('yi', 'vi', data=dat)
print(res.ids[:3])
print(numpy.argmax(numpy.abs(rstudent(res).z)))
```

```text
[0 1 2]
3
```

</div>
</div>

### `C()` names its columns like a plain factor

A factor wrapped in `C()` names its coefficients as the plain factor does: `allocrandom`, not `C(alloc)random`. Writing `factor(alloc)`
names them as R does, and so does plain `alloc`.

*Why:* in metafopy `C()` is formulaic's categorical marker, the way to say that a numeric column is a factor. In R it is the function that
sets a factor's contrasts, and R's name keeps the call.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
names(coef(rma(yi, vi, mods = ~ C(alloc), data=dat)))
names(coef(rma(yi, vi, mods = ~ factor(alloc), data=dat)))
names(coef(rma(yi, vi, mods = ~ alloc, data=dat)))
```

```text
[1] "intrcpt"            "C(alloc)random"     "C(alloc)systematic"
[1] "intrcpt"                 "factor(alloc)random"    
[3] "factor(alloc)systematic"
[1] "intrcpt"         "allocrandom"     "allocsystematic"
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, escalc, rma

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
print(rma('yi', 'vi', mods='~ C(alloc)', data=dat).coef_names)
print(rma('yi', 'vi', mods='~ factor(alloc)', data=dat).coef_names)
print(rma('yi', 'vi', mods='~ alloc', data=dat).coef_names)
```

```text
('intrcpt', 'allocrandom', 'allocsystematic')
('intrcpt', 'factor(alloc)random', 'factor(alloc)systematic')
('intrcpt', 'allocrandom', 'allocsystematic')
```

</div>
</div>

### Fitted models are read-only

`res$field <- value` changes a fit in R and can add a field that does not exist. A fit in metafopy is a frozen dataclass: use
`dataclasses.replace(res, field=value)` for a changed copy. Assigning to it, or adding an attribute, raises
`FrozenInstanceError`.

*Why:* a fit that quietly changes after the fact is a common source of wrong numbers, and R's list-like access is kept for
reading (`res.tau2`, `res.beta`).

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
res <- rma(yi, vi, data=dat)
res$tau2 <- 0
res$tau2
res$zz <- 1
res$zz
```

```text
[1] 0
[1] 1
```

</div>
<div markdown>

**Python, metafopy**

```python
# docs: skip
import dataclasses

from metafopy import datasets, escalc, rma

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
res = rma('yi', 'vi', data=dat)
res2 = dataclasses.replace(res, tau2=0.0)
print(res2.tau2)
res.zz = 1
```

```text
0.0
FrozenInstanceError: cannot assign to field 'zz'
```

</div>
</div>

### summary() returns text

In R, `summary(res)` is the fit itself with another print method. In metafopy it is the printed text, as a `str` that also has
the fields of the fit as attributes (`s.beta`), so printing it and reading from it both work.

*Why:* Python has no print methods dispatched on the class of a value; a `str` subclass gives the same printout without a second
fit class.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
res <- rma(yi, vi, data=dat)
s <- summary(res)
is.character(s)
s$beta
```

```text
[1] FALSE
              [,1]
intrcpt -0.7145323
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, escalc, rma

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
res = rma('yi', 'vi', data=dat)
s = res.summary()
print(isinstance(s, str))
print(s.beta)
```

```text
True
[-0.71453235]
```

</div>
</div>

### Frames from escalc() print like R, selections do not

`escalc()` returns a `pandas.DataFrame` subclass that prints as R's `print.escalc` does: rows numbered from 1, the `digits` of the
effect sizes and variances. Any selection of rows or columns, and pandas operations such as `merge`, give a plain `DataFrame`
that keeps the attributes (`dat.attrs['measure']`) but prints the pandas way: rows from 0 and wide frames abbreviated.

*Why:* pandas builds a new plain frame for every selection, and R's `[.escalc` keeps the class. Print the whole frame
(`print(dat)`) to get R's layout.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
dat[1:3, ]
class(dat)
```

```text
  trial           author year tpos tneg cpos cneg ablat  alloc      yi     vi 
1     1          Aronson 1948    4  119   11  128    44 random -0.8893 0.3256 
2     2 Ferguson & Simes 1949    6  300   29  274    55 random -1.5854 0.1946 
3     3  Rosenthal et al 1960    3  228   11  209    42 random -1.3481 0.4154 

[1] "escalc"     "data.frame"
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, escalc

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
print(dat.iloc[:3])
print(type(dat).__name__, dat.attrs['measure'])
```

```text
   trial            author  year  tpos  ...  ablat   alloc        yi        vi
0      1           Aronson  1948     4  ...     44  random -0.889311  0.325585
1      2  Ferguson & Simes  1949     6  ...     55  random -1.585389  0.194581
2      3   Rosenthal et al  1960     3  ...     42  random -1.348073  0.415368

[3 rows x 11 columns]
EscalcFrame RR
```

</div>
</div>

### digits= where R passes it to print()

R changes the digits of a fit when printing it: `print(res, digits=2)`. A metafopy fit prints with the `digits` it was fitted with, so
pass `digits=` to `rma()`; `predict()`, `cumul()`, `leave1out()` and `influence()` results take a named vector (a dict) as in R,
and `result.with_digits(...)` is the counterpart of `print(result, digits=...)`.

*Why:* Python's `print` takes no arguments. The printed text is the same as R's.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
res <- rma(yi, vi, data=dat)
print(res, digits=2)
print(predict(res), digits=c(pred=1, ci=3))
```

```text
Random-Effects Model (k = 13; tau^2 estimator: REML)

tau^2 (estimated amount of total heterogeneity): 0.31 (SE = 0.17)
tau (square root of estimated tau^2 value):      0.56
I^2 (total heterogeneity / total variability):   92.22%
H^2 (total variability / sampling variability):  12.86

Test for Heterogeneity:
Q(df = 12) = 152.23, p-val < .01

Model Results:

estimate    se   zval  pval  ci.lb  ci.ub      
   -0.71  0.18  -3.97  <.01  -1.07  -0.36  *** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


    pred     se  ci.lb  ci.ub  pi.lb pi.ub 
 -0.7145 0.1798 -1.067 -0.362 -1.867 0.438 
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, escalc, predict, rma

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
res = rma('yi', 'vi', data=dat, digits=2)
print(res)
print(predict(res, digits=4).with_digits({'pred': 1, 'ci': 3}))
```

```text
Random-Effects Model (k = 13; tau^2 estimator: REML)

tau^2 (estimated amount of total heterogeneity): 0.31 (SE = 0.17)
tau (square root of estimated tau^2 value):      0.56
I^2 (total heterogeneity / total variability):   92.22%
H^2 (total variability / sampling variability):  12.86

Test for Heterogeneity:
Q(df = 12) = 152.23, p-val < .01

Model Results:

estimate    se   zval  pval  ci.lb  ci.ub
   -0.71  0.18  -3.97  <.01  -1.07  -0.36  ***

---
Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1


    pred     se  ci.lb  ci.ub  pi.lb pi.ub
 -0.7145 0.1798 -1.067 -0.362 -1.867 0.438
```

</div>
</div>

### update(evaluate=False) returns a Python call

`update(res, method='DL', evaluate=False)` returns the call that would refit the model instead of fitting it, as R's does.
metafopy's call prints in Python syntax, `rma_uni(yi='yi', vi='vi', data=<EscalcFrame>, method='DL')`, where R prints
`rma(yi = yi, vi = vi, data = dat, method = "DL")`.

*Why:* the call is a Python object, and its text is what Python code would run.

### regplot() returns a RegplotResult

metafor has no print method for the object `regplot()` returns invisibly, so R prints it with `print.default`: each element under
`$slab`, `$ids`, `$xi`, ... `$pred`, then its attributes. metafopy returns a `RegplotResult` dataclass with the same elements and the
axes drawn on, and prints it as a dataclass; `to_frame()` gives the elements as a table. `ids` and `order` are 0-based, as every
index in metafopy, where R's are 1-based (checked 2026-11-07, R 4.6.2, metafor 5.2-1).

### reporter() is not ported

`reporter()` writes an R Markdown report of a fit. There is no counterpart: use a Jupyter notebook, which runs the same
metafopy code and keeps its output.

```python
# docs: skip
import metafopy

metafopy.reporter
```

```text
AttributeError: module 'metafopy' has no attribute 'reporter'
```

## Optimiser stop points

metafor maximises some likelihoods with R's `nlminb` (the PORT library) or `optim`. metafopy uses SciPy's optimisers, and ports
R's `optim` BFGS and Nelder-Mead where metafor uses them: `rma_glmm` (`CM.EL`), `selmodel`, location-scale fits with an identity link,
`escalc(measure='RTET')`, `conv_fivenum`'s maximum-likelihood method and the diagnostic-cell solver of `conv_2x2`. PORT is not ported. Where the likelihood has a single clear maximum the two agree
to about 1e-4 relative or better. Where it is flat, or has several maxima, the two stop at different points, and the examples
below are those cases.

### rma_glmm: a variance at the boundary

R's lme4 stops a hair inside the boundary: on `dat.bcg` (`rma_glmm`, `model="UM.FS"`, `method="ML"`, `mods = ~ ablat`, one study dropped for an NA) R's `tau2`
is 1.78e-18 and `print()` shows `tau 0.0000`, where metafopy's estimate is exactly 0 and prints `0` (checked 2026-12-01, lme4 2.1-0).
`test_print_exact[fs_ml_mod_na]` accepts R's `0.0000` for a `tau2` below 1e-10.

### rma_mv with struct GEN stops at another maximum

On `dat.konstantopoulos2011` the REML log-likelihood of `~ year | district` has more than one local maximum. R's `nlminb` stops
at a log-likelihood of -32.20462; metafopy's BFGS follows the ridge to its end and finishes higher, at -31.86847, with `rho` at
the boundary. 

*Why:* different optimiser on the same surface. metafopy's value is the higher likelihood, so it is not the worse fit. For the
`struct='GDIAG'` variant, `control={'tau2_init': [0.01, 0.01]}` starts metafopy at R's point; see the
[notes](differences-notes.md#optimisers-and-flat-likelihoods).

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
res <- rma.mv(yi, vi, random = ~ year | district, struct = "GEN", data = dat.konstantopoulos2011)
c(logLik = logLik(res))
res$tau2
res$rho
```

```text
   logLik 
-32.20462 
[1] 3.486942e+00 1.167101e-06
[1] -0.9997167
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, rma_mv

res = rma_mv('yi', 'vi', random='~ year | district', struct='GEN', data=datasets.load('dat.konstantopoulos2011'))
print(res.logLik())
print(res.tau2)
print(res.rho)
```

```text
'log Lik.' -31.86847 (df=4)
[3.13185214e+03 7.94227943e-04]
[-1.]
```

</div>
</div>

### rma_mv with struct UN and a fixed tau2

With one `tau2` fixed at 0.5 on `dat.berkey1998`, metafopy's default fit (a Cholesky parametrisation) stops at a log-likelihood
of -1.5004, R at -0.8600. Passing `control={'cholesky': False}` reaches R's value.

*Why:* a worse local maximum of metafopy's BFGS than R's `nlminb`. For this reason the refits of `profile()` and of the
profile-likelihood `confint()` of `rma_mv` fits start at the estimates of the full fit and keep the higher log-likelihood.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
V <- vcalc(vi=1, cluster=author, rvars=c(v1i, v2i), data=dat.berkey1998)
res <- rma.mv(yi, V, mods = ~ 0 + outcome, random = ~ outcome | trial, struct = "UN",
              tau2 = c(NA, 0.5), data = dat.berkey1998)
c(logLik = logLik(res))
```

```text
    logLik 
-0.8600248 
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, rma_mv, vcalc

dat = datasets.load('dat.berkey1998')
V = vcalc(vi=1, cluster='author', rvars=['v1i', 'v2i'], data=dat)
res = rma_mv('yi', V, mods='~ 0 + outcome', random='~ outcome | trial', struct='UN', tau2=[None, 0.5], data=dat)
print(res.logLik())
res = rma_mv('yi', V, mods='~ 0 + outcome', random='~ outcome | trial', struct='UN', tau2=[None, 0.5], data=dat, control={'cholesky': False})
print(res.logLik())
```

```text
'log Lik.' -1.500362 (df=4)
'log Lik.' -0.8600248 (df=4)
```

</div>
</div>

### rma_mv with struct SPEXP: the range rho and the Hessian

On `dat.konstantopoulos2011` the REML log-likelihood of `~ year | district` with `struct='SPEXP'` is flat in the range `rho`:
R's `nlminb` stops at 0.0559 and metafopy at 0.0560, with the same log-likelihood (-31.91350753) and `tau2`. With
`optbeta=True` (or `lambda1`, `lambda2`, which imply it) the two stop further apart, at 0.0561 in R and 0.0427 here, where
metafopy's log-likelihood is 3e-9 higher. Both then drop from the Hessian every row whose entries are within `hesstol`
(1.5e-8). R's curvature in `rho` is 8.6e-7, so R keeps the row and its Hessian is 3 x 3. At metafopy's point it is 4e-9, so
metafopy drops the row and its Hessian and `vvc` are 2 x 2.

*Why:* different optimiser on a flat surface. With `rho` fixed at R's value metafopy reaches R's log-likelihood. Accepted by
decision of the operator (checked 2026-11-05, R 4.6.2, metafor 5.2-1).

### rma_mv with three levels: confint() and simulate() in the fifth digit

The fit `rma_mv(yi, vi, mods='~ log(year - 1900 + 1000)', random='~ 1 | district/school')` of `dat.konstantopoulos2011`
agrees with R to about 1e-6 (metafopy's REML log-likelihood is 6e-10 higher). `confint()` finds each limit with the same Brent
root-finder and R's tolerance of 1.2e-4, so the upper limit of `sigma^2.2` stops at 0.0626269 in R and 0.0626080 here; with
`control={'tol': 1e-10}` both give 0.0626101223. `simulate()` carries the coefficients into its draws, which differ by about
6e-7.

*Why:* both stop inside the same tolerance, from estimates that differ in the sixth digit (checked 2026-11-05, R 4.6.2,
metafor 5.2-1).

### Standard errors of a location-scale model on a flat scale

With `link='identity'` the scale slope of this model is near zero, and the Hessian of the log-likelihood is computed by
numerical differences that shrink to rounding error. R gives 0.539892 for the first scale standard error and metafopy 0.539688,
a relative difference of 4e-4; R's own `r=8` and `r=4` Richardson depths already differ from each other by 5e-4.

*Why:* the value is rounding noise in both implementations. metafopy's optimum is also polished on the analytic score (see
[Location-scale fits with link="identity"](#location-scale-fits-with-linkidentity)), so its slope differs slightly from R's, which
moves the standard error; the default depth `hessian_r=4` gives 0.539688 here against R's `r=4` value of 0.539623, and
`control={'hessian_r': 8}` gives the noisy variant.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
res <- rma(yi, vi, scale = ~ ablat, link = "identity", data = dat)
res$se.alpha
```

```text
[1] 0.53989225 0.01556825
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, escalc, rma

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
res = rma('yi', 'vi', scale='~ ablat', link='identity', data=dat)
print(res.se_alpha)
```

```text
[0.53968806 0.01556356]
```

</div>
</div>

### Refits of a location-scale model that R's optimiser leaves short

`confint` and `permutest` refit a location-scale model many times, with one scale coefficient fixed or with permuted rows.
Where the scale likelihood is flat, R's `nlminb` stops some of these refits short, or fails them, and metafopy's optimiser
finishes them. Here the lower bound for the scale intercept refits the model with that coefficient fixed. At R's bound,
-18.7856, R's refit ends at a log-likelihood of -11.58, below the cut-off of -9.75. metafopy's refit reaches -8.01 by moving
the other scale coefficients, so it keeps searching and finds no crossing within its interval, which it shows as `<-44.2512`, the end of
the interval (checked 2026-11-16). In the same way, `permutest` skips a permutation whose
refit R fails ("did not achieve convergence") and draws the next one, while metafopy keeps it, so the later rows are shifted.

*Why:* the refits run on the same likelihood, and metafopy's reach the higher value. A failure or early stop of R's optimiser
is not a property of the model, so metafopy does not reproduce it (checked 2026-11-04, R 4.6.2, metafor 5.2-1).

The fit itself does the same where the scale intercept runs towards `tau2 = 0`. With `mods = ~ ablat + alloc` and
`scale = ~ alloc` on `dat.bcg`, both reach a log-likelihood of -7.0165323, R with the scale intercept at -21.54 and metafopy
at -33.71. At R's point the numerical Hessian still inverts, with standard errors of 44591; at metafopy's it does not, so the
standard errors and the scale test `QS` are `NaN` and the printout leaves out the line "Test of Scale Coefficients". The same
holds for `optbeta=True` on `mods = scale = ~ ablat + year`, where metafopy leaves out the location test (checked
2026-11-04, R 4.6.2, metafor 5.2-1).

`vif(sim=True)` refits the model once per permutation of the data variables, and metafopy draws R's permutations. Where R's
`nlminb` fails a refit, R stores `NA` and metafopy a value (on `mods = scale = ~ ablat + year`, iteration 153 after
`set.seed(1234)`); where a scale refit runs towards a boundary, R's stops with a finite Hessian and metafopy's goes further, to
where its numerical Hessian is `NaN`, so metafopy drops the draw. The proportion of simulated VIFs below the observed one then
counts a draw more or less (0.6984 in R and 0.6965 here on `dat.bangertdrowns2004`; checked 2026-11-05, R 4.6.2, metafor
5.2-1).

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
res <- rma(yi, vi, mods = ~ ablat, scale = ~ alloc, data = dat)
confint(res, alpha = 1)
```

```text
        estimate    ci.lb  ci.ub
alpha.1  -3.0288 -18.7856 0.4381
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import confint, datasets, escalc, rma

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
res = rma('yi', 'vi', mods='~ ablat', scale='~ alloc', data=dat)
print(confint(res, alpha=0))
```

```text
        estimate     ci.lb  ci.ub
alpha.1  -3.0288 <-44.2512 0.4381
```

</div>
</div>

### A location-scale fit restarts at the higher maximum

The log-likelihood of a location-scale model with a log link can have two regular maxima, one with the scale slope near zero and a higher
one with the slope far from it. metafor starts `nlminb` once and stops at whichever it reaches. metafopy fits once, then refits from one
further start per scale slope (that slope moved by `-sign(alpha) * 4 / sd(Z)`, `Z` being the scale model matrix) and keeps the end point
with the higher log-likelihood, when the gain is more than `1e-6` and the end point is a regular maximum (an observed information on the
standardised scale matrix whose smallest eigenvalue is positive and more than `1e-5` of the largest). A ridge end point, where a scale coefficient
runs off to minus infinity, is never taken. The restart runs only when the link is `'log'`, `control={'restarts': True}` (the default),
every scale coefficient is free (no fixed coefficient, so no `profile()` or `confint()` refit of a scale coefficient), `alpha_min` and
`alpha_max` are infinite, `optbeta` is off, no weights are given, and the scale model has a column that is not constant. The identity link
restarts in its own way, described under [Location-scale fits with link="identity"](#location-scale-fits-with-linkidentity). The refits of `permutest()`, `vif(sim=True)` and `profile()` of the location part run through the same fit, so they
restart too.

In `permutest(exact=True)` of `mods = ~ lat`, `scale = ~ lat` on `dat.bcg`, the refit at permutation 433 (below, `perm` is the permuted
`lat` of the location part, and the scale part keeps `lat`) is the example: R stops at a log-likelihood of -12.3321 with a `z` of -2.5047 for `perm`; the higher maximum is at -11.9679 with a
`z` of 1.9024. The exact `permutest` of that model counts 306 hits for `lat` here and 308 without the restart (checked 2026-11-25).

*Why:* the paper defining the model estimates by maximum likelihood, and the higher regular maximum is that estimate; metafor's single
start does not always reach it, and the departure would otherwise move with the optimiser's path. `control={'restarts': False}` gives R's
single start (checked 2026-11-25, R 4.6.2, metafor 5.2-1).

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- data.frame(
  tpos = c(4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27),
  tneg = c(119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493, 16886),
  cpos = c(11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29),
  cneg = c(128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338, 17825),
  lat = c(1, 1, 1, 1, 0, 1, 0, 0, 0, 1, 0, 1, 1),
  perm = c(0, 1, 1, 1, 1, 0, 0, 1, 0, 1, 1, 1, 0))
dat <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat)
res <- rma(yi, vi, mods = ~ perm, scale = ~ lat, method = "ML", data = dat)
c(logLik = logLik(res), z = res$zval[2])
```

```text
    logLik          z 
-12.332065  -2.504695 
```

</div>
<div markdown>

**Python, metafopy**

```python
import pandas

from metafopy import escalc, rma

bcg_perm = pandas.DataFrame(
    {
        'tpos': [4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27],
        'tneg': [119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493, 16886],
        'cpos': [11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29],
        'cneg': [128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338, 17825],
        'lat': [1, 1, 1, 1, 0, 1, 0, 0, 0, 1, 0, 1, 1],
        'perm': [0, 1, 1, 1, 1, 0, 0, 1, 0, 1, 1, 1, 0],
    }
)
bcg_perm = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=bcg_perm)
for control in (None, {'restarts': False}):
    res = rma('yi', 'vi', mods='~ perm', scale='~ lat', method='ML', data=bcg_perm, control=control)
    print(round(res.fit_stats.loc['ll', 'ML'], 4), round(res.zval[1], 4))
```

```text
-11.9679 1.9024
-12.3321 -2.5047
```

</div>
</div>

### Numerical Hessians of selection models and failed refits of rma_mv

Standard errors of selection models come from a numerical Hessian, and R's and metafopy's are computed differently. On the
same maximum they agree to about four digits: `selmodel(type='beta')` of the trim-and-fill fit of `dat.bcg` has the same
log-likelihood (-99.049066667) and `delta` in both, and the standard error of the estimate is 0.06952 in R (with either of
R's optimisers) and 0.06949 here, so its z value and p-value differ in the fourth digit. Where the Hessian is close to
singular, R may fail to invert it where metafopy does not: `profile()` of `selmodel(res, type='stepfun')` refits each grid
point to the same log-likelihood in both, but R reports "Error when trying to invert the Hessian" and gives `NA` intervals,
where metafopy gives values. In the same way, `profile()` of an `rma_mv` fit can fail a refit in R (`ll` is `NA`) that
metafopy completes.

*Why:* a numerical Hessian, or a refit that R's optimiser fails, is not a property of the model, so metafopy keeps the
inverted Hessian and the completed refit (checked 2026-11-04, R 4.6.2, metafor 5.2-1).

### trimfill of a trim-and-fill result: SE of k0

`trimfill()` applied to the result of `trimfill()` ranks the observed and the filled studies by their distance from the pooled
estimate. A filled study is the mirror image of an observed one, so in exact arithmetic the two are the same distance away and
tie. R's estimate comes from its BLAS matrix products and differs from metafopy's in the last bits, so in R the filled member
of each pair is a little closer and ranks first, while here the pair ties exactly and the observed study ranks first. The rank
sum of the `L0` and `Q0` estimators then differs (71 in R, 75 here on `dat.bcg`), and with it the standard error of `k0`:
2.4267 in R and 2.5278 here. `k0` itself (0) and the estimates agree.

*Why:* R's answer depends on which way a rounding error falls, and its BLAS (OpenBLAS) picks its summation kernel by
processor, so no fixed order of operations reproduces it (checked 2026-11-05, R 4.6.2, metafor 5.2-1).

### hettest(): the data compared with itself

`hettest()` computes its bootstrap p-value as the share of statistics that exceed the observed one, and its first sample is the
data itself. Both languages compute that sample's statistic apart from the observed one, so the two equal values differ in the
last bits and the strict `>` counts the data against itself by chance. On the odds ratios of `dat.bcg` with `test='lrt'` and
`set.seed(1234)` every bootstrap statistic agrees to 3e-15, but R's first one is 4 ulp above its observed value and metafopy's 8
ulp below, so the p-value is 0.928 in R and 0.927 here.

*Why:* R's answer depends on which way a rounding error falls (checked 2026-11-05, R 4.6.2, metafor 5.2-1).

### emmeans mvt adjustment: the integrator's draws

The `mvt` adjustment of the emmeans functions integrates the multivariate t (or normal) distribution by randomised quasi-Monte
Carlo, as emmeans does through `mvtnorm`. metafopy seeds SciPy's integrator with a fixed seed (`MVT_SEED` in
`metafopy.methods.emm_adjust`), which cannot reproduce R's `mvtnorm` draw for draw, so adjusted p-values and critical values
agree with R only up to the integrator's error.

*Why:* SciPy's integrator takes a NumPy generator, not R's, so the draws cannot be the same.

### selmodel on a flat likelihood

`selmodel(type='beta')` on `dat.baskerville2012` has `tau2` near zero and a `delta` on its lower bound (both languages warn
about it). The log-likelihood is identical to the printed digits and `tau2` agrees to six digits, but `delta`, which sits on its
lower bound, is 1.000e-05 in R and 1.013e-05 here.

*Why:* R's PORT stops on `rel.tol` of 1e-10 on a flat likelihood, and SciPy's optimiser stops a little elsewhere on the same
plateau.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- dat.baskerville2012
res <- rma(smd, se^2, data = dat)
sel <- selmodel(res, type = "beta", steps = c(0.025, 0.975), control = list(optimizer = "nlminb"))
c(logLik = logLik(sel))
sel$tau2
sel$delta
```

```text
Warning message:
One or more 'delta' estimates are (almost) equal to their lower or upper bound.
Treat results with caution (or consider adjusting 'delta.min' and/or 'delta.max'). 
   logLik 
-1.945572 
[1] 0.05736726
[1] 1.000028e-05 1.741239e+00
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, rma, selmodel

dat = datasets.load('dat.baskerville2012')
res = rma(dat['smd'], dat['se'] ** 2)
sel = selmodel(res, type='beta', steps=[0.025, 0.975], control={'optimizer': 'nlminb'})
print(sel.logLik())
print(sel.tau2)
print(sel.delta)
```

```text
UserWarning: One or more 'delta' estimates are (almost) equal to their lower or upper bound.
Treat results with caution (or consider adjusting 'delta.min' and/or 'delta.max').
'log Lik.' -1.945572 (df=4)
0.057367183357824106
[1.01337247e-05 1.74123884e+00]
```

</div>
</div>

### rma_glmm with UM.FS: z value in the fourth digit

The z value of the pooled log odds ratio is -4.2436 here against -4.2434 in R. The estimate and the log-likelihood agree, and the
standard error differs in the fifth digit.

*Why:* the cause has not been traced. metafopy maximises the exact likelihood and R fits it with lme4 (its own quadrature and
optimiser), and the difference is within the 2e-3 to 1e-1 relative tolerance that the tests allow for mixed-model fits.

With moderators the printed tests differ in the same way. With `mods = ~ alloc`, `~ year` or `~ 0 + alloc`, and with `nAGQ = 3`,
R's `glmer()` stops before it converges ("Model failed to converge with max|grad| = 0.0187", 0.0137, 0.0041 and 0.0050): for
`~ alloc` metafopy's estimates are 4.4e-5 higher on glmer's own Laplace objective, and `QM` is 1.8844 against R's 1.8981. Where
glmer converges (`~ I(ablat^2)`) the two maxima agree to 1e-8, and `QM` still differs (76.2266 against 76.2183), because the
covariance matrix comes from lme4's finite-difference Hessian at estimates that differ in the sixth digit (checked 2026-11-04,
R 4.6.2, metafor 5.2-1, lme4 2.1-0).

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
res <- rma.glmm(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg, model = "UM.FS")
res$zval
res$se
```

```text
[1] -4.243433
[1] 0.1755679
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, rma_glmm

res = rma_glmm(measure='OR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'), model='UM.FS')
print(res.zval)
print(res.se)
```

```text
[-4.24356287]
[0.17556082]
```

</div>
</div>

## rma_glmm back-ends and links

`rma_glmm(control={'package': ...})` takes `'lme4'` (the default), `'GLMMadaptive'` and `'glmmTMB'`, and `link=` takes the links logit, probit, cauchit, cloglog, log, identity and sqrt. The examples fit `dat.bcg` with the intercept-only model.

### GLMMadaptive reproduces R's iterates

metafopy's GLMMadaptive back-end is a step-by-step port of `mixed_fit` (EM stage, then BFGS with R's `parscale` and re-centred nodes), so it agrees with R to 1e-7 here and usually reproduces where R stops short of the maximum.

*Why:* the same algorithm, not just the same objective. The exception is a chaotic BFGS path (`UM.RS` with `mods` on bcg), where a 1e-12 change of the start moves the coefficients by about 1e-2; see the [notes](differences-notes.md#rma_glmm).

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
res <- rma.glmm(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg, measure = "OR", model = "UM.FS", control = list(package = "GLMMadaptive"))
c(beta = coef(res), tau2 = res$tau2)
```

```text
beta.intrcpt         tau2 
  -0.7450203    0.2948830 
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, rma_glmm

res = rma_glmm(ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'), measure='OR', model='UM.FS', control={'package': 'GLMMadaptive'})
print(res.beta, res.tau2)
```

```text
[-0.74502029] 0.29488295031432865
```

</div>
</div>

### glmmTMB agrees to about 1e-5

glmmTMB uses the Laplace approximation (`nAGQ` is ignored, as in R). The estimate agrees to 5e-6 relative and `tau2` to 1e-5.

*Why:* the objective is the same; SciPy and TMB's optimiser stop at slightly different points.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
res <- rma.glmm(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg, measure = "OR", model = "UM.FS", control = list(package = "glmmTMB"))
c(beta = coef(res), tau2 = res$tau2)
```

```text
beta.intrcpt         tau2 
  -0.7450230    0.2955427 
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, rma_glmm

res = rma_glmm(ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'), measure='OR', model='UM.FS', control={'package': 'glmmTMB'})
print(res.beta, res.tau2)
```

```text
[-0.74502565] 0.2955402442108204
```

</div>
</div>

### Fits that fail in R are returned

glmmTMB cannot fit the experimental `RR` model in R ("Cannot fit ML model"). metafopy returns its maximum-likelihood fit with the same "experimental" warning. The same holds for other measures and models that fail in R; their estimates have no R value to be compared with.

*Why:* an error that comes from R's optimiser is not a property of the model, so metafopy does not reproduce it.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
res <- rma.glmm(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg, measure = "RR", model = "UM.FS", control = list(package = "glmmTMB"))
c(beta = coef(res), tau2 = res$tau2)
```

```text
Error in rma.glmm(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg,  : 
  Cannot fit ML model (set 'verbose=TRUE' to obtain further details).
In addition: Warning message:
The use of this 'measure' is experimental - treat results with caution. 
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, rma_glmm

res = rma_glmm(ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'), measure='RR', model='UM.FS', control={'package': 'glmmTMB'})
print(res.beta, res.tau2)
```

```text
UserWarning: The use of this 'measure' is experimental - treat results with caution.
[-0.71381759] 0.27177360791709804
```

</div>
</div>

### Link functions

With `link='probit'` the estimate agrees with R to 3e-5 relative and `tau2` to 6e-6. The cauchit link is only checked with fixed effects, because lme4 reports a convergence warning and a huge random-effect variance there.

*Why:* the same lme4 differences as for the logit link, within the 3e-5 to 1e-2 that the tests allow for mixed fits.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
res <- rma.glmm(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg, measure = "OR", model = "UM.FS", link = "probit")
c(beta = coef(res), tau2 = res$tau2)
```

```text
beta.intrcpt         tau2 
 -0.30394760   0.05784742 
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, rma_glmm

res = rma_glmm(ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'), measure='OR', model='UM.FS', link='probit')
print(res.beta, res.tau2)
```

```text
[-0.30395671] 0.05784773841202242
```

</div>
</div>

## Random numbers

### Seeded draws reproduce R

`conv_fivenum(method='bc', seed=1)` simulates with a port of R's generator, so it gives the same means and SDs as R's
`set.seed(1)`; so does `gosh(seed=)`. The values are identical here; only the row labels differ (0-based, from pandas). Without
`seed`, metafopy draws from the stream of `set_seed`.

*Why:* an analysis that reports simulated numbers can be checked against its R original.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- data.frame(n = c(30, 40), mn = c(1, 2), q1 = c(3, 4), md = c(5, 6), q3 = c(8, 9), mx = c(14, 16))
conv.fivenum(min = mn, q1 = q1, median = md, q3 = q3, max = mx, n = n, data = dat, method = "bc", seed = 1, test = FALSE)
```

```text
   n mn q1 md q3 mx     mean       sd
1 30  1  3  5  8 14 5.832434 3.930443
2 40  2  4  6  9 16 6.905464 4.144375
```

</div>
<div markdown>

**Python, metafopy**

```python
import pandas

from metafopy import conv_fivenum

dat = pandas.DataFrame({'n': [30, 40], 'mn': [1, 2], 'q1': [3, 4], 'md': [5, 6], 'q3': [8, 9], 'mx': [14, 16]})
print(conv_fivenum(min='mn', q1='q1', median='md', q3='q3', max='mx', n='n', data=dat, method='bc', seed=1, test=False))
```

```text
    n  mn  q1  md  q3  mx      mean        sd
0  30   1   3   5   8  14  5.832434  3.930443
1  40   2   4   6   9  16  6.905464  4.144375
```

</div>
</div>

## Stricter than R

Places where metafopy raises an error and R passes on, or the other way round.

### A misspelt control entry raises

R matches the names in `control` against the settings it knows with `pmatch` and ignores the rest, so a typo does nothing. In
metafopy an entry that no function reads raises `ArgumentError`, so the typo is not lost. Entries that another metafor function
reads (`optimizer` for `confint`, for example) are ignored as in R.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
res <- rma(yi, vi, data=dat)
res <- rma(yi, vi, data=dat, control = list(optimzer = "nlminb"))
res$tau2
```

```text
[1] 0.3132433
```

</div>
<div markdown>

**Python, metafopy**

```python
# docs: skip
from metafopy import datasets, escalc, rma

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
res = rma('yi', 'vi', data=dat, control={'optimzer': 'nlminb'})
print(res.tau2)
```

```text
ArgumentError: unknown control argument 'optimzer'
```

</div>
</div>

### Unknown plot arguments raise

The `...` of metafor's plot functions is passed on to base graphics, which ignores (and warns about) what it does not know.
The plot functions of metafopy take explicit keywords, so an unknown one is a `TypeError`.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
res <- rma(yi, vi, data=dat)
pdf(NULL)
forest(res, notaparameter = 1)
cat("no error\n")
```

```text
There were 50 or more warnings (use warnings() to see the first 50)
no error
```

</div>
<div markdown>

**Python, metafopy**

```python
# docs: skip
from metafopy import datasets, escalc, forest, rma

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
res = rma('yi', 'vi', data=dat)
forest(res, notaparameter=1)
```

```text
TypeError: forest() got an unexpected keyword argument 'notaparameter'
```

</div>
</div>

### escalc() with the reserved measure HR

`HR` and `HD` are names that metafor 5.2-1 reserves without computing anything. R fails because `vi` is missing; metafopy
passes `yi` and `vi` or `sei` through when they are given, and otherwise raises `NotSupportedError` with the reason.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
escalc(measure = "HR", ai = c(1, 2), bi = c(3, 4), ci = c(5, 6), di = c(7, 8))
```

```text
Error in escalc(measure = "HR", ai = c(1, 2), bi = c(3, 4), ci = c(5,  : 
  argument "vi" is missing, with no default
```

</div>
<div markdown>

**Python, metafopy**

```python
# docs: skip
from metafopy import escalc

escalc(measure='HR', ai=[1, 2], bi=[3, 4], ci=[5, 6], di=[7, 8])
```

```text
NotSupportedError: measure='HR' is reserved in metafor but not computed there; supply 'yi' and 'vi' or 'sei'.
```

</div>
</div>

### fsn() of a Mantel-Haenszel fit

Both refuse. R fails with an internal error from `inherits(x, "rma") && x$tau2.fix`; metafopy raises
`NotSupportedError` with the message R's other methods use.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
res <- rma.mh(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
fsn(res)
```

```text
Error in inherits(x, "rma") && x$tau2.fix : invalid 'y' type in 'x && y'
```

</div>
<div markdown>

**Python, metafopy**

```python
# docs: skip
from metafopy import datasets, fsn, rma_mh

res = rma_mh(ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
fsn(res)
```

```text
NotSupportedError: Method not available for objects of class "rma.mh".
```

</div>
</div>

### permutest(exact=TRUE) beyond what R can hold

Both refuse. R's exact test holds three arrays of permutation statistics and the matrix of every permutation, so a test with hundreds of
millions of permutations needs tens of gigabytes. R is killed or stops for memory; metafopy counts the same bytes against a fixed 16 GiB on every
platform and raises R's own error at once. Use `exact=False` with a larger `iter` instead.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
permutest(rma(yi, vi, mods = ~ ablat, data = dat), exact = TRUE)
```

```text
Running 389188800 iterations for an exact permutation test.
Error in permutest.rma.uni(res, exact = TRUE) :
  Number of iterations requested too large.
```

R stops with this error only when its memory is limited (`R_MAX_VSIZE=4Gb` here). Without a limit it allocates 14.5 GiB of arrays and is
killed or stops for memory.

</div>
<div markdown>

**Python, metafopy**

```python
# docs: skip
from metafopy import datasets, escalc, permutest, rma_uni

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
res = rma_uni('yi', 'vi', mods='~ ablat', data=dat)
permutest(res, exact=True)
```

```text
InputError: Number of iterations requested too large.
```

</div>
</div>

*Why:* 389188800 permutations need 389188800 x 5 x 8 = 15567552000 bytes of arrays and 389188800 x 13 x 8 = 40475635200 bytes of permutation
matrix, 56043187200 bytes against 16 GiB. Without the matrix in the count metafopy would run for days where R could never confirm the result;
the decision to count it was answered on 2026-11-18 (D1 of `agents/reviews/order-todo-items-1-5-specs.md`, `agents/specs/permutest-exact-limit/spec.md`).
Checked on 2026-11-18 with R 4.6.2 and metafor 5.2-1. The same holds for the location-scale `ls_bcg` model of the audit.

### vcov(type="resid") under na.fail

With `options(na.action="na.fail")` R stops with the internal error "object 'out' not found" when the fit has studies with missing
values. metafopy raises `InputError` that names the problem.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
dat$ablat[2] <- NA
res <- rma(yi, vi, mods = ~ ablat, data=dat)
options(na.action = "na.fail")
vcov(res, type = "resid")
```

```text
Warning message:
1 study with NAs omitted from model fitting. 
Error in vcov.rma(res, type = "resid") : object 'out' not found
```

</div>
<div markdown>

**Python, metafopy**

```python
# docs: skip
from metafopy import datasets, escalc, rma, vcov

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
dat.loc[1, 'ablat'] = float('nan')
res = rma('yi', 'vi', mods='~ ablat', data=dat)
vcov(res, type='resid', na_action='fail')
```

```text
UserWarning: 1 study with NAs omitted from model fitting.
InputError: vcov(type='resid') cannot be used with na_action='fail'.
```

</div>
</div>

### predict() of a fit with missing moderator values

R keeps `pi.se` (and `pi.ddf`) at one value per study of the data (13 here) even though the predictions drop the study with a
missing moderator (12). metafopy returns them for the rows it returns, so every field has the same length.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
dat$ablat[2] <- NA
res <- rma(yi, vi, mods = ~ ablat, data=dat)
pred <- predict(res)
length(pred$pred)
length(pred$pi.se)
```

```text
Warning message:
1 study with NAs omitted from model fitting. 
[1] 12
[1] 13
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, escalc, predict, rma

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
dat.loc[1, 'ablat'] = float('nan')
res = rma('yi', 'vi', mods='~ ablat', data=dat)
pred = predict(res)
print(len(pred.pred))
print(len(pred.pi_se))
```

```text
UserWarning: 1 study with NAs omitted from model fitting.
12
12
```

</div>
</div>

## metafopy gives a value where R does not

### emmprep() of an rma_mh fit

R's `emmprep` gives an estimate of 0 with standard error 0 for `rma_mh` (and `rma_peto`) fits, and fails for `selmodel` fits.
metafopy computes the estimated marginal mean from the fit.

*Why:* R's result is a placeholder, not an estimate (the pooled log risk ratio of these data is -0.47). A port that reproduced
zeros would give a misleading answer.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
library(emmeans)
res <- rma.mh(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
emmeans(emmprep(res), ~ 1)
```

```text
 1       emmean SE  df asymp.LCL asymp.UCL
 overall      0  0 Inf         0         0

Results are given on the log (not the response) scale. 
Confidence level used: 0.95 
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, emmeans, emmprep, rma_mh

res = rma_mh(ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
print(emmeans(emmprep(res), '~ 1'))
```

```text
 1       emmean    SE  df asymp.LCL asymp.UCL
 overall -0.473 0.041 Inf    -0.554    -0.393

Results are given on the log (not the response) scale. 
Confidence level used: 0.95 
```

</div>
</div>

### fmtx(drop0ifint=TRUE)

R drops trailing zeros only when `digits` is an integer (`2L`); a double `2` does not. Python has no `2` against `2L`, so
metafopy always drops them.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
fmtx(c(1, 2.5, 3.25), digits = 2, drop0ifint = TRUE)
fmtx(c(1, 2.5, 3.25), digits = 2L, drop0ifint = TRUE)
```

```text
[1] 1.00 2.50 3.25
[1]    1  2.5 3.25
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import fmtx

print(fmtx([1, 2.5, 3.25], digits=2, drop0ifint=True))
```

```text
[1]    1  2.5 3.25
```

</div>
</div>

### ranef() of an rma_mv fit with transf=transf_ilogit

R's `ranef.rma.mv` applies `transf` to each data frame of predicted random effects at once. `exp` accepts a data frame, but
`plogis`, which `transf.ilogit` calls, does not, so R stops with "Non-numeric argument to mathematical function". metafopy
applies the function to the values and gives what R gives for an element-wise function such as `function(x) 1/(1+exp(-x))`
(0.4526, 0.4788, 0.5351 for the first schools of `dat.konstantopoulos2011`; checked 2026-11-05, R 4.6.2, metafor 5.2-1).

### leave1out() under options(na.action = "na.fail")

R's `leave1out` methods for `rma.uni`, `rma.mh` and `rma.peto` fits name the left-out study (`slab`) only when `na.action` is
`"na.omit"`, `"na.exclude"` or `"na.pass"`. Under `"na.fail"` the result has no `slab`, and printing it stops in `print.list.rma`
with "argument must be coercible to non-negative integer". The values are the same; metafopy names each row as under `"na.omit"`
(`-1`, `-2`, ... for `dat.bcg`) and prints the table (checked 2026-11-06, R 4.6.2, metafor 5.2-1).

### A location-scale fit whose start lies on an alpha_max bound

With `alpha_min` and `alpha_max` set, R clips the starting values of the scale coefficients onto the box and then maps them
through a logistic function, which sends a start lying on a bound to infinity. In the example below the start of the intercept
lands on `alpha_max = 0`, and R stops with "Optimizer (nlminb) did not achieve convergence". metafopy keeps a clipped start
1e-4 of the box's width inside each bound (`BOX_START_MARGIN` in `metafopy.models.rma_ls_fit`) and returns the maximum inside the box,
alpha (-4.9575, 0.0386) with log-likelihood -7.5393; a start already further inside is unchanged.

*Why:* the box does not bind here (the unconstrained maximum lies inside it), so the maximum is the answer the model defines
(Viechtbauer and Lopez-Lopez 2022, equation 7, maximised within `alpha_min` and `alpha_max`); before this change metafopy stopped at
alpha (0, -0.0796), log-likelihood -8.6762, with only a warning that coefficients are near their bound. Chosen by the user on
2026-11-20 (decision D1 in `agents/specs/correctness-ls-extensions/mismatches.md`), checked by the correctness case
`ls.alpha.bounds.ML.bcg.wide`; checked 2026-11-20, R 4.6.2, metafor 5.2-1.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
rma(yi, vi, data = dat, mods = ~ ablat, scale = ~ ablat, method = "ML",
    control = list(alpha.min = c(-10, -1.2), alpha.max = c(0, 1.2)))
```

```text
Error: Optimizer (nlminb) did not achieve convergence (convergence = 1).
```

</div>
<div markdown>

**Python, metafopy**

```python
import numpy
from metafopy import datasets, escalc, rma

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
res = rma(yi='yi', vi='vi', data=dat, mods='~ ablat', scale='~ ablat', method='ML', control={'alpha_min': [-10, -1.2], 'alpha_max': [0, 1.2]})
print(numpy.round(res.alpha.ravel(), 4), round(float(res.logLik()), 4))
```

```text
[-4.9575  0.0386] -7.5393
```

</div>
</div>

## R's quirks copied on purpose

### blup() of a cluster-robust fit recycles quantiles

For a `robust(..., club_sandwich=True)` fit, R computes the prediction interval of study i with the quantile of coefficient
`i` (modulo the number of coefficients), and warns that the lengths do not match. This is probably a bug in R. metafopy follows
it on purpose, gives the same warning, and the two print the same intervals (study 1: -2.4384 to 0.4335; the normal quantile
would give -1.5480 to -0.4570).

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
res <- rma(yi, vi, mods = ~ ablat, data=dat)
rr <- robust(res, cluster=alloc, clubSandwich=TRUE)
head(blup(rr), 2)
```

```text
     pred     se   pi.lb  pi.ub 
1 -1.0025 0.2783 -2.4384 0.4335 
2 -1.4157 0.2747 -3.0415 0.2101 

Warning messages:
1: In crit * se :
  longer object length is not a multiple of shorter object length
2: In crit * se :
  longer object length is not a multiple of shorter object length
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import blup, datasets, escalc, rma, robust

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
res = rma('yi', 'vi', mods='~ ablat', data=dat)
rr = robust(res, cluster=dat['alloc'], club_sandwich=True)
print(blup(rr)[:2])
```

```text
UserWarning: longer object length is not a multiple of shorter object length

1 -1.0025 0.2783 -2.4384 0.4335
2 -1.4157 0.2747 -3.0415 0.2101
```

</div>
</div>

### Diagnostics refuse robust fits, as R does

`rstandard`, `rstudent`, `dfbetas`, `influence`, `leave1out`, `cumul`, `permutest` and a few more refuse a `robust()` fit, with
the same message as R. `simulate()`, `cooks_distance()` and `hatvalues()` still work, as in R.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
res <- rma(yi, vi, data=dat)
rr <- robust(res, cluster=dat$alloc)
rstandard(rr)
```

```text
Error: Method not available for objects of class "robust.rma".
```

</div>
<div markdown>

**Python, metafopy**

```python
# docs: skip
from metafopy import datasets, escalc, rma, robust, rstandard

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
res = rma('yi', 'vi', data=dat)
rr = robust(res, cluster=dat['alloc'])
rstandard(rr)
```

```text
NotSupportedError: Method not available for objects of class "robust.rma".
```

</div>
</div>

## Where metafor departs from its reference

metafopy follows the publication that defines a method where metafor departs from it, after the user has confirmed each case.
The correctness case that checks the method against the publication is named under each difference.

### confint(type="ht") of a fit other than DL

The Higgins and Thompson interval of `confint()` is centred on `H` from `Q`, with `H^2 = Q / (k - 1)`, for every estimator of
`tau2`. metafor centres it on `log(H2)` of the fit, and the fit's `H2` equals `Q / (k - 1)` only for `DL`, so for `REML`, `ML`,
`PM` and the other estimators the bounds differ. The estimate column (the fit's `tau2`, `tau`, `I2` and `H2`) is the same in both.
On the `REML` fit of `dat.bcg` log risk ratios metafopy gives the `tau^2` bounds 0.1997 to 0.4704, the same for every estimator,
and metafor 0.2027 to 0.4770. The correctness case is `confint.ht.reml.bcg.none`.

*Why:* Higgins and Thompson (2002, section 4.1.1 and Appendix, method III) and Borenstein et al. (2009, equations 16.14 to 16.19)
build the interval on `ln H` with `H^2 = Q / (k - 1)`, so it depends on `Q` and `k` only. A bound that moves with the estimator
of `tau2` is not the published interval (checked 2026-11-14, R 4.6.2, metafor 5.2-1).

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
res <- rma(yi, vi, data=dat)
confint(res, type="HT")
```

```text
       estimate   ci.lb   ci.ub 
tau^2    0.3132  0.2027  0.4770 
tau      0.5597  0.4503  0.6907 
I^2(%)  92.2214 88.4706 94.7520 
H^2     12.8558  8.6735 19.0547 
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import confint, datasets, escalc, rma

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
res = rma('yi', 'vi', data=dat)
print(confint(res, type='ht'))
```

```text
       estimate   ci.lb   ci.ub
tau^2    0.3132  0.1997  0.4704
tau      0.5597  0.4469  0.6858
I^2(%)  92.2214 88.3164 94.6818
H^2     12.8558  8.5590 18.8032
```

</div>
</div>

### QE and tau2 of a model without an intercept

`QE` is Cochran's `Q = y' P y = sum w (y - X b)^2` for every design. metafor centres `yi` once (`ymci` in `rma.uni`) and computes `QE`
and the estimators of `tau2` (moment, `ML`, `REML`, `EB`, `PM`, `MP`, `PMM`) from the centred values. That changes nothing when the columns of
`X` span the constant (an intercept, or a full set of dummy columns), but when they do not, as with `~ x - 1`, metafor's `QE` is smaller and
its `tau2` is smaller too. On `dat.bangertdrowns2004` (rows with `ni` and `yi`) with `~ I(ni/100) - 1`, metafopy gives `QE` 135.998 and the `DL`
`tau2` 0.07008, and metafor 95.742 and 0.03838; the `REML` `tau2` is 0.09303 in metafopy and 0.03876 in metafor. The correctness cases
are the no-intercept cases of `QE` and `tau2` in `src/tests/correctness/cases`.

*Why:* Cochran (1954) defines `Q` as the weighted sum of squared residuals, and the residuals of a model without a constant are not those of
the centred data. The likelihoods of `ML`, `REML` and `EB` are likewise functions of `y' P y` (checked 2026-11-14, R 4.6.2, metafor 5.2-1).

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- dat.bangertdrowns2004[!is.na(dat.bangertdrowns2004$ni), ]
res <- rma(yi, vi, mods = ~ I(ni/100) - 1, data = dat, method = "DL")
c(QE = res$QE, tau2 = res$tau2)
```

```text
      QE     tau2
95.74239  0.03838
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, rma

dat = datasets.load('dat.bangertdrowns2004')
dat = dat.dropna(subset=['ni', 'yi'])
res = rma('yi', 'vi', mods='~ I(ni/100) - 1', data=dat, method='DL')
print(res.QE, res.tau2)
```

```text
135.99842 0.07008
```

</div>
</div>

The difference reaches `vif(res, reestimate=True, intercept=True)` of an `rma_uni` fit: each refit uses only the columns of one coefficient set,
without an intercept, so its `tau2` and the variance-covariance matrix differ from metafor's. On `dat.bcg` with `~ ablat + year`, the
re-estimated VIFs of `ablat` and `year` are 10.209 and 25681.9 in metafopy and 4.2266 and 25834.4 in metafor; the `tau2` of the `ablat`-only
refit is 0.08645, the minimum of the `REML` likelihood (checked 2026-11-15 with a separate scalar minimiser), against about 0.3 implied by metafor's
value. The VIF of the intercept does not refit and agrees.

### fsn(): Fisher pooling and the General type

The fail-safe N of Rosenthal's type with `pool='fisher'` and of the General type is the least integer N whose criterion holds: the Fisher
statistic reaches its critical value, or the p-value of the refit with N added studies reaches `alpha` (with a `target`, the estimate falls
to it). metafor treats N as a real number over what is a step function of N, finds a root with `uniroot` and rounds it up, so its result can
be one above the least integer (General: 26 against 25 on `dat.bcg` with a default fit) or one below it (Fisher: 47 against 48 below). With
`maxint = 100` on that fit, metafor's search ends at the upper end of the interval and returns 100 with `ub.sign` `>`, where metafopy
returns 25. The other types (Stouffer, Orwin, Rosenberg, Binomial) compute N in closed form and agree. The correctness
cases are `bias.fsn.egger2001.rosenthal.fisher` and `bias.fsn.egger2001.general.target`.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure="RR", ai=ai, n1i=n1i, ci=ci, n2i=n2i,
              data=dat.egger2001[-c(8,16),], add=1/2, to="all")
fsn(yi, vi, data=dat, pool="fisher")
```

```text
Fail-safe N Calculation Using the Rosenthal Approach

Observed Significance Level: <.0001
Target Significance Level:   0.05

Fail-safe N: 47
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, escalc, fsn

dat = datasets.load('dat.egger2001').drop(index=[7, 15])
dat = escalc(measure='RR', ai='ai', n1i='n1i', ci='ci', n2i='n2i', data=dat, add=0.5, to='all')
print(fsn('yi', 'vi', data=dat, pool='fisher'))
```

```text
Fail-safe N Calculation Using the Rosenthal Approach

Observed Significance Level: <.0001
Target Significance Level:   0.05

Fail-safe N: 48
```

</div>
</div>

*Why:* Becker (2005) and Viechtbauer (2024) count added studies, so N is an integer and the criterion is a step function of it, for which
the answer is the least integer that satisfies it (checked 2026-11-15, R 4.6.2, metafor 5.2-1).

### selmodel(type="truncest"): the truncation point

With the truncation point free, the likelihood of `type="truncest"` is a step function of the cut: a study counts as selected only when its
effect lies above the cut, so the likelihood jumps at each observed effect. metafor's optimiser starts from the observed effects and stops at a
local maximum inside one stretch between two observed effects. metafopy runs that fit first, then refits inside every stretch that meets
`delta.min[1]` and `delta.max[1]` and keeps the fit with the highest log-likelihood, so its log-likelihood is never lower than metafor's. On the
`ML` fit of `dat.bangertdrowns2004` the best stretch lies below the effect 0.49, and the likelihood keeps rising towards it: there is no
maximum, only a supremum at the observed effect. metafopy then reports the cut a step of 1e-8 inside the stretch and warns that the truncation
point sits at an observed effect; the cut is left out of the Hessian, so its standard error, z value, p-value and interval are `NA`. A fixed
truncation point (`delta=[nan, c]`) runs no search. The correctness case is `selmodel.truncest.bangertdrowns2004`.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
res <- rma(yi, vi, data=dat.bangertdrowns2004, method="ML")
selmodel(res, type="truncest")
```

```text
Random-Effects Model (k = 48; tau^2 estimator: ML)

tau^2 (estimated amount of total heterogeneity): 0.0542 (SE = 0.0256)
tau (square root of estimated tau^2 value):      0.2328

Test for Heterogeneity:
LRT(df = 1) = 0.0000, p-val = 1.0000

Model Results:

estimate      se    zval    pval   ci.lb   ci.ub     
  0.2649  0.0873  3.0352  0.0024  0.0938  0.4360  ** 

Test for Selection Model Parameters:
LRT(df = 1) = 0.9426, p-val = 0.3316

Selection Model Results:

         estimate      se      zval    pval   ci.lb   ci.ub      
delta.1    1.4223  0.7402    0.5705  0.5684  0.0000  2.8731      
delta.2    0.2707  0.0013  201.6020  <.0001  0.2681  0.2734  *** 
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, rma, selmodel

dat = datasets.load('dat.bangertdrowns2004')
res = rma('yi', 'vi', data=dat, method='ML')
print(selmodel(res, type='truncest'))
```

```text
Random-Effects Model (k = 48; tau^2 estimator: ML)

tau^2 (estimated amount of total heterogeneity): 0.0097 (SE = 0.0081)
tau (square root of estimated tau^2 value):      0.0983

Test for Heterogeneity:
LRT(df = 1) = 2.4316, p-val = 0.1189

Model Results:

estimate      se    zval    pval   ci.lb   ci.ub
  0.0961  0.0360  2.6660  0.0077  0.0255  0.1668  **

Test for Selection Model Parameters:
LRT(df = 1) = 15.2206, p-val < .0001

Selection Model Results:

         estimate      se      zval    pval   ci.lb   ci.ub
delta.1    0.1275  0.0600  -14.5376  <.0001  0.0098  0.2451  ***
delta.2    0.4900      NA        NA      NA      NA      NA
```

The call also warns: "The truncation point sits at an observed effect: the likelihood has no maximum there, only a supremum approached from
inside the stretch (the estimate is 0.48999999, a step of 1e-08 inside). Treat results with caution."

</div>
</div>

*Why:* the maximum-likelihood estimate of the truncation point is the cut with the highest likelihood over all cuts, and a local maximum inside
one stretch is not it: the log-likelihood is -10.652 in metafopy against -17.791 in metafor on these data (checked 2026-11-15, R 4.6.2,
metafor 5.2-1). metafopy follows the maximum over all stretches (decided 2026-11-15).

### rma_glmm with CM.EL: standard errors and QE_Wld

The exact conditional model (`measure="OR"`, `model="CM.EL"`) gives standard errors, `vb`, `se_tau2`, the `tau2` interval and `QE_Wld` that differ
from R's in the third digit or more: the standard error is 0.09955789 on the Collins data where R gives 0.09946104, and `QE_Wld` of `dat.bcg` with
`method="FE"` is 163.0895 where Homebrew's R 4.6.2 with OpenBLAS gave 268.5990 (2026-11-14; the fixtures' R gives `NA`, below). Coefficients, `tau2` and log-likelihoods are the same as R's.

*Why:* metafopy reports the analytic information of the exact likelihood (van Houwelingen et al. 1993): the sum over studies of the variance of
the cell count under the non-central hypergeometric distribution, or, for `method='ML'`, the exact Hessian from each study's posterior moments. R takes a
numDeriv Hessian with Richardson extrapolation over 16 halvings (`r = 16`) of an objective that is itself noisy (`integrate()` with `rel.tol` 1.2e-4 and the
truncation of BiasedUrn), so R's value moves in the third digit under tiny shifts and cannot be matched. The analytic value agrees with a central
second difference of the exact log-likelihood to 1e-7. The correctness cases `glmm.fit.or.cm.el.{fe,ml}.*.se` and
`glmm.heterogeneity.qe-wld.cm.el.fe.bcg` check it against the analytic value.

R's numerical Hessian of the saturated model can also fail outright: it is singular to roundoff, so whether R can invert it depends on the BLAS R
is linked to. Under the pinned R 4.6.2 with R's reference BLAS (checked 2026-12-02), R warns "Cannot invert the Hessian for the saturated model" and
gives `QE_Wld` and its p-value as `NA` for `dat.bcg` with `model = "CM.EL"` and no moderators (`method = "FE"` and `"ML"`, and the probit link with
`"FE"`), where metafopy gives 163.0895 for `"FE"`. With `mods = ~ ablat` and `method = "FE"` the same R inverts it and gives `QE_Wld` 108.4337 against
metafopy's 25.0868; under Homebrew's R with OpenBLAS it failed there instead (checked 2026-12-01). metafopy's analytic Hessian of each of these models
is invertible. The print tests (`test_print_layout` in `test_rma_glmm.py` and `test_glmm_links.py`) mask the value of the `Wld` line for that reason.

`control={'hesspack': 'numDeriv'}` (or `'pracma'`, `'calculus'`), a non-empty `hessianCtrl`, `dnchgcalc='dFNCHypergeo'` or a `dnchgprec` restores the numerical
Hessian of metafor; see the [notes](differences-notes.md#rma_glmm) for the other options.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
res <- rma.glmm(ai = b.xci, n1i = nci, ci = b.xti, n2i = nti, data = dat.collins1985a,
                measure = "OR", model = "CM.EL", method = "FE")
res$se
```

```text
Warning messages:
1: 3 studies with NAs omitted from model fitting. 
2: Some yi/vi values are NA. 
[1] 0.09946104
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, rma_glmm

res = rma_glmm(ai='b.xci', n1i='nci', ci='b.xti', n2i='nti', data=datasets.load('dat.collins1985a'), measure='OR', model='CM.EL', method='FE')
print(res.se)
```

```text
UserWarning: 3 studies with NAs omitted from model fitting.
UserWarning: Some yi/vi values are NA.
[0.09955789]
```

</div>
</div>

### Location-scale fits with link="identity"

With `link='identity'` metafor maximises the likelihood over `Z alpha >= 0` with `constrOptim`, which stops when its barrier objective
changes by less than 1e-5 relative, so it ends about 1e-5 short of the maximum: the score of the scale coefficients is not zero there.
metafopy takes the optimiser's point and polishes it on the analytic score of the scale coefficients (Fisher scoring with an active set for
the rows with `tau2_i = 0`), so every identity-link fit ends at the maximum within `tau2_i >= 0`, which can lie on the boundary. On `dat.bcg`
log risk ratios with `mods = ~ ablat` and `scale = ~ ablat` (ML) the scale intercept is -0.0266587 in metafopy and -0.0266760 in metafor, a
relative difference of 6.5e-4, and metafopy's log-likelihood is the higher (-7.139288823 against -7.139288984). The fits of
`dat.bangertdrowns2004` with `mods = scale = ~ imag` differ by up to 1e-2 relative in the scale coefficients. The correctness cases are
`ls.fit.{ML,REML}.identity.{bd,bcg}`, `property.ls.fit.{ML,REML}.identity.{bd,bcg}` and `property.ls.links.{ML,REML}.bd`. `confint()`,
`profile()`, `permutest()` and `vif()` refit through the same fit, so their identity-link refits are polished too. The fit is not polished with
`optbeta=True`.

The identity-link likelihood can also have its maximum on a face where `tau2_i = 0` for some rows, which metafor's single start does not
always reach. After the polish, metafopy polishes again from derived starts (one on each face `z_i' alpha = 0` that is feasible on every row,
and one reflection of each scale slope when the scale model has a constant column) and keeps the end point with the higher log-likelihood,
when the gain is more than `1e-6` and the information projected on the face where the maximum lies is positive definite. No optimiser
runs for these starts: the barrier optimiser needs an interior start and drifts off a face maximum. The restart runs under the same
conditions as the log link's: `control={'restarts': True}` (the default), every scale coefficient free, `optbeta` off, no weights, and a scale
model with a column that is not constant. On the `ls.permutest.location.exact.ML.z.bcglat` data (`dat.bcg` `lat` as the location moderator and
the scale moderator), the refit at permutation 18 of the exact `permutest` ends at a log-likelihood of -12.6249 in R, with a `z` of 0.2490 for
the permuted moderator, and at -11.4294, with a `z` of -3.5966, here (checked 2026-11-26). The correctness case is
`ls.fit.ML.identity.bcglat.permuted18`. `control={'restarts': False}` gives R's single start, polished; the restart leaves out fixed
coefficients (`profile()` and `confint()` of a scale coefficient), `optbeta=True` and weights.

*Why:* the maximum-likelihood estimate of Viechtbauer and Lopez-Lopez (2022, equations 7 to 9) is the maximiser of the log-likelihood, not a
point within the optimiser's tolerance of it, and the correctness cases check the fit against an independent maximiser of the analytic
log-likelihood (checked 2026-11-16, R 4.6.2, metafor 5.2-1).

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
res <- rma(yi, vi, mods = ~ ablat, scale = ~ ablat, link = "identity", method = "ML", data = dat)
res$alpha
logLik(res)
```

```text
                [,1]
intrcpt -0.026676029
ablat    0.002052002
'log Lik.' -7.139288984 (df=4)
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import datasets, escalc, rma

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
res = rma('yi', 'vi', mods='~ ablat', scale='~ ablat', link='identity', method='ML', data=dat)
print(res.alpha)
print(round(float(res.fit_stats.loc['ll', 'ML']), 9))
```

```text
[-0.02665867  0.00205067]
-7.139288823
```

</div>
</div>

### Profile-likelihood bounds of the scale coefficients

`confint(res, alpha=j)` of a location-scale fit finds the values of the scale coefficient `j` at which twice the drop of the profile
log-likelihood reaches the chi-square cut-off. Two things differ from metafor 5.2-1, and both make metafopy's bound a crossing of
the profile where metafor's is not. First, the profile refits the other coefficients with `alpha_j` fixed, and metafor refits once,
from its default start, which can end at a lower local maximum: on the ML fit of `dat.bcg` log risk ratios with `mods = scale = ~
ablat`, R's refit at `a = 1.1` has jumped to the `tau2 = 0` branch and gives `2 (ll_max - ll)` = 3.86864, above the cut-off 3.84146,
where the continuous branch gives 3.13614. metafor therefore reports no lower bound ("Cannot obtain lower bound") and an upper bound
of 1.0198, and metafopy keeps the highest log-likelihood of several starts and finds 1.8030. On the same fit the upper bound of
`alpha.2` is 1.3812 in metafopy, where R prints `>0.4245` (checked 2026-11-18, R 4.6.2, metafor 5.2-1): metafopy also tries starts
beyond the line from the estimate, because the profile optimum there has `alpha.1` near -74, past every start of the line, while R's
refits from its default start sit on the `tau2 = 0` plateau at every value. Second, metafor searches the estimate
plus and minus the smaller of `10 |estimate|` and `10 crit se`, so a coefficient near zero gets a narrow interval: for the social
sciences coefficient of Table 2 of Viechtbauer and Lopez-Lopez (2022) metafor prints `<-4.6807 >5.7208`, where the paper has an
upper bound of 7.7000. metafopy searches `10 crit se` either side, so it finds 7.7000, and shows a bound that is still not crossed
with a `<` or `>` sign at the end of the interval, as metafor does. `confint(..., xlim=...)` reproduces metafor's interval, and
`profile()` draws the same refits as `confint()`. On the ML identity-link fit of `dat.bcg` log risk ratios with `mods = scale = ~ ablat`, metafor 5.2-1 gives NA for the lower bound of `alpha.1` because its refit from the default start fails, and metafopy gives the crossing -0.2143. The correctness cases are `ls.confint.scale.ML.bcg`, `ls.confint.scale.REML.bcg`,
`published.vl2022.table1.plci.size` and `published.vl2022.table2.plci.soc`.

*Why:* the profile likelihood of the paper (section 2.5.3) maximises the log-likelihood over the other coefficients, so a refit
that ends below the maximum is not the profile; and the paper's own bounds lie outside metafor's default interval, which the
paper's authors widened with `xlim` (checked 2026-11-16, R 4.6.2, metafor 5.2-1).

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
res <- rma(yi, vi, mods = ~ ablat, scale = ~ ablat, method = "ML", data = dat)
confint(res, alpha = 1)

dat2 <- dat.bangertdrowns2004
dat2$ni100 <- dat2$ni / 100
dat2$sci <- as.numeric(seq_len(48) %in% c(1, 2, 17, 20, 34, 36, 37, 40, 46))
dat2$soc <- as.numeric(seq_len(48) %in% c(6, 10, 12, 21, 25, 26, 27, 33, 35, 43, 47))
res2 <- rma(yi, vi, mods = ~ ni100, scale = ~ sci + soc, test = "knha", data = dat2)
confint(res2, alpha = 3)
```

```text
        estimate ci.lb  ci.ub
alpha.1  -4.9575    NA 1.0198

        estimate    ci.lb   ci.ub
alpha.3   0.5201 <-4.6807 >5.7208
```

</div>
<div markdown>

**Python, metafopy**

```python
from metafopy import confint, datasets, escalc, rma

dat = escalc(measure='RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=datasets.load('dat.bcg'))
res = rma('yi', 'vi', mods='~ ablat', scale='~ ablat', method='ML', data=dat)
print(confint(res, alpha=0))

dat2 = datasets.load('dat.bangertdrowns2004')
dat2['ni100'] = dat2['ni'] / 100
dat2['sci'] = [float(i in (1, 2, 17, 20, 34, 36, 37, 40, 46)) for i in range(1, 49)]
dat2['soc'] = [float(i in (6, 10, 12, 21, 25, 26, 27, 33, 35, 43, 47)) for i in range(1, 49)]
res2 = rma('yi', 'vi', mods='~ ni100', scale='~ sci + soc', test='knha', data=dat2)
print(confint(res2, alpha=2))
```

```text
        estimate     ci.lb  ci.ub
alpha.1  -4.9575 <-69.0010 1.8030
        estimate    ci.lb  ci.ub
alpha.3   0.5201 <-31.1917 7.7000
```

</div>
</div>

### selmodel(type="stepfun") with a precision measure

metafopy raises `InputError` for `type="stepfun"` with `prec`. metafor warns that the combination is undocumented and experimental, and fits it.
`type="stepfun"` with `decreasing=TRUE` and `type="stepcon"` keep metafor's behaviour: `prec` is ignored with a warning. The correctness cases
`selmodel.prec.sei.halfnorm.bangertdrowns2004`, `selmodel.prec.vi.halfnorm.bangertdrowns2004`, `selmodel.prec.ninv.halfnorm.bangertdrowns2004` and
`selmodel.prec.sqrtninv.halfnorm.bangertdrowns2004` cover `prec` on `type="halfnorm"`, the model `?selmodel` defines it for.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
res <- rma(yi, vi, data=dat.bangertdrowns2004, method="ML")
selmodel(res, type="stepfun", steps=c(0.025, 0.5, 1), prec="sei")
```

```text
Random-Effects Model (k = 48; tau^2 estimator: ML)

tau^2 (estimated amount of total heterogeneity): 0.0308 (SE = 0.0227)
tau (square root of estimated tau^2 value):      0.1755

Test for Heterogeneity:
LRT(df = 1) = 4.6718, p-val = 0.0307

Model Results:

estimate      se    zval    pval    ci.lb   ci.ub    
  0.1378  0.0881  1.5642  0.1178  -0.0349  0.3105    

Test for Selection Model Parameters:
LRT(df = 2) = 28.3186, p-val < .0001

Selection Model Results:

                     k  estimate      se     zval    pval   ci.lb   ci.ub      
0     < p <= 0.025  14    1.0000     ---      ---     ---     ---     ---      
0.025 < p <= 0.5    23    0.2030  0.1347  -5.9191  <.0001  0.0000  0.4669  *** 
0.5   < p <= 1      11    0.1575  0.1471  -5.7280  <.0001  0.0000  0.4458  *** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Warning message:
Adding a precision measure to this selection model is undocumented and experimental.
```

The log-likelihood of that fit is -4.1029.

</div>
<div markdown>

**Python, metafopy**

```python
# docs: skip
from metafopy import datasets, rma_uni, selmodel

res = rma_uni('yi', 'vi', data=datasets.load('dat.bangertdrowns2004'), method='ML')
selmodel(res, type='stepfun', steps=[0.025, 0.5, 1], prec='sei')
```

```text
metafopy.errors.InputError: Argument 'prec' cannot be used with type='stepfun': a step-function selection model with a precision measure is not defined (see docs/differences.md).
```

</div>
</div>

*Why:* no publication defines a step function with a precision measure: `?selmodel` names `prec` only for the continuous types (Preston et
al. 2004). In metafor's version the first interval has weight 1 in the normalising constant but `delta[0] / preci` for the observed p-value, so
its likelihood is not a density. Its estimates are the maximum of the density in which the first interval has weight 1 and the others
`delta[j] / preci`, and its log-likelihood exceeds that density's by the sum of `-log(preci_i)` over the studies in the first interval. That
inflates the LRT and shifts AIC, BIC and AICc. Vevea and Hedges (1995, Psychometrika 60:419-435, pp. 424-425) fix the first weight at 1. The
user chose rejection on 2026-11-15 (decision D3 in `agents/reviews/order-numerical-fixes-specs.md`); checked 2026-11-16, R 4.6.2, metafor 5.2-1.

### selmodel(type="stepfun") with a fixed first weight

metafopy raises `InputError` for a first `delta` other than 1 or `nan` on `type="stepfun"`, with or without `decreasing=TRUE`, and on
`type="stepcon"`. metafor fits `type="stepfun"` with the first weight as 1 in the normalising constant and `delta[1]` for the observed p-values, and
silently replaces `delta[1]` by 1 for `decreasing=TRUE` and for `"stepcon"`. Dividing every weight by the first gives the model you meant.

<div class="compare" markdown>
<div markdown>

**R, metafor 5.2-1**

```r
library(metafor)
res <- rma(yi, vi, data=dat.bangertdrowns2004, method="ML")
selmodel(res, type="stepfun", steps=c(0.025, 0.5, 1), delta=c(2, NA, NA))
```

```text
Random-Effects Model (k = 48; tau^2 estimator: ML)

tau^2 (estimated amount of total heterogeneity): 0.0274 (SE = 0.0262)
tau (square root of estimated tau^2 value):      0.1655

Test for Heterogeneity:
LRT(df = 1) = 1.8660, p-val = 0.1719

Model Results:

estimate      se    zval    pval    ci.lb   ci.ub    
  0.1057  0.0903  1.1703  0.2419  -0.0713  0.2827    

Test for Selection Model Parameters:
LRT(df = 2) = 21.0891, p-val < .0001

Selection Model Results:

                     k  estimate      se     zval    pval   ci.lb   ci.ub    
0     < p <= 0.025  14    2.0000     ---      ---     ---     ---     ---    
0.025 < p <= 0.5    23    0.4014  0.3273  -1.8290  0.0674  0.0000  1.0429  . 
0.5   < p <= 1      11    0.2764  0.2964  -2.4412  0.0146  0.0000  0.8574  * 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

With `delta=c(1, NA, NA)` the log-likelihood is -17.4217 and LRT 1.6810.

</div>
<div markdown>

**Python, metafopy**

```python
# docs: skip
import math

from metafopy import datasets, rma_uni, selmodel

res = rma_uni('yi', 'vi', data=datasets.load('dat.bangertdrowns2004'), method='ML')
selmodel(res, type='stepfun', steps=[0.025, 0.5, 1], delta=[2, math.nan, math.nan])
```

```text
metafopy.errors.InputError: The first value of 'delta' must be 1 or nan for this type of selection model: the weight of the first p-value interval is fixed at 1, so give the other weights relative to it (see docs/differences.md).
```

</div>
</div>

*Why:* with the other weights free, a fixed first weight `d0` only adds the constant `n1 * log(d0)` to the log-likelihood (`n1` the number of
observed p-values in the first interval), so the estimates are those of `d0 = 1` while the log-likelihood, LRT, AIC, BIC and AICc move. With every
weight fixed, metafor fits `1, d1, d2` in place of the relative weights you wrote (`c(0.5, 0.25, 0.125)` is fitted as `1 : 0.25 : 0.125`), so a
sensitivity analysis with a priori weights (Vevea and Woods 2005) is given other weights. Vevea and Hedges (1995, Psychometrika 60:419-435, pp.
424-425) and `?selmodel` fix the first weight at 1 to identify the model. The user chose rejection on 2026-11-17 (decision D1 in
`agents/reviews/order-todo-items-1-10-specs.md`; `agents/specs/selmodel-fixed-delta0/spec.md`); checked 2026-11-17, R 4.6.2, metafor 5.2-1.

## Everything else

The [detailed notes](differences-notes.md) hold the rest, grouped by topic:

- [Names, results and printing](differences-notes.md#names-results-and-printing)
- [Optimisers and flat likelihoods](differences-notes.md#optimisers-and-flat-likelihoods)
- [rma_glmm](differences-notes.md#rma_glmm)
- [Robust and cluster-robust fits](differences-notes.md#robust-and-cluster-robust-fits)
- [Plots](differences-notes.md#plots)
- [Individual functions](differences-notes.md#individual-functions)
- [Arguments, defaults and errors](differences-notes.md#arguments-defaults-and-errors)
- [Not ported](differences-notes.md#not-ported)
- [The audit](differences-notes.md#the-audit)
